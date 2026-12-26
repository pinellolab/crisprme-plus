#!/usr/bin/env python3
"""The run's own genotype stores, asked by region -- the questions ``Variants`` answers
from VCFs, answered from what a standard install actually has.

WHY THIS EXISTS. ``extract-flanks`` reconstructs each observed haplotype of a site, and
to do that it needs per-sample genotypes. Until now it could only get them from raw
VCFs. But the documented install does not ship raw VCFs: ``download_data_*.sh`` fetches
a prebuilt index (~50 GB) that brings the Dictionaries bundle, the Tier-1 phased
genotype store and the phased indel genotype store, and it offers the raw VCFs only as
the OTHER way to satisfy the dataset gate. So a user who followed the documented path
has every genotype the search used, sitting on their disk, and cannot run
extract-flanks -- nor the carrier roster, the oligo library or the validation panel
built on it. Asking them to download the VCFs a second time defeats the point of
shipping the index.

THE STORES ARE THE SAME GENOTYPES, VERIFIED. Against the HGDP+1kGP panel (4,091
samples), six windows on six chromosomes, Tier-1 versus bcftools on the VCFs the index
was built from: 2,429 of 2,429 records identical -- same records, same carrier set, the
same phased genotype on each.

TWO STORES, BECAUSE ONE DOES NOT HOLD EVERYTHING:

    Dictionaries/genotypes_<vcf>/gt_<chrom>.bin|.idx     SNVs  (tier1_genotypes)
    Dictionaries/indel_genotypes_<vcf>/gt_indel_<chrom>.tsv.gz
                                                        indels + MNVs
                                                              (build_indel_genotypes)

Tier-1 holds single-base ref and alt BY CONSTRUCTION -- it raises on anything else --
so reading it alone and calling the result "the variants here" would drop every indel
silently, and an indel is exactly what moves a target span and makes a flank worth
re-reading. Both are read, and a missing indel store is REPORTED, never treated as
"this window holds no indel".

WHAT THE STORES CANNOT ANSWER, said out loud rather than implied:

  * FILTER. The stores keep what the search read and no FILTER column, so this source
    cannot list the non-PASS records in a window the way the VCF source does. It
    returns that list as UNKNOWN rather than empty, because empty means "there are
    none" and that is a claim it is not entitled to make. ``--include-filtered`` is
    therefore refused against a store, instead of quietly writing a PASS-only sequence
    under a flag that promises otherwise.
"""

from __future__ import print_function

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_SCRIPTS = os.path.normpath(os.path.join(_HERE, os.pardir, "scripts"))
for _p in (_HERE, _SCRIPTS):
    if _p not in sys.path:
        sys.path.append(_p)

from variant_haplotypes import Allele, parse_gt  # noqa: E402


class StoreError(Exception):
    """Refusing, with the reason."""


# "we were not told", as distinct from "there are none". A caller that prints this
# list must print this marker, not an empty line.
FILTER_UNKNOWN = ("filtered-records-unknown"
                  "(read-from-the-genotype-store,-which-keeps-no-FILTER)")


def store_dirs(dictionaries_dir, vcf_name):
    """``(snv_dir, indel_dir)`` for a dataset, whether or not either is there."""
    return (os.path.join(dictionaries_dir, "genotypes_" + vcf_name),
            os.path.join(dictionaries_dir, "indel_genotypes_" + vcf_name))


def available(dictionaries_dir, vcf_name):
    """True when the SNV store is present -- the one this source cannot work without."""
    snv, _indel = store_dirs(dictionaries_dir, vcf_name)
    return os.path.isdir(snv)


class StoreVariants(object):
    """``Variants``' interface, served from the run's genotype stores.

    Deliberately the same shape as ``extract_flanks.Variants``: ``samples()`` and
    ``alleles(chrom, beg, end)`` returning ``([Allele], {line id: calls}, filtered)``.
    The caller that builds haplotypes must not need to know which of the two it got,
    or the two sources would drift into writing different haplotypes from the same
    genotypes -- which is the one thing a validation sequence may not do.
    """

    def __init__(self, dictionaries_dir, vcf_name, panel=None):
        self.dictionaries_dir = dictionaries_dir
        self.vcf_name = vcf_name
        self.panel = panel
        self.snv_dir, self.indel_dir = store_dirs(dictionaries_dir, vcf_name)
        if not os.path.isdir(self.snv_dir):
            raise StoreError(
                "no Tier-1 genotype store for %s at %s. That store is what the search "
                "itself read; without it this command has no genotypes and would "
                "write the reference sequence for every sample, which reads as 'nobody "
                "carries anything here'." % (vcf_name, self.snv_dir))
        self.indel_store_present = os.path.isdir(self.indel_dir)
        self._snv = {}      # chrom -> GenotypeReader
        self._indel = {}    # chrom -> IndelGenotypeReader or None
        self._notes = []
        if not self.indel_store_present:
            self._notes.append(
                "no phased indel genotype store for %s at %s: the SNVs of each window "
                "are read, its INDELS are not, so a haplotype that differs only by an "
                "indel is not written and the span of one that an indel moves is not "
                "adjusted. This is a gap in what was read, not a finding about the "
                "genome." % (vcf_name, self.indel_dir))

    # ---- what the caller may print about this source ---- #
    def notes(self):
        """Everything this source could not read, for the caller to say out loud."""
        return list(self._notes)

    def describe(self):
        return ("genotype store %s (SNVs%s)"
                % (self.vcf_name,
                   " + indels" if self.indel_store_present else ", NO indel store"))

    # ---- readers, opened once per chromosome ---- #
    def _snv_reader(self, chrom):
        if chrom not in self._snv:
            import tier1_genotypes
            b = os.path.join(self.snv_dir, "gt_%s.bin" % chrom)
            i = os.path.join(self.snv_dir, "gt_%s.idx" % chrom)
            if os.path.isfile(b) and os.path.isfile(i):
                self._snv[chrom] = tier1_genotypes.GenotypeReader(b, i)
            else:
                self._snv[chrom] = None
                self._notes.append(
                    "the genotype store of %s holds no %s: its rows are the reference "
                    "sequence alone, because no sample was checked there"
                    % (self.vcf_name, chrom))
        return self._snv[chrom]

    def _indel_reader(self, chrom):
        if chrom not in self._indel:
            self._indel[chrom] = None
            if self.indel_store_present:
                import build_indel_genotypes
                p = os.path.join(self.indel_dir, "gt_indel_%s.tsv.gz" % chrom)
                if os.path.isfile(p):
                    self._indel[chrom] = build_indel_genotypes.IndelGenotypeReader(p)
        return self._indel[chrom]

    def holds(self, chrom):
        """Whether any genotype of ``chrom`` can be read at all."""
        return self._snv_reader(chrom) is not None

    def samples(self):
        """Every sample on the store's axis, narrowed to the panel where one is given.

        Read off whichever chromosome is present: the axis is global to the dataset by
        construction (tier1_genotypes compiles one axis over the whole panel), so any
        chromosome answers for all of them.
        """
        for name in sorted(os.listdir(self.snv_dir)):
            if not name.startswith("gt_") or not name.endswith(".bin"):
                continue
            r = self._snv_reader(name[len("gt_"):-len(".bin")])
            if r is None:
                continue
            out = {r.sample_id(i) for i in range(r.n_samples())}
            return {s for s in out if self.panel is None or s in self.panel}
        raise StoreError(
            "the genotype store at %s holds no chromosome: it cannot say who was "
            "genotyped, and an empty panel would read as 'no sample carries anything'."
            % self.snv_dir)

    def alleles(self, chrom, beg, end, include_filtered=False):
        """``([Allele], {line id: calls}, filtered)`` over ``[beg, end)``, 0-based.

        ONE LINE PER RECORD, allele number 1. The stores are built from the datasets'
        normalised VCFs, where a multiallelic site is already split one ALT per line.
        Verified on a store CRISPRitz 2.10.0 enriched: every multiallelic position in it
        is a set of separate records whose genotypes are each written against their own
        ALT (G>A carrying 0|1 and 1|0, G>C carrying 1|0 at the same position). So each
        record is its own line with its own calls, exactly as the VCF source sees it.

        THAT IS A PROPERTY OF THE STORE, NOT OF THIS READER, and an older store does not
        have it. A dataset enriched by a CRISPRitz of 2.9.1 or earlier kept only the LAST
        ALT of a position its VCF writes on several records: such a store holds ZERO
        positions with more than one record -- measured, on the whole of chr21 of a
        published HGDP+1kGP build, 0 of 1,652,782, against 36,841 extra records in the
        2.10.0 build of the same panel. This reader returns what is there and cannot tell
        the difference. A search refuses such a store (``indel_window.precomputed_refusal``
        on a shipped one, ``reenrichment_refusal`` on one it would enrich beside); a
        caller reading a store directly should check it the same way.

        ``filtered`` is FILTER_UNKNOWN, never an empty list: see the module docstring.
        """
        if include_filtered:
            raise StoreError(
                "--include-filtered cannot be served from a genotype store: the stores "
                "keep what the search read and no FILTER column, so a non-PASS record "
                "can be neither written nor listed. Pass the dataset's VCFs to use it.")
        if end < beg:
            raise StoreError("alleles: end (%d) is before beg (%d)" % (end, beg))

        out, calls = [], {}
        reader = self._snv_reader(chrom)
        # the store's positions are 1-based, as a VCF writes them; the window here is
        # 0-based half-open, as the caller's reference slices are
        lo1, hi1 = beg + 1, end
        if reader is not None and hi1 >= lo1:
            for pos, ref, alt, carriers in reader.records_in(lo1, hi1,
                                                             with_carriers=True):
                got = self._calls_from_tokens(carriers)
                if not got:
                    continue
                lid = len(calls)
                calls[lid] = got
                out.append(Allele(pos, ref, alt, lid, 1))

        indels = self._indel_reader(chrom)
        if indels is not None:
            for pos, ref, alt in indels.indels():
                # an indel's reference footprint is [pos-1, pos-1+len(ref)); it belongs
                # to this window when that footprint touches it, not only when its
                # start does -- a deletion beginning before the window still changes
                # the bases inside it
                lo0 = int(pos) - 1
                if lo0 + len(ref) <= beg or lo0 >= end:
                    continue
                got = self._calls_from_dict(indels.carriers_dict(pos, ref, alt))
                if not got:
                    continue
                lid = len(calls)
                calls[lid] = got
                out.append(Allele(int(pos), ref, alt, lid, 1))

        out.sort(key=lambda a: (a.lo, a.hi, a.key))
        return out, calls, [FILTER_UNKNOWN]

    # ---- genotype decoding, shared with the VCF path ---- #
    def _keep(self, sample):
        return self.panel is None or sample in self.panel

    def _calls_from_tokens(self, tokens):
        """``{sample: (allele numbers, phased)}`` from ["sample:gt", ...].

        Uses the SAME parse_gt the VCF path uses, so "1|0" means the same thing on
        both and a haplotype cannot come out phased from one source and not the other.
        """
        out = {}
        for tok in tokens:
            sid, _, gt = tok.partition(":")
            if not gt or not self._keep(sid):
                continue
            alle, phased = parse_gt(gt)
            if any(x for x in alle if x):
                out[sid] = (alle, phased)
        return out

    def _calls_from_dict(self, mapping):
        out = {}
        for sid, gt in mapping.items():
            if not gt or not self._keep(sid):
                continue
            alle, phased = parse_gt(gt)
            if any(x for x in alle if x):
                out[sid] = (alle, phased)
        return out

    def close(self):
        for r in self._snv.values():
            if r is not None:
                try:
                    r.close()
                except Exception:  # noqa: BLE001 - closing must not mask a real error
                    pass
        self._snv.clear()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False
