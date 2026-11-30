"""ADDITIVE carrier-zygosity companion writer (CRISPRme+).

Surfaces, per PHASE-RESOLVED variant off-target haplotype, how many copies of that
haplotype each carrier holds -- so a reader can tell a homozygous carrier from a
heterozygous one without re-deriving it from a VCF.

WHY IT EXISTS. ``observed_haplotypes._per_sample_variant_sets`` builds {slot -> variant
set} per individual and then folds identical slots together ("two identical slots (hom)
=> one set"). Collapsing to one set is right -- it IS one haplotype -- but the COUNT of
slots that held it is the zygosity, and it went nowhere. That is why ``extract-flanks``,
which keeps its own ``sample:slot`` list, can answer the question while every search
sidecar reports "unknown" on every row.

WHY A COMPANION AND NOT A COLUMN. The count belongs beside the carrier list, but
``Variant_samples_`` is read by every downstream consumer as a plain comma list of
sample ids, and both scorers address the finalized row by NEGATIVE INDEX -- so neither
reshaping that cell nor appending a column is safe. ``phase_confirmation_companion``
solved the identical problem the identical way, and this is deliberately its twin: same
identity key, same gate, same out-of-band file.

ONLY PHASE-RESOLVED HAPLOTYPES APPEAR, and absence is a statement. An unphased
individual's haplotypes are not resolved and cannot be -- the whole diploid alt
collection collapses into one PUTATIVE set -- so "how many copies of THIS haplotype" has
no answer and none is invented. Such a site is ABSENT here, meaning "not resolvable",
NOT "no homozygous carriers". (An unphased ``1/1`` call is still homozygous for the
VARIANT; that is a different statement from this one, and this file does not make it.)

ZYGOSITY IS REPORTED, NEVER RANKED. A heterozygous carrier is as usable as a homozygous
one -- allele-specific quantification handles it -- so nothing here filters, sorts or
warns on it.
"""

from __future__ import print_function

import io

# The identity key the phase-confirmation companion joins on, so a reader can join both
# to the report with one expression.
IDENTITY = ("Chromosome", "Position", "Direction", "crRNA", "DNA", "SNP")
COLUMNS = IDENTITY + ("Carrier_copies", "N_homozygous", "N_heterozygous")

HEADER_LINES = (
    "# CRISPRme+ carrier-zygosity companion. One row per PHASE-RESOLVED variant",
    "# off-target haplotype.",
    "#",
    "# Carrier_copies = sample:copies. 2 means that individual carries THIS haplotype",
    "#   on both chromosomes -- homozygous FOR THIS HAPLOTYPE.",
    "# N_homozygous / N_heterozygous = how many carriers of each, so the split needs",
    "#   no parsing.",
    "#",
    "# ZYGOSITY IS REPORTED, NEVER RANKED. A heterozygous carrier is as usable as a",
    "#   homozygous one -- allele-specific quantification handles it -- so nothing",
    "#   here filters, sorts or warns on it.",
    "#",
    "# ONLY PHASE-RESOLVED HAPLOTYPES ARE HERE, AND ABSENCE IS A STATEMENT. An",
    "#   unphased individual's haplotypes cannot be resolved, so 'how many copies of",
    "#   THIS haplotype' has no answer and none is invented: such a site is ABSENT",
    "#   from this file, which means 'not resolvable', NOT 'no homozygous carriers'.",
    "#   (An unphased 1/1 call is still homozygous for the VARIANT -- a different",
    "#   statement, which this file does not make.)",
    "#",
    "# Joins the report on Chromosome/Position/Direction/crRNA/DNA/SNP: the same key",
    "#   the phase-confirmation companion uses.",
)


def summarise(carrier_slots):
    """``(cell, n_homozygous, n_heterozygous)`` from ``{sample: copies}``.

    A copy count of 0 or less is not a carrier and is dropped rather than written as a
    zero: the file lists who carries the haplotype, and a row saying "carries it zero
    times" would be read as a carrier.
    """
    real = dict((s, int(n)) for s, n in (carrier_slots or {}).items() if int(n) > 0)
    cell = ",".join("%s:%d" % (s, n) for s, n in sorted(real.items())) or "NA"
    hom = sum(1 for n in real.values() if n >= 2)
    het = sum(1 for n in real.values() if n == 1)
    return cell, hom, het


def write_companion(out_path, rows):
    """Write the companion. Returns the number of data rows written.

    ``rows`` is a list of dicts carrying the identity columns plus ``Carrier_copies``,
    ``N_homozygous`` and ``N_heterozygous``. Writing NOTHING for an empty list is
    deliberate: a file of zero rows would read as "no haplotype has a homozygous
    carrier", which is not what an empty collection means.
    """
    if not rows:
        return 0
    with io.open(out_path, "w", encoding="utf-8", newline="") as fh:
        for line in HEADER_LINES:
            fh.write(line + "\n")
        fh.write("\t".join(COLUMNS) + "\n")
        for rec in rows:
            # NEVER A BLANK CELL. rec.get(c, "NA") covers a MISSING key but not a
            # present-and-empty one, and an empty cell is an absence with no stated
            # reason -- the thing every companion in this project refuses to write.
            fh.write("\t".join(
                (str(rec.get(c, "")).strip() or "NA") for c in COLUMNS) + "\n")
    return len(rows)
