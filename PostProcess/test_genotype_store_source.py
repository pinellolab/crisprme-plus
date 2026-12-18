#!/usr/bin/env python3
"""Tests for reading flank genotypes from the run's own stores.

THE CONTRACT UNDER TEST is "a drop-in for the VCF source": the caller that builds
haplotypes must not be able to tell which source it got, or the two would drift into
writing different haplotypes from the same genotypes -- the one thing a validation
sequence may not do. So most of these assert the SHAPE the VCF path produces
(``Allele`` objects, ``{line: {sample: (allele numbers, phased)}}``), not merely that
something came back.

The equivalence itself was measured on real data and is recorded in the commit: the
FASTA byte-identical, 178/178 alleles with matching per-sample calls. These tests pin
the behaviours that measurement cannot -- the refusals, the absences, and the cases a
real run happened not to contain.
"""

from __future__ import print_function

import gzip
import os
import shutil
import sys
import tempfile
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (_HERE, os.path.normpath(os.path.join(_HERE, os.pardir, "scripts"))):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import genotype_store_source as gss  # noqa: E402
import tier1_genotypes as t1  # noqa: E402
import test_extract_flanks as TEF  # noqa: E402  (its fixtures, reused)

VCF_NAME = "hg38_testpanel"

SAMPLES = {
    "S_EUR_M1": ("1000G", "EUR", "male"),
    "S_EUR_F1": ("1000G", "EUR", "female"),
    "S_AFR_M1": ("1000G", "AFR", "male"),
    "H_EAS_F1": ("HGDP", "EAS", "female"),
}


class Base(unittest.TestCase):
    """A dataset with both stores, laid out as a run keeps them."""

    SNVS = {
        # pos 1000: two carriers, one phased het each way
        (1000, "G"): ({"S_EUR_M1": "1|0", "S_EUR_F1": "0|1"}, "A"),
        # pos 1000, a SECOND alt at the same position (multiallelic, split one per line
        # as the normalised VCFs the stores are built from write it)
        (1000, "C"): ({"H_EAS_F1": "1|0"}, "A"),
        # pos 1010: homozygous, and an UNPHASED call
        (1010, "T"): ({"S_AFR_M1": "1|1", "H_EAS_F1": "0/1"}, "C"),
        # pos 2000: outside the windows these tests ask for
        (2000, "A"): ({"S_EUR_M1": "1|0"}, "G"),
    }
    # (pos, REF, ALT) -> tokens. The deletion at 1016 removes bases 1017-1018, so its
    # FOOTPRINT reaches into a window starting at 1017 even though its position does not.
    INDELS = {
        (1005, "C", "CAT"): "S_EUR_F1:1|0,H_EAS_F1:0|1",
        (1016, "CTG", "C"): "S_AFR_M1:1|0",
    }

    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="gss_")
        self.dicts = os.path.join(self.d, "Dictionaries")
        self.snv_dir = os.path.join(self.dicts, "genotypes_" + VCF_NAME)
        self.indel_dir = os.path.join(self.dicts, "indel_genotypes_" + VCF_NAME)
        os.makedirs(self.snv_dir)
        os.makedirs(self.indel_dir)
        axis = t1.build_sample_axis(SAMPLES)
        records = [(pos, alt, carriers, ref)
                   for (pos, alt), (carriers, ref) in self.SNVS.items()]
        t1.compile_genotypes(records, axis,
                             os.path.join(self.snv_dir, "gt_chr1.bin"),
                             os.path.join(self.snv_dir, "gt_chr1.idx"))
        with gzip.open(os.path.join(self.indel_dir, "gt_indel_chr1.tsv.gz"), "wt") as fh:
            for (pos, ref, alt), toks in sorted(self.INDELS.items()):
                fh.write("%d_%s_%s\t%s\n" % (pos, ref, alt, toks))

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def source(self, panel=None):
        return gss.StoreVariants(self.dicts, VCF_NAME, panel)

    @staticmethod
    def by_key(alleles, calls):
        """{(pos, ref, alt): calls} -- line ids are assignment order, not identity."""
        return {a.key: calls[a.line] for a in alleles}


class WhatItReads(Base):
    def test_the_calls_have_the_shape_the_vcf_path_produces(self):
        """{sample: (allele numbers, phased)} -- the form parse_calls returns, so the
        haplotype builder cannot tell the two sources apart."""
        src = self.source()
        alleles, calls, _f = src.alleles("chr1", 990, 1020)
        got = self.by_key(alleles, calls)
        self.assertEqual(got[(1000, "A", "G")],
                         {"S_EUR_M1": ((1, 0), True), "S_EUR_F1": ((0, 1), True)})
        # phase travels: an unphased call must not come back phased, or a PUTATIVE
        # haplotype would be reported as a real one
        self.assertEqual(got[(1010, "C", "T")],
                         {"S_AFR_M1": ((1, 1), True), "H_EAS_F1": ((0, 1), False)})
        src.close()

    def test_a_multiallelic_position_is_separate_lines_each_numbered_one(self):
        """The stores are built from normalised VCFs, one ALT per line, and each
        record's genotypes are written against its OWN alt. Merging them onto one line
        would make allele number 1 mean two different bases."""
        src = self.source()
        alleles, calls, _f = src.alleles("chr1", 990, 1005)
        at1000 = [a for a in alleles if a.key[0] == 1000]
        self.assertEqual(sorted(a.key[2] for a in at1000), ["C", "G"])
        self.assertEqual({a.number for a in at1000}, {1})
        self.assertNotEqual(len({a.line for a in at1000}), 1)
        self.assertEqual(self.by_key(alleles, calls)[(1000, "A", "C")],
                         {"H_EAS_F1": ((1, 0), True)})
        src.close()

    def test_indels_are_read_too_not_only_snvs(self):
        """Tier-1 holds single-base ref and alt BY CONSTRUCTION. Reading it alone and
        calling the result 'the variants here' drops every indel -- and an indel is
        what moves a target span and makes a flank worth re-reading."""
        src = self.source()
        alleles, _c, _f = src.alleles("chr1", 990, 1020)
        self.assertIn((1005, "C", "CAT"), {a.key for a in alleles})
        src.close()

    def test_an_indel_reaching_into_the_window_from_before_it_is_read(self):
        """A deletion starting before the window still changes the bases inside it, so
        membership is the record's FOOTPRINT, not its start position."""
        src = self.source()
        keys = {a.key for a in src.alleles("chr1", 1017, 1019)[0]}
        self.assertIn((1016, "CTG", "C"), keys)
        src.close()

    def test_records_outside_the_window_are_not_read(self):
        src = self.source()
        keys = {a.key for a in src.alleles("chr1", 990, 1005)[0]}
        self.assertNotIn((2000, "G", "A"), keys)
        src.close()

    def test_alleles_come_back_in_coordinate_order(self):
        src = self.source()
        alleles, _c, _f = src.alleles("chr1", 0, 3000)
        self.assertEqual([a.lo for a in alleles], sorted(a.lo for a in alleles))
        src.close()

    def test_the_window_is_half_open_as_the_callers_slices_are(self):
        """beg inclusive, end exclusive -- the convention of the reference slices the
        caller cuts, not the 1-based inclusive one the store records use."""
        src = self.source()
        # the SNV at 1-based 1000 sits at 0-based 999
        self.assertIn((1000, "A", "G"), {a.key for a in src.alleles("chr1", 999, 1000)[0]})
        self.assertNotIn((1000, "A", "G"),
                         {a.key for a in src.alleles("chr1", 1000, 1005)[0]})
        # AND THE EXCLUSIVE END ITSELF. Without a record sitting exactly one past the
        # window, making the end INCLUSIVE changes nothing any assertion can see --
        # an off-by-one that pulls an extra variant into every flank, and which the
        # byte-identical FASTA comparison also misses because the fixtures have no
        # record there. The 1010 SNV is one past this window's last base.
        self.assertNotIn((1010, "C", "T"),
                         {a.key for a in src.alleles("chr1", 1000, 1009)[0]},
                         "the window's end must be EXCLUSIVE")
        self.assertIn((1010, "C", "T"),
                      {a.key for a in src.alleles("chr1", 1000, 1010)[0]})
        src.close()


class WhoItReports(Base):
    def test_samples_are_the_stores_whole_axis(self):
        src = self.source()
        self.assertEqual(src.samples(), set(SAMPLES))
        src.close()

    def test_a_panel_narrows_both_the_samples_and_the_calls(self):
        src = self.source({"S_EUR_M1", "S_AFR_M1"})
        self.assertEqual(src.samples(), {"S_EUR_M1", "S_AFR_M1"})
        alleles, calls, _f = src.alleles("chr1", 990, 1020)
        got = self.by_key(alleles, calls)
        self.assertEqual(set(got[(1000, "A", "G")]), {"S_EUR_M1"})
        # a record whose only carriers are outside the panel is not an allele at all
        self.assertNotIn((1000, "A", "C"), got)
        src.close()

    def test_a_contig_the_store_has_no_file_for_is_reported_not_silently_empty(self):
        src = self.source()
        self.assertTrue(src.holds("chr1"))
        self.assertFalse(src.holds("chr9"))
        self.assertEqual(src.alleles("chr9", 0, 10 ** 6)[0], [])
        self.assertTrue(any("holds no chr9" in n for n in src.notes()), src.notes())
        src.close()


class WhatItRefuses(Base):
    def test_no_snv_store_is_refused_with_the_reason(self):
        shutil.rmtree(self.snv_dir)
        with self.assertRaises(gss.StoreError) as cm:
            self.source()
        self.assertIn("no Tier-1 genotype store", str(cm.exception))
        # and says what the damage would be, not just that it is missing
        self.assertIn("nobody carries anything", str(cm.exception))

    def test_a_missing_indel_store_is_a_stated_gap_not_a_finding(self):
        """Without it, a haplotype differing only by an indel is not written. Saying
        nothing would present that as 'this window holds no indel'."""
        shutil.rmtree(self.indel_dir)
        src = self.source()
        self.assertTrue(any("no phased indel genotype store" in n for n in src.notes()),
                        src.notes())
        self.assertTrue(any("gap in what was read" in n for n in src.notes()))
        # the SNVs are still read -- a missing indel store is not a dead source
        self.assertIn((1000, "A", "G"),
                      {a.key for a in src.alleles("chr1", 990, 1020)[0]})
        self.assertNotIn((1005, "C", "CAT"),
                         {a.key for a in src.alleles("chr1", 990, 1020)[0]})
        src.close()

    def test_include_filtered_is_refused_rather_than_quietly_ignored(self):
        """The flag promises the non-PASS records are IN the sequence you will order
        oligos against. A source with no FILTER column cannot keep that promise, and
        writing a PASS-only sequence under it would be the worst outcome."""
        src = self.source()
        with self.assertRaises(gss.StoreError) as cm:
            src.alleles("chr1", 990, 1020, include_filtered=True)
        self.assertIn("no FILTER column", str(cm.exception))
        src.close()

    def test_the_filtered_list_is_unknown_never_empty(self):
        """An empty list means 'there are none in your window'. This source cannot know
        that, and the difference is the whole point of the marker."""
        src = self.source()
        self.assertEqual(src.alleles("chr1", 990, 1020)[2], [gss.FILTER_UNKNOWN])
        self.assertNotEqual(src.alleles("chr1", 990, 1020)[2], [])
        src.close()

    def test_an_inverted_window_is_refused(self):
        src = self.source()
        with self.assertRaises(gss.StoreError):
            src.alleles("chr1", 2000, 1000)
        src.close()

    def test_a_home_reference_or_missing_call_is_not_a_carrier(self):
        """The store keeps alt-carriers, but a store written by another tool might
        carry a 0|0; it must not become a haplotype."""
        src = self.source()
        self.assertEqual(src._calls_from_tokens(["X:0|0", "Y:./.", "Z:1|0"]),
                         {"Z": ((1, 0), True)})
        src.close()


class WhereItLooks(unittest.TestCase):
    """_store_for only accepts a dataset the run actually searched."""

    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="gss_find_")
        self.dicts = os.path.join(self.d, "Dictionaries")
        os.makedirs(os.path.join(self.dicts, "genotypes_" + VCF_NAME))

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def test_available_sees_the_store(self):
        self.assertTrue(gss.available(self.dicts, VCF_NAME))
        self.assertFalse(gss.available(self.dicts, "some_other_panel"))

    def test_another_datasets_store_is_not_picked_up(self):
        """Using whatever store happens to be on disk would write the haplotypes of
        the wrong panel, which is worse than refusing."""
        import extract_flanks as ef
        self.assertIsNone(ef._store_for(self.dicts, None, None, ["a_panel_not_here"]))
        self.assertEqual(ef._store_for(self.dicts, None, None, [VCF_NAME])[1], VCF_NAME)

    def test_the_working_directory_is_searched(self):
        """An install is a folder holding Genomes/, Dictionaries/, PAMs/ and the rest,
        and every documented command is run from inside it. Leaving the CWD out made
        extract-flanks refuse with "no genotype store under Dictionaries/" while
        ./Dictionaries sat beside it."""
        import extract_flanks as ef
        here = os.getcwd()
        try:
            os.chdir(self.d)
            got = ef._store_for(None, None, None, [VCF_NAME])
            self.assertIsNotNone(got, "the store beside the working directory was missed")
            self.assertEqual(os.path.realpath(got[0]), os.path.realpath(self.dicts))
        finally:
            os.chdir(here)

    def test_the_dictionaries_folder_is_found_under_a_given_workdir(self):
        import extract_flanks as ef
        got = ef._store_for(None, self.d, None, [VCF_NAME])
        self.assertIsNotNone(got)
        self.assertEqual(os.path.realpath(got[0]), os.path.realpath(self.dicts))


class SameAnswerAsTheVcfSource(unittest.TestCase):
    """THE WHOLE POINT, in CI. The same variants, written once as a VCF and once as
    the two stores, run through extract-flanks: the sequences must be identical.

    Measured on real data too (the 2.10.1 HBB-1 run: FASTA byte-identical over 837
    sequences, every TSV column but `notes` identical). This pins it on a fixture so a
    change to either source has to keep them agreeing.
    """

    # (pos1, ref, alt, {sample: GT}, FILTER). Inside the flank window of the standard
    # row (its target sits at 0-based TARGET_AT), and each REF taken FROM the reference
    # so the records describe the contig the run reads rather than contradicting it.
    # A phased het pair, a homozygote, an unphased call, an insertion and a deletion,
    # so both stores are exercised.
    @staticmethod
    def _records():
        ref = TEF.REF
        at = TEF.TARGET_AT                     # 0-based start of the target
        def base(pos1):
            return ref[pos1 - 1]
        p1, p2 = at - 4, at + 26               # 1-based: just before and just after
        ins, dele = at + 30, at + 34
        return [
            (p1, base(p1), "A" if base(p1) != "A" else "C",
             {"S1": "1|0", "S2": "0|1"}, "PASS"),
            (p2, base(p2), "G" if base(p2) != "G" else "T",
             {"S3": "1|1", "S4": "0/1"}, "PASS"),
            (ins, base(ins), base(ins) + "TT", {"S2": "1|0"}, "PASS"),
            (dele, ref[dele - 1:dele + 2], base(dele), {"S5": "0|1"}, "PASS"),
        ]

    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="gss_equiv_")
        self.dicts = os.path.join(self.d, "Dictionaries")
        snv = os.path.join(self.dicts, "genotypes_" + VCF_NAME)
        indel = os.path.join(self.dicts, "indel_genotypes_" + VCF_NAME)
        os.makedirs(snv)
        os.makedirs(indel)
        meta = {s: ("1000G", "EUR", "male") for s in TEF.SAMPLES}
        axis = t1.build_sample_axis(meta)
        snvs, indels = [], []
        for pos, ref, alt, gts, _f in self._records():
            if len(ref) == 1 and len(alt) == 1:
                snvs.append((pos, alt, dict(gts), ref))
            else:
                indels.append((pos, ref, alt, gts))
        t1.compile_genotypes(snvs, axis, os.path.join(snv, "gt_chr1.bin"),
                             os.path.join(snv, "gt_chr1.idx"))
        with gzip.open(os.path.join(indel, "gt_indel_chr1.tsv.gz"), "wt") as fh:
            for pos, ref, alt, gts in sorted(indels):
                fh.write("%d_%s_%s\t%s\n"
                         % (pos, ref, alt,
                            ",".join("%s:%s" % (k, v) for k, v in sorted(gts.items()))))

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def _path(self, name):
        return os.path.join(self.d, name)

    def _run(self, **kw):
        genome = TEF.write_fasta(self._path("ref" + kw.get("tag", "")), "chr1", TEF.REF)
        table = TEF.write_targets(self._path("t%s.tsv" % kw.get("tag", "")),
                                  TEF.ROW, curated=True)
        out = self._path("out" + kw.get("tag", ""))
        TEF.F.run(targets=table, reference=genome, out=out,
                  samples=[TEF.write_samples(self._path("s.txt"), TEF.SAMPLES)],
                  vcfs=kw.get("vcfs", []), genotype_store=kw.get("store"),
                  window=30)
        return out

    def test_the_sequences_are_identical_from_either_source(self):
        vcf = TEF.write_vcf_gzip(self._path("v.vcf.gz"), self._records(),
                                 TEF.SAMPLES, "chr1")
        a = self._run(tag="a", vcfs=[vcf])
        b = self._run(tag="b", store=self.dicts)
        self.assertEqual(TEF.read_fasta(a + ".fa"), TEF.read_fasta(b + ".fa"))

    def test_every_column_but_notes_is_identical(self):
        vcf = TEF.write_vcf_gzip(self._path("v.vcf.gz"), self._records(),
                                 TEF.SAMPLES, "chr1")
        rows_a = TEF.read_tsv(self._run(tag="a", vcfs=[vcf]) + ".tsv")
        rows_b = TEF.read_tsv(self._run(tag="b", store=self.dicts) + ".tsv")
        self.assertEqual(len(rows_a), len(rows_b))
        self.assertTrue(rows_a, "the fixture produced no row, so this proves nothing")
        for ra, rb in zip(rows_a, rows_b):
            for col in ra:
                if col == "notes":
                    continue
                self.assertEqual(ra[col], rb[col],
                                 "column %r differs between the two sources" % col)

    def test_the_store_run_says_filter_is_unknown_on_every_row(self):
        """The one deliberate difference. Its ABSENCE would read as 'no filtered
        records in your window', which the stores cannot know."""
        rows = TEF.read_tsv(self._run(tag="b", store=self.dicts) + ".tsv")
        self.assertTrue(rows)
        notes = [r["notes"] for r in rows]
        self.assertTrue([n for n in notes if "filtered-records-unknown" in n], notes)
        # and NEVER a count, which would be a fact about the source dressed up as a
        # fact about the genome
        self.assertFalse([n for n in notes if "filtered-records-in-window" in n], notes)

    def test_two_stores_in_one_folder_are_refused_rather_than_guessed(self):
        os.makedirs(os.path.join(self.dicts, "genotypes_another_panel"))
        with self.assertRaises(TEF.F.FlankError) as cm:
            self._run(tag="c", store=self.dicts)
        self.assertIn("nothing says which one", str(cm.exception))


if __name__ == "__main__":
    unittest.main(verbosity=2)
