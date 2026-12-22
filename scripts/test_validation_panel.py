#!/usr/bin/env python3
"""Tests for the validation panel.

WHAT THESE TESTS ARE AIMED AT. Across nine review rounds on this workflow, two failure
patterns recurred: a test PINNED A DEFECT AS THE CONTRACT (four times), and a claim
about the pipeline was CONTRADICTED BY THE PRODUCING FILE (five times). So:

  * every assertion that could pass vacuously reads a PARSED CELL, not the file text.
    An ``assertIn("CONFIRMED", text)`` passes when the legend says "CONFIRMED" and
    every row says n/a -- that exact trap made a whole suite meaningless once.
  * the fixtures spell the REAL column names, taken from the producing modules:
    TSV_COLUMNS in extract_flanks, COLUMNS in haplotype_scores and carrier_roster,
    COMPANION_HEADER in observed_haplotypes_companion. ``test_fixtures_match_the_real_
    producers`` imports them and fails if a fixture has drifted.
"""

from __future__ import print_function

import io
import os
import re
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import validation_panel as vp  # noqa: E402

FLANK_HEADER = (
    "row_id\trank\tguide\tchrom\ttarget_start\ttarget_end\ttarget_strand\thaplotype\t"
    "fasta_id\tflank_len\ttarget_found\ttarget_sequence\tprotospacer_on_strand\t"
    "n_carriers\tcarriers\tvariants\tbulge_type\tnotes")


def flank_row(row_id, chrom="chr1", start=1000, end=1022, found="yes",
              variants="chr1_1005_A_G", rank=1, hap="hap1", carriers="NA18507:0"):
    return "\t".join(str(c) for c in (
        row_id, rank, "GTTGAC" + "A" * 14 + "NGG", chrom, start, end, "+", hap,
        "row%s_%s" % (row_id, hap), 32, found, "ACGT" * 8, "ACGT" * 8,
        1, carriers, variants, "none", "-"))


def write(path, *lines):
    with io.open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


class PanelTest(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="panel_test_")
        self.out = os.path.join(self.dir, "panel.tsv")
        self.flanks = write(
            os.path.join(self.dir, "flanks.tsv"),
            "# extract-flanks legend line, prose that is not a header",
            FLANK_HEADER,
            flank_row(1),
            flank_row(2, start=2000, end=2022, variants="chr1_2500_C_T"),  # in padding
            flank_row(3, start=3000, end=3022, found="no",
                      variants="chr1_3005_G_A"))

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    # ---------- reading the two header styles this pipeline really ships

    def test_hash_prefixed_header_is_a_header_not_a_comment(self):
        """observed_haplotypes.tsv's header IS a '#' line.

        Skipping every '#' line -- the obvious reading -- eats it and then names every
        column after the first DATA row. The rows would still parse, so nothing would
        look wrong; the values would simply be attached to the wrong names.
        """
        p = write(os.path.join(self.dir, "oh.tsv"),
                  "#Chromosome\tSite_start\tPhase\tN_carriers",
                  "chr1\t999\tCONFIRMED\t12")
        rows = list(vp.read_tsv(p))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["Chromosome"], "chr1")
        self.assertEqual(rows[0]["Phase"], "CONFIRMED")

    def test_bare_header_after_hash_legend_keeps_every_data_row(self):
        """The other style: prose '#' legend, then a bare header.

        The bug to avoid is the mirror of the one above -- treating the last legend
        line as the header and then reading the real header as data.
        """
        rows = list(vp.read_tsv(self.flanks))
        self.assertEqual(len(rows), 3)
        self.assertEqual([r["row_id"] for r in rows], ["1", "2", "3"])
        self.assertEqual(rows[0]["chrom"], "chr1")

    def test_prose_hash_line_is_never_mistaken_for_a_header(self):
        p = write(os.path.join(self.dir, "prose.tsv"),
                  "# a legend with spaces in its first field",
                  "chrom\tvalue", "chr1\t7")
        rows = list(vp.read_tsv(p))
        self.assertEqual(rows, [{"chrom": "chr1", "value": "7"}])

    def test_a_quote_in_a_cell_does_not_swallow_the_next_line(self):
        """TSV is not CSV. The default dialect once turned four lines into two rows."""
        p = write(os.path.join(self.dir, "q.tsv"),
                  'chrom\tnote', 'chr1\there is a " quote', 'chr2\tplain')
        rows = list(vp.read_tsv(p))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[1]["chrom"], "chr2")

    def test_a_truncated_row_refuses_rather_than_reading_as_absent(self):
        p = write(os.path.join(self.dir, "t.tsv"), "a\tb\tc", "1\t2")
        with self.assertRaises(vp.PanelError) as cm:
            list(vp.read_tsv(p))
        self.assertIn("truncated", str(cm.exception))

    # ---------- the three different absences

    def test_an_input_not_given_reads_not_supplied_never_blank_or_zero(self):
        vp.build(self.out, flanks=self.flanks, log=lambda m: None)
        rows = list(vp.read_tsv(self.out))
        self.assertTrue(rows)
        for r in rows:
            self.assertEqual(r["crispr_bulge"], vp.NOT_SUPPLIED)
            self.assertEqual(r["phase"], vp.NOT_SUPPLIED)
            self.assertEqual(r["gene"], vp.NOT_SUPPLIED)
            self.assertEqual(r["has_orderable_carrier"], vp.NOT_SUPPLIED)

    def test_never_a_blank_cell_anywhere_in_the_output(self):
        """A blank reads as 'no' to a spreadsheet and as 'unknown' to a person."""
        vp.build(self.out, flanks=self.flanks, log=lambda m: None)
        for r in vp.read_tsv(self.out):
            for col in vp.COLUMNS:
                self.assertTrue(str(r[col]).strip(),
                                "%s was blank on row_id=%s" % (col, r["row_id"]))

    def test_an_input_given_but_silent_on_a_row_reads_not_joined(self):
        """Different fact from 'not supplied', and from 'none'."""
        scores = write(os.path.join(self.dir, "s.tsv"),
                       "chrom\tvariant_set\tcrispr_bulge\tabove_threshold",
                       "chr1\tchr1_1005_A_G\t0.42\tyes")
        vp.build(self.out, flanks=self.flanks, scores=scores, log=lambda m: None)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_id["1"]["crispr_bulge"], "0.42")
        self.assertEqual(by_id["3"]["crispr_bulge"], vp.NOT_JOINED)
        self.assertNotEqual(by_id["3"]["crispr_bulge"], vp.NOT_SUPPLIED)

    # ---------- the join that matched half a real shortlist

    def test_variants_outside_the_target_span_are_not_part_of_the_key(self):
        """extract-flanks lists the WINDOW; the scorers mean the TARGET.

        Row 2's only variant sits at 2500, outside its 2000-2022 target. Joining the
        raw window sets made rows like it look like misses; they are not -- they carry
        no variant the score was computed on.
        """
        self.assertEqual(vp.variants_in_span("chr1_2500_C_T", 2000, 2022), "")
        self.assertEqual(vp.variants_in_span("chr1_2005_C_T", 2000, 2022),
                         "chr1_2005_C_T")
        vp.build(self.out, flanks=self.flanks, log=lambda m: None)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_id["2"]["variants"], "none-inside-the-target")
        self.assertEqual(by_id["2"]["n_variants"], "0")

    def test_underscore_contigs_keep_their_alleles(self):
        """hg38 ships ~500 of them. Splitting from the LEFT once produced a false YES."""
        tok = "chr1_KI270713v1_random_5000_A_G"
        self.assertEqual(vp.variants_in_span(tok, 4990, 5010), tok)
        self.assertEqual(vp.variants_in_span(tok, 1, 10), "")

    def test_variant_order_does_not_change_the_key(self):
        self.assertEqual(vp.norm_variants("b,a"), vp.norm_variants("a,b"))

    # ---------- phase comes from the only file that carries it

    def test_phase_is_read_from_observed_haplotypes(self):
        hap = write(os.path.join(self.dir, "oh.tsv"),
                    "#Chromosome\tSite_start\tVariant_info_genome\tPhase\tN_carriers",
                    "chr1\t999\tchr1_1005_A_G\tCONFIRMED\t12",
                    "chr1\t2999\tchr1_3005_G_A\tPUTATIVE\t3")
        vp.build(self.out, flanks=self.flanks, haplotypes=hap, log=lambda m: None)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        # read the CELL, not the legend -- the legend names both words on every run
        self.assertEqual(by_id["1"]["phase"], "CONFIRMED")
        self.assertEqual(by_id["3"]["phase"], "PUTATIVE")
        self.assertEqual(by_id["2"]["phase"], vp.NOT_JOINED)

    # ---------- phase comes from the per-chromosome companions

    def _phase_files(self):
        a = write(os.path.join(self.dir, "chr1.phase_confirmation.tsv"),
                  "# dict-less phase-confirmation companion, prose legend",
                  "Chromosome\tPosition\tDirection\tcrRNA\tDNA\tSNP\t"
                  "Phase_Confirmation",
                  "chr1\t999\t+\tGTT\tGTT\tchr1_1005_A_G\tCONFIRMED")
        b = write(os.path.join(self.dir, "chr2.phase_confirmation.tsv"),
                  "Chromosome\tPosition\tDirection\tcrRNA\tDNA\tSNP\t"
                  "Phase_Confirmation",
                  "chr1\t2999\t+\tGTT\tGTT\tchr1_3005_G_A\tPUTATIVE")
        return [a, b]

    def test_phase_companions_are_per_chromosome_and_all_are_read(self):
        """A run writes one beside each chromosome. Reading only the first would
        report the rest as unphased, which is a false negative, not a gap."""
        vp.build(self.out, flanks=self.flanks, phase=self._phase_files(),
                 log=lambda m: None)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_id["1"]["phase"], "CONFIRMED")
        self.assertEqual(by_id["3"]["phase"], "PUTATIVE")   # from the SECOND file
        self.assertEqual(by_id["2"]["phase"], vp.NOT_JOINED)

    def test_a_haplotype_confirmed_in_one_alignment_and_not_another_is_putative(self):
        """Not seen on the manuscript run -- 129,888 keys, zero conflicts -- but
        assuming it cannot happen is how a false CONFIRMED gets shipped."""
        f = write(os.path.join(self.dir, "mixed.phase_confirmation.tsv"),
                  "Chromosome\tSNP\tPhase_Confirmation",
                  "chr1\tchr1_1005_A_G\tCONFIRMED",
                  "chr1\tchr1_1005_A_G\tPUTATIVE")
        ix = vp.load_phase([f])
        self.assertEqual(ix[("chr1", "chr1_1005_A_G")],
                         "PUTATIVE(mixed-across-alignments)")

    def test_observed_haplotypes_NA_phase_is_not_reported_as_a_verdict(self):
        """On the real 2.10.1 runs that column is the literal string NA on every one
        of its rows: the companion is rebuilt from integrated_results, which carries
        no phase. Printing NA reads like a verdict and is not one."""
        hap = write(os.path.join(self.dir, "oh_na.tsv"),
                    "#Chromosome\tVariant_info_genome\tPhase\tAF",
                    "chr1\tchr1_1005_A_G\tNA\t0.001")
        vp.build(self.out, flanks=self.flanks, haplotypes=hap, log=lambda m: None)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_id["1"]["phase"], "not-recorded(source-carries-no-phase)")

    def test_the_phase_companion_wins_over_observed_haplotypes(self):
        hap = write(os.path.join(self.dir, "oh_na2.tsv"),
                    "#Chromosome\tVariant_info_genome\tPhase",
                    "chr1\tchr1_1005_A_G\tNA")
        vp.build(self.out, flanks=self.flanks, haplotypes=hap,
                 phase=self._phase_files(), log=lambda m: None)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_id["1"]["phase"], "CONFIRMED")

    def test_phase_is_not_supplied_when_no_phase_input_is_given(self):
        vp.build(self.out, flanks=self.flanks, log=lambda m: None)
        for r in vp.read_tsv(self.out):
            self.assertEqual(r["phase"], vp.NOT_SUPPLIED)

    def test_padding_only_variants_never_borrow_another_sites_facts(self):
        """THE REAL CASE, not the both-empty one.

        extract-flanks lists every record in the WINDOW; this file narrows them to the
        target. A row whose variants all sit in the padding narrows to empty while its
        raw set is non-empty -- the common case, not an edge one. The guard used to
        fire only when BOTH were empty, so such a row looked up (chrom, "") first and
        took whatever sat there. The scored companion writes variant_set = variants or
        "-", so that bucket is routinely populated: the row came back carrying another
        site's score, its above_threshold, its carrier count, and another haplotype's
        phase, on the file a bench scientist cuts a panel from.
        """
        flanks = write(os.path.join(self.dir, "pad.tsv"), FLANK_HEADER,
                       flank_row(2, start=2000, end=2022, variants="chr1_2500_C_T"))
        scores = write(os.path.join(self.dir, "s_dash.tsv"),
                       "chrom\tvariant_set\tcrispr_bulge\tabove_threshold\tn_carriers",
                       "chr1\t-\t0.99\tyes\t4091")
        phase = write(os.path.join(self.dir, "p_na.tsv"),
                      "Chromosome\tSNP\tPhase_Confirmation",
                      "chr1\tNA\tCONFIRMED")
        vp.build(self.out, flanks=flanks, scores=scores, phase=[phase],
                 log=lambda m: None)
        r = list(vp.read_tsv(self.out))[0]
        self.assertEqual(r["variants"], "none-inside-the-target")
        for col in ("crispr_bulge", "above_threshold", "phase"):
            self.assertEqual(r[col], vp.NOT_JOINED,
                             "%s was taken from an unrelated row" % col)

    def test_an_empty_variant_set_is_not_an_index_key(self):
        """('chr1', '') is a TRUTHY tuple, so it sailed past index_by's falsy-key
        check and created a bucket matching every blank/NA/'-' variant cell."""
        self.assertEqual(vp._vkey("chr1", ""), "")
        self.assertEqual(vp._vkey("chr1", "-"), "")
        self.assertEqual(vp._vkey("chr1", "NA"), "")
        self.assertEqual(vp._vkey("chr1", "chr1_1_A_G"), ("chr1", "chr1_1_A_G"))

    def test_a_reference_flank_matches_no_library_member(self):
        """AN EMPTY VARIANT SET IS NOT A KEY. Keying the library on the variant set
        put every reference flank of a chromosome in the same (chrom, "") bucket, so
        each matched whichever member landed there: 432 of 598 rows came back
        'in-library' on a real guide, for a library of 264 members over 275
        target-bearing rows. The library carries row_id and haplotype; those are the
        key."""
        flanks = write(os.path.join(self.dir, "libref.tsv"), FLANK_HEADER,
                       flank_row(1, hap="ref", variants=""),
                       flank_row(1, hap="hap1", variants="chr1_1005_A_G"))
        lib = write(os.path.join(self.dir, "lib.tsv"),
                    "row_id\thaplotype\tchrom\tvariants\tbarcode",
                    "1\thap1\tchr1\tchr1_1005_A_G\tACGTACGTA")
        vp.build(self.out, flanks=flanks, library=lib, log=lambda m: None)
        by_hap = {r["haplotype"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_hap["hap1"]["oligo_barcode"], "ACGTACGTA")
        self.assertEqual(by_hap["ref"]["oligo_barcode"], "not-in-library")
        self.assertIn("in-library", by_hap["hap1"]["suggested_assay"])
        self.assertIn("synthesise-it", by_hap["ref"]["suggested_assay"])

    def test_a_reference_flank_matches_no_variant_keyed_table(self):
        """The same guard, for the score and haplotype tables: a source row that
        happens to carry an empty variant cell must not become every reference
        flank's answer."""
        flanks = write(os.path.join(self.dir, "ref2.tsv"), FLANK_HEADER,
                       flank_row(1, hap="ref", variants=""))
        scores = write(os.path.join(self.dir, "s_empty.tsv"),
                       "chrom\tvariant_set\tcrispr_bulge",
                       "chr1\t\t0.99")
        vp.build(self.out, flanks=flanks, scores=scores, log=lambda m: None)
        row = list(vp.read_tsv(self.out))[0]
        self.assertEqual(row["crispr_bulge"], vp.NOT_JOINED)

    def test_a_reference_flank_is_not_counted_as_a_join_miss(self):
        """extract-flanks writes the REFERENCE flank of every row -- 300 of the 598
        rows on a real guide. It carries no variants, so a variant-keyed table can
        never speak for it. Counting those as misses once turned a 77% join into a
        reported 28% and sent me hunting a bug that did not exist."""
        flanks = write(os.path.join(self.dir, "withref.tsv"), FLANK_HEADER,
                       flank_row(1, hap="ref", variants=""),
                       flank_row(2, variants="chr1_1005_A_G"))
        scores = write(os.path.join(self.dir, "s2.tsv"),
                       "chrom\tvariant_set\tcrispr_bulge",
                       "chr1\tchr1_1005_A_G\t0.5")
        said = []
        vp.build(self.out, flanks=flanks, scores=scores, log=said.append)
        joined = [m for m in said if "score-joined: 1" in m]
        notjoinable = [m for m in said
                       if "score-not-joinable(reference-flank): 1" in m]
        self.assertTrue(joined, said)
        self.assertTrue(notjoinable, said)
        # and with nothing genuinely missed, there is no warning at all
        self.assertFalse([m for m in said if "WARNING" in m], said)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_id["1"]["variants"], "none-inside-the-target")

    def test_a_reference_flank_phase_cell_says_it_has_no_variants(self):
        flanks = write(os.path.join(self.dir, "withref2.tsv"), FLANK_HEADER,
                       flank_row(1, hap="ref", variants=""))
        vp.build(self.out, flanks=flanks, phase=self._phase_files(),
                 log=lambda m: None)
        row = list(vp.read_tsv(self.out))[0]
        self.assertEqual(row["phase"], "n/a(reference-flank-has-no-variants)")

    # ---------- the roster, collapsed

    def test_roster_joins_on_row_id_and_puts_buyable_carriers_first(self):
        roster = write(
            os.path.join(self.dir, "r.tsv"),
            "row_id\thaplotype\tindividual\torderable_accession\tzygosity",
            "1\thap1\tNA12878\tno(not-in-catalogue)\theterozygous",
            "1\thap1\tNA18507\tyes:GM18507\thomozygous",
            "1\thap1\tHG00096\tno(not-in-catalogue)\theterozygous",
            "1\thap1\tHG00097\tno(not-in-catalogue)\theterozygous")
        vp.build(self.out, flanks=self.flanks, roster=roster, max_examples=2,
                 log=lambda m: None)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_id["1"]["has_orderable_carrier"], "yes")
        self.assertTrue(by_id["1"]["example_carriers"].startswith("NA18507"),
                        by_id["1"]["example_carriers"])
        # the examples are capped, and the cap SAYS so rather than looking complete
        self.assertIn("(+2 more)", by_id["1"]["example_carriers"])
        self.assertEqual(by_id["1"]["example_orderable_individuals"], "NA18507")
        self.assertEqual(by_id["2"]["has_orderable_carrier"], vp.NOT_JOINED)

    def test_a_reference_flank_never_inherits_a_haplotypes_carriers(self):
        """row_id NAMES THE INPUT ROW, NOT THE HAPLOTYPE. extract-flanks emits several
        lines per row_id -- the reference flank and one per distinct haplotype -- so
        keying the roster on row_id alone hands all of them the same carrier list. On a
        real guide that attached carriers to 400 of 598 rows when only 275 bear their
        target: the REFERENCE sequence of a site was reported as carried by the people
        who carry a VARIANT of it. A false statement about named individuals."""
        flanks = write(os.path.join(self.dir, "pair.tsv"), FLANK_HEADER,
                       flank_row(1, hap="ref", variants=""),
                       flank_row(1, hap="hap1", variants="chr1_1005_A_G"))
        roster = write(os.path.join(self.dir, "r3.tsv"),
                       "row_id\thaplotype\tindividual\torderable_accession",
                       "1\thap1\tNA18507\tyes:GM18507")
        vp.build(self.out, flanks=flanks, roster=roster, log=lambda m: None)
        by_hap = {r["haplotype"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_hap["hap1"]["example_carriers"], "NA18507")
        self.assertEqual(by_hap["hap1"]["has_orderable_carrier"], "yes")
        self.assertEqual(by_hap["ref"]["example_carriers"], vp.NOT_JOINED)
        self.assertEqual(by_hap["ref"]["has_orderable_carrier"], vp.NOT_JOINED)
        # and the reference row must not be routed to an amplicon on that line
        self.assertNotIn("amplicon-on-a-carrier-line",
                         by_hap["ref"]["suggested_assay"])

    def test_counts_come_from_the_scores_file_not_recounted_from_the_roster(self):
        """Recomputing a count from however many roster rows are present is how two
        files start disagreeing. n_carriers must be the scorer's number."""
        scores = write(os.path.join(self.dir, "s.tsv"),
                       "chrom\tvariant_set\tn_carriers",
                       "chr1\tchr1_1005_A_G\t117")
        roster = write(os.path.join(self.dir, "r.tsv"),
                       "row_id\thaplotype\tindividual\torderable_accession\t"
                       "panel_size\tcarrier_frequency",
                       "1\thap1\tNA18507\tyes:GM18507\t3202\t0.0366")
        vp.build(self.out, flanks=self.flanks, scores=scores, roster=roster,
                 log=lambda m: None)
        by_id = {r["row_id"]: r for r in vp.read_tsv(self.out)}
        self.assertEqual(by_id["1"]["n_carriers"], "117")   # the scorer's, not 1
        # THE DENOMINATOR IS THE ROSTER'S. haplotype_scores does not write panel_size
        # at all -- this test used to ask it for one, and so pinned as the contract a
        # column that could only ever read "unknown".
        self.assertEqual(by_id["1"]["panel_size"], "3202")
        self.assertEqual(by_id["1"]["carrier_frequency"], "0.0366")

    # ---------- routing

    def test_assay_routing_covers_every_case(self):
        ns = vp.NOT_SUPPLIED
        self.assertEqual(vp.suggested_assay("yes", "no", True),
                         "none(does-not-bear-the-target)")
        self.assertEqual(vp.suggested_assay("yes", "yes", False),
                         "amplicon-on-a-carrier-line or stand-in-oligo(synthesise-it)")
        self.assertEqual(vp.suggested_assay("yes", "yes", True),
                         "amplicon-on-a-carrier-line or stand-in-oligo(in-library)")
        self.assertEqual(vp.suggested_assay("no", "yes", False),
                         "stand-in-oligo(synthesise-it)")
        self.assertIn("no-roster-given", vp.suggested_assay(ns, "yes", False))

    def test_a_row_that_does_not_bear_the_target_says_so_and_sorts_last(self):
        """Its carriers have the sequence, not the risk. Keeping it visible beats
        dropping it silently, and it must never head a panel."""
        vp.build(self.out, flanks=self.flanks, log=lambda m: None)
        rows = list(vp.read_tsv(self.out))
        self.assertEqual(rows[-1]["row_id"], "3")
        self.assertEqual(rows[-1]["suggested_assay"],
                         "none(does-not-bear-the-target)")

    def test_bearing_only_drops_them_and_the_count_is_reported(self):
        said = []
        n, _ = vp.build(self.out, flanks=self.flanks, bearing_only=True,
                        log=said.append)
        self.assertEqual(n, 2)
        self.assertTrue(any("dropped-not-bearing-the-target: 1" in m for m in said),
                        said)

    # ---------- ordering

    def test_scored_rows_lead_and_an_unscored_one_does_not_ride_a_zero(self):
        scores = write(os.path.join(self.dir, "s.tsv"),
                       "chrom\tvariant_set\tcrispr_bulge",
                       "chr1\tchr1_1005_A_G\t0.9")
        vp.build(self.out, flanks=self.flanks, scores=scores, log=lambda m: None)
        rows = [r for r in vp.read_tsv(self.out) if r["target_found"] == "yes"]
        self.assertEqual(rows[0]["row_id"], "1")
        self.assertEqual(rows[0]["crispr_bulge"], "0.9")

    # ---------- refusals

    def test_no_rows_refuses_instead_of_writing_an_empty_panel(self):
        empty = write(os.path.join(self.dir, "e.tsv"), FLANK_HEADER)
        with self.assertRaises(vp.PanelError) as cm:
            vp.build(self.out, flanks=empty, log=lambda m: None)
        self.assertIn("nothing to validate", str(cm.exception))
        self.assertFalse(os.path.exists(self.out))

    def test_bearing_only_dropping_everything_says_which_filter_did_it(self):
        only_no = write(os.path.join(self.dir, "n.tsv"), FLANK_HEADER,
                        flank_row(1, found="no"))
        with self.assertRaises(vp.PanelError) as cm:
            vp.build(self.out, flanks=only_no, bearing_only=True, log=lambda m: None)
        self.assertIn("--bearing-only", str(cm.exception))

    def test_flanks_is_required_and_says_why(self):
        with self.assertRaises(vp.PanelError) as cm:
            vp.build(self.out, scores="x", log=lambda m: None)
        self.assertIn("target_found", str(cm.exception))

    def test_zero_examples_is_rejected(self):
        rc = vp.main(["--flanks", self.flanks, "--out", self.out,
                      "--max-examples", "0"])
        self.assertEqual(rc, 2)

    # ---------- the file as a whole

    def test_the_header_names_every_input_including_the_ones_not_given(self):
        vp.build(self.out, flanks=self.flanks, log=lambda m: None)
        with io.open(self.out, encoding="utf-8") as fh:
            head = fh.read()
        for label in ("scores", "roster", "haplotypes", "annotation", "library"):
            self.assertIn("%-12s NOT SUPPLIED" % label, head)

    def test_the_output_is_readable_back_and_carries_every_column(self):
        vp.build(self.out, flanks=self.flanks, log=lambda m: None)
        rows = list(vp.read_tsv(self.out))
        self.assertEqual(sorted(rows[0].keys()), sorted(vp.COLUMNS))

    def test_a_low_join_rate_is_reported_but_not_called_a_failure(self):
        """A LOW RATE IS USUALLY CORRECT, so it must not read like an error.
        Measured against the dataset the search itself used: of 201 unjoined rows
        carrying variants, 142 (71%) hold variants the search never reports -- those
        haplotypes are not off-targets. extract-flanks enumerates every haplotype
        observed at a site; the scorer holds only the ones the search scored. Calling
        that a WARNING sent me hunting a data mismatch that did not exist."""
        said = []
        scores = write(os.path.join(self.dir, "s.tsv"),
                       "chrom\tvariant_set\tcrispr_bulge",
                       "chr1\tchr1_1005_A_G\t0.9")
        vp.build(self.out, flanks=self.flanks, scores=scores, log=said.append)
        line = [m for m in said if "score join matched" in m]
        self.assertTrue(line, said)
        self.assertIn("1 of the 3", line[0])
        self.assertIn("not an off-target", line[0])
        self.assertNotIn("WARNING", line[0])

    def test_cli_round_trip(self):
        rc = vp.main(["--flanks", self.flanks, "--out", self.out])
        self.assertEqual(rc, 0)
        self.assertTrue(list(vp.read_tsv(self.out)))


class FixturesMatchTheRealProducersTest(unittest.TestCase):
    """The recurring defect was a claim about the pipeline contradicted by the file
    that writes it -- five times over nine rounds, including a fixture that invented a
    column and a fixture that put a score on a block which never carries one. So the
    fixtures are checked against the producing modules rather than against memory."""

    def _producer(self, rel):
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        path = os.path.join(root, rel)
        if not os.path.exists(path):
            self.skipTest("%s is not on this branch" % rel)
        with io.open(path, encoding="utf-8") as fh:
            return fh.read()

    def _block(self, text, opener):
        """The literal between ``opener`` and the close-delimiter ON ITS OWN LINE.

        Slicing at the first ``)`` or ``]`` stops inside a trailing comment -- the
        real TSV_COLUMNS carries "(ALWAYS genomic)" a third of the way down -- and the
        columns after it then read as missing. A test that trusts that truncation
        fails on a correct fixture, which is the same class of mistake it exists to
        catch.
        """
        block = text[text.index(opener):]
        close = "\n)" if opener.endswith("(") else "\n]"
        end = block.index(close)
        return block[:end]

    def test_flank_fixture_columns_all_exist_in_extract_flanks(self):
        text = self._producer(os.path.join("PostProcess", "extract_flanks.py"))
        block = self._block(text, "TSV_COLUMNS = (")
        for col in FLANK_HEADER.split("\t"):
            self.assertIn('"%s"' % col, block,
                          "the fixture names %s but TSV_COLUMNS does not" % col)

    def test_the_columns_we_read_from_haplotype_scores_exist(self):
        text = self._producer(os.path.join("scripts", "haplotype_scores.py"))
        block = self._block(text, "COLUMNS = [")
        for col in ("crispr_bulge", "above_threshold", "score_status", "max_af",
                    "n_carriers", "carriers_homozygous", "carriers_heterozygous",
                    "carrier_panels", "carrier_superpopulations", "variant_set",
                    "chrom", "row_reported_alignment_found"):
            self.assertIn('"%s"' % col, block,
                          "we read %s from haplotype_scores, which does not write it"
                          % col)

    def test_haplotype_scores_does_not_carry_phase(self):
        """It does not -- so phase must come from observed_haplotypes, not from here.
        If this ever starts failing, the panel can read phase from the scores file and
        --haplotypes becomes optional for it."""
        text = self._producer(os.path.join("scripts", "haplotype_scores.py"))
        block = self._block(text, "COLUMNS = [")
        self.assertNotIn('"phase"', block)

    def test_observed_haplotypes_companion_writes_phase_as_a_hash_header(self):
        text = self._producer(os.path.join("PostProcess",
                                           "observed_haplotypes_companion.py"))
        self.assertIn("COMPANION_HEADER = (", text)
        self.assertIn('"#Chromosome', text)
        self.assertIn("Phase", text)

    def test_the_roster_columns_we_read_exist(self):
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        path = os.path.join(root, "scripts", "carrier_roster.py")
        if not os.path.exists(path):
            self.skipTest("carrier_roster.py is not on this branch")
        with io.open(path, encoding="utf-8") as fh:
            text = fh.read()
        block = self._block(text, "COLUMNS = [")
        for col in ("row_id", "individual", "orderable_accession"):
            self.assertIn('"%s"' % col, block)


class EveryColumnWeReadIsOneItsProducerWritesTest(unittest.TestCase):
    """The structural fix for the defect that recurred five times.

    Each producer's column list is read from its own source and every name this tool
    reads is checked against it. A name that does not exist there fails HERE, loudly,
    instead of silently yielding "unknown" on every row of every run forever.
    """

    def _columns_of(self, rel, opener):
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        path = os.path.join(root, rel)
        if not os.path.exists(path):
            self.skipTest("%s is not on this branch" % rel)
        with io.open(path, encoding="utf-8") as fh:
            text = fh.read()
        block = text[text.index(opener):]
        close = "\n)" if opener.endswith("(") else "\n]"
        return set(re.findall(r'"([^"]+)"', block[:block.index(close)]))

    def test_every_column_we_read_from_haplotype_scores_it_writes(self):
        have = self._columns_of(os.path.join("scripts", "haplotype_scores.py"),
                                "COLUMNS = [")
        missing = [c for c in vp.FROM_SCORES + vp.FROM_SCORES_KEY if c not in have]
        self.assertEqual(missing, [],
                         "we read these from haplotype_scores, which writes none of "
                         "them: %s" % missing)

    def test_every_column_we_read_from_the_roster_it_writes(self):
        have = self._columns_of(os.path.join("scripts", "carrier_roster.py"),
                                "COLUMNS = [")
        missing = [c for c in vp.FROM_ROSTER if c not in have]
        self.assertEqual(missing, [], "the roster writes none of: %s" % missing)

    def test_the_scores_columns_we_name_are_the_ones_we_actually_ask_for(self):
        """FROM_SCORES must not drift from the code: anything passed to from_scores()
        has to be declared, or the check above silently stops covering it."""
        with io.open(vp.__file__.replace(".pyc", ".py"), encoding="utf-8") as fh:
            src = fh.read()
        asked = set(re.findall(r'from_scores\("([^"]+)"', src))
        undeclared = sorted(asked - set(vp.FROM_SCORES))
        self.assertEqual(undeclared, [],
                         "read from haplotype_scores but not declared in "
                         "FROM_SCORES: %s" % undeclared)


if __name__ == "__main__":
    unittest.main(verbosity=2)
