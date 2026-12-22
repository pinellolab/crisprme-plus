"""``scripts/carrier_roster.py`` -- the orderable reagent list.

Every number quoted in these tests was MEASURED on the delivered sensitive-tier flanking
file (1,258 rows, 2026-11-23), not taken from a note: an earlier backlog entry recorded
120 target-bearing rows and 8% homozygous carriers, and the real file says 235 and 30%.
The fixtures are synthetic -- no real guide, sample identity or coordinate lands in git.

What is pinned, and why each matters:

  * ONLY TARGET-BEARING haplotypes, because 54% of carrier entries sit on rows that do
    not bear the target. Those individuals carry the SEQUENCE, not the RISK, and a list
    that mixes them sends a reader to the wrong cell lines.
  * ZYGOSITY IS REPORTED, NEVER RANKED -- no filter, no sort key, no warning. And an
    unknown slot can never make a homozygote.
  * THE DENOMINATOR IS THE PANEL, not extract-flanks' n_samples, which counts only the
    samples with a record in that window. Dividing by the second gives a conditional
    frequency a reader takes for a population one.
  * AN EMPTY ROSTER IS NEVER WRITTEN. "Nothing to order here" and "nobody is at risk"
    are different claims and the second is not ours to make.
"""

import io
import os
import shutil
import sys
import tempfile
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
_SCRIPTS = os.path.normpath(os.path.join(_HERE, "..", "scripts"))
for _p in (_SCRIPTS, _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import carrier_roster as cr  # noqa: E402


FLANK_COLS = ["row_id", "rank", "guide", "chrom", "target_start", "target_end",
              "target_strand", "haplotype", "target_found", "target_sequence",
              "protospacer_on_strand", "n_haplotypes", "n_samples", "n_carriers",
              "carriers", "variants", "notes"]

GUIDE = "AAAACCCCGGGGTTTTAAAANNN"


def _flank(chrom="chr1", start="100", found="yes", carriers="NA00001:0,NA00002:1",
           variants="chr1_100_A_C", n_samples="10", haplotype="hap1"):
    return {
        "row_id": "1", "rank": "1", "protospacer_on_strand": "CCATTTTAAAACCCCGGGGTTTT",
        "guide": GUIDE, "chrom": chrom, "target_start": start,
        "target_end": str(int(start) + 22), "target_strand": "+",
        "haplotype": haplotype, "target_found": found,
        "target_sequence": "AAAACCCCGGGGTTTTAAAATGG", "n_haplotypes": "2",
        "n_samples": n_samples, "n_carriers": str(len(carriers.split(","))),
        "carriers": carriers, "variants": variants, "notes": "",
    }


class RosterFixture(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="roster_")
        self.addCleanup(shutil.rmtree, self.dir, True)

    def _flanks(self, rows):
        path = os.path.join(self.dir, "flanks.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(FLANK_COLS) + "\n")
            for r in rows:
                fh.write("\t".join(r.get(c, "") for c in FLANK_COLS) + "\n")
        return path

    def _samples(self, lines):
        path = os.path.join(self.dir, "panel.samplesID.txt")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
            for l in lines:
                fh.write("\t".join(l) + "\n")
        return path

    def _run(self, rows, **kw):
        out = os.path.join(self.dir, "roster.tsv")
        msgs = []
        res = cr.build(self._flanks(rows), out, log=msgs.append, **kw)
        with io.open(out, "r", encoding="utf-8") as fh:
            text = fh.read()
        return res, self._parse(text), msgs, text

    @staticmethod
    def _parse(text):
        lines = [l for l in text.splitlines() if l and not l.startswith("#")]
        hdr = lines[0].split("\t")
        return [dict(zip(hdr, l.split("\t"))) for l in lines[1:]]


class TestOnlyTheRiskBearingHaplotypes(RosterFixture):
    """Measured: of 77,400 carrier entries on the delivered file, 42,066 -- 54% -- sit
    on rows that do NOT bear the target. Those people carry the sequence, not the risk,
    and an unfiltered list mostly buys the wrong cell lines."""

    def test_a_non_bearing_row_is_left_out(self):
        _res, body, _msgs, _t = self._run([
            _flank(found="yes", carriers="NA00001:0"),
            _flank(chrom="chr2", start="200", found="no", carriers="NA00002:0")])
        self.assertEqual(set(r["chrom"] for r in body), {"chr1"})

    def test_the_count_left_out_is_stated(self):
        _res, _body, msgs, _t = self._run([
            _flank(found="yes", carriers="NA00001:0"),
            _flank(chrom="chr2", start="200", found="no", carriers="NA00002:0")])
        self.assertTrue([m for m in msgs if "1 row(s) bear their target, 1 do not" in m],
                        msgs)

    def test_include_non_bearing_lists_them_and_says_which(self):
        _res, body, _msgs, _t = self._run([
            _flank(found="yes", carriers="NA00001:0"),
            _flank(chrom="chr2", start="200", found="no", carriers="NA00002:0")],
            include_non_bearing=True)
        self.assertEqual(set(r["chrom"] for r in body), {"chr1", "chr2"})
        self.assertEqual(set(r["target_found"] for r in body), {"yes", "no"})

    def test_a_file_with_no_bearing_row_refuses(self):
        """An empty roster reads as 'nobody is at risk'. That is a claim this file
        cannot make; 'nothing to order here' is what it knows."""
        with self.assertRaises(cr.RosterError) as cm:
            self._run([_flank(found="no", carriers="NA00001:0")])
        self.assertIn("not 'nobody is at risk'", str(cm.exception))

    def test_an_empty_source_refuses(self):
        with self.assertRaises(cr.RosterError):
            self._run([])


class TestZygosityIsReportedNeverRanked(RosterFixture):

    def test_two_known_slots_is_homozygous(self):
        _res, body, _msgs, _t = self._run([_flank(carriers="NA00001:0,NA00001:1")])
        self.assertEqual([r["zygosity"] for r in body], ["homozygous"])

    def test_one_known_slot_is_heterozygous(self):
        _res, body, _msgs, _t = self._run([_flank(carriers="NA00001:0")])
        self.assertEqual([r["zygosity"] for r in body], ["heterozygous"])

    def test_an_unknown_slot_never_makes_a_homozygote(self):
        """'The source did not say which copy' is not 'both copies'. A bare sample id
        appears on an unresolved line, where the genotype is unphased or missing."""
        self.assertEqual(cr.zygosity_of({""}), "unknown(slot-not-recorded)")
        self.assertEqual(cr.zygosity_of({"0", ""}), "heterozygous(at-least)")
        self.assertNotEqual(cr.zygosity_of({"0", ""}), "homozygous")

    def test_rows_are_not_ordered_by_zygosity(self):
        """No sort key, no filter, no warning -- heterozygous is not a degraded case.
        Ordering is by site then individual, so a het row can precede a hom one."""
        _res, body, _msgs, _t = self._run(
            [_flank(carriers="NA00001:0,NA00002:0,NA00002:1")])
        self.assertEqual([r["individual"] for r in body], ["NA00001", "NA00002"])
        self.assertEqual([r["zygosity"] for r in body],
                         ["heterozygous", "homozygous"])

    def test_nothing_warns_about_a_heterozygous_carrier(self):
        _res, _body, msgs, _t = self._run([_flank(carriers="NA00001:0")])
        self.assertFalse([m for m in msgs
                          if "heterozyg" in m.lower() and "WARNING" in m], msgs)


class TestTheDenominatorIsThePanel(RosterFixture):
    """extract-flanks' n_samples is "panel samples with a record in this flank", so
    carriers/n_samples is a CONDITIONAL frequency a reader takes for a population one.
    The first version of this script used it as the denominator."""

    def test_the_frequency_uses_the_panel_not_n_samples(self):
        panel = self._samples([("NA0000%d" % i, "GBR", "EUR", "male")
                               for i in range(1, 11)])
        _res, body, _msgs, _t = self._run(
            [_flank(carriers="NA00001:0,NA00002:0", n_samples="2")],
            samples_path=panel)
        self.assertEqual(body[0]["panel_size"], "10")
        self.assertEqual(body[0]["carrier_frequency"], "0.2")
        self.assertEqual(body[0]["samples_with_a_record_here"], "2",
                         "the other number is kept, in its own column")

    def test_without_a_panel_it_says_unknown_rather_than_the_wrong_ratio(self):
        _res, body, _msgs, _t = self._run([_flank(n_samples="2")])
        self.assertTrue(body[0]["carrier_frequency"].startswith("unknown"))
        self.assertTrue(body[0]["panel_size"].startswith("unknown"))

    def test_the_missing_denominator_is_said_out_loud(self):
        _res, _body, msgs, _t = self._run([_flank()])
        self.assertTrue([m for m in msgs if "NO panel denominator" in m], msgs)

    def test_a_panel_outside_results_is_still_found(self):
        """The delivering run keeps its panel at DATA/samplesIDs/*.samplesID.txt, not
        in Results -- so --results alone found nothing and the roster had no
        denominator at all."""
        panel = self._samples([("NA00001", "GBR", "EUR", "male")])
        got, how = cr.read_panel(results_dir=self.dir, samples_path=panel)
        self.assertEqual(len(got), 1)
        self.assertIn("--samples", how)


class TestNotEveryIdIsOrderable(RosterFixture):
    """Measured: 60,357 carrier tokens are 1000G-style, 14,659 HGDP, and 2,384 are
    neither. The last are unlikely to be purchasable and the file says so."""

    def test_the_three_classes(self):
        self.assertEqual(cr.panel_of("NA12878"), cr.PANEL_1000G)
        self.assertEqual(cr.panel_of("HG00096"), cr.PANEL_1000G)
        self.assertEqual(cr.panel_of("HGDP00001"), cr.PANEL_HGDP)
        self.assertEqual(cr.panel_of("LP6005441-DNA_A01"), cr.PANEL_OTHER)
        self.assertEqual(cr.panel_of("SS6004468"), cr.PANEL_OTHER)

    def test_a_non_accession_is_marked_not_orderable(self):
        _res, body, _msgs, _t = self._run([_flank(carriers="LP6005441-DNA_A01:0")])
        self.assertEqual(body[0]["panel"], cr.PANEL_OTHER)
        self.assertTrue(body[0]["orderable_accession"].startswith("no("))

    def test_it_never_claims_a_line_is_in_stock(self):
        """We list what our panel holds; availability is the reader's to check. A
        catalogue mapping here would go stale and is not ours to own."""
        _res, body, _msgs, text = self._run([_flank(carriers="NA12878:0")])
        # The DATA, not the header: the header carries these words in a DISCLAIMER
        # ("neither claims a line is in stock"), and a bare substring test over the
        # whole file flags its own denial -- the same mistake made once already in the
        # companion's suite.
        rows = "\n".join("\t".join(r.values()) for r in body).lower()
        for claim in ("in stock", "available from", "coriell", "catalog"):
            self.assertNotIn(claim, rows)
        # and the header must NOT make the claim, only deny it
        header = "\n".join(l for l in text.splitlines() if l.startswith("#")).lower()
        self.assertIn("neither claims a line is in stock", header)
        self.assertIn("you check availability", header)


class TestTheAncestryTheRunAlreadyKnows(RosterFixture):

    def test_population_and_sex_reach_the_roster(self):
        panel = self._samples([("NA00001", "GBR", "EUR", "male")])
        _res, body, _msgs, _t = self._run([_flank(carriers="NA00001:0")],
                                          samples_path=panel)
        self.assertEqual((body[0]["population"], body[0]["superpopulation"],
                          body[0]["sex"]), ("GBR", "EUR", "male"))

    def test_an_unlisted_carrier_is_unknown_not_dropped(self):
        panel = self._samples([("NA00001", "GBR", "EUR", "male")])
        _res, body, _msgs, _t = self._run(
            [_flank(carriers="NA00001:0,MYSTERY:0")], samples_path=panel)
        self.assertEqual(len(body), 2)
        got = dict((r["individual"], r["superpopulation"]) for r in body)
        self.assertEqual(got["MYSTERY"], "unknown")


class TestNeverABlankCell(RosterFixture):

    def test_no_cell_is_ever_empty(self):
        panel = self._samples([("NA00001", "GBR", "EUR", "male")])
        for kw in ({}, {"samples_path": panel}, {"anonymise": True},
                   {"include_non_bearing": True}):
            self.setUp()
            rows = [_flank(carriers="NA00001:0,LP6005441-DNA_A01:1"),
                    _flank(chrom="chr2", start="200", found="no",
                           carriers="NA00002:0")]
            _res, body, _msgs, _t = self._run(rows, **kw)
            for r in body:
                blank = [k for k, v in r.items() if v == ""]
                self.assertFalse(blank, "blank %s under %r" % (blank, kw))

    def test_anonymise_withholds_the_identity_and_keeps_the_rest(self):
        panel = self._samples([("NA00001", "GBR", "EUR", "male")])
        _res, body, _msgs, text = self._run([_flank(carriers="NA00001:0")],
                                            samples_path=panel, anonymise=True)
        self.assertEqual(body[0]["individual"], "withheld")
        self.assertNotIn("NA00001", "\n".join(
            l for l in text.splitlines() if not l.startswith("#")))
        self.assertEqual(body[0]["zygosity"], "heterozygous")
        self.assertEqual(body[0]["superpopulation"], "EUR")


class TestTheScoreJoin(RosterFixture):

    def _scores(self, rows):
        path = os.path.join(self.dir, "scores.tsv")
        cols = ["chrom", "variant_set", "crispr_bulge", "above_threshold",
                "score_status"]
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("# a per-haplotype companion\n")
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(r.get(c, "") for c in cols) + "\n")
        return path

    def test_a_matching_haplotype_gets_its_score(self):
        sc = self._scores([{"chrom": "chr1", "variant_set": "chr1_100_A_C",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        _res, body, _msgs, _t = self._run([_flank()], scores_path=sc)
        self.assertEqual(body[0]["crispr_bulge"], "0.9")
        self.assertEqual(body[0]["above_threshold"], "yes")

    def test_the_join_is_order_independent(self):
        sc = self._scores([{"chrom": "chr1", "variant_set": "chr1_101_G_T,chr1_100_A_C",
                            "crispr_bulge": "0.5", "above_threshold": "yes",
                            "score_status": "scored"}])
        _res, body, _msgs, _t = self._run(
            [_flank(variants="chr1_100_A_C,chr1_101_G_T")], scores_path=sc)
        self.assertEqual(body[0]["crispr_bulge"], "0.5")

    def test_no_match_says_so_rather_than_reading_as_unscored(self):
        sc = self._scores([{"chrom": "chr9", "variant_set": "chr9_1_A_T",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        _res, body, _msgs, _t = self._run([_flank()], scores_path=sc)
        self.assertEqual(body[0]["score_source"], "no-match-in-scores")

    def test_without_a_scores_file_the_cell_is_not_a_number(self):
        _res, body, _msgs, _t = self._run([_flank()])
        self.assertEqual(body[0]["crispr_bulge"], "not-joined")
        self.assertTrue(body[0]["above_threshold"].startswith("unknown("))


class TestTheSourceIsReadAsATsv(RosterFixture):

    def test_a_stray_quote_does_not_swallow_rows(self):
        """A TSV is not a CSV: csv's default dialect joins lines until a quote closes,
        silently dropping every row between."""
        rows = [_flank(carriers='"opens:0'),
                _flank(chrom="chr2", start="200", carriers="NA00002:0"),
                _flank(chrom="chr3", start="300", carriers="NA00003:0")]
        _res, body, _msgs, _t = self._run(rows)
        self.assertEqual(set(r["chrom"] for r in body), {"chr1", "chr2", "chr3"})

    def test_a_truncated_source_refuses(self):
        path = os.path.join(self.dir, "cut.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(FLANK_COLS) + "\n")
            full = _flank()
            fh.write("\t".join(full.get(c, "") for c in FLANK_COLS) + "\n")
            fh.write("1\tGUIDE\n")
        with self.assertRaises(cr.RosterError) as cm:
            cr.build(path, os.path.join(self.dir, "o.tsv"), log=lambda m: None)
        self.assertIn("truncated", str(cm.exception))


class TestItIsPerSiteNotALeagueTable(RosterFixture):
    """Every one of the 4,091 individuals in the delivering panel bears at least one
    target-bearing haplotype, so 'who is risky' has no useful answer."""

    def test_the_same_individual_appears_once_per_site(self):
        _res, body, _msgs, _t = self._run([
            _flank(chrom="chr1", start="100", carriers="NA00001:0"),
            _flank(chrom="chr2", start="200", carriers="NA00001:0")])
        self.assertEqual(len(body), 2)
        self.assertEqual(set(r["individual"] for r in body), {"NA00001"})
        self.assertEqual(set(r["chrom"] for r in body), {"chr1", "chr2"})

    def test_every_row_names_its_site(self):
        _res, body, _msgs, _t = self._run([_flank()])
        for r in body:
            for col in ("chrom", "target_start", "guide"):
                self.assertTrue(r[col] and r[col] != "-", col)


class TestTheScoreJoinMeansTheSameThingOnBothSides(RosterFixture):
    """THE DEFECT THIS CLASS EXISTS FOR, measured on the delivered shortlist: the join
    matched 60 of 120 keys -- 50% -- and said nothing, while the shipped example roster
    was built without --scores at all so it was never exercised.

    The two files mean different things by "variants":
      * extract-flanks writes every record in the FLANK WINDOW, padding included;
      * haplotype_scores writes Variant_info_genome_, the variants inside the
        protospacer+PAM ALIGNMENT.
    So a flank row whose padding carries a variant can never equal the alignment's set.
    49 of 235 target-bearing rows do, at NINE bases of padding; the mechanism is
    monotonic in window size, so --window 200 would join almost nowhere.
    """

    def _scores(self, rows):
        path = os.path.join(self.dir, "scores.tsv")
        cols = ["chrom", "variant_set", "crispr_bulge", "above_threshold",
                "score_status"]
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("# a per-haplotype companion\n")
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(r.get(c, "") for c in cols) + "\n")
        return path

    def test_a_variant_in_the_padding_no_longer_breaks_the_join(self):
        """The 44-of-60 case. target spans 100..122; the flank window also caught a
        record at 95, which the alignment never saw."""
        sc = self._scores([{"chrom": "chr1", "variant_set": "chr1_110_A_C",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        rows = [_flank(start="100", variants="chr1_95_G_T,chr1_110_A_C")]
        _res, body, _msgs, _t = self._run(rows, scores_path=sc)
        self.assertEqual(body[0]["crispr_bulge"], "0.9",
                         "a padding variant still breaks the join")

    def test_a_variant_inside_the_target_is_kept(self):
        sc = self._scores([{"chrom": "chr1", "variant_set": "chr1_110_A_C",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        rows = [_flank(start="100", variants="chr1_110_A_C")]
        _res, body, _msgs, _t = self._run(rows, scores_path=sc)
        self.assertEqual(body[0]["crispr_bulge"], "0.9")

    def test_a_genuinely_different_haplotype_still_does_not_join(self):
        """Narrowing must not become matching anything."""
        sc = self._scores([{"chrom": "chr1", "variant_set": "chr1_110_A_C",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        rows = [_flank(start="100", variants="chr1_111_G_T")]
        _res, body, _msgs, _t = self._run(rows, scores_path=sc)
        self.assertEqual(body[0]["score_source"], "no-match-in-scores")

    def test_a_contig_whose_name_holds_the_separator_keeps_its_position(self):
        """hg38 ships ~500 of them; splitting left-to-right loses the position and the
        intersection would drop every variant."""
        self.assertEqual(cr._variant_pos("chr1_KI270706v1_random_12345_A_T"), 12345)
        self.assertEqual(cr._variant_pos("chr1_110_A_C"), 110)
        self.assertIsNone(cr._variant_pos("rubbish"))

    def test_the_hit_rate_is_always_reported(self):
        """A silent join failure is the worst outcome: crispr_bulge is the roster's only
        risk signal and an empty one reads as 'no score', not 'not joined'."""
        sc = self._scores([{"chrom": "chr1", "variant_set": "chr1_110_A_C",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        _res, _body, msgs, _t = self._run([_flank(start="100",
                                                  variants="chr1_110_A_C")],
                                          scores_path=sc)
        self.assertTrue([m for m in msgs if "score join matched" in m], msgs)

    def test_a_poor_hit_rate_warns_with_the_right_cause(self):
        """The warning must not blame the window: the set is narrowed to the target
        span before the key is built, so a residual miss is something else."""
        sc = self._scores([{"chrom": "chr9", "variant_set": "chr9_1_A_T",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        rows = [_flank(start="100", variants="chr1_110_A_C"),
                _flank(chrom="chr2", start="200", variants="chr2_210_G_T")]
        _res, _body, msgs, _t = self._run(rows, scores_path=sc)
        warn = [m for m in msgs if "found no score" in m]
        self.assertTrue(warn, msgs)
        self.assertIn("fewest_mm+b", warn[0])
        self.assertIn("window is NOT the cause", warn[0])

    def test_a_haplotype_with_no_variant_inside_the_target_is_not_a_miss(self):
        """Every record it holds is in the PADDING, so the alignment saw none of them:
        it is the reference target on a different genomic background and no
        per-haplotype score exists. Counting these as failures made the rate read 28%
        when the joinable rows were matching at 77%."""
        sc = self._scores([{"chrom": "chr1", "variant_set": "chr1_110_A_C",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        rows = [_flank(start="100", variants="chr1_110_A_C"),
                _flank(chrom="chr2", start="200", variants="chr2_150_G_T")]
        _res, _body, msgs, _t = self._run(rows, scores_path=sc)
        joined = [m for m in msgs if "JOINABLE" in m][0]
        self.assertIn("1 of 1", joined, joined)
        self.assertTrue([m for m in msgs if "no variant inside the protospacer" in m],
                        msgs)
        self.assertFalse([m for m in msgs if "found no score" in m],
                         "an unjoinable row was counted as a failure")

    def test_no_warning_when_the_join_is_healthy(self):
        sc = self._scores([{"chrom": "chr1", "variant_set": "chr1_110_A_C",
                            "crispr_bulge": "0.9", "above_threshold": "yes",
                            "score_status": "scored"}])
        _res, _body, msgs, _t = self._run([_flank(start="100",
                                                  variants="chr1_110_A_C")],
                                          scores_path=sc)
        self.assertFalse([m for m in msgs if "matching only" in m], msgs)


class TestTheRosterJoinsBackToEverythingElse(RosterFixture):
    """extract-flanks leads with row_id -- "the join key" -- and its annotation output
    with flank_row_id. Dropping it left a reader unable to reach the gene/COSMIC
    annotation, the flank sequence or the FASTA record from a roster row."""

    def test_row_id_and_rank_are_carried(self):
        _res, body, _msgs, _t = self._run([_flank()])
        self.assertEqual(body[0]["row_id"], "1")
        self.assertEqual(body[0]["rank"], "1")

    def test_the_strand_read_is_carried_beside_the_plus_strand_one(self):
        """target_sequence is the plus strand; on a minus-strand row that is the
        reverse complement of the protospacer, which is the wrong sequence for an
        amplicon or allele-specific assay."""
        _res, body, _msgs, _t = self._run([_flank()])
        self.assertEqual(body[0]["protospacer_on_strand"],
                         "CCATTTTAAAACCCCGGGGTTTT")
        self.assertNotEqual(body[0]["protospacer_on_strand"],
                            body[0]["target_sequence"])


class TestTheFileCanBeCutIntoAPanel(RosterFixture):
    """Sorted alphabetically by chromosome, with an empty score column, there was
    nothing in the file to rank on at all."""

    def _scores(self, rows):
        path = os.path.join(self.dir, "s.tsv")
        cols = ["chrom", "variant_set", "crispr_bulge", "above_threshold",
                "score_status"]
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(r.get(c, "") for c in cols) + "\n")
        return path

    def test_the_highest_scoring_site_comes_first(self):
        sc = self._scores([
            {"chrom": "chr1", "variant_set": "chr1_110_A_C", "crispr_bulge": "0.01",
             "above_threshold": "yes", "score_status": "scored"},
            {"chrom": "chr9", "variant_set": "chr9_910_G_T", "crispr_bulge": "0.9",
             "above_threshold": "yes", "score_status": "scored"}])
        rows = [_flank(chrom="chr1", start="100", variants="chr1_110_A_C"),
                _flank(chrom="chr9", start="900", variants="chr9_910_G_T")]
        _res, body, _msgs, _t = self._run(rows, scores_path=sc)
        self.assertEqual(body[0]["chrom"], "chr9",
                         "alphabetical, not by risk: %s"
                         % [r["chrom"] for r in body])

    def test_unscored_rows_sort_last_never_above_a_measured_one(self):
        sc = self._scores([{"chrom": "chr9", "variant_set": "chr9_910_G_T",
                            "crispr_bulge": "0.5", "above_threshold": "yes",
                            "score_status": "scored"}])
        rows = [_flank(chrom="chr1", start="100", variants="chr1_110_A_C"),
                _flank(chrom="chr9", start="900", variants="chr9_910_G_T")]
        _res, body, _msgs, _t = self._run(rows, scores_path=sc)
        self.assertEqual(body[0]["chrom"], "chr9")

    def test_without_scores_it_falls_back_to_the_inputs_own_rank(self):
        rows = [dict(_flank(chrom="chr1", start="100"), rank="7"),
                dict(_flank(chrom="chr9", start="900"), rank="2")]
        _res, body, _msgs, _t = self._run(rows)
        self.assertEqual(body[0]["rank"], "2")


class TestTheHeaderCarriesWhatAReaderNeeds(RosterFixture):
    """The roster is the file a bench scientist actually reads, and it carried none of
    the caveats that make these numbers honest in the companion they come from."""

    def test_it_states_the_coordinate_base(self):
        _res, _body, _msgs, text = self._run([_flank()])
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        self.assertIn("1-BASED", head)
        self.assertIn("0-BASED", head)

    def test_it_states_the_operating_point_is_not_a_safe_line(self):
        _res, _body, _msgs, text = self._run([_flank()])
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        self.assertIn("NOT a safe/unsafe line", head)
        self.assertIn("5.8e-06", head)

    def test_it_explains_every_above_threshold_value_it_can_write(self):
        _res, _body, _msgs, text = self._run([_flank()])
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        for value in ("unknown(model-refused)", "unknown(not-computed-for-this-pam)",
                      "not-joined"):
            self.assertIn(value, head, "no legend for %r" % value)

    def test_it_states_the_join_precondition(self):
        _res, _body, _msgs, text = self._run([_flank()])
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        self.assertIn("--upstream 0 --downstream 0", head)


if __name__ == "__main__":
    unittest.main(verbosity=2)
