"""``scripts/haplotype_scores.py`` -- the per-haplotype scored companion.

The fixtures here are SYNTHETIC. The behaviour they pin was found on real delivered data,
but no real guide, sample identity or coordinate is committed: the repo rule is that those
never land in git, and a regression test does not need them to pin a rule.

What is pinned, and why each one matters:

  * ``row_reported_alignment_found`` fires when a site's own reported alignment is on NONE
    of the haplotypes written. On the delivering run this happened at exactly one site, of
    724 haplotypes -- the only signal distinguishing "all the haplotypes" from "the ones we
    could reconstruct". It must be a loud default, and a non-zero exit only under --strict.
  * A score is NEVER blank and the -1.0 sentinel is NEVER printed. A never-scored cell and
    an out-of-domain cell used to render alike, so a reader filtering on the score
    discarded both and called the site clean. That is the failure this file exists to stop.
  * Scores print ``%.6g``. At 3 decimal places the sensitive operating point (1.9e-4)
    rounds to 0.000 -- the threshold destroyed inside the file meant to carry it.
  * Counters are computed BEFORE any cap, so a capped file still reports true totals.
  * An unreadable budget, or a run with no haplotype source, REFUSES to write rather than
    emitting a complete-looking file that means "never enumerated".
"""

import io
import os
import shutil
import sys
import tempfile
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
_SCRIPTS = os.path.normpath(os.path.join(_HERE, "..", "scripts"))
if _SCRIPTS not in sys.path:
    sys.path.insert(0, _SCRIPTS)

import haplotype_scores as hs  # noqa: E402


SPACER = "AAAACCCCGGGGTTTTAAAANNN"          # synthetic, not any real guide
REPORTED = "AAAACCCCGGGGTTTTAAAATGG"        # what the site's own row reports
HAP_ONE = "AAAACCCCGGGGTTTTAAACTGG"         # a haplotype that is NOT the reported one
HAP_TWO = "AAAACCCCGGGGTTTTAAAGTGG"

PARAMS = (
    "Genome_selected\thg38\n"
    "Pam\tNRR\n"
    "Max_bulges\t1\n"
    "Mismatches\t6\n"
    "DNA\t1\n"
    "RNA\t1\n"
    "Max_total_edits\t8\n"
    "Scorer\tcrispr-bulge\n"
)

_BLOCKS = ("highest_CFD", "fewest_mm+b", "highest_CRISPR_BULGE")


def _header():
    """The REAL per-block schema, read off a real run rather than assumed.

    Measured on ml008, nrr281/N3 observed_haplotypes_raw.tsv:
        CFD_score_(highest_CFD)                  CFD_score_(fewest_mm+b)
        CRISPR_BULGE_score_(highest_CRISPR_BULGE)
    and NO CFD_score_(highest_CRISPR_BULGE). So NO observation ever carries both a CFD
    and a CRISPR-Bulge number: each block has exactly one score column.

    This fixture has now been wrong twice. First it wrote one start into all three blocks
    and invented a CRISPR-Bulge column on each, hiding five defects. Then it was
    "corrected" to put CFD on all three -- still a column no writer emits, which made the
    composite scored(cb-model-refused) status it was green on UNREACHABLE in production.
    A fixture that is not the real shape is not coverage; it is a second implementation
    nobody runs.
    """
    cols = ["Spacer+PAM", "Chromosome"]
    for b in _BLOCKS:
        cols += ["Start_coordinate_(%s)" % b, "Strand_(%s)" % b,
                 "Aligned_spacer+PAM_(%s)" % b,
                 "Aligned_protospacer+PAM_REF_(%s)" % b,
                 "Aligned_protospacer+PAM_ALT_(%s)" % b,
                 "REF/ALT_origin_(%s)" % b]
        cols += (["CRISPR_BULGE_score_(%s)" % b] if b == "highest_CRISPR_BULGE"
                 else ["CFD_score_(%s)" % b])
        cols += ["Variant_info_genome_(%s)" % b, "Variant_MAF_(%s)" % b,
                 "Variant_samples_(%s)" % b]
    return cols


def _row(chrom, start, alt, cfd, cb, variants, samples="s1,s2", origin="alt",
         cb_start=None):
    """One results row. ``cb_start`` places the CRISPR-Bulge block at a DIFFERENT
    coordinate, which about 2% of real rows do (measured) and what the site-identity
    anchor has to survive."""
    out = [SPACER, chrom]
    for b in _BLOCKS:
        st = cb_start if (b == "highest_CRISPR_BULGE" and cb_start is not None) else start
        out += [str(st), "+", SPACER, REPORTED, alt, origin,
                str(cb) if b == "highest_CRISPR_BULGE" else str(cfd)]
        out += [variants, "0.01", samples]
    return out


class HaplotypeScoresMixin(object):
    """setUp and helpers ONLY -- never a TestCase.

    This used to be a TestCase carrying its own tests, and every class that reused the
    helpers inherited and re-ran them. Five subclasses turned ~35 real tests into 109
    collected, multiplying runtime and inflating the count.
    """

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="hapscores_")
        self.addCleanup(shutil.rmtree, self.dir, True)
        with io.open(os.path.join(self.dir, ".Params.txt"), "w", encoding="utf-8") as fh:
            fh.write(PARAMS)

    def _write_source(self, rows, name="x_observed_haplotypes_raw.tsv"):
        path = os.path.join(self.dir, name)
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        return path

    @staticmethod
    def _parse(text):
        """Body rows as dicts keyed by the header. NEVER index a column by position:
        adding rank_score_axis silently shifted every later index."""
        lines = [l for l in text.splitlines() if l and not l.startswith("#")]
        hdr = lines[0].split("\t")
        return [dict(zip(hdr, l.split("\t"))) for l in lines[1:]]

    def _run(self, rows, **kw):
        self._write_source(rows)
        out = os.path.join(self.dir, "out.tsv")
        msgs = []
        res = hs.build(self.dir, out, log=msgs.append, **kw)
        with io.open(out, "r", encoding="utf-8") as fh:
            text = fh.read()
        return res, text, msgs

    def _targets(self, rows):
        """A curated table naming each site's OWN reported haplotype.

        Reconciliation keys on the VARIANT SET, not the alignment string: the curated
        alignment is the representative's own, while a per-haplotype row carries the
        haplotype's bases in the candidate's alignment shape. The curated notation is
        ``chr;pos;REF;ALT (rsID)`` against the per-row ``chr_pos_REF_ALT``, so both are
        reduced to a canonical key.
        """
        path = os.path.join(self.dir, "targets.tsv")
        guides = [r[4] if len(r) > 4 else None for r in rows]
        named = any(g is not None for g in guides)
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tPosition\tVariant\tREF/ALT_origin\t"
                     "Aligned_protospacer+PAM\tCRISPR-Bulge"
                     + ("\tSpacer+PAM\n" if named else "\n"))
            for row, guide in zip(rows, guides):
                chrom, pos, variant, origin = row[:4]
                fh.write("%s\t%s\t%s\t%s\t%s\t0.01%s\n"
                         % (chrom, pos, variant, origin, REPORTED,
                            ("\t%s" % (guide or "")) if named else ""))
        return path


class HaplotypeScoresFixture(HaplotypeScoresMixin, unittest.TestCase):
    """The reconciliation signal and the file's invariants."""

    def test_a_site_whose_reported_alignment_is_on_no_haplotype_is_flagged(self):
        """The signal separating 'all the haplotypes' from 'the ones we could get'.

        Reproduces, synthetically, the one site in the delivered data where the published
        ALT protospacer appeared on none of the 724 haplotypes written.
        """
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.4, 0.003, "chr1_100_A_G")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;T (rs9)", "ALT")])  # on NEITHER
        (_n, _s, unreconciled), text, msgs = self._run(rows, targets=tgt)
        self.assertEqual(unreconciled, ["chr1:100:+:%s" % SPACER],
                         "the site must be reported as unreconciled")
        self.assertIn("row_reported_alignment_found", text.splitlines()[
            next(i for i, l in enumerate(text.splitlines())
                 if l.startswith("site_key"))])
        body = [l for l in text.splitlines() if l and not l.startswith("#")]
        head, data = body[0].split("\t"), [l.split("\t") for l in body[1:]]
        i = head.index("row_reported_alignment_found")
        self.assertTrue(all(r[i] == "no" for r in data), "every row of the site says no")
        self.assertTrue(any("WARNING" in m for m in msgs), "it must warn loudly")

    def test_a_site_whose_reported_alignment_is_present_reconciles(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])  # IS one of them
        (_n, _s, unreconciled), text, _msgs = self._run(rows, targets=tgt)
        self.assertEqual(unreconciled, [], "it reconciles")
        body = [l for l in text.splitlines() if l and not l.startswith("#")]
        head, data = body[0].split("\t"), [l.split("\t") for l in body[1:]]
        i = head.index("row_reported_alignment_found")
        self.assertTrue(all(r[i] == "yes" for r in data))

    def test_a_systematically_miskeyed_comparison_is_called_out_not_reported(self):
        """A signal that fires on nearly every site is a wrong key, not a finding.

        Measured on the delivering run: the curated Aligned_protospacer+PAM equals the
        per-haplotype ALT alignment on 0 of 244 rows, so a naive comparison flagged 106 of
        114 sites. Emitting that as 106 failures would be noise a reader cannot tell from
        signal, so it degrades to 'unknown' and says why.
        """
        rows, tgt_rows = [], []
        for i in range(12):
            pos = 1000 + i
            rows.append(_row("chr1", pos, HAP_ONE, 0.5, 0.004, "chr1_%d_A_C" % pos))
            tgt_rows.append(("chr1", str(pos), "chr1;%d;A;T (rs9)" % pos, "ALT"))
        tgt = self._targets(tgt_rows)
        (_n, _s, unreconciled), text, msgs = self._run(rows, targets=tgt)
        self.assertEqual(unreconciled, [], "a mis-keyed comparison reports no failures")
        self.assertTrue(any("LOOKS like a mis-keyed comparison" in m for m in msgs),
                        "it must say the key looks wrong")
        self.assertTrue(any("Variant column" in m for m in msgs),
                        "it must name the column actually compared, not the alignment")
        body = [l for l in text.splitlines() if l and not l.startswith("#")]
        head, data = body[0].split("\t"), [l.split("\t") for l in body[1:]]
        i = head.index("row_reported_alignment_found")
        self.assertTrue(all(r[i] == "unknown(key-looks-wrong)" for r in data), 
                        set(r[i] for r in data))

    def test_one_genuine_failure_is_not_suppressed_by_that_guard(self):
        """The guard needs evidence: below its floor, a real failure still reports."""
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.4, 0.003, "chr1_100_A_G")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;T (rs9)", "ALT")])
        (_n, _s, unreconciled), _text, msgs = self._run(rows, targets=tgt)
        self.assertEqual(len(unreconciled), 1, "a lone genuine failure must survive")
        self.assertFalse(any("mis-keyed" in m for m in msgs))

    def test_without_targets_it_says_unknown_never_yes(self):
        """Silence must not be reported as success."""
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        body = [l for l in text.splitlines() if l and not l.startswith("#")]
        head, data = body[0].split("\t"), [l.split("\t") for l in body[1:]]
        i = head.index("row_reported_alignment_found")
        self.assertTrue(all(r[i] == "unknown" for r in data))

    def test_it_warns_loudly_and_still_exits_zero_by_default(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.4, 0.003, "chr1_100_A_G")]
        self._write_source(rows)
        tgt = self._targets([("chr1", "100", "chr1;100;A;T (rs9)", "ALT")])
        out = os.path.join(self.dir, "out.tsv")
        rc = hs.main(["--results", self.dir, "--out", out, "--targets", tgt])
        self.assertEqual(rc, 0, "default is warn, never fail")

    def test_strict_turns_the_same_condition_into_a_non_zero_exit(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.4, 0.003, "chr1_100_A_G")]
        self._write_source(rows)
        tgt = self._targets([("chr1", "100", "chr1;100;A;T (rs9)", "ALT")])
        out = os.path.join(self.dir, "out.tsv")
        rc = hs.main(["--results", self.dir, "--out", out, "--targets", tgt, "--strict"])
        self.assertEqual(rc, 1, "--strict opts in to failing")

    # -- never a blank, never -1.0 ------------------------------------------ #

    def test_the_null_sentinel_is_never_printed_as_a_number(self):
        """-1.0 means 'the model refused', not 'scored very low'."""
        self.assertEqual(hs.fmt_score(-1.0), "NA")
        self.assertEqual(hs.fmt_score(hs.CB_NULL), "NA")
        self.assertEqual(hs.fmt_score(None), "NA")

    def test_every_row_carries_a_score_status(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, -1.0, "chr1_100_A_C"),
                _row("chr2", 200, HAP_TWO, "NA", "NA", "chr2_200_A_G")]
        _res, text, _msgs = self._run(rows)
        body = [l for l in text.splitlines() if l and not l.startswith("#")]
        head, data = body[0].split("\t"), [l.split("\t") for l in body[1:]]
        i = head.index("score_status")
        self.assertTrue(data, "fixture produced no rows")
        for row in data:
            self.assertTrue(row[i].strip(), "score_status must never be blank")

    def test_a_score_keeps_six_significant_digits(self):
        """At 3 dp the 1.9e-4 operating point rounds to 0.000."""
        self.assertEqual(hs.fmt_score(0.00019), "0.00019")
        self.assertNotEqual(hs.fmt_score(0.00019), "0.000")
        self.assertEqual(hs.fmt_score(0.001933604129590094), "0.0019336")

    # -- count before you cap ------------------------------------------------ #

    def test_a_cap_hides_a_sequence_but_never_a_number(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.9, 0.5, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.8, 0.4, "chr1_100_A_G"),
                _row("chr1", 100, "AAAACCCCGGGGTTTTAAATTGG", 0.7, 0.3, "chr1_100_A_T")]
        _res, text, _msgs = self._run(rows, cap=1)
        body = [l for l in text.splitlines() if l and not l.startswith("#")]
        head, data = body[0].split("\t"), [l.split("\t") for l in body[1:]]
        n_i = head.index("n_haplotypes_at_site")
        totals = {r[n_i] for r in data}
        self.assertEqual(len(data), 1, "the cap limits rows written")
        self.assertEqual(totals, {"3"}, "counters are the TRUE totals, not the capped ones")

    # -- refuse rather than mislead ------------------------------------------ #

    def test_a_run_with_no_haplotype_source_refuses_to_write(self):
        """An empty file would read as 'nothing above threshold'. It must not."""
        with self.assertRaises(hs.HaplotypeScoreError) as cm:
            hs.build(self.dir, os.path.join(self.dir, "out.tsv"))
        self.assertIn("population-level fast mode", str(cm.exception))

    def test_an_unreadable_budget_refuses_rather_than_guessing_one(self):
        os.remove(os.path.join(self.dir, ".Params.txt"))
        self._write_source([_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")])
        with self.assertRaises(hs.HaplotypeScoreError) as cm:
            hs.build(self.dir, os.path.join(self.dir, "out.tsv"))
        self.assertIn("never passed as a flag", str(cm.exception))

    def test_the_budget_is_quoted_inside_the_status_not_invented(self):
        budget = hs.read_budget(self.dir)
        self.assertEqual(hs.budget_text(budget), "6mm/1DNA/1RNA/8total")

    # -- the header carries its own preconditions ---------------------------- #

    def test_the_header_states_the_threshold_its_ci_and_the_frame_caveat(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        for needle in ("score_source=", "budget=6mm/1DNA/1RNA/8total",
                       "[5.8e-06, 3.1e-03]", "candidate_frame", "COUNT BEFORE CAP",
                       "population-level fast mode", "targets-scoring"):
            comments = "\n".join(l for l in text.splitlines() if l.startswith("#"))
            self.assertIn(needle, comments,
                          "the HEADER must carry %r -- asserted against the comment "
                          "block only, because searching the whole file let a data "
                          "row satisfy a claim about the header" % needle)

    def test_carrier_identities_can_be_withheld(self):
        """Withheld, and SAID to be withheld.

        This test used to assert the cell was EMPTY -- encoding the bug as the contract.
        A blank is an absence with no stated reason, which is the one thing this file
        does not do, and an anonymised run therefore failed the project's own gate
        (scripts/check_haplotype_scores.py) on every row. Asserted as the invariant now,
        not as a literal: not blank, no identity in it, count still real.
        """
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C", samples="a,b,c")]
        _res, text, _msgs = self._run(rows, anonymise=True)
        body = self._parse(text)
        self.assertNotEqual(body[0]["carriers"], "",
                            "a blank cell is an absence with no stated reason")
        for identity in ("a", "b", "c"):
            self.assertNotIn(identity, body[0]["carriers"].split(","),
                             "an identity survived --anonymise")
        self.assertEqual(body[0]["n_carriers"], "3", "the count is still reported")

    def test_an_anonymised_file_passes_the_projects_own_gate(self):
        """The gate ships with this file; a shipped flag must not produce a file it
        fails."""
        import check_haplotype_scores as chk
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C", samples="a,b,c")]
        self._write_source(rows)
        out = os.path.join(self.dir, "anon.tsv")
        hs.build(self.dir, out, log=lambda m: None, anonymise=True)
        self.assertEqual([v.name for v in chk.check(out)], [],
                         "an anonymised run fails the gate shipped beside it")




class CarrierReporting(unittest.TestCase):
    """Carriers are a reagent list: 1000G and HGDP lines can be bought, so a carrier id is
    something a reader acts on. Zygosity is REPORTED so they can plan the quantification --
    allele-specific quantification handles a heterozygote, so it is never a filter, a
    warning, or a reason to prefer one line over another."""

    def test_a_sample_on_both_slots_is_homozygous(self):
        n, hom, het = hs.carrier_breakdown("S1:0,S1:1,S2:0")[:3]
        self.assertEqual((n, hom, het), (2, "1", "1"))

    def test_zygosity_is_counted_not_ranked(self):
        """A haplotype carried only heterozygously is reported, never flagged."""
        n, hom, het = hs.carrier_breakdown("S1:0,S2:1,S3:0")[:3]
        self.assertEqual((n, hom, het), (3, "0", "3"))

    def test_a_source_without_slots_says_unknown_not_zero(self):
        """THE BUG THIS PINS. Only the SAMPLE:slot form records which chromosome copy
        carries the haplotype; the per-haplotype results columns give bare sample names.
        Printing 0 homozygous there reads as 'none are', when the truth is 'this source
        does not say' -- a not-measured cell wearing the clothes of a measured zero, which
        is the exact failure this file exists to prevent. Seen on real data: 690 rows all
        reporting 0 homozygous."""
        n, hom, het, panels = hs.carrier_breakdown("S1,S2,S3")[:4]
        self.assertEqual(n, 3, "the carriers are still counted")
        self.assertEqual(hom, "unknown")
        self.assertEqual(het, "unknown")
        self.assertNotEqual(hom, "0", "never a measured-looking zero")
        self.assertTrue(panels, "the panel breakdown still works without slots")

    def test_panels_are_named_so_nothing_implies_orderability(self):
        """Not every carrier id is a standard accession; say which collection it is from
        rather than implying every one can be bought."""
        panels = hs.carrier_breakdown(
            "NA19144:0,HG01052:1,HGDP00197:0,LP6005441-DNA_A11:1,SS6004474:0")[3]
        self.assertIn("1000G:2", panels)
        self.assertIn("HGDP:1", panels)
        self.assertIn("other:2", panels)

    def test_no_carriers_is_zero_not_a_crash(self):
        self.assertEqual(hs.carrier_breakdown("")[:4], (0, "0", "0", "-"))
        self.assertEqual(hs.carrier_breakdown(None)[:4], (0, "0", "0", "-"))

    # -- ancestry ----------------------------------------------------------- #

    def test_ancestry_is_summarised_per_carrier_set(self):
        """The run knows the ancestry of everyone it searched; no delivered file says so."""
        anc = {"S1": {"population": "Yoruba", "superpopulation": "AFR", "sex": "male"},
               "S2": {"population": "Tuscan", "superpopulation": "EUR", "sex": "female"},
               "S3": {"population": "Yoruba", "superpopulation": "AFR", "sex": "female"}}
        out = hs.carrier_breakdown("S1:0,S2:0,S3:1", ancestry=anc)
        self.assertIn("Yoruba:2", out[4])
        self.assertIn("Tuscan:1", out[4])
        self.assertIn("AFR:2", out[5])
        self.assertIn("EUR:1", out[5])

    def test_no_panel_file_says_unknown_not_an_undiverse_panel(self):
        """An absent ancestry file must not read as 'this panel has no diversity'."""
        out = hs.carrier_breakdown("S1:0,S2:1", ancestry={})
        self.assertEqual(out[4], "unknown")
        self.assertEqual(out[5], "unknown")

    def test_a_carrier_missing_from_the_panel_is_unlabelled_not_dropped(self):
        anc = {"S1": {"population": "Yoruba", "superpopulation": "AFR", "sex": ""}}
        out = hs.carrier_breakdown("S1:0,MYSTERY:1", ancestry=anc)
        self.assertIn("unlabelled:1", out[4])
        self.assertIn("Yoruba:1", out[4])


class TestSiteIdentityAcrossDivergentBlocks(HaplotypeScoresMixin, unittest.TestCase):
    """The three alignment blocks place the same physical off-target at DIFFERENT starts.

    Measured on real runs: 2.1% of 73,994 rows genome-wide per-sample, 2.6% of 31,502 on a
    three-chromosome run, almost all a 1-2 bp shift. Before the anchor, the site key was
    built from
    whichever block was being read, so one site split into up to three and every "per-site"
    roll-up was really per-FRAME. With --targets it was worse than cosmetic: the filter
    compared the per-block start against a curated Position that is always the highest-CFD
    start, so the CRISPR-Bulge observation was DROPPED -- and the only axis carrying a
    CRISPR-Bulge score disappeared, rendering a scored haplotype as unscored.

    The old fixture could not catch any of this: it wrote the same start into all three
    blocks, so divergence was never exercised.
    """

    def test_divergent_block_starts_are_one_site_not_three(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C", cb_start=97)]
        (_n, n_sites, _u), text, _msgs = self._run(rows)
        self.assertEqual(n_sites, 1,
                         "one physical off-target must be one site, whatever each block "
                         "calls its start:\n" + text)
        self.assertEqual(len(set(r["site_key"] for r in self._parse(text))), 1)

    def test_each_row_still_reports_its_own_blocks_coordinate(self):
        """Anchoring site IDENTITY must not rewrite the coordinate a block actually used."""
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C", cb_start=97)]
        _res, text, _msgs = self._run(rows)
        body = self._parse(text)
        starts = set(r["site_start"] for r in body)
        self.assertEqual(starts, {"100", "97"},
                         "each observation reports its own block's start: %s" % starts)

    def test_targets_does_not_drop_the_block_that_sits_elsewhere(self):
        """The false clean. --targets names the highest-CFD start; the CRISPR-Bulge block
        sits 3 bp away and is the ONLY axis carrying a CRISPR-Bulge score. If the filter
        keys on the per-block start, that score vanishes and a haplotype thousands of
        times over the operating point renders as never scored."""
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C", cb_start=97)]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        _res, text, _msgs = self._run(rows, targets=tgt)
        body = self._parse(text)
        self.assertTrue(body, "the CRISPR-Bulge observation was dropped entirely")
        cb = set(r["crispr_bulge"] for r in body)
        self.assertIn("0.9", cb,
                      "the CRISPR-Bulge score was lost with the block it lives on: %s" % cb)
        self.assertEqual(set(r["site_max_crispr_bulge"] for r in body), {"0.9"},
                         "site_max_crispr_bulge must see the score too")

    def test_reconciliation_survives_the_divergence(self):
        """The reported haplotype is found even though one block sits at another start."""
        rows = [_row("chr1", 100, REPORTED, 0.4, 0.9, "chr1_100_A_C", cb_start=97)]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        (_n, _s, unreconciled), text, _msgs = self._run(rows, targets=tgt)
        self.assertEqual(unreconciled, [], text)
        self.assertEqual(set(r["row_reported_alignment_found"]
                             for r in self._parse(text)), {"yes"})


class TestTargetsKeyIsPerGuide(HaplotypeScoresMixin, unittest.TestCase):
    """Two guides can report at the SAME locus. Keying --targets on (chrom, position)
    alone let the later curated row overwrite the earlier one, so one guide was quietly
    reconciled against the other guide's haplotype."""

    def test_two_guides_at_one_locus_are_kept_apart(self):
        rep = hs.read_reported(self._targets([
            ("chr1", "100", "chr1;100;A;C (rs1)", "ALT", "GUIDE_ONE"),
            ("chr1", "100", "chr1;100;A;T (rs9)", "ALT", "GUIDE_TWO"),
        ]))
        self.assertEqual(len(rep), 2, rep)
        self.assertNotEqual(rep[("chr1", "100", "GUIDE_ONE")].variants,
                            rep[("chr1", "100", "GUIDE_TWO")].variants)

    def test_lookup_prefers_the_matching_guide(self):
        rep = hs.read_reported(self._targets([
            ("chr1", "100", "chr1;100;A;C (rs1)", "ALT", "GUIDE_ONE"),
            ("chr1", "100", "chr1;100;A;T (rs9)", "ALT", "GUIDE_TWO"),
        ]))
        got = hs.lookup_reported(rep, "chr1", "100", "GUIDE_TWO")
        self.assertEqual(got.variants, ("chr1:100:A:T",))

    def test_a_table_with_no_guide_column_still_works(self):
        """Every curated table shipped so far has no guide column. It must keep working."""
        rep = hs.read_reported(self._targets(
            [("chr1", "100", "chr1;100;A;C (rs1)", "ALT")]))
        got = hs.lookup_reported(rep, "chr1", "100", SPACER)
        self.assertIsNotNone(got)
        self.assertEqual(got.variants, ("chr1:100:A:C",))

    def test_an_incompatible_duplicate_is_refused_not_guessed(self):
        """Same locus, same (or absent) guide, two DIFFERENT reported haplotypes. There is
        no right answer, so the answer is 'unknown', loudly -- never the last row read."""
        msgs = []
        rep = hs.read_reported(self._targets([
            ("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
            ("chr1", "100", "chr1;100;A;T (rs9)", "ALT"),
        ]), say=msgs.append)
        self.assertIs(rep[("chr1", "100", "")], hs._AMBIGUOUS)
        self.assertTrue(any("named more than once" in m for m in msgs), msgs)

    def test_an_ambiguous_locus_never_claims_yes_or_no(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets([
            ("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
            ("chr1", "100", "chr1;100;A;T (rs9)", "ALT"),
        ])
        (_n, _s, unreconciled), text, _msgs = self._run(rows, targets=tgt)
        # ASSERTED ON THE BODY. The header legend is generated from VERDICTS and so
        # names every possible value, which made this assertIn pass even when every
        # data row said n/a -- the flagship failure (an unknown wearing the clothes of
        # a measured fact) in the one test named for it. The header improvement made
        # every whole-text assertion in this file vacuous; they were all audited.
        self.assertEqual(set(r["row_reported_alignment_found"]
                             for r in self._parse(text)),
                         {"unknown(ambiguous-in-targets)"})
        self.assertEqual(unreconciled, [],
                         "an ambiguous locus is not a reconciliation FAILURE")

    def test_an_identical_duplicate_row_is_not_ambiguous(self):
        """Curated tables repeat a site across guides/rows; identical repeats are fine."""
        msgs = []
        rep = hs.read_reported(self._targets([
            ("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
            ("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
        ]), say=msgs.append)
        self.assertIsNot(rep[("chr1", "100", "")], hs._AMBIGUOUS)
        self.assertFalse([m for m in msgs if "named more than once" in m], msgs)


class TestTheFixtureMatchesTheRealSchema(unittest.TestCase):
    """The fixture is itself under test. It once invented a CRISPR-Bulge column on all
    three blocks -- a shape the pipeline never writes -- so the suite was green against a
    file that does not exist."""

    def test_crispr_bulge_is_only_on_the_crispr_bulge_block(self):
        cols = _header()
        cb = [c for c in cols if c.startswith("CRISPR_BULGE_score_")]
        self.assertEqual(cb, ["CRISPR_BULGE_score_(highest_CRISPR_BULGE)"], cb)

    def test_cfd_is_not_on_the_crispr_bulge_block(self):
        """Measured on a real run: CFD is on highest_CFD and fewest_mm+b ONLY."""
        cols = _header()
        self.assertEqual(
            sorted(c for c in cols if c.startswith("CFD_score_")),
            sorted(["CFD_score_(highest_CFD)", "CFD_score_(fewest_mm+b)"]))

    def test_no_observation_can_carry_both_scores(self):
        """The consequence that matters: each block has exactly one score column, so a
        row with a CFD number AND a CRISPR-Bulge number is not a shape that exists."""
        cols = _header()
        for b in _BLOCKS:
            here = [c for c in cols if c.endswith("(%s)" % b) and "_score_" in c]
            self.assertEqual(len(here), 1, (b, here))


class TestAnEmptySourceNeverWins(HaplotypeScoresMixin, unittest.TestCase):
    """Found on real data, not by reading the code.

    The raw sidecar is gated on a Tier-1 dict-less genotype store. A run without that
    store writes the header and NO rows. probe_source preferred it unconditionally, so a
    run whose integrated table held 16,208 ALT rows with real carriers produced a 0-row
    companion and exited 0 -- a false clean, from the file written to stop false cleans.
    """

    def _write(self, name, rows):
        path = os.path.join(self.dir, name)
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        return path

    def test_a_header_only_raw_falls_through_to_the_alt_table(self):
        self._write("x_observed_haplotypes_raw.tsv", [])                      # header only
        self._write("x_all_results_with_alternative_alignments.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        path, kind = hs.probe_source(self.dir)
        self.assertEqual(kind, "all_results_with_alternative_alignments", path)

    def test_the_fallthrough_actually_produces_rows(self):
        self._write("x_observed_haplotypes_raw.tsv", [])
        self._write("x_all_results_with_alternative_alignments.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        out = os.path.join(self.dir, "out.tsv")
        (n_rows, n_sites, _u) = hs.build(self.dir, out, log=lambda m: None)
        self.assertTrue(n_rows > 0 and n_sites == 1, (n_rows, n_sites))

    def test_a_populated_raw_is_still_preferred(self):
        """The fall-through must not demote the richer source when it HAS rows."""
        self._write("x_observed_haplotypes_raw.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        self._write("x_all_results_with_alternative_alignments.tsv",
                    [_row("chr1", 100, HAP_TWO, 0.4, 0.9, "chr1_100_A_G")])
        _path, kind = hs.probe_source(self.dir)
        self.assertEqual(kind, "observed_haplotypes_raw")

    def test_all_sources_empty_refuses_rather_than_writing_a_clean_looking_file(self):
        self._write("x_observed_haplotypes_raw.tsv", [])
        self._write("x_all_results_with_alternative_alignments.tsv", [])
        with self.assertRaises(hs.HaplotypeScoreError) as cm:
            hs.probe_source(self.dir)
        self.assertIn("header-only", str(cm.exception))

    def test_the_refusal_is_a_non_zero_exit(self):
        self._write("x_observed_haplotypes_raw.tsv", [])
        rc = hs.main(["--results", self.dir,
                      "--out", os.path.join(self.dir, "out.tsv")])
        self.assertNotEqual(rc, 0)
        self.assertFalse(os.path.exists(os.path.join(self.dir, "out.tsv")),
                         "a refusal must leave no file to be mistaken for an answer")


class TestTargetsGapsAreNamed(HaplotypeScoresMixin, unittest.TestCase):
    """A --targets site that produced nothing must be SAID, not silently absent.

    Measured on a real NRR run: of 200 curated top-CFD ALT sites, only 97 appear at that
    exact start in the haplotype source (14 more at another block's start, 47 within 5 bp,
    42 absent). Returning 97 rows with no further word lets a reader believe the other
    103 were examined and found clean.
    """

    def test_a_requested_site_that_produced_nothing_is_reported(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
                             ("chr9", "777", "chr9;777;G;T (rs7)", "ALT")])   # absent
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "produced" in m and "NO rows" in m]
        self.assertTrue(gap, msgs)
        self.assertIn("chr9:777", gap[0])
        self.assertIn("1 of the 2 site(s)", gap[0])

    def test_nothing_is_said_when_every_requested_site_produced_rows(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        self.assertFalse([m for m in msgs if "NO rows" in m], msgs)

    def test_a_divergent_block_is_not_miscounted_as_a_gap(self):
        """The gap is measured against the ANCHOR, not the block that created the site.
        Comparing against the creating block's own start would invent a gap on the ~2% of
        rows whose blocks diverge."""
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C", cb_start=97)]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        self.assertFalse([m for m in msgs if "NO rows" in m], msgs)

    def test_the_gap_message_refuses_to_call_it_clean(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
                             ("chr9", "777", "chr9;777;G;T (rs7)", "ALT")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "NO rows" in m][0]
        self.assertIn("not enumerated", gap)
        self.assertIn("NOT fuzzy-matched", gap)


class TestACapNeverDiscardsTheScoredAxis(HaplotypeScoresMixin, unittest.TestCase):
    """CFD and CRISPR-Bulge are different scales and were ordered in one sequence.

    CFD runs 0..1; the CRISPR-Bulge operating point is 1.9e-4. Only the CRISPR-Bulge
    block carries a CB column, so every CFD-only row sorted above every CB row -- and
    cap=1 on a site with CFD 0.6 and CB 0.004 (20x the operating point) wrote the CFD
    row and DISCARDED the only haplotype above the threshold, on a line that still said
    n_above_threshold=1.
    """

    def test_the_above_threshold_row_survives_a_cap_of_one(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.6, 0.004, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows, cap=1)
        body = self._parse(text)
        self.assertEqual(len(body), 1)
        self.assertEqual(body[0]["crispr_bulge"], "0.004",
                         "the cap kept the CFD row and dropped the scored one")
        self.assertEqual(body[0]["above_threshold"], "yes")

    def test_the_counter_is_the_true_total_even_under_a_cap(self):
        """COUNT BEFORE CAP, asserted the right way round.

        This asserted n_above_threshold == the number of yes rows SHOWN, which is the
        opposite of the file's stated contract: the counters come from the full stream,
        so a cap must leave the counter HIGHER than what is visible. As written it would
        have passed only while the cap hid nothing, and it pinned "a cap may hide a
        number" as correct.
        """
        rows = [_row("chr1", 100, HAP_ONE, 0.6, 0.9, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.5, 0.8, "chr1_100_A_G")]
        _res, text, _msgs = self._run(rows, cap=1)
        body = self._parse(text)
        shown = len(set(r["variant_set"] for r in body
                        if r["above_threshold"] == "yes"))
        total = int(body[0]["n_above_threshold"])
        self.assertEqual(total, 2, "the counter must be the TRUE total, not the shown")
        self.assertGreater(total, shown, "the cap hid a haplotype and the counter knew")

    def test_rank_says_which_score_it_used(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.6, 0.004, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        axes = set(r["rank_score_axis"] for r in self._parse(text))
        self.assertTrue(axes <= {"crispr_bulge", "cfd", "none"}, axes)
        self.assertIn("crispr_bulge", axes)

    def test_hidden_is_counted_in_haplotypes_not_rows(self):
        """One haplotype across three frames is ONE haplotype. The message said 2 were
        not written while the rows said n_haplotypes_at_site=1."""
        rows = [_row("chr1", 100, HAP_ONE, 0.6, 0.004, "chr1_100_A_C")]
        _res, text, msgs = self._run(rows, cap=1)
        note = [m for m in msgs if "not written" in m]
        self.assertTrue(note, msgs)
        self.assertIn("0 haplotype(s)", note[0])
        self.assertEqual(self._parse(text)[0]["n_haplotypes_at_site"], "1")


class TestARefusedCfdIsNotCalledUnalignable(HaplotypeScoresMixin, unittest.TestCase):
    """new_simple_analysis.py writes -1.000 into the CFD column when it computes no
    score. CFD is on two of the three blocks (highest_CFD and fewest_mm+b, measured off
    a real run), so on a block with no CB column a
    refused CFD left both None and typed the row 'needs-realignment' -- saying the frame
    could not hold it when the scorer reached it and declined."""

    def test_a_minus_one_cfd_types_as_refused_not_needs_realignment(self):
        rows = [_row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        statuses = set(r["score_status"] for r in self._parse(text))
        self.assertTrue(all("model-refused" in st for st in statuses), statuses)
        self.assertFalse([st for st in statuses if "needs-realignment" in st], statuses)

    def test_the_sentinel_is_still_never_printed(self):
        rows = [_row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        for r in self._parse(text):
            self.assertNotIn("-1.0", (r["cfd"], r["crispr_bulge"]))


class TestRefOnlySitesAreNotCalledAbsent(HaplotypeScoresMixin, unittest.TestCase):
    """A curated table is mostly REF-origin (115 of 187 sites on the delivering run).
    Those sites ARE in the source; they just carry no ALT haplotype. The gap warning
    skipped ref rows before noting the anchor, so it called them 'not enumerated here'."""

    def test_a_ref_only_site_is_reported_as_present_with_no_alt(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C", origin="ref")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "REF")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        present = [m for m in msgs if "carry only reference rows" in m]
        self.assertTrue(present, msgs)
        self.assertFalse([m for m in msgs if "NO rows" in m],
                         "a ref-only site must not be called absent")

    def test_a_genuinely_absent_site_is_still_called_absent(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C", origin="ref")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "REF"),
                             ("chr9", "777", "chr9;777;G;T (rs7)", "ALT")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "NO rows" in m]
        self.assertTrue(gap, msgs)
        self.assertIn("chr9:777", gap[0])
        self.assertNotIn("chr1:100", gap[0])


class TestAGuideMismatchIsNotSilent(HaplotypeScoresMixin, unittest.TestCase):
    """A curated 'crRNA'/'Guide' column holds the 20-mer WITHOUT the PAM while the
    source's Spacer+PAM includes it. The locus passes the coarse filter, no guide-keyed
    entry matches, and reconciliation goes 'unknown' on every row with nothing said."""

    def _targets_named(self, guide):
        path = os.path.join(self.dir, "targets_g.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tPosition\tVariant\tREF/ALT_origin\tcrRNA\n")
            fh.write("chr1\t100\tchr1;100;A;C (rs1)\tALT\t%s\n" % guide)
        return path

    def test_a_guide_that_does_not_match_the_source_is_warned_about(self):
        rows = [_row("chr1", 100, REPORTED, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets_named(SPACER[:20])          # the 20-mer, no PAM
        _res, text, msgs = self._run(rows, targets=tgt)
        warn = [m for m in msgs if "DIFFERENT guide" in m]
        self.assertTrue(warn, msgs)
        self.assertIn("WITHOUT the PAM", warn[0])
        self.assertEqual(set(r["row_reported_alignment_found"]
                             for r in self._parse(text)), {"unknown"})

    def test_a_matching_guide_says_nothing_and_reconciles(self):
        rows = [_row("chr1", 100, REPORTED, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets_named(SPACER)
        _res, text, msgs = self._run(rows, targets=tgt)
        self.assertFalse([m for m in msgs if "DIFFERENT guide" in m], msgs)
        self.assertEqual(set(r["row_reported_alignment_found"]
                             for r in self._parse(text)), {"yes"})


class TestAnUnreadableSourceIsNotCalledEmpty(HaplotypeScoresMixin, unittest.TestCase):

    def test_a_corrupt_archive_raises_instead_of_reading_as_header_only(self):
        path = os.path.join(self.dir, "x_observed_haplotypes_raw.zip")
        with io.open(path, "wb") as fh:
            fh.write(b"this is not a zip file")
        with self.assertRaises(hs.HaplotypeScoreError) as cm:
            hs.probe_source(self.dir)
        msg = str(cm.exception)
        self.assertIn("cannot be read", msg)
        self.assertNotIn("header-only", msg)


class TestOneAxisRefusingIsNotTheRowRefusing(HaplotypeScoresMixin, unittest.TestCase):
    """Introduced by the fix for the CFD sentinel, caught on the next review pass.

    Marking the row out-of-domain whenever EITHER axis held the -1 sentinel made a
    haplotype with a real CRISPR-Bulge score of 0.004 -- twenty times the operating
    point -- count as never scored. The same row was above_threshold=yes AND part of
    n_not_scored, and a reader keeping only score_status=scored discarded the one row
    above the threshold.
    """

    def test_a_refused_cfd_and_a_real_cb_are_separate_rows_with_separate_answers(self):
        """In the REAL schema no observation carries both scores: each block has exactly
        one score column. So "CFD refused while CB scored" is two ROWS, and each must
        tell the truth about itself."""
        rows = [_row("chr1", 100, HAP_ONE, -1.0, 0.004, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        body = self._parse(text)
        cb = [r for r in body if "CRISPR_BULGE" in r["haplotype_id"]]
        cfd = [r for r in body if "CRISPR_BULGE" not in r["haplotype_id"]]
        self.assertEqual(len(cb), 1)
        self.assertEqual(cb[0]["score_status"], "scored")
        self.assertEqual(cb[0]["above_threshold"], "yes")
        for r in cfd:
            self.assertIn("model-refused", r["score_status"],
                          "a -1 CFD must not read as never measured")

    def test_a_row_is_never_both_above_threshold_and_never_scored(self):
        rows = [_row("chr1", 100, HAP_ONE, -1.0, 0.004, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        for r in self._parse(text):
            if int(r["n_above_threshold"]) > 0:
                self.assertEqual(r["n_not_scored"], "0",
                                 "the one haplotype is counted as both")

    def test_nothing_surviving_is_still_out_of_domain(self):
        rows = [_row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        self.assertTrue(all("model-refused" in r["score_status"]
                            for r in self._parse(text)))


class TestAnUnreadableCandidateDoesNotKillTheFallback(HaplotypeScoresMixin,
                                                      unittest.TestCase):
    """Also introduced by the previous fix. Making has_data_row raise aborted
    probe_source before the alt table was looked at, so a corrupt raw sidecar beside a
    complete alt table refused a run that could be answered."""

    def _write(self, name, rows):
        path = os.path.join(self.dir, name)
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        return path

    def test_a_corrupt_raw_falls_through_to_a_good_alt_table(self):
        with io.open(os.path.join(self.dir, "x_observed_haplotypes_raw.zip"), "wb") as fh:
            fh.write(b"this is not a zip file")
        self._write("x_all_results_with_alternative_alignments.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        path, kind = hs.probe_source(self.dir)
        self.assertEqual(kind, "all_results_with_alternative_alignments", path)

    def test_it_still_refuses_when_nothing_is_usable(self):
        with io.open(os.path.join(self.dir, "x_observed_haplotypes_raw.zip"), "wb") as fh:
            fh.write(b"this is not a zip file")
        with self.assertRaises(hs.HaplotypeScoreError) as cm:
            hs.probe_source(self.dir)
        self.assertIn("cannot be read", str(cm.exception))


class TestHiddenCountsTheSameHaplotypeTheCountersDo(HaplotypeScoresMixin,
                                                    unittest.TestCase):
    """``_hap`` tested ``variant_set`` for truthiness, but it is written as
    ``obs.variants or "-"`` and so is never empty -- the fallback to the aligned
    sequence was unreachable. Two variantless haplotypes with DIFFERENT sequences
    collapsed to one, so a cap hid a whole haplotype and reported 0 hidden."""

    def test_two_variantless_haplotypes_are_two(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, ""),
                _row("chr1", 100, HAP_TWO, 0.3, 0.8, "")]
        _res, text, msgs = self._run(rows, cap=1)
        body = self._parse(text)
        self.assertEqual(body[0]["n_haplotypes_at_site"], "2")
        note = [m for m in msgs if "not written" in m]
        self.assertTrue(note, msgs)
        self.assertNotIn("0 haplotype(s)", note[0],
                         "a whole haplotype was hidden and the message said 0")


class TestARefusalIsNeverErased(HaplotypeScoresMixin, unittest.TestCase):
    """The file's first invariant, re-broken twice while fixing it.

    Round 2 let a refusal on one axis mark the whole row unscored, so a haplotype 20x
    over the operating point counted as never measured. Round 3 let the surviving score
    erase the refusal, so a reached-and-declined axis rendered EXACTLY like one that has
    no column at all. The status now carries both.
    """

    def test_a_declined_cb_does_not_look_like_an_absent_column(self):
        """THE LIVE CASE: 139,656 rows of a real run. The CRISPR-Bulge axis was reached
        and declined; the other two blocks have no CRISPR-Bulge column at all. Both end
        with crispr_bulge=NA, so above_threshold is the only thing that can tell them
        apart -- and it read a bare 'unknown' on both, which the header defines as never
        measured."""
        declined = self._run([_row("chr1", 100, HAP_ONE, 0.6, -1.0, "chr1_100_A_C")])[1]
        body = self._parse(declined)
        cb_row = [r for r in body if "CRISPR_BULGE" in r["haplotype_id"]][0]
        other = [r for r in body if "CRISPR_BULGE" not in r["haplotype_id"]]
        self.assertIn("model-refused", cb_row["score_status"])
        self.assertEqual(cb_row["above_threshold"], "unknown(model-refused)")
        self.assertTrue(other)
        for r in other:
            self.assertEqual(r["above_threshold"], "unknown",
                             "never-measured must stay distinguishable from declined")

    def test_an_axis_with_no_column_still_says_plain_unknown(self):
        """The contrast that makes the value above mean something."""
        text = self._run([_row("chr1", 100, HAP_ONE, 0.6, 0.004, "chr1_100_A_C")])[1]
        plain = [r for r in self._parse(text)
                 if "CRISPR_BULGE" not in r["haplotype_id"]]
        self.assertTrue(plain)
        for r in plain:
            self.assertEqual(r["above_threshold"], "unknown")
            self.assertEqual(r["score_status"], "scored")

    def test_a_scored_with_refusal_row_counts_as_scored(self):
        text = self._run([_row("chr1", 100, HAP_ONE, -1.0, 0.004, "chr1_100_A_C")])[1]
        for r in self._parse(text):
            if r["crispr_bulge"] != "NA":
                self.assertEqual(r["n_not_scored"], "0")


class TestTheHaplotypeKeyIsCarriedNotRebuilt(HaplotypeScoresMixin, unittest.TestCase):
    """A source cell holding a literal "-" is truthy, so Site.add keyed on "-" while
    _hap mapped the written "-" back to empty and fell through to the sequence. A site
    then reported 1 haplotype, wrote 1, and said 1 was hidden."""

    def test_a_literal_dash_variant_cell_does_not_split_the_count(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "-"),
                _row("chr1", 100, HAP_TWO, 0.3, 0.8, "-")]
        _res, text, msgs = self._run(rows, cap=1)
        body = self._parse(text)
        total = int(body[0]["n_haplotypes_at_site"])
        note = [m for m in msgs if "not written" in m]
        hidden = int(note[0].split("covering ")[1].split(" haplotype")[0]) if note else 0
        self.assertEqual(total, len(body) + hidden,
                         "the site's own numbers do not add up: %d total, %d written, "
                         "%d hidden" % (total, len(body), hidden))

    def test_the_key_never_reaches_the_file(self):
        text = self._run([_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])[1]
        self.assertNotIn("_hap_key", text.splitlines()[
            next(i for i, l in enumerate(text.splitlines())
                 if l.startswith("site_key"))])


class TestADamagedPreferredSourceIsAnnounced(HaplotypeScoresMixin, unittest.TestCase):
    """An interrupted search leaves a truncated sidecar beside a complete alt table.
    Falling back silently leaves a damaged file sitting there unnoticed."""

    def test_the_fallback_says_the_preferred_source_is_damaged(self):
        with io.open(os.path.join(self.dir, "x_observed_haplotypes_raw.zip"), "wb") as fh:
            fh.write(b"this is not a zip file")
        path = os.path.join(self.dir, "x_all_results_with_alternative_alignments.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            fh.write("\t".join(_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")) + "\n")
        msgs = []
        _p, kind = hs.probe_source(self.dir, msgs.append)
        self.assertEqual(kind, "all_results_with_alternative_alignments")
        self.assertTrue([m for m in msgs if "cannot be read" in m], msgs)
        self.assertTrue([m for m in msgs if "should be" in m and "regenerated" in m], msgs)

    def test_a_clean_run_says_nothing(self):
        path = os.path.join(self.dir, "x_observed_haplotypes_raw.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            fh.write("\t".join(_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")) + "\n")
        msgs = []
        hs.probe_source(self.dir, msgs.append)
        self.assertEqual(msgs, [])


class TestTheThreeValuesAreEachExercised(HaplotypeScoresMixin, unittest.TestCase):
    """"THREE VALUES, NOT TWO" is the file's headline claim, and 'no' -- measured and
    BELOW -- had no positive assertion anywhere: flipping the branch to "yes" left the
    suite green. Same for needs-realignment and a non-zero n_not_scored, the module's
    stated contract for the Tier-2 case it deliberately did not build."""

    def test_measured_and_below_reads_no(self):
        thr = hs._threshold()[0]
        rows = [_row("chr1", 100, HAP_ONE, 0.5, thr / 190.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        cb = [r for r in self._parse(text) if "CRISPR_BULGE" in r["haplotype_id"]][0]
        self.assertEqual(cb["above_threshold"], "no")
        self.assertEqual(cb["score_status"], "scored")

    def test_at_the_threshold_exactly_reads_yes(self):
        thr = hs._threshold()[0]
        rows = [_row("chr1", 100, HAP_ONE, 0.5, thr, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        cb = [r for r in self._parse(text) if "CRISPR_BULGE" in r["haplotype_id"]][0]
        self.assertEqual(cb["above_threshold"], "yes")

    def test_no_score_on_any_axis_is_needs_realignment_and_counted(self):
        rows = [_row("chr1", 100, HAP_ONE, "NA", "NA", "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        body = self._parse(text)
        self.assertTrue(body)
        for r in body:
            self.assertTrue(r["score_status"].startswith("needs-realignment:"),
                            r["score_status"])
            self.assertIn("chr1", r["score_status"], "the site key must be in it")
            self.assertEqual(r["n_not_scored"], "1")
            self.assertEqual(r["n_haplotypes_at_site"], "1")


class TestTheFourthReconciliationAbsence(HaplotypeScoresMixin, unittest.TestCase):
    """n/a asserts a MEASURED fact: "it reported a REFERENCE haplotype, so there is no
    ALT for it to appear among". Folding "the table has no origin column" and "the
    Variant cell did not parse" into it asserted a reason nobody read, left unreconciled
    empty, printed nothing, and made --strict exit 0 on a genuine failure."""

    def _targets_raw(self, header, row):
        path = os.path.join(self.dir, "t.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write(header + "\n" + row + "\n")
        return path

    def test_an_absent_origin_column_is_not_n_a(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets_raw("Chromosome\tPosition\tVariant",
                                "chr1\t100\tchr1;100;A;T (rs9)")
        _res, text, msgs = self._run(rows, targets=tgt)
        vals = set(r["row_reported_alignment_found"] for r in self._parse(text))
        self.assertEqual(vals, {"unknown(origin-not-in-targets)"}, vals)
        self.assertTrue(any("no REF/ALT_origin column" in m for m in msgs), msgs)

    def test_an_unparsable_variant_on_an_alt_row_is_not_n_a(self):
        """generate_report._format_variant_id documents falling back to the rsID when no
        coordinate is available, so this is a shape the producer emits."""
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets_raw("Chromosome\tPosition\tVariant\tREF/ALT_origin",
                                "chr1\t100\trs10136\talt")
        _res, text, _msgs = self._run(rows, targets=tgt)
        vals = set(r["row_reported_alignment_found"] for r in self._parse(text))
        self.assertEqual(vals, {"unknown(unparsable-variant-in-targets)"}, vals)

    def test_a_real_ref_row_still_reads_n_a(self):
        """The contrast that makes n/a mean something."""
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "REF")])
        _res, text, _msgs = self._run(rows, targets=tgt)
        self.assertEqual(set(r["row_reported_alignment_found"]
                             for r in self._parse(text)), {"n/a"})


class TestAnEmptyTargetsTableIsNotNoTargets(HaplotypeScoresMixin, unittest.TestCase):
    """Branching on the truthiness of the parsed table made a --targets file that
    yielded zero usable rows indistinguishable from not passing --targets at all: the
    filter switched off and the WHOLE run was written, with none of the per-site
    accounting the flag exists for, and nothing said."""

    def test_a_targets_table_with_no_usable_rows_refuses(self):
        path = os.path.join(self.dir, "empty_targets.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tPosition\tVariant\tREF/ALT_origin\n")
        self._write_source([_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C"),
                            _row("chr9", 900, HAP_TWO, 0.4, 0.9, "chr9_900_A_C")])
        with self.assertRaises(hs.HaplotypeScoreError) as cm:
            hs.build(self.dir, os.path.join(self.dir, "o.tsv"),
                     log=lambda m: None, targets=path)
        self.assertIn("no usable rows", str(cm.exception))

    def test_it_does_not_quietly_write_the_whole_run(self):
        path = os.path.join(self.dir, "empty_targets.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tPosition\tVariant\tREF/ALT_origin\n")
        out = os.path.join(self.dir, "o.tsv")
        self._write_source([_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        rc = hs.main(["--results", self.dir, "--out", out, "--targets", path])
        self.assertNotEqual(rc, 0)
        self.assertFalse(os.path.exists(out))


class TestAnAltSiteHoldingOnlyRefRowsIsAGap(HaplotypeScoresMixin, unittest.TestCase):
    """The curated row says ALT; this source holds only REF rows. The user's own table
    says a variant haplotype is there. Reporting "no variant haplotype here" is the worst
    answer available -- it is a clean, asserted against their own evidence."""

    def test_it_is_called_a_gap_not_a_clean(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C", origin="ref")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        self.assertTrue([m for m in msgs if "ALT-origin in the curated table" in m], msgs)
        self.assertFalse([m for m in msgs if "no variant haplotype here" in m
                          and "NOT" not in m], msgs)

    def test_a_curated_ref_row_is_still_reported_as_present_with_no_alt(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C", origin="ref")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "REF")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        self.assertTrue([m for m in msgs if "carry only reference rows" in m], msgs)
        self.assertFalse([m for m in msgs if "ALT-origin in the curated" in m], msgs)


class TestABudgetLabelIsNotAGate(HaplotypeScoresMixin, unittest.TestCase):
    """The budget is rendered into the header and quoted in score_status; nothing
    computes with it. Refusing the whole file over a missing label made the companion
    impossible for an assembly-search combined run, whose .Params.txt has no
    Max_total_edits by construction (pages/history_page.py carries a fallback for the
    same gap), and blamed search parameters that were all present."""

    def test_a_missing_max_total_edits_still_writes(self):
        with io.open(os.path.join(self.dir, ".Params.txt"), "w", encoding="utf-8") as fh:
            fh.write(PARAMS.replace("Max_total_edits\t8\n", ""))
        _res, text, _msgs = self._run([_row("chr1", 100, HAP_ONE, 0.4, 0.9,
                                            "chr1_100_A_C")])
        self.assertIn("?total",
                      "\n".join(l for l in text.splitlines() if l.startswith("#")),
                      "the header must SHOW the gap, not hide it")
        self.assertTrue(self._parse(text))

    def test_a_missing_scorer_still_writes(self):
        with io.open(os.path.join(self.dir, ".Params.txt"), "w", encoding="utf-8") as fh:
            fh.write(PARAMS.replace("Scorer\tcrispr-bulge\n", ""))
        _res, text, _msgs = self._run([_row("chr1", 100, HAP_ONE, 0.4, 0.9,
                                            "chr1_100_A_C")])
        self.assertTrue(self._parse(text))

    def test_no_params_file_at_all_still_refuses(self):
        os.remove(os.path.join(self.dir, ".Params.txt"))
        with self.assertRaises(hs.HaplotypeScoreError):
            hs.build(self.dir, os.path.join(self.dir, "o.tsv"), log=lambda m: None)

    def test_the_budget_text_never_invents_a_number(self):
        self.assertEqual(hs.budget_text({"mismatches": 6, "dna": 1, "rna": 1}),
                         "6mm/1DNA/1RNA/?total")


class TestAContigNameWithAnUnderscoreKeepsItsAlleles(unittest.TestCase):
    """hg38 ships ~500 contigs whose NAME contains the field separator --
    chr1_KI270706v1_random, chrUn_KI270302v1. Splitting left-to-right took the first
    four pieces, so chr1_KI270706v1_random_12345_A_T reduced to
    chr1:KI270706v1:RANDOM:12345 with THE ALLELES DROPPED, and two different variants at
    that position compared EQUAL -- a site reconciling 'yes' against a haplotype it does
    not carry. A false yes is the one answer this file must never give."""

    def test_two_variants_at_one_position_on_an_alt_contig_do_not_collide(self):
        a = hs.canonical_variants("chr1_KI270706v1_random_12345_A_T")
        b = hs.canonical_variants("chr1_KI270706v1_random_12345_G_C")
        self.assertNotEqual(a, b, "different variants reduced to the same key")

    def test_the_alleles_survive(self):
        got = hs.canonical_variants("chr1_KI270706v1_random_12345_A_T")[0]
        self.assertTrue(got.endswith(":12345:A:T"), got)
        self.assertTrue(got.startswith("chr1_KI270706v1_random:"), got)

    def test_the_two_notations_still_agree_on_a_plain_contig(self):
        self.assertEqual(hs.canonical_variants("chr11_6482966_T_G"),
                         hs.canonical_variants("chr11;6482966;T;G (rs10136)"))

    def test_a_shape_it_cannot_read_is_kept_whole_not_invented(self):
        """Position must be numeric. If it is not, this is not the shape we think, and a
        made-up key could collide with a real one."""
        got = hs.canonical_variants("something_odd_here_now")
        self.assertEqual(got, ("SOMETHING_ODD_HERE_NOW",))


class TestTheTargetsAccountingKnowsTheGuide(HaplotypeScoresMixin, unittest.TestCase):
    """read_reported and site_key went per-guide when the multi-guide collision was
    fixed, but wanted/seen_anchors/ref_only_anchors stayed keyed on (chrom, start) -- so
    one guide's rows marked the coordinate 'seen' for every other guide curated at it,
    and a requested (locus, guide) that produced nothing vanished from a file whose
    header promises such sites are counted and named."""

    OTHER = "TTTTGGGGCCCCAAAATTTTNNN"

    def test_a_second_guide_at_the_same_locus_is_reported_as_a_gap(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT", SPACER),
                             ("chr1", "100", "chr1;100;A;T (rs9)", "ALT", self.OTHER)])
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "NO rows" in m]
        self.assertTrue(gap, "the second guide's site vanished silently: %s" % msgs)
        self.assertIn(self.OTHER, gap[0])

    def test_the_counts_in_the_two_log_lines_agree(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT", SPACER),
                             ("chr1", "100", "chr1;100;A;T (rs9)", "ALT", self.OTHER)])
        _res, _text, msgs = self._run(rows, targets=tgt)
        restricted = [m for m in msgs if "restricted to the" in m][0]
        self.assertIn("2 site(s)", restricted,
                      "two curated (locus,guide) pairs were counted as one")

    def test_a_guideless_table_is_unchanged(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        self.assertFalse([m for m in msgs if "NO rows" in m], msgs)


class TestTheAltVsRefVerdictDoesNotDependOnRowOrder(HaplotypeScoresMixin,
                                                    unittest.TestCase):
    """The ALT-in-targets / REF-only-in-source bucket used a lookup that fell back to
    'any curated row at this coordinate', so at a locus curated under two guides the
    verdict was whichever row the dict happened to yield: the SAME data gave 'GAP' or
    'no variant haplotype here' depending on the order of lines in the table."""

    OTHER = "TTTTGGGGCCCCAAAATTTTNNN"

    def _verdict(self, order):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C", origin="ref")]
        tgt = self._targets(order)
        _res, _text, msgs = self._run(rows, targets=tgt)
        return ("GAP" if [m for m in msgs if "ALT-origin in the curated table" in m]
                else ("CLEAN" if [m for m in msgs if "carry only reference rows" in m]
                      else "NONE"))

    def test_both_orders_give_the_same_answer(self):
        a = [("chr1", "100", "chr1;100;A;C (rs1)", "ALT", SPACER),
             ("chr1", "100", "chr1;100;A;T (rs9)", "REF", self.OTHER)]
        self.assertEqual(self._verdict(a), self._verdict(list(reversed(a))),
                         "the verdict flipped with the order of lines")

    def test_the_guide_that_was_curated_alt_is_the_one_reported(self):
        a = [("chr1", "100", "chr1;100;A;C (rs1)", "ALT", SPACER)]
        self.assertEqual(self._verdict(a), "GAP")

    def test_an_ambiguous_locus_is_in_neither_bucket(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C", origin="ref")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
                             ("chr1", "100", "chr1;100;A;T (rs9)", "REF")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        self.assertTrue([m for m in msgs if "incompatibly" in m], msgs)
        self.assertFalse([m for m in msgs if "carry only reference rows" in m
                          and "incompatibly" not in m],
                         "an unknown was rendered as a measured clean")


class TestACutFileIsNotAnUnmeasuredRow(HaplotypeScoresMixin, unittest.TestCase):

    def test_a_row_cut_mid_line_refuses(self):
        path = os.path.join(self.dir, "x_observed_haplotypes_raw.tsv")
        full = "\t".join(_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"))
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            fh.write(full + "\n")
            fh.write("\t".join(full.split("\t")[:9]) + "\n")       # cut mid-row
        with self.assertRaises(hs.HaplotypeScoreError) as cm:
            hs.build(self.dir, os.path.join(self.dir, "o.tsv"), log=lambda m: None)
        self.assertIn("truncated", str(cm.exception))


class TestANegativeCapMeansNoCap(HaplotypeScoresMixin, unittest.TestCase):
    """-1 is CRISPRme's own 'off' (--max-total-edits, --max-degeneracy), so a user asking
    for no cap got ranked[:-1]: every site truncated by one row, a single-row site
    emptied, silently, exit 0."""

    def test_minus_one_writes_every_row(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        _res, text, msgs = self._run(rows, cap=-1)
        self.assertTrue(self._parse(text), "a single-row site was emptied")
        self.assertTrue([m for m in msgs if "means NO cap" in m], msgs)

    def test_minus_one_matches_zero(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.4, 0.003, "chr1_100_A_G")]
        a = len(self._parse(self._run(rows, cap=-1)[1]))
        self.setUp()
        b = len(self._parse(self._run(rows, cap=0)[1]))
        self.assertEqual(a, b)


class TestEveryCombinationUpholdsTheInvariants(HaplotypeScoresMixin, unittest.TestCase):
    """EXHAUSTIVE, not hand-picked.

    Five review rounds found the same class of defect over and over: two genuinely
    different situations rendering as the same cell, or a counter contradicting the rows
    beside it. Every one was found by a person noticing, which does not scale and did not
    converge -- rounds 4 and 5 each found defects inside the previous round's fixes.

    The input space is small and finite, so it is enumerated instead. Each case is built,
    run, and checked against the invariants the file states about itself. A defect of this
    class now fails here on the next run rather than waiting for a reviewer.
    """

    SCORES = ("0.5", "NA", "-1.0")          # measured / absent / model-refused sentinel
    ORIGINS = ("alt", "ref", "")
    CAPS = (0, 1, -1)

    # Every case records whether it produced rows, so a build that REFUSES everything
    # cannot look like a clean pass. Swallowing the refusal silently meant 6 of these 9
    # tests passed against a build whose first statement was `raise` -- two thirds of an
    # "exhaustive" suite proving nothing.
    def setUp(self):
        HaplotypeScoresMixin.setUp(self)
        self._produced = getattr(self, "_produced", 0)
        self._refused = getattr(self, "_refused", 0)

    def _one(self, cfd, cb, origin, cap, variants, targets=None):
        self.setUp()
        rows = [_row("chr1", 100, HAP_ONE, cfd, cb, variants, origin=origin),
                _row("chr1", 100, HAP_TWO, cfd, cb, variants + ",chr1_101_G_T",
                     origin=origin)]
        kw = {"cap": cap}
        if targets is not None:
            kw["targets"] = self._targets(targets)
        try:
            _res, text, _msgs = self._run(rows, **kw)
        except hs.HaplotypeScoreError:
            self._refused += 1
            return None                      # a refusal is an allowed outcome, counted
        body = self._parse(text)
        if body:
            self._produced += 1
        return body

    def _assert_the_enumeration_actually_ran(self, minimum=40):
        """A test over an enumeration that produced nothing is not a passing test."""
        self.assertGreaterEqual(
            self._produced, minimum,
            "only %d of %d case(s) produced any rows (%d refused): this test proved "
            "nothing" % (self._produced, self._produced + self._refused, self._refused))

    def _cases(self):
        for cfd in self.SCORES:
            for cb in self.SCORES:
                for origin in self.ORIGINS:
                    for cap in self.CAPS:
                        for variants in ("chr1_100_A_C", "-", "NA"):
                            yield cfd, cb, origin, cap, variants

    def test_no_cell_is_ever_blank(self):
        n = 0
        for case in self._cases():
            body = self._one(*case)
            if not body:
                continue
            n += 1
            for r in body:
                blank = [k for k, v in r.items() if v == ""]
                self.assertFalse(blank, "blank %s on case %r" % (blank, (case,)))
        self.assertGreater(n, 50, "the enumeration produced almost no rows")

    def test_the_sentinel_is_never_printed(self):
        for case in self._cases():
            body = self._one(*case) or []
            for r in body:
                for col in ("cfd", "crispr_bulge"):
                    self.assertNotIn(r[col], ("-1.0", "-1", "-1.000"),
                                     "the sentinel reached the file as %r" % r[col])
        self._assert_the_enumeration_actually_ran()

    def test_every_written_value_is_declared_in_the_table(self):
        for case in self._cases():
            body = self._one(*case) or []
            for r in body:
                for col in ("score_status", "above_threshold",
                            "row_reported_alignment_found"):
                    hs._verdict(col, r[col])     # raises if undeclared
        self._assert_the_enumeration_actually_ran()

    def test_a_row_is_never_both_above_threshold_and_unscored(self):
        for case in self._cases():
            body = self._one(*case) or []
            for r in body:
                if r["above_threshold"] == "yes":
                    self.assertTrue(r["score_status"].startswith("scored"),
                                    "%s on case %r" % (r["score_status"], (case,)))
        self._assert_the_enumeration_actually_ran()

    def test_the_site_counters_add_up(self):
        """n_haplotypes_at_site is the TRUE total, so it must equal what was written
        plus what the cap hid -- the contradiction found twice by hand."""
        for case in self._cases():
            self.setUp()
            cfd, cb, origin, cap, variants = case
            rows = [_row("chr1", 100, HAP_ONE, cfd, cb, variants, origin=origin),
                    _row("chr1", 100, HAP_TWO, cfd, cb, variants + ",chr1_101_G_T",
                         origin=origin)]
            try:
                _res, text, msgs = self._run(rows, cap=cap)
            except hs.HaplotypeScoreError:
                self._refused += 1
                continue
            body = self._parse(text)
            if not body:
                continue
            self._produced += 1
            total = int(body[0]["n_haplotypes_at_site"])
            shown = len(set(r["variant_set"] for r in body))
            note = [m for m in msgs if "not written" in m]
            hidden = (int(note[0].split("covering ")[1].split(" haplotype")[0])
                      if note else 0)
            self.assertEqual(total, shown + hidden,
                             "case %r: total %d, shown %d, hidden %d"
                             % ((case,), total, shown, hidden))
        self._assert_the_enumeration_actually_ran()

    def test_above_threshold_agrees_with_the_number_beside_it(self):
        thr = hs._threshold()[0]
        for case in self._cases():
            body = self._one(*case) or []
            for r in body:
                if r["crispr_bulge"] == "NA":
                    self.assertTrue(r["above_threshold"].startswith("unknown"),
                                    "%s with no number, case %r"
                                    % (r["above_threshold"], (case,)))
                else:
                    want = "yes" if float(r["crispr_bulge"]) >= thr else "no"
                    self.assertEqual(r["above_threshold"], want, (case,))
        self._assert_the_enumeration_actually_ran()

    def test_the_composite_status_is_unreachable_today(self):
        """Mutation testing found no test could tell whether scored(<axis>-model-refused)
        existed. That is not a gap in the tests -- it is unreachable with the schema
        CRISPRme writes, because each block carries exactly one score column. Stated as a
        fact so it stays true: if a future schema puts both columns on one block, this
        fails and whoever does it has to decide deliberately."""
        cols = _header()
        for b in _BLOCKS:
            scores = [c for c in cols if "_score_" in c and c.endswith("(%s)" % b)]
            self.assertEqual(len(scores), 1,
                             "%s now has %s -- the composite status becomes REACHABLE "
                             "and needs a test of its own" % (b, scores))
        produced = set()
        for case in self._cases():
            for r in (self._one(*case) or []):
                produced.add(r["score_status"])
        self.assertFalse([v for v in produced if v.startswith("scored(")],
                         "the composite fired: %s" % produced)
        self._assert_the_enumeration_actually_ran()

    def test_declined_and_never_measured_never_render_alike(self):
        """The class behind four of the five rounds' findings.

        Asserted PER COLUMN, not on the row as a whole. A first version of this test
        compared the (score, above_threshold, status) tuple -- which still differed when
        above_threshold alone collapsed, so planting the exact round-3 regression left it
        green. A reader partitions on ONE column; the invariant has to hold there.
        """
        declined = self._one("0.5", "-1.0", "alt", 0, "chr1_100_A_C") or []
        absent = self._one("0.5", "NA", "alt", 0, "chr1_100_A_C") or []

        def cb_rows(body):
            return [r for r in body if "CRISPR_BULGE" in r["haplotype_id"]]

        d, a = cb_rows(declined), cb_rows(absent)
        self.assertTrue(d and a)
        # above_threshold is the column the header says tells these two apart.
        self.assertNotEqual(set(r["above_threshold"] for r in d),
                            set(r["above_threshold"] for r in a),
                            "above_threshold renders declined and never-measured alike")
        self.assertNotEqual(set(r["score_status"] for r in d),
                            set(r["score_status"] for r in a),
                            "score_status renders declined and never-measured alike")

    def test_each_verdict_column_distinguishes_what_its_table_says_it_does(self):
        """Generalises the above: for every pair of situations the VERDICTS table gives
        DIFFERENT meanings to, the column must actually differ between them."""
        cases = {
            "declined": self._one("0.5", "-1.0", "alt", 0, "chr1_100_A_C") or [],
            "never-measured": self._one("0.5", "NA", "alt", 0, "chr1_100_A_C") or [],
            "measured-below": self._one("0.5", "1e-09", "alt", 0, "chr1_100_A_C") or [],
            "measured-above": self._one("0.5", "0.5", "alt", 0, "chr1_100_A_C") or [],
        }
        seen = {}
        for name, body in cases.items():
            cb = [r for r in body if "CRISPR_BULGE" in r["haplotype_id"]]
            self.assertTrue(cb, name)
            val = cb[0]["above_threshold"]
            self.assertNotIn(val, seen,
                             "%s and %s both render above_threshold=%r"
                             % (name, seen.get(val), val))
            seen[val] = name


class TestNAIsNotACoordinate(HaplotypeScoresMixin, unittest.TestCase):
    """cell() returns this pipeline's "NA" as a truthy string, so `anchor_start or
    start` kept it: every row with an unset anchor was keyed chr1:NA:NA:<guide>, merging
    PHYSICALLY DISTINCT LOCI into one site. One locus's site_max_crispr_bulge was then
    stamped on another's rows, and a cap could delete whole loci from the file."""

    def _rows_with_na_anchor(self):
        out = []
        for start, cb in ((100, 0.9), (500000, 0.001)):
            r = _row("chr1", start, HAP_ONE, 0.4, cb, "chr1_%d_A_C" % start)
            cols = _header()
            r[cols.index("Start_coordinate_(highest_CFD)")] = "NA"
            r[cols.index("Strand_(highest_CFD)")] = "NA"
            out.append(r)
        return out

    def test_two_distant_loci_do_not_become_one_site(self):
        (_n, n_sites, _u), text, _msgs = self._run(self._rows_with_na_anchor())
        keys = set(r["site_key"] for r in self._parse(text))
        self.assertNotIn("chr1:NA:NA:%s" % SPACER, keys, keys)
        self.assertGreater(len(keys), 1,
                           "500 kb apart and merged into one site: %s" % keys)

    def test_a_rollup_from_one_locus_is_not_stamped_on_another(self):
        _res, text, _msgs = self._run(self._rows_with_na_anchor())
        for r in self._parse(text):
            if r["crispr_bulge"] not in ("NA", ""):
                self.assertGreaterEqual(float(r["site_max_crispr_bulge"]),
                                        float(r["crispr_bulge"]))
                self.assertEqual(r["site_max_crispr_bulge"], r["crispr_bulge"],
                                 "another locus's maximum on this row")


class TestAGuidelessTableCannotSpeakForTwoGuides(HaplotypeScoresMixin,
                                                 unittest.TestCase):
    """The SHIPPED curated shape has no guide column. When the source carries several
    guides at one coordinate, lookup_reported hands the same curated row to all of them
    and each answers yes/no -- an answer about a guide the table never described, one of
    which is necessarily wrong."""

    OTHER = "TTTTGGGGCCCCAAAATTTTNNN"

    def test_it_answers_unknown_rather_than_guessing(self):
        rows = [_row("chr1", 100, REPORTED, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.5, 0.004, "chr1_100_A_C")]
        rows[1][0] = self.OTHER                      # a second guide at the same locus
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        _res, text, _msgs = self._run(rows, targets=tgt)
        vals = set(r["row_reported_alignment_found"] for r in self._parse(text))
        self.assertEqual(vals, {"unknown(guide-ambiguous-in-targets)"}, vals)

    def test_one_guide_at_the_locus_still_answers(self):
        rows = [_row("chr1", 100, REPORTED, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        _res, text, _msgs = self._run(rows, targets=tgt)
        self.assertEqual(set(r["row_reported_alignment_found"]
                             for r in self._parse(text)), {"yes"})

    def test_a_table_that_names_guides_still_answers_for_both(self):
        rows = [_row("chr1", 100, REPORTED, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.5, 0.004, "chr1_100_A_C")]
        rows[1][0] = self.OTHER
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT", SPACER),
                             ("chr1", "100", "chr1;100;A;C (rs1)", "ALT", self.OTHER)])
        _res, text, _msgs = self._run(rows, targets=tgt)
        vals = set(r["row_reported_alignment_found"] for r in self._parse(text))
        self.assertNotIn("unknown(guide-ambiguous-in-targets)", vals, vals)


class TestASiteInTheFileIsNeverCalledAbsent(HaplotypeScoresMixin, unittest.TestCase):
    """A crRNA column holds the 20-mer without the PAM -- the shape the guide-mismatch
    warning exists for. Every such site was reported as 'produced NO rows and is absent
    from this file' in the SAME run as the warning saying its rows matched under a
    different guide, while its rows were in the file."""

    def _targets_crrna(self, guide):
        path = os.path.join(self.dir, "t_crrna.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tPosition\tVariant\tREF/ALT_origin\tcrRNA\n")
            fh.write("chr1\t100\tchr1;100;A;C (rs1)\tALT\t%s\n" % guide)
        return path

    def test_a_locus_whose_rows_are_written_is_not_called_absent(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets_crrna(SPACER[:20])       # the 20-mer, no PAM
        _res, text, msgs = self._run(rows, targets=tgt)
        self.assertTrue(self._parse(text), "no rows were written at all")
        self.assertFalse([m for m in msgs if "NO rows" in m],
                         "its rows are in the file and it was called absent: %s" % msgs)
        self.assertTrue([m for m in msgs if "DIFFERENT guide" in m], msgs)

    def test_a_genuinely_absent_locus_is_still_named(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT", SPACER),
                             ("chr9", "777", "chr9;777;G;T (rs7)", "ALT", SPACER)])
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "NO rows" in m]
        self.assertTrue(gap, msgs)
        self.assertIn("chr9:777", gap[0])


class TestTheRefOnlyBucketNeverAssertsAnUnreadOrigin(HaplotypeScoresMixin,
                                                     unittest.TestCase):

    def test_no_origin_column_is_not_the_table_agreeing(self):
        path = os.path.join(self.dir, "t.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tPosition\tVariant\n")
            fh.write("chr1\t100\tchr1;100;A;C (rs1)\n")
        self._write_source([_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C",
                                 origin="ref")])
        msgs = []
        hs.build(self.dir, os.path.join(self.dir, "o.tsv"), log=msgs.append,
                 targets=path)
        self.assertFalse([m for m in msgs if "curated table agrees" in m],
                         "it asserted an origin the table never stated: %s" % msgs)
        self.assertTrue([m for m in msgs if "never read" in m], msgs)


class TestNeverComputedIsNotDeclined(HaplotypeScoresMixin, unittest.TestCase):
    """11 of the 17 shipped PAM files are not 3 nt, so CFD is never computed for them
    and the pipeline writes the SAME -1 it uses to decline a target. Reporting that as
    a refusal asserts a judgement nothing made -- on every row of every Cas12a and
    SaCas9 run."""

    def _params(self, pam):
        with io.open(os.path.join(self.dir, ".Params.txt"), "w",
                     encoding="utf-8") as fh:
            fh.write(PARAMS.replace("Pam\tNRR", "Pam\t%s" % pam))

    def test_a_four_nt_pam_says_not_computed_not_declined(self):
        """A do_scores=False run nulls BOTH axes, so every frame says not-computed --
        including the CRISPR-Bulge one, which has no CFD column and so could never
        reach the first version of this check."""
        self._params("TTTV")
        rows = [_row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        body = self._parse(text)
        statuses = set(r["score_status"] for r in body)
        self.assertTrue(all("scores-not-defined-for-this-pam" in st
                            for st in statuses), statuses)
        self.assertFalse([st for st in statuses if "model-refused" in st], statuses)
        self.assertEqual(set(r["above_threshold"] for r in body),
                         {"unknown(not-computed-for-this-pam)"})

    def test_the_pam_is_named_so_the_reader_can_check(self):
        self._params("TTTV")
        rows = [_row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        self.assertIn("TTTV", [r["score_status"] for r in self._parse(text)][0])

    def test_a_three_nt_pam_still_reports_a_real_refusal(self):
        self._params("NRR")
        rows = [_row("chr1", 100, HAP_ONE, -1.0, "NA", "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        self.assertTrue(any("model-refused" in r["score_status"]
                            for r in self._parse(text)))

    def test_the_crispr_bulge_frame_is_covered_too(self):
        """This test previously asserted the OPPOSITE, with the docstring "the
        do_scores gate is CFD-specific; CRISPR-Bulge has its own domain rule".

        That is contradicted by the source: PostProcess/cbulge_rows.py:103 is
        `if not do_scores: ... return` -- every row gets -1 BEFORE the model is loaded,
        "every row then gets -1" in its own words. I wrote that docstring from an
        assumption instead of reading the writer, and it pinned the defect as the
        contract on every Cas12a and SaCas9 run. Its fixture (cfd=0.5 under TTTV) was
        also a shape such a run cannot produce, since do_scores=False forces CFD to -1
        on every row.
        """
        self._params("TTTV")
        rows = [_row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        cb = [r for r in self._parse(text) if "CRISPR_BULGE" in r["haplotype_id"]][0]
        self.assertNotIn("model-refused", cb["score_status"],
                         "it names refusal reasons nothing evaluated")
        self.assertIn("scores-not-defined-for-this-pam", cb["score_status"])

    def test_a_real_refusal_on_a_three_nt_pam_is_still_a_refusal(self):
        """The contrast. With a scorable shape, -1 really is the model declining."""
        self._params("NRR")
        rows = [_row("chr1", 100, HAP_ONE, 0.5, -1.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        cb = [r for r in self._parse(text) if "CRISPR_BULGE" in r["haplotype_id"]][0]
        self.assertIn("model-refused", cb["score_status"])
        self.assertEqual(cb["above_threshold"], "unknown(model-refused)")

    def test_every_frame_of_such_a_run_agrees_with_every_other(self):
        """The row group used to contradict itself: two frames said not-computed and
        the third said declined, from the identical -1 and the identical cause."""
        self._params("TTTV")
        rows = [_row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")]
        _res, text, _msgs = self._run(rows)
        self.assertEqual(len(set(r["score_status"] for r in self._parse(text))), 1)


class TestAStrayQuoteCannotSwallowTheFile(HaplotypeScoresMixin, unittest.TestCase):
    """A TSV is not a CSV. csv's default dialect treats a double quote as an opening
    quote and, where it closes on a later line, JOINS those lines into one row --
    silently dropping every row between, with no short row to trip the truncation
    guard. PostProcess/extract_flanks.py:310 documents this exact failure for these
    exact tables; this file had not followed it."""

    def test_rows_after_a_quoted_cell_are_still_read(self):
        """The quote must OPEN a cell. Mid-cell csv treats it literally; at the start
        of a field it opens a quoted region that closes on a later line, and every row
        between is joined into one -- measured: 4 lines become 2 rows."""
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, 'chr1_100_A_C',
                     samples='"opens'),
                _row("chr2", 200, HAP_TWO, 0.5, 0.9, "chr2_200_G_T"),
                _row("chr3", 300, HAP_ONE, 0.5, 0.9, "chr3_300_T_A")]
        (_n, n_sites, _u), text, _msgs = self._run(rows)
        chroms = set(r["chrom"] for r in self._parse(text))
        self.assertEqual(chroms, {"chr1", "chr2", "chr3"},
                         "rows after the quote were swallowed: %s" % chroms)
        self.assertEqual(n_sites, 3)

    def test_the_quote_survives_into_the_output_verbatim(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C",
                     samples='a"b,c')]
        _res, text, _msgs = self._run(rows)
        body = [l for l in text.splitlines() if not l.startswith("#")]
        self.assertTrue(any('a"b,c' in l for l in body),
                        "a double quote in a cell is a double quote, in and out")
        self.assertFalse(any('""' in l for l in body),
                         "the writer CSV-quoted a file every reader parses as a TSV")


class TestAnUnsetAnchorStillKeepsOneRowOneSite(HaplotypeScoresMixin,
                                               unittest.TestCase):
    """When the preferred anchor block is unset, falling back to each block's OWN start
    re-split one row into up to three sites and re-opened the --targets false clean the
    anchor exists to close."""

    def _row_na_cfd(self, start, cb_start):
        r = _row("chr1", start, HAP_ONE, 0.5, 0.9, "chr1_%d_A_C" % start,
                 cb_start=cb_start)
        cols = _header()
        r[cols.index("Start_coordinate_(highest_CFD)")] = "NA"
        return r

    def test_the_row_is_one_site(self):
        (_n, n_sites, _u), text, _msgs = self._run([self._row_na_cfd(100, 97)])
        self.assertEqual(n_sites, 1,
                         "one row became %d sites: %s"
                         % (n_sites, set(r["site_key"]
                                         for r in self._parse(text))))

    def test_the_crispr_bulge_score_is_not_dropped_under_targets(self):
        """The false clean: the curated Position matches the fallback anchor, and the
        CRISPR-Bulge observation 3 bp away must not be filtered out with its score."""
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT")])
        _res, text, _msgs = self._run([self._row_na_cfd(100, 97)], targets=tgt)
        cb = set(r["crispr_bulge"] for r in self._parse(text))
        self.assertIn("0.9", cb, "the CRISPR-Bulge score was dropped: %s" % cb)


class TestAGapIsStillNamedWhenAnotherGuideMatched(HaplotypeScoresMixin,
                                                  unittest.TestCase):
    """The suppression added last round dropped every curated key sharing a coordinate
    with a mismatch -- including a curated guide that genuinely produced nothing, the
    very case its own comment promised was still reported."""

    OTHER = "TTTTGGGGCCCCAAAATTTTNNN"

    def test_an_exact_match_beside_a_genuine_gap_still_reports_the_gap(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT", SPACER),
                             ("chr1", "100", "chr1;100;A;T (rs9)", "ALT", self.OTHER)])
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "NO rows" in m]
        self.assertTrue(gap, "a curated guide that produced nothing was swallowed")
        self.assertIn(self.OTHER, gap[0])

    def test_a_pure_spelling_mismatch_is_still_not_called_absent(self):
        path = os.path.join(self.dir, "t.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tPosition\tVariant\tREF/ALT_origin\tcrRNA\n")
            fh.write("chr1\t100\tchr1;100;A;C (rs1)\tALT\t%s\n" % SPACER[:20])
        self._write_source([_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")])
        msgs = []
        hs.build(self.dir, os.path.join(self.dir, "o.tsv"), log=msgs.append,
                 targets=path)
        self.assertFalse([m for m in msgs if "NO rows" in m], msgs)


class TestOneBlankGuideCellDoesNotDisarmTheGuard(HaplotypeScoresMixin,
                                                 unittest.TestCase):
    """targets_name_guides was a run-wide any(), so ONE curated row with a blank guide
    cell switched the guide-ambiguity guard off for the whole run."""

    OTHER = "TTTTGGGGCCCCAAAATTTTNNN"

    def test_a_blank_cell_elsewhere_does_not_affect_this_locus(self):
        rows = [_row("chr1", 100, REPORTED, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.5, 0.004, "chr1_100_A_C")]
        rows[1][0] = self.OTHER
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT", ""),
                             ("chr9", "777", "chr9;777;G;T (rs7)", "ALT", SPACER)])
        _res, text, _msgs = self._run(rows, targets=tgt)
        vals = set(r["row_reported_alignment_found"] for r in self._parse(text))
        self.assertEqual(vals, {"unknown(guide-ambiguous-in-targets)"}, vals)

    def test_n_a_is_guarded_too(self):
        """n/a asserts the table says REF -- about a guide it may never have named."""
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.5, 0.004, "chr1_100_A_C")]
        rows[1][0] = self.OTHER
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "REF")])
        _res, text, _msgs = self._run(rows, targets=tgt)
        vals = set(r["row_reported_alignment_found"] for r in self._parse(text))
        self.assertNotIn("n/a", vals, "n/a asserted for an unnamed guide")


class TestACutInTheFirstCellsIsStillACut(HaplotypeScoresMixin, unittest.TestCase):

    def test_a_row_cut_to_two_fields_refuses(self):
        path = os.path.join(self.dir, "x_observed_haplotypes_raw.tsv")
        full = "\t".join(_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"))
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            fh.write(full + "\n")
            fh.write("\t".join(full.split("\t")[:2]) + "\n")
        with self.assertRaises(hs.HaplotypeScoreError) as cm:
            hs.build(self.dir, os.path.join(self.dir, "o.tsv"), log=lambda m: None)
        self.assertIn("truncated", str(cm.exception))

    def test_a_blank_line_is_still_skipped(self):
        path = os.path.join(self.dir, "x_observed_haplotypes_raw.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            fh.write("\t".join(_row("chr1", 100, HAP_ONE, 0.5, 0.004,
                                     "chr1_100_A_C")) + "\n")
            fh.write("\n")
        n_rows, _s, _u = hs.build(self.dir, os.path.join(self.dir, "o.tsv"),
                                  log=lambda m: None)
        self.assertGreater(n_rows, 0)


class TestAnUnreadableCuratedRowIsCounted(HaplotypeScoresMixin, unittest.TestCase):

    def test_a_short_curated_row_is_reported_not_dropped(self):
        path = os.path.join(self.dir, "t.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tPosition\tVariant\tREF/ALT_origin\n")
            fh.write("chr1\t100\tchr1;100;A;C (rs1)\tALT\n")
            fh.write("chr9\n")                       # too short to read
        self._write_source([_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")])
        msgs = []
        hs.build(self.dir, os.path.join(self.dir, "o.tsv"), log=msgs.append,
                 targets=path)
        self.assertTrue([m for m in msgs if "too short to read" in m],
                        "the shortlist shrank silently: %s" % msgs)


class TestAllThreeDoScoresClausesAreReconstructed(HaplotypeScoresMixin,
                                                  unittest.TestCase):
    """The producer's rule is `len_pam != 3 or guide_len != 20 or pam_at_beginning`
    (new_simple_analysis.py:3083). The first version of scores_are_defined implemented
    only the first clause while its own docstring quoted all three. Every shipped PAM
    file happens to make the first coincide with do_scores, so this is reachable only
    with a user-written PAM file -- which the docs tell users to write, and a 21 nt
    spacer is documented as routine."""

    def _params(self, pam):
        with io.open(os.path.join(self.dir, ".Params.txt"), "w",
                     encoding="utf-8") as fh:
            fh.write(PARAMS.replace("Pam\tNRR", "Pam\t%s" % pam))

    def _statuses(self, spacer, pam):
        self._params(pam)
        r = _row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")
        r[0] = spacer
        _res, text, _msgs = self._run([r])
        return set(x["score_status"] for x in self._parse(text))

    def test_a_three_nt_pam_with_a_21_nt_guide_is_not_a_refusal(self):
        """clause two: guide_len != 20."""
        st = self._statuses("A" * 21 + "NNN", "NGG")
        self.assertFalse([x for x in st if "model-refused" in x], st)
        self.assertTrue(all("scores-not-defined" in x for x in st), st)

    def test_a_five_prime_three_nt_pam_is_not_a_refusal(self):
        """clause three: pam_at_beginning. The guide carries an N at every PAM
        POSITION, so a LEADING run of Ns is a 5-prime PAM."""
        st = self._statuses("NNN" + "A" * 20, "TTN")
        self.assertFalse([x for x in st if "model-refused" in x], st)

    def test_the_ordinary_shape_still_reports_a_real_refusal(self):
        st = self._statuses("A" * 20 + "NNN", "NGG")
        self.assertTrue([x for x in st if "model-refused" in x], st)

    def test_an_unverifiable_run_claims_the_weaker_thing(self):
        """No PAM recorded: "not computed" claims strictly less than "the model
        declined this target", so that is what an unverifiable run gets."""
        with io.open(os.path.join(self.dir, ".Params.txt"), "w",
                     encoding="utf-8") as fh:
            fh.write(PARAMS.replace("Pam\tNRR\n", ""))
        r = _row("chr1", 100, HAP_ONE, -1.0, -1.0, "chr1_100_A_C")
        _res, text, _msgs = self._run([r])
        st = set(x["score_status"] for x in self._parse(text))
        self.assertFalse([x for x in st if "model-refused" in x], st)

    def test_the_real_guide_shape_reads_as_three_prime(self):
        """A real Spacer+PAM cell is ACTGAAATCTGTAAGCAGGCNNN -- literal Ns at the PAM
        positions. A first version matched the motif against those characters and so
        read every ordinary 3-prime guide as 5-prime."""
        self.assertFalse(hs._pam_is_five_prime("ACTGAAATCTGTAAGCAGGCNNN", "NRG"))
        self.assertTrue(hs._pam_is_five_prime("NNNNACTGAAATCTGTAAGCAGGC", "TTTV"))
        self.assertFalse(hs._pam_is_five_prime("ACTGAAATCTGTAAGCAGGC", "NGG"),
                         "neither end is N: not evidence of a 5-prime PAM")


class TestACuratedRefSiteAbsentFromTheSourceIsStillACountedGap(HaplotypeScoresMixin,
                                                                unittest.TestCase):
    """The curated origin EXPLAINS an absence; it does not create a presence.

    This class previously asserted the opposite -- that a curated REF site absent from
    the source must NOT be named as a gap -- which is how the round-5 fix came to
    announce "PRESENT in <source> ... carry only reference rows" about a file that does
    not contain the site, and positively declare "no variant haplotype here". A curated
    row is REF-origin because the site's TOP-CFD alignment is reference; the same locus
    can still carry a lower-scoring ALT haplotype this source never held. The fourth
    test of mine to pin the wrong contract.
    """

    def test_it_is_still_counted_and_named(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
                             ("chr9", "777", "chr9;777;G;T (rs7)", "REF")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "NO rows" in m]
        self.assertTrue(gap and "chr9:777" in gap[0],
                        "a site the source does not hold went unnamed: %s" % msgs)

    def test_the_curated_origin_is_offered_as_the_explanation(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
                             ("chr9", "777", "chr9;777;G;T (rs7)", "REF")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        note = [m for m in msgs if "REF-origin in the curated" in m]
        self.assertTrue(note, msgs)
        self.assertIn("did not enumerate", note[0])

    def test_it_is_never_called_present(self):
        """The false clean. Nothing may say the source holds a site it does not."""
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr5", "500", "chr5;500;G;T (rs5)", "REF")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        self.assertFalse([m for m in msgs if "PRESENT in" in m],
                         "claimed presence in a file without the site: %s" % msgs)
        # The positive CLAIM, not the phrase: the explanatory line below deliberately
        # quotes it in order to say this is NOT that.
        self.assertFalse([m for m in msgs
                          if "That is 'no variant haplotype here'" in m],
                         "positively declared a clean: %s" % msgs)

    def test_a_curated_alt_site_absent_from_the_source_is_still_a_gap(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")]
        tgt = self._targets([("chr1", "100", "chr1;100;A;C (rs1)", "ALT"),
                             ("chr9", "777", "chr9;777;G;T (rs7)", "ALT")])
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "NO rows" in m]
        self.assertTrue(gap and "chr9:777" in gap[0], msgs)


class TestTheGapSuppressionIsActuallyExercised(HaplotypeScoresMixin,
                                               unittest.TestCase):
    """The class written to pin round 4's matched_coarse subtraction never engaged it:
    the suppression could be deleted and the suite stayed green while a curated gap was
    silently swallowed."""

    OTHER = "TTTTGGGGCCCCAAAATTTTNNN"
    THIRD = "CCCCAAAATTTTGGGGCCCCNNN"

    def test_a_third_curated_guide_that_produced_nothing_is_still_named(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C"),
                _row("chr1", 100, HAP_TWO, 0.5, 0.004, "chr1_100_A_C")]
        rows[1][0] = self.OTHER              # a source guide matching no curated key
        tgt = self._targets([
            ("chr1", "100", "chr1;100;A;C (rs1)", "ALT", SPACER),    # matches exactly
            ("chr1", "100", "chr1;100;A;T (rs9)", "ALT", self.THIRD),  # produced nothing
        ])
        _res, _text, msgs = self._run(rows, targets=tgt)
        gap = [m for m in msgs if "NO rows" in m]
        self.assertTrue(gap, "the curated guide that produced nothing was swallowed")
        self.assertIn(self.THIRD, gap[0])


class TestAMeasuredZeroIsNotAnUnmeasuredOne(HaplotypeScoresMixin, unittest.TestCase):
    """probe_source already refuses a source with no data rows, so an empty companion
    past that point means the source WAS read and held no variant haplotype. That is a
    fact; "never enumerated" is not. A bare empty file reads as the second, and the
    shipped gate rightly fails it."""

    def _all_ref(self):
        return [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C", origin="ref")]

    def test_it_says_so_on_stderr(self):
        _res, _text, msgs = self._run(self._all_ref())
        self.assertTrue([m for m in msgs if "nothing to score" in m], msgs)

    def test_the_file_carries_the_marker(self):
        _res, text, _msgs = self._run(self._all_ref())
        self.assertIn("ZERO ALT HAPLOTYPES, MEASURED", text)

    def test_the_shipped_gate_accepts_it(self):
        import check_haplotype_scores as chk
        self._write_source(self._all_ref())
        out = os.path.join(self.dir, "zero.tsv")
        hs.build(self.dir, out, log=lambda m: None)
        self.assertEqual([v.name for v in chk.check(out)], [],
                         "a measured zero failed the gate shipped beside it")

    def test_the_gate_still_fails_an_unexplained_empty_file(self):
        import check_haplotype_scores as chk
        path = os.path.join(self.dir, "bare.tsv")
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("# a companion with no explanation for being empty\n")
            fh.write("site_key\tchrom\n")
        self.assertIn("no-rows", [v.name for v in chk.check(path)])

    def test_a_populated_run_carries_no_marker(self):
        _res, text, _msgs = self._run(
            [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C")])
        self.assertNotIn("ZERO ALT HAPLOTYPES", text)


class TestZygosityFromTheRunsOwnCompanion(HaplotypeScoresMixin, unittest.TestCase):
    """The per-haplotype results columns give BARE sample names, so this file could
    only ever say "unknown" about zygosity. A PHASED run now writes the copy count out
    of band and this reads it, turning a true-but-avoidable "unknown" into the
    measurement. An UNPHASED run writes no companion, and absence must stay "unknown" --
    never 0, which would read as "none are homozygous"."""

    def _companion(self, rows, chrom="chr1"):
        path = os.path.join(self.dir, "x.carrier_zygosity.tsv")
        cols = ["Chromosome", "Position", "Direction", "crRNA", "DNA", "SNP",
                "Carrier_copies", "N_homozygous", "N_heterozygous"]
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("# a carrier-zygosity companion\n")
            fh.write("\t".join(cols) + "\n")
            for snp, cell in rows:
                fh.write("\t".join([chrom, "100", "+", SPACER, "ACGT", snp, cell,
                                     "0", "0"]) + "\n")
        return path

    def test_a_phased_run_measures_it(self):
        self._companion([("chr1_100_A_C", "s1:2,s2:1")])
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C",
                     samples="s1,s2")]
        _res, text, msgs = self._run(rows)
        r = self._parse(text)[0]
        self.assertEqual((r["carriers_homozygous"], r["carriers_heterozygous"]),
                         ("1", "1"))
        self.assertTrue([m for m in msgs if "MEASURED here" in m], msgs)

    def test_without_a_companion_it_stays_unknown_not_zero(self):
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C",
                     samples="s1,s2")]
        _res, text, msgs = self._run(rows)
        r = self._parse(text)[0]
        self.assertEqual((r["carriers_homozygous"], r["carriers_heterozygous"]),
                         ("unknown", "unknown"))
        self.assertTrue([m for m in msgs if "never 0" in m], msgs)

    def test_a_carrier_the_companion_does_not_name_leaves_a_floor_not_a_guess(self):
        """An unphased individual has no row there. Calling them heterozygous by
        default would invent a measurement; the count is marked a floor instead."""
        self._companion([("chr1_100_A_C", "s1:2")])
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C",
                     samples="s1,s2,s3")]
        _res, text, _msgs = self._run(rows)
        r = self._parse(text)[0]
        self.assertEqual(r["n_carriers"], "3")
        self.assertTrue(r["carriers_homozygous"].endswith("+"),
                        "a partial count must say it is a floor: %r"
                        % r["carriers_homozygous"])

    def test_a_companion_for_another_haplotype_is_not_applied_here(self):
        self._companion([("chr9_999_G_T", "s1:2")])
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C",
                     samples="s1,s2")]
        _res, text, _msgs = self._run(rows)
        self.assertEqual(self._parse(text)[0]["carriers_homozygous"], "unknown")

    def test_the_variant_set_order_does_not_break_the_join(self):
        self._companion([("chr1_101_G_T,chr1_100_A_C", "s1:2")])
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004,
                     "chr1_100_A_C,chr1_101_G_T", samples="s1")]
        _res, text, _msgs = self._run(rows)
        self.assertEqual(self._parse(text)[0]["carriers_homozygous"], "1")

    def test_an_unreadable_companion_never_costs_the_file(self):
        path = os.path.join(self.dir, "x.carrier_zygosity.tsv")
        with io.open(path, "wb") as fh:
            fh.write(b"\x00\x01 not a tsv")
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C",
                     samples="s1")]
        _res, text, _msgs = self._run(rows)
        self.assertTrue(self._parse(text), "an additive companion broke the file")

    def test_the_explicit_slot_form_still_wins(self):
        """extract-flanks' SAMPLE:slot is per-carrier and more direct; a companion must
        not override it."""
        self._companion([("chr1_100_A_C", "s1:1")])
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, "chr1_100_A_C",
                     samples="s1:0,s1:1")]
        _res, text, _msgs = self._run(rows)
        self.assertEqual(self._parse(text)[0]["carriers_homozygous"], "1")


class TestTheBestAlignmentsAreReadToo(HaplotypeScoresMixin, unittest.TestCase):
    """The #130 regression: both old sources were the NON-best alignments.

    crisprme.py calls the altMerge dump "the NON-best alignments per locus cluster",
    and the raw sidecar is a row filter over that same file. So a site whose only
    alignment is its best one was in NEITHER -- by construction. It produced no row at
    all, so the companion still looked complete and its own self-check still passed.
    Measured on a real 4/1/1 run: 65,283 of 79,026 ALT-origin sites absent, 83%, and
    the class that dominated the gap was the off-targets that exist ONLY on a variant
    haplotype -- what this tool is for.
    """

    def _write(self, name, rows):
        path = os.path.join(self.dir, name)
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("\t".join(_header()) + "\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        return path

    def test_a_site_only_in_the_integrated_table_is_written(self):
        """THE BUG. Before the fix this produced no row for chr2 at all."""
        self._write("x_observed_haplotypes_raw.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        self._write("x_integrated_results.tsv",
                    [_row("chr2", 200, HAP_TWO, 0.5, 0.8, "chr2_200_G_T")])
        out = os.path.join(self.dir, "out.tsv")
        n_rows, n_sites, _u = hs.build(self.dir, out, log=lambda m: None)
        self.assertEqual(n_sites, 2, "the integrated table's site was not enumerated")
        text = io.open(out, encoding="utf-8").read()
        self.assertIn("chr2_200_G_T", text)
        self.assertIn("chr1_100_A_C", text)

    def test_both_sources_are_named_in_the_log(self):
        self._write("x_observed_haplotypes_raw.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        self._write("x_integrated_results.tsv",
                    [_row("chr2", 200, HAP_TWO, 0.5, 0.8, "chr2_200_G_T")])
        said = []
        hs.build(self.dir, os.path.join(self.dir, "out.tsv"), log=said.append)
        kinds = [m for m in said if m.startswith("haplotype-scores: source ")]
        self.assertEqual(len(kinds), 2, said)
        self.assertTrue(any("integrated_results" in m for m in kinds), kinds)

    def test_probe_sources_returns_the_alt_derived_source_first(self):
        """Order matters: the richer per-haplotype enumeration should establish a site
        before the single best-alignment row for it arrives."""
        self._write("x_observed_haplotypes_raw.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        self._write("x_integrated_results.tsv",
                    [_row("chr1", 100, HAP_TWO, 0.5, 0.8, "chr1_100_A_G")])
        got = hs.probe_sources(self.dir)
        self.assertEqual([k for _p, k in got],
                         ["observed_haplotypes_raw", "integrated_results"])

    def test_an_integrated_table_alone_is_a_usable_source(self):
        """A run with no alt dump at all -- emit_alt is OFF for a population-level
        search -- used to refuse outright. Its best alignments are still real."""
        self._write("x_integrated_results.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        n_rows, n_sites, _u = hs.build(self.dir, os.path.join(self.dir, "o.tsv"),
                                       log=lambda m: None)
        self.assertEqual((n_rows > 0, n_sites), (True, 1))

    def test_no_integrated_table_warns_that_best_alignments_are_absent(self):
        """Not scored low -- ABSENT. The warning must say which, because a missing row
        has no status column to carry a reason."""
        self._write("x_observed_haplotypes_raw.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        said = []
        hs.build(self.dir, os.path.join(self.dir, "o.tsv"), log=said.append)
        warn = [m for m in said if "WARNING" in m and "integrated_results" in m]
        self.assertTrue(warn, said)
        self.assertIn("absent", warn[0])

    def test_an_observation_in_both_sources_is_counted_once(self):
        """The sources are complements by construction, so this should not happen --
        but counting one haplotype twice would inflate every per-site counter, and
        'should not happen' is not a guarantee."""
        row = _row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")
        # the control: that row from ONE source (a row names each alignment block, so
        # it is several observations -- the point is that two sources give no more)
        self._write("x_observed_haplotypes_raw.tsv", [row])
        alone, _s, _u = hs.build(self.dir, os.path.join(self.dir, "alone.tsv"),
                                 log=lambda m: None)
        self._write("x_integrated_results.tsv", [row])
        said = []
        n_rows, n_sites, _u = hs.build(self.dir, os.path.join(self.dir, "o.tsv"),
                                       log=said.append)
        self.assertEqual(n_sites, 1)
        self.assertEqual(n_rows, alone,
                         "the same haplotype was written twice (%d vs %d alone)"
                         % (n_rows, alone))
        self.assertTrue(any("counted once" in m for m in said), said)

    def test_scope_reason_names_the_source_each_row_came_from(self):
        """It was stamped from sources[0] on EVERY row, so rows from the second source
        wore the first one's name -- and the header's caveat about that source (it is
        filtered on two of three alignment axes) was attached to rows it is false for."""
        self._write("x_all_results_with_alternative_alignments.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        self._write("x_integrated_results.tsv",
                    [_row("chr2", 200, HAP_TWO, 0.5, 0.8, "chr2_200_G_T")])
        out = os.path.join(self.dir, "scope.tsv")
        hs.build(self.dir, out, log=lambda m: None)
        got = {}
        hdr = None
        for line in io.open(out, encoding="utf-8"):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = f
                continue
            r = dict(zip(hdr, f))
            got[r["chrom"]] = r["scope_reason"]
        self.assertEqual(got.get("chr1"), "all_results_with_alternative_alignments")
        self.assertEqual(got.get("chr2"), "integrated_results")

    def test_only_an_integrated_table_warns_that_it_is_not_an_enumeration(self):
        """probe_source refuses at length when there is no per-haplotype source --
        integrated_results holds ONE representative per site per axis. Swallowing that
        wrote the very file the refusal exists to prevent, and the pipeline now builds
        this companion on every run, so it would ship on exactly those runs."""
        self._write("x_integrated_results.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        said = []
        hs.build(self.dir, os.path.join(self.dir, "o.tsv"), log=said.append)
        warn = [m for m in said if "WARNING" in m and "NO per-haplotype source" in m]
        self.assertTrue(warn, said)
        self.assertIn("NOT the enumeration", warn[0])
        header = io.open(os.path.join(self.dir, "o.tsv"), encoding="utf-8").read()
        self.assertIn("NO PER-HAPLOTYPE SOURCE IN THIS RUN", header)

    def test_the_budget_is_read_from_either_params_name(self):
        """crisprme.py writes `Params.txt` at job start; it becomes `.Params.txt` only
        after the pipeline shell returns. The automatic step runs INSIDE that shell, so
        it only ever sees the undotted name -- and looking for the dotted one alone
        meant it failed on every real search, non-fatally, in a log nobody reads.
        Caught by running it for real, not by a test."""
        import shutil as _sh
        dotted = os.path.join(self.dir, ".Params.txt")
        undotted = os.path.join(self.dir, "Params.txt")
        self.assertTrue(os.path.isfile(dotted), "fixture has no .Params.txt")
        _sh.move(dotted, undotted)
        self._write("x_integrated_results.tsv",
                    [_row("chr1", 100, HAP_ONE, 0.4, 0.9, "chr1_100_A_C")])
        n_rows, _s, _u = hs.build(self.dir, os.path.join(self.dir, "o.tsv"),
                                  log=lambda m: None)
        self.assertTrue(n_rows > 0, "the undotted Params.txt was not read")

    def test_still_refuses_when_there_is_no_source_at_all(self):
        with self.assertRaises(hs.HaplotypeScoreError):
            hs.probe_sources(self.dir)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestAVariantListOverTheCsvDefaultCap(HaplotypeScoresMixin, unittest.TestCase):
    """A field past Python's 131,072-char csv default must not lose the whole file.

    Found on a cold 2.10.2 install, searching the HPRC pangenome panel with the README's
    own guide at the default 4/1/1 budget: Variant_info_genome reached 190,645 characters
    and csv.reader raised ``field larger than field limit (131072)``. csv raises rather
    than truncating, so ONE long row cost every row -- the report bundled 607 haplotypes
    all reading not-scored, and the whole-run companion was never written at all. Exit
    code 0, one line on stderr.

    HGDP's 4,091 samples stay under the cap, which is why a year of HGDP runs never saw
    it: the trigger is dense pangenome VARIATION, not panel size. Every sibling that
    reads these same tables already raises the limit (carrier_roster, validation_panel,
    extract_flanks); haplotype_scores was the one that did not.
    """

    def test_a_long_variant_field_still_scores_every_row(self):
        # comfortably past the 131,072 default, as HPRC's real 190,645 is
        huge = ",".join("chr1_%d_A_C" % i for i in range(1, 12000))
        self.assertGreater(len(huge), 131072, "the fixture must actually exceed the cap")
        rows = [_row("chr1", 100, HAP_ONE, 0.5, 0.004, huge),
                _row("chr1", 200, HAP_TWO, 0.4, 0.003, "chr1_200_A_G")]
        (n, _s, _u), text, _msgs = self._run(rows)
        self.assertTrue(n, "a field over the cap must not empty the file")
        body = self._parse(text)
        # BOTH sites, not just the short one: csv raises on the long field rather than
        # truncating it, so before the fix neither survived.
        self.assertEqual({r["site_start"] for r in body}, {"100", "200"},
                         "the long row must not take the short one with it: %r"
                         % sorted({r["site_start"] for r in body}))
        self.assertTrue(all(r["score_status"] != "not-scored" for r in body),
                        "a readable row must not be reported as never scored: %r"
                        % sorted({r["score_status"] for r in body}))
        self.assertTrue(any(len(r["variant_set"]) > 131072 for r in body),
                        "the oversized field must be CARRIED, not quietly shortened")

    def test_the_limit_is_raised_at_import(self):
        """Pin the mechanism: a later import must not silently drop it back."""
        import csv as _csv
        self.assertGreater(_csv.field_size_limit(), 131072)
