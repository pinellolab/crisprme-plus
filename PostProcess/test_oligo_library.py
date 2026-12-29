"""``scripts/oligo_library.py`` -- the stand-in oligo library.

The tool is assay-agnostic: PRESETS holds one entry per design actually read, and every
value is also its own flag, so an assay with no preset is a normal invocation. The
defaults exercised here are the ABSOLVE-seq preset (Lin et al., bioRxiv 2024,
doi:10.1101/2024.07.24.605019), because it is the one whose Methods we have.

What is pinned, and why each matters:

  * THE INTEGRANT GEOMETRY. 32 nt = 3 upstream + 20 protospacer + 3 PAM + 6 downstream,
    which is extract-flanks' own default window, so a normal flanking run already emits
    it.
  * AN OFF-LENGTH CANDIDATE IS KEPT, NOT DROPPED. An indel or bulge MOVES the target
    span: on the delivered pool 127 of 236 members are 27..41 nt rather than 32.
    Enforcing the nominal length by default discarded most of the library silently --
    and those are precisely the candidates an indel-aware tool exists to surface.
  * REFERENCE AND ALTERNATIVE BOTH. The paper's point is testing them in parallel; a
    library of alternatives alone has no internal control.
  * BARCODES ARE DERIVED, NOT COUNTED, so re-generating gives the same candidate the
    same barcode. A counter would relabel everything on a second order and orphan the
    first run's sequencing data.
  * THEY AVOID THE CLONING SITES. The insert is cloned at BsmBI; a barcode carrying one
    would cut the insert it labels. The paper does not say this because the paper did
    not generate barcodes programmatically.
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

import oligo_library as al  # noqa: E402


FLANK_COLS = ["row_id", "rank", "guide", "chrom", "target_start", "target_end",
              "target_strand", "haplotype", "fasta_id", "target_found",
              "n_carriers", "carriers", "variants", "notes",
              # extract-flanks records the window it cut at; the builder checks it
              # against the length its preset declares (TestTheWindowMustMatch).
              "window_spec", "pad_upstream", "pad_downstream"]

# 32 nt: 3 + 20 + 3 + 6, the paper's integrant
INTEGRANT = "ACG" + "AAAACCCCGGGGTTTTAAAA" + "TGG" + "GATTAC"


def _flank(fid="r1_hap1", chrom="chr1", start="100", found="yes",
           hap="hap1", variants="chr1_110_A_C", carriers="NA00001:0"):
    return {"window_spec": "up3+down6", "pad_upstream": "3", "pad_downstream": "6",
            "row_id": "1", "rank": "1", "guide": "AAAACCCCGGGGTTTTAAAANNN",
            "chrom": chrom, "target_start": start, "target_end": str(int(start) + 22),
            "target_strand": "+", "haplotype": hap, "fasta_id": fid,
            "target_found": found, "n_carriers": "1", "carriers": carriers,
            "variants": variants, "notes": ""}


class LibraryFixture(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="absolve_")
        self.addCleanup(shutil.rmtree, self.dir, True)

    def _write(self, rows, seqs):
        t = os.path.join(self.dir, "f.tsv")
        with io.open(t, "w", encoding="utf-8") as fh:
            fh.write("\t".join(FLANK_COLS) + "\n")
            for r in rows:
                fh.write("\t".join(r.get(c, "") for c in FLANK_COLS) + "\n")
        f = os.path.join(self.dir, "f.fa")
        with io.open(f, "w", encoding="utf-8") as fh:
            for name, seq in seqs.items():
                fh.write(">%s\n%s\n" % (name, seq))
        return t, f

    def _run(self, rows, seqs, **kw):
        t, f = self._write(rows, seqs)
        out = os.path.join(self.dir, "lib.tsv")
        msgs = []
        res = al.build(t, f, out, log=msgs.append, **kw)
        with io.open(out, encoding="utf-8") as fh:
            text = fh.read()
        return res, self._parse(text), msgs, text

    @staticmethod
    def _parse(text):
        lines = [l for l in text.splitlines() if l and not l.startswith("#")]
        hdr = lines[0].split("\t")
        return [dict(zip(hdr, l.split("\t"))) for l in lines[1:]]


class TestTheIntegrantGeometry(LibraryFixture):

    def test_the_paper_default_is_3_plus_20_plus_3_plus_6(self):
        self.assertEqual(al.DEFAULT_INTEGRANT_LENGTH, 32)
        self.assertEqual(len(INTEGRANT), 32)

    def test_a_32mer_passes_through_verbatim(self):
        _res, body, _m, _t = self._run([_flank()], {"r1_hap1": INTEGRANT})
        self.assertEqual(body[0]["integrant"], INTEGRANT)
        self.assertEqual(body[0]["integrant_length"], "32")

    def test_variable_is_the_default_and_keeps_an_off_length_candidate(self):
        """An indel moves the span. Dropping these by default removed 71% of the real
        library, and they are the ones an indel-aware tool exists to surface."""
        short = INTEGRANT[:-1]
        _res, body, msgs, _t = self._run([_flank()], {"r1_hap1": short})
        self.assertEqual(len(body), 1, "an indel-bearing candidate was dropped")
        note = [m for m in msgs if "not the nominal 32 nt" in m]
        self.assertTrue(note, msgs)
        self.assertIn("MIXED-LENGTH", note[0])
        self.assertEqual(body[0]["pad_added"], "-")

    def test_drop_keeps_the_pool_uniform_and_loses_the_candidate(self):
        short = INTEGRANT[:-1]
        with self.assertRaises(al.LibraryError):
            self._run([_flank()], {"r1_hap1": short}, length_policy="drop")

    def test_pad_keeps_both_and_never_presents_filler_as_genomic(self):
        """The third option: a uniform pool WITHOUT losing indel-bearing candidates.
        The filler is not genome -- we only have the bases extract-flanks cut -- so
        every padded row says how much was added."""
        short = INTEGRANT[:-3]
        _res, body, msgs, _t = self._run([_flank()], {"r1_hap1": short},
                                         length_policy="pad", pad_with="A")
        r = body[0]
        self.assertEqual(len(r["integrant"]), 32, "pad did not reach the nominal length")
        self.assertEqual(r["integrant_length"], "32")
        self.assertIn("non-genomic", r["pad_added"])
        self.assertIn("3nt", r["pad_added"].replace("+3nt", "3nt"))
        self.assertIn(short, r["integrant"], "the genomic bases must survive intact")

    def test_pad_cannot_shorten_an_over_length_oligo(self):
        """Trimming would remove real genomic context the alignment depends on."""
        long_seq = INTEGRANT + "AAAA"
        with self.assertRaises(al.LibraryError):
            self._run([_flank()], {"r1_hap1": long_seq}, length_policy="pad")

    def test_an_unknown_policy_refuses(self):
        with self.assertRaises(al.LibraryError):
            self._run([_flank()], {"r1_hap1": INTEGRANT}, length_policy="shrink")

    def test_the_header_records_which_policy_ran(self):
        for policy in ("variable", "pad"):
            self.setUp()
            _res, _b, _m, text = self._run([_flank()], {"r1_hap1": INTEGRANT},
                                           length_policy=policy)
            head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
            self.assertIn("LENGTH POLICY: %s" % policy, head)

    def test_a_mixed_length_pool_warns(self):
        rows = [_flank(fid="a"), _flank(fid="b", start="200",
                                        variants="chr1_210_G_T")]
        _res, _body, msgs, _t = self._run(
            rows, {"a": INTEGRANT, "b": INTEGRANT[:-1]})
        self.assertTrue([m for m in msgs if "not all one length" in m], msgs)


class TestBothAllelesAreInTheLibrary(LibraryFixture):
    """The paper's point is testing reference and alternative in parallel: same editor,
    same pool, one differing base. A library of alternatives alone has no control."""

    def test_a_reference_haplotype_is_labelled_reference(self):
        rows = [_flank(fid="ref", hap="ref", variants="-"),
                _flank(fid="alt", hap="hap1")]
        _res, body, _m, _t = self._run(rows, {"ref": INTEGRANT,
                                              "alt": INTEGRANT[:-1] + "A"})
        got = dict((r["candidate_id"], r["allele"]) for r in body)
        self.assertIn("reference", got.values())
        self.assertIn("alternative", got.values())

    def test_the_candidate_id_says_which(self):
        rows = [_flank(fid="ref", hap="ref", variants="-")]
        _res, body, _m, _t = self._run(rows, {"ref": INTEGRANT})
        self.assertTrue(body[0]["candidate_id"].endswith("_ref"))


class TestUnalignedTargets(unittest.TestCase):
    """Targets with no alignment behind them still belong in the pool.

    A Caliper-GW nomination is a 40-41 nt window with no PAM to orient on and nothing
    for CRISPR-Bulge to score. van Bauer asked for them in the ABSOLVE-seq panel
    (2026-12-22). They cannot come through extract-flanks, whose job is to find and
    align targets -- so they are read as id + sequence and carried as given.

    Deliberately GENERIC: the reader knows nothing about Caliper. Any target from any
    source with no alignment uses the same door.
    """

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="unaligned_")
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def _write(self, text, name="extra.csv"):
        path = os.path.join(self.tmp, name)
        with open(path, "w") as fh:
            fh.write(text)
        return path

    def test_it_reads_id_and_sequence_from_csv_or_tsv(self):
        csv_p = self._write("locus_id,allele,sequence,crispr_bulge_score\n"
                            "caliper_chr10_17862197,REF,"
                            "ACTTTCGAGGCAGACCGAATAAAATGTAAGGGATACTGTTG,\n")
        tsv_p = self._write("locus_id\tallele\tsequence\n"
                            "caliper_chr3_9260123\tREF\t"
                            "ACAGTGCTATCCAGCCCAGATACTATGCTTTTCCCATTGTC\n", "extra.tsv")
        for path, ident in ((csv_p, "caliper_chr10_17862197"),
                            (tsv_p, "caliper_chr3_9260123")):
            got = al.read_extra_targets(path)
            self.assertEqual(len(got), 1)
            self.assertEqual(got[0]["chrom"], ident)
            self.assertEqual(got[0]["integrant_length"], "41")
            # NOT "reference", though the file says REF. An unaligned target has no
            # alignment, so it is neither a site's reference counterpart nor an
            # alternative allele at one -- and the pool header counts it as a third
            # category. Honouring the column made the delivered panel's allele COLUMN
            # read 111 reference where the header two lines above said 102.
            self.assertEqual(got[0]["allele"], "unspecified")

    def test_an_unaligned_target_is_never_counted_as_a_reference_counterpart(self):
        """The header breaks the unaligned out as their own category; the column has to
        agree with it, whatever the input file claims."""
        p = self._write("locus_id,allele,sequence\n"
                        "u1,REF,ACGTACGTACGTACGTACGTACGTACGTACGT\n"
                        "u2,ALT,ACGTACGTACGTACGTACGTACGTACGTACGA\n")
        got = al.read_extra_targets(p)
        self.assertEqual([g["allele"] for g in got], ["unspecified", "unspecified"])

    def test_an_ambiguity_code_is_refused_not_silently_deleted(self):
        """An N or an R is a MIXTURE, and the pool orders one sequence per name. The
        old behaviour stripped anything non-ACGTN, so a U vanished and an RNA target
        became a different, shorter DNA molecule under the same name and barcode."""
        for seq, bad in (("ACGTNNNNACGTACGTACGTACGTACGTACGT", "'N'"),
                         ("ACGTRYACGTACGTACGTACGTACGTACGTAC", "'R'"),
                         ("ACGUACGUACGUACGUACGUACGUACGUACGU", "'U'")):
            p = self._write("locus_id,sequence\nx1,%s\n" % seq, "amb.csv")
            with self.assertRaises(al.LibraryError) as cm:
                al.read_extra_targets(p)
            self.assertIn("not DNA", str(cm.exception))
            self.assertIn(bad, str(cm.exception))

    def test_an_unaligned_target_is_not_claimed_to_be_absent_or_scored(self):
        """`no` would say we looked and it is not there; `unaligned` says nobody
        looked, which is the true statement. Likewise the score is NA, not 0."""
        p = self._write("locus_id,sequence\nx1,ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA\n")
        got = al.read_extra_targets(p)[0]
        self.assertEqual(got["target_found"], "unaligned")
        self.assertNotEqual(got["target_found"], "no")
        self.assertEqual(got["crispr_bulge"], "NA")
        self.assertIn("unaligned", got["above_threshold"])
        self.assertEqual(got["n_carriers"], "0")

    def test_a_table_without_the_two_columns_refuses_with_the_reason(self):
        p = self._write("foo,bar\n1,2\n")
        with self.assertRaises(al.LibraryError) as cm:
            al.read_extra_targets(p)
        self.assertIn("sequence", str(cm.exception))

    def test_no_file_is_simply_no_extras(self):
        self.assertEqual(al.read_extra_targets(None), [])
        self.assertEqual(al.read_extra_targets(""), [])


class TestTheBarcodes(LibraryFixture):

    def test_they_are_unique(self):
        rows = [_flank(fid="a%d" % i, start=str(100 + i * 50),
                       variants="chr1_%d_A_C" % (110 + i * 50)) for i in range(25)]
        seqs = dict((r["fasta_id"], INTEGRANT[:-2] + "ACGT"[i % 4] + "ACGT"[i // 4 % 4])
                    for i, r in enumerate(rows))
        _res, body, _m, _t = self._run(rows, seqs)
        bcs = [r["barcode"] for r in body]
        self.assertEqual(len(set(bcs)), len(bcs))

    def test_they_are_the_length_the_lab_asked_for(self):
        """14 nt, not the paper's 9.

        The paper used 9. The lab raised it for this use (van Bauer, Slack
        2026-12-21) and the reason is capacity, not taste: at 9 nt there are only
        ~134 barcodes at Hamming >= 5 and ~2-3k at Hamming >= 3 once the GC and
        homopolymer filters apply, which cannot carry a 10k-100k pool.
        """
        self.assertEqual(al.DEFAULT_BARCODE_LENGTH, 14)
        _res, body, _m, _t = self._run([_flank()], {"r1_hap1": INTEGRANT})
        self.assertEqual(len(body[0]["barcode"]), 14)

    def test_they_meet_every_constraint_the_assay_asked_for(self):
        """Checked against the SPEC, not against the generator that made them."""
        names = ["cand_%d" % i for i in range(300)]
        bcs = al.barcodes(300, 14, al.DEFAULT_AVOID, names)
        self.assertEqual(len(set(bcs)), 300)
        for bc in bcs:
            self.assertEqual(len(bc), 14)
            gc = (bc.count("G") + bc.count("C")) / 14.0
            self.assertTrue(al.DEFAULT_GC_LO <= gc <= al.DEFAULT_GC_HI,
                            "GC %.2f outside [%.2f, %.2f] for %s"
                            % (gc, al.DEFAULT_GC_LO, al.DEFAULT_GC_HI, bc))
            self.assertLessEqual(al._homopolymer(bc), al.DEFAULT_MAX_HOMOPOLYMER)
        worst = min(al._hamming(bcs[i], bcs[j])
                    for i in range(len(bcs)) for j in range(i + 1, len(bcs)))
        self.assertGreaterEqual(worst, al.DEFAULT_MIN_DISTANCE)

    def test_a_restriction_site_is_refused_on_EITHER_strand(self):
        """BsmBI reads CGTCTC; a GAGACG in the sense strand IS that site to the
        enzyme coming the other way, and cuts the insert the barcode labels. Checking
        one strand would pass it."""
        self.assertIn("GAGACG", set(al.DEFAULT_AVOID.values()),
                      "the reverse complement of BsmBI must be avoided too")
        self.assertTrue(al._hits_site("AAACGTCTCAAA", {"BsmBI": "CGTCTC"}))
        self.assertTrue(al._hits_site("AAAGAGACGAAA", {"BsmBI": "CGTCTC"}),
                        "the reverse-strand site must be caught by the forward entry")
        self.assertFalse(al._hits_site("AAAACCAGGTTA", {"BsmBI": "CGTCTC"}))
        bcs = al.barcodes(200, 14, al.DEFAULT_AVOID,
                          ["c%d" % i for i in range(200)])
        for bc in bcs:
            self.assertNotIn("CGTCTC", bc)
            self.assertNotIn("GAGACG", bc)

    def test_they_are_deterministic_across_runs(self):
        """A counter would relabel every candidate on a second synthesis order and
        orphan the first run's sequencing data."""
        first = self._run([_flank()], {"r1_hap1": INTEGRANT})[1][0]["barcode"]
        self.setUp()
        second = self._run([_flank()], {"r1_hap1": INTEGRANT})[1][0]["barcode"]
        self.assertEqual(first, second)

    def test_they_avoid_the_cloning_sites(self):
        """The insert is cloned at BsmBI: a barcode containing one cuts the insert it
        labels. 14 nt, not the paper's 9 -- see the capacity test below."""
        names = ["cand%d" % i for i in range(200)]
        for bc in al.barcodes(len(names), 14, al.DEFAULT_AVOID, names):
            for site in al.DEFAULT_AVOID.values():
                self.assertNotIn(site, bc)

    def test_they_have_no_long_homopolymer(self):
        names = ["cand%d" % i for i in range(200)]
        for bc in al.barcodes(len(names), 14, al.DEFAULT_AVOID, names):
            self.assertLessEqual(al._homopolymer(bc), al.DEFAULT_MAX_HOMOPOLYMER, bc)

    def test_nine_nt_cannot_carry_a_pool_which_is_why_it_is_fourteen(self):
        """The whole reason the tBC grew from the paper's 9 nt.

        Lin predicted (Slack 2026-12-21) that 9 nt "maxes out at ~134 barcodes at
        Hamming >= 5" once GC and homopolymer filters apply. Measured here, by binary
        search over the same names: it CARRIES 103 and REFUSES at 104. So 9 nt cannot
        carry even a 200-member pool, let alone the 1k-10k ones this is for -- and it
        refuses rather than quietly relaxing a constraint the wet lab asked for, which
        is the behaviour that makes the number trustworthy. The two numbers are pinned
        below, because an assertion only at 200 lets the ceiling drift anywhere under it.
        """
        self.assertEqual(al.DEFAULT_BARCODE_LENGTH, 14)
        names = ["c%d" % i for i in range(200)]
        self.assertEqual(len(set(al.barcodes(103, 9, al.DEFAULT_AVOID, names[:103]))),
                         103)
        with self.assertRaises(al.LibraryError):
            al.barcodes(104, 9, al.DEFAULT_AVOID, names[:104])
        with self.assertRaises(al.LibraryError):
            al.barcodes(200, 9, al.DEFAULT_AVOID, names)
        # and 14 nt carries it comfortably
        got = al.barcodes(200, 14, al.DEFAULT_AVOID, ["c%d" % i for i in range(200)])
        self.assertEqual(len(set(got)), 200)

    def test_the_sites_are_the_ones_the_lab_named(self):
        """van Bauer, 2026-12-22: "we can keep XhoI sites in the tBC but wish to avoid
        PacI (TTAATTAA) and AsiSI (GCGATCGC)". XhoI had been ours on a guess from the
        paper's Supplementary Figure 1 -- forbidding it only threw away usable
        barcodes. BsmBI stays because Golden Gate structurally requires it."""
        sites = al.DEFAULT_AVOID
        self.assertNotIn("CTCGAG", set(sites.values()),
                         "XhoI is ALLOWED in the tBC -- the lab said so")
        self.assertIn("TTAATTAA", set(sites.values()))   # PacI
        self.assertIn("GCGATCGC", set(sites.values()))   # AsiSI
        self.assertIn("CGTCTC", set(sites.values()))     # BsmBI
        self.assertIn("GAGACG", set(sites.values()))     # BsmBI, other strand
        # PacI and AsiSI are palindromes, so each IS its own reverse complement;
        # _hits_site checks both strands anyway, which a non-palindromic site needs.
        for pal in ("TTAATTAA", "GCGATCGC"):
            self.assertEqual(al._revcomp(pal), pal)
        self.assertTrue(al._hits_site("AAATTAATTAAAA", sites))
        self.assertTrue(al._hits_site("AAGCGATCGCAA", sites))
        self.assertFalse(al._hits_site("AACTCGAGAA", sites),
                         "an XhoI site must NOT disqualify a barcode now")

    def test_the_distance_default_is_the_two_error_correcting_one(self):
        """van Bauer chose Hamming >= 5 at 14 nt: two-error correcting, not one."""
        self.assertEqual(al.DEFAULT_MIN_DISTANCE, 5)
        bcs = al.barcodes(150, 14, al.DEFAULT_AVOID, ["x%d" % i for i in range(150)])
        worst = min(al._hamming(bcs[i], bcs[j])
                    for i in range(len(bcs)) for j in range(i + 1, len(bcs)))
        self.assertGreaterEqual(worst, 5)
        self.assertEqual((worst - 1) // 2, 2, "should correct two read errors")

    def test_an_impossible_request_refuses_rather_than_repeating_one(self):
        with self.assertRaises(al.LibraryError):
            al.barcodes(100, 2, al.DEFAULT_AVOID, ["c%d" % i for i in range(100)])


class TestTheOligoAssembly(LibraryFixture):

    def test_the_reverse_oligo_has_the_papers_layout(self):
        _res, body, _m, _t = self._run([_flank()], {"r1_hap1": INTEGRANT})
        r = body[0]
        rc = al._revcomp(INTEGRANT)
        self.assertTrue(r["reverse_oligo"].startswith(al.DEFAULT_REVERSE_HEAD))
        self.assertIn(rc, r["reverse_oligo"], "the integrant is reverse-complemented")
        self.assertTrue(r["reverse_oligo"].endswith(al.DEFAULT_REVERSE_TAIL))
        # the barcode sits between the integrant and the tail, PAM-distal
        self.assertIn(rc + r["barcode"] + al.DEFAULT_REVERSE_TAIL, r["reverse_oligo"])

    def test_the_forward_oligo_carries_the_umi_as_degenerate_positions(self):
        _res, body, _m, _t = self._run([_flank()], {"r1_hap1": INTEGRANT})
        fwd = body[0]["forward_oligo"]
        self.assertIn("N" * al.DEFAULT_UMI_LENGTH, fwd)
        self.assertTrue(fwd.startswith(al.DEFAULT_FIVE_PRIME))
        self.assertTrue(fwd.endswith(al.DEFAULT_FORWARD_TAIL))

    def test_every_paper_value_is_overridable(self):
        _res, body, _m, _t = self._run(
            [_flank()], {"r1_hap1": INTEGRANT},
            barcode_length=12, umi_length=8, five_prime="AAAA",
            forward_tail="TTTT", reverse_head="CCCC", reverse_tail="GGGG")
        r = body[0]
        self.assertEqual(len(r["barcode"]), 12)
        self.assertEqual(r["forward_oligo"], "AAAA" + "N" * 8 + "TTTT")
        self.assertTrue(r["reverse_oligo"].startswith("CCCC"))
        self.assertTrue(r["reverse_oligo"].endswith("GGGG"))


class TestWhatIsLeftOut(LibraryFixture):

    def test_a_haplotype_that_does_not_bear_the_target_is_excluded(self):
        """A stand-in for a sequence without the protospacer+PAM cannot be edited, so
        it measures nothing."""
        rows = [_flank(fid="a"), _flank(fid="b", start="200", found="no",
                                        variants="chr1_210_G_T")]
        _res, body, msgs, _t = self._run(rows, {"a": INTEGRANT,
                                                "b": INTEGRANT[:-1] + "A"})
        self.assertEqual(len(body), 1)
        self.assertTrue([m for m in msgs if "does-not-bear-the-target" in m], msgs)

    def test_a_sequence_with_an_N_is_excluded(self):
        """An N cannot be synthesised as one defined molecule."""
        _res, _b, msgs, _t = self._run(
            [_flank(fid="a"), _flank(fid="b", start="200",
                                     variants="chr1_210_G_T")],
            {"a": INTEGRANT, "b": "N" + INTEGRANT[1:]})
        self.assertTrue([m for m in msgs if "contains-N" in m], msgs)

    def test_an_empty_library_refuses(self):
        """"Nothing worth testing" is a claim this file cannot make."""
        with self.assertRaises(al.LibraryError) as cm:
            self._run([_flank(found="no")], {"r1_hap1": INTEGRANT})
        self.assertIn("cannot make", str(cm.exception))

    def test_identical_integrants_are_written_once(self):
        """The read IS the sequence, so two identical molecules cannot be told apart."""
        rows = [_flank(fid="a"), _flank(fid="b", chrom="chr2", start="200",
                                        variants="chr2_210_G_T")]
        _res, body, msgs, _t = self._run(rows, {"a": INTEGRANT, "b": INTEGRANT})
        self.assertEqual(len(body), 1)
        self.assertIn("also chr2:200", body[0]["notes"])
        self.assertTrue([m for m in msgs if "share an integrant" in m], msgs)


class TestTheHeaderTravelsWithTheOrder(LibraryFixture):

    def test_it_states_the_geometry_and_that_it_is_a_flag(self):
        _res, _b, _m, text = self._run([_flank()], {"r1_hap1": INTEGRANT})
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        self.assertIn("3 nt upstream + 20 nt protospacer + 3 nt PAM", head)
        self.assertIn("--integrant-length", head)

    def test_it_explains_why_the_barcodes_are_derived(self):
        _res, _b, _m, text = self._run([_flank()], {"r1_hap1": INTEGRANT})
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        self.assertIn("same barcode", head)
        self.assertIn("BsmBI", head)

    def test_it_says_what_it_does_not_know(self):
        _res, _b, _m, text = self._run([_flank()], {"r1_hap1": INTEGRANT})
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        self.assertIn("DOES NOT KNOW", head)
        self.assertIn("vendor", head)

    def test_the_umi_is_not_mistaken_for_a_literal_order(self):
        _res, _b, _m, text = self._run([_flank()], {"r1_hap1": INTEGRANT})
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        self.assertIn("not a sequence to order literally", head)


class TestTheToolIsAssayAgnostic(LibraryFixture):
    """The second goal: this is a library emitter, not an ABSOLVE-seq script. ONE-seq
    and anything else of this class differ only in the oligo's SHAPE, which is
    configuration a wet-lab protocol owns."""

    def test_the_generic_preset_assumes_nothing(self):
        g = al.PRESETS["generic"]
        self.assertEqual(g["integrant_length"], 0, "generic must not impose a length")
        for k in ("five_prime", "forward_tail", "reverse_head", "reverse_tail"):
            self.assertEqual(g[k], "", "generic must not impose %s" % k)
        self.assertEqual(g["avoid"], {})

    def test_every_preset_declares_the_same_keys(self):
        """A preset missing a key would fall through to whatever happened to be in the
        module, which is how a half-configured assay ships."""
        keys = set(al.PRESETS[al.DEFAULT_PRESET])
        for name, cfg in al.PRESETS.items():
            self.assertEqual(set(cfg), keys, "%s has a different key set" % name)

    def test_every_preset_says_where_it_came_from(self):
        for name, cfg in al.PRESETS.items():
            self.assertTrue(cfg["description"].strip(),
                            "%s has no provenance; an unsourced number in this table "
                            "is indistinguishable from a verified one" % name)

    def test_the_module_constants_come_from_the_default_preset(self):
        """One definition, so the two cannot drift."""
        d = al.PRESETS[al.DEFAULT_PRESET]
        self.assertEqual(al.DEFAULT_INTEGRANT_LENGTH, d["integrant_length"])
        self.assertEqual(al.DEFAULT_BARCODE_LENGTH, d["barcode_length"])
        self.assertEqual(al.DEFAULT_FIVE_PRIME, d["five_prime"])
        self.assertEqual(al.DEFAULT_AVOID, d["avoid"])

    def test_a_generic_run_emits_a_bare_oligo(self):
        """No adapters, no imposed length -- just the sequence and its barcode."""
        g = al.PRESETS["generic"]
        _res, body, _m, _t = self._run(
            [_flank()], {"r1_hap1": INTEGRANT},
            integrant_length=g["integrant_length"],
            five_prime=g["five_prime"], umi_length=g["umi_length"],
            forward_tail=g["forward_tail"], reverse_head=g["reverse_head"],
            reverse_tail=g["reverse_tail"], avoid=g["avoid"])
        r = body[0]
        self.assertEqual(r["forward_oligo"], "")
        self.assertEqual(r["reverse_oligo"], al._revcomp(INTEGRANT) + r["barcode"])

    def test_a_longer_window_is_a_wider_flanks_run_not_a_new_tool(self):
        """An assay wanting more context re-cuts extract-flanks; this accepts it.

        The flanks row must SAY it was cut wider -- the builder checks the recorded
        window against the length asked for (TestTheWindowMustMatchTheGeometryAsked),
        so a wider --integrant-length over an unchanged 3/6 window is now refused,
        which is the whole point of that guard."""
        long_seq = "TTTT" + INTEGRANT + "AAAA"
        wide = _flank()
        wide["window_spec"], wide["pad_upstream"], wide["pad_downstream"] = \
            "up7+down10", "7", "10"          # 7 + 23 + 10 = 40 = len(long_seq)
        _res, body, _m, _t = self._run([wide], {"r1_hap1": long_seq},
                                       integrant_length=len(long_seq))
        self.assertEqual(body[0]["integrant"], long_seq)
        self.assertEqual(body[0]["integrant_length"], str(len(long_seq)))

    def test_the_header_records_the_shape_actually_used(self):
        """"What did this run use" must be answerable from the file, since a flag can
        override the preset."""
        _res, _b, _m, text = self._run([_flank()], {"r1_hap1": INTEGRANT},
                                       preset_name="absolve-seq")
        head = "\n".join(l for l in text.splitlines() if l.startswith("#"))
        self.assertIn("Assay preset: absolve-seq", head)
        self.assertIn("Shape AS USED", head)
        self.assertIn("oligo 32 nt, barcode 14 nt, UMI 16 nt", head)




class TestTheReferenceCounterpartSurvives(LibraryFixture):
    """The reference gate must judge a reference row on its own REFERENCE score.

    ``target_found`` asks whether a sequence spells the row's DISPLAYED protospacer. At
    a site where the VARIANT creates or improves the match, the reference legitimately
    spells something else -- which is the whole fact the reference counterpart exists to
    measure. Judging a reference row by that flag discarded 75 of 181 sites' internal
    controls on a delivered pool, the SBDS paralog reference at chr7:66994207 (one
    mismatch from the guide, 27 carriers) among them, and it made ``--ref-scores`` a
    no-op: the gate never saw the rows it exists for.
    """

    REF_SEQ = "ACG" + "AAAACCCCGGGGTTTTAAAC" + "TGG" + "GATTAC"   # one base off

    def _rows(self):
        return ([_flank(fid="r1_ref", hap="ref", found="no", variants=""),
                 _flank(fid="r1_hap1", hap="hap1", found="yes")],
                {"r1_ref": self.REF_SEQ, "r1_hap1": INTEGRANT})

    def _scores(self, value):
        p = os.path.join(self.dir, "ref.tsv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tStart_coordinate_(highest_CRISPR_BULGE)\t"
                     "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)\n")
            fh.write("chr1\t99\t%s\n" % value)
        return p

    def test_a_nominated_reference_is_kept_though_it_does_not_bear_the_target(self):
        rows, seqs = self._rows()
        _res, out, msgs, _t = self._run(rows, seqs,
                                        ref_scores_path=self._scores("0.5"))
        alleles = sorted(r["allele"] for r in out)
        self.assertEqual(alleles, ["alternative", "reference"],
                         "the reference counterpart was dropped: %s" % alleles)
        ref = [r for r in out if r["allele"] == "reference"][0]
        self.assertEqual(ref["integrant"], self.REF_SEQ)
        # and it says so, rather than implying the sequence holds the protospacer
        self.assertEqual(ref["target_found"], "no")
        self.assertIn("reference counterpart", ref["notes"])
        self.assertTrue(any("KEPT 1" in m for m in msgs), msgs)

    def test_a_reference_below_the_threshold_is_still_dropped(self):
        rows, seqs = self._rows()
        _res, out, _m, _t = self._run(rows, seqs,
                                      ref_scores_path=self._scores("0.00001"))
        self.assertEqual([r["allele"] for r in out], ["alternative"])

    def test_without_a_score_table_a_non_bearing_reference_is_not_guessed_at(self):
        """No table, nothing to judge it by -- so it is skipped and SAID, not admitted.

        Admitting it would put the whole reference half of a run into the pool, which is
        the opposite of the rule it is meant to implement.
        """
        rows, seqs = self._rows()
        _res, out, msgs, _t = self._run(rows, seqs)
        self.assertEqual([r["allele"] for r in out], ["alternative"])
        self.assertTrue(any("no-ref-scores-to-judge-it" in m for m in msgs), msgs)

    def test_an_alt_that_does_not_bear_the_target_is_still_dropped(self):
        """The ALT half of the old gate was right and must not have been loosened."""
        rows = [_flank(fid="r1_hap1", hap="hap1", found="no"),
                _flank(fid="r2_hap1", chrom="chr2", hap="hap1", found="yes",
                       variants="chr2_110_A_C")]
        _res, out, msgs, _t = self._run(
            rows, {"r1_hap1": INTEGRANT,
                   "r2_hap1": "TTA" + "AAAACCCCGGGGTTTTAAAA" + "AGG" + "CCGTAC"})
        self.assertEqual([r["chrom"] for r in out], ["chr2"],
                         "a non-bearing ALT reached the pool")
        self.assertTrue(any("alt-does-not-bear-the-target" in m for m in msgs), msgs)


class TestTheBarcodeIsGeneratedInContext(LibraryFixture):
    """A barcode is generated in isolation but ordered between its neighbours.

    Checking it alone left a delivered pool with 91 homopolymer runs over the limit
    across the barcode's junctions -- the worst a 6 nt T-run where a barcode ending
    ...GATT met a target starting TTTT -- and one BsmBI site, the only restriction site
    in the whole pool, formed where a target ending ...GAGAC met a barcode starting G.
    Both are removed by choosing a different barcode, so neither should ever ship.
    """

    @staticmethod
    def _runs_across(seq, lo, hi):
        return al._run_across(seq, lo, hi)

    def test_no_homopolymer_is_created_at_either_junction(self):
        """Enough targets ending in a run that an unconstrained draw would hit one.

        rc(integrant) ends in AAAA for each of these, so any barcode starting with A --
        one draw in four -- makes a run of 5 at the junction. With 24 of them the
        unconstrained generator produces several; this asserts zero.
        """
        rows, seqs = [], {}
        for i in range(24):
            fid = "h%d" % i
            # 32 nt whose reverse complement ends ...AAAA  (i.e. starts TTTT);
            # the tail varies so the 24 are distinct molecules
            tail = "".join("ACGT"[(i >> (2 * k)) & 3] for k in range(3))
            seqs[fid] = "TTTT" + "ACCCCGGGGTTTTAAAACG" + "TGG" + "ACG" + tail
            rows.append(_flank(fid=fid, chrom="chr%d" % (i + 1), hap="hap1",
                               found="yes", variants="chr%d_110_A_C" % (i + 1)))
        _res, out, _m, _t = self._run(rows, seqs)
        self.assertEqual(len(out), 24)
        bad = []
        for row in out:
            span = (al._revcomp(row["integrant"]) + row["barcode"]
                    + al.DEFAULT_REVERSE_TAIL)
            lo = len(row["integrant"])
            run = al._run_across(span, lo, lo + len(row["barcode"]))
            if run > 2:
                bad.append((row["candidate_id"], row["barcode"], run))
        self.assertEqual(bad, [], "homopolymers run across a junction: %s" % bad)

    def test_no_restriction_site_is_created_at_a_junction(self):
        """The real case: rc(integrant) ends GAGAC, so a barcode starting G makes BsmBI."""
        # integrant chosen so its reverse complement ends ...GAGAC
        integ = "GTCTC" + "TGAAACCTACAAGCAGGTTGGTTTAGA"
        self.assertTrue(al._revcomp(integ).endswith("GAGAC"))
        rows = [_flank(fid="r1_hap1", hap="hap1", found="yes")]
        _res, out, msgs, _t = self._run(rows, {"r1_hap1": integ})
        row = out[0]
        self.assertFalse(row["barcode"].startswith("G"),
                         "the generator handed back a barcode that completes GAGACG")
        for site in al.DEFAULT_AVOID.values():
            self.assertNotIn(site, row["reverse_oligo"])
            self.assertNotIn(al._revcomp(site), row["reverse_oligo"])
        self.assertFalse([m for m in msgs if "NOTE" in m and "BsmBI" in m], msgs)

    # Pinned from the code BEFORE context existed. Comparing barcodes() against itself
    # with contexts=None would pass however the stream was rewritten -- it is the branch
    # against the branch. These literals are the only thing that makes the claim
    # "a run without context is byte-identical to before" testable.
    BEFORE_CONTEXT = ["CTCTCTAACTGCGT", "GCATCTTACCGTAG", "ACCTACGAAGGACG",
                      "TCTATGTCCGGATA", "AGGACCACGTGCAA", "AAGGCACTGCTGGT"]

    def test_the_stream_is_what_it_was_before_context_existed(self):
        names = ["cand_%d" % i for i in range(6)]
        self.assertEqual(al.barcodes(6, 14, al.DEFAULT_AVOID, names),
                         self.BEFORE_CONTEXT)

    def test_context_only_rejects_a_draw_it_never_reorders_the_stream(self):
        """Passing an all-None context must change nothing at all."""
        names = ["cand_%d" % i for i in range(6)]
        self.assertEqual(
            al.barcodes(6, 14, al.DEFAULT_AVOID, names, contexts=[(None, None)] * 6),
            self.BEFORE_CONTEXT)

    def test_an_empty_reserved_set_changes_nothing_either(self):
        names = ["cand_%d" % i for i in range(6)]
        self.assertEqual(al.barcodes(6, 14, al.DEFAULT_AVOID, names, reserved=[]),
                         self.BEFORE_CONTEXT)

    def test_a_homopolymer_wholly_inside_the_genome_is_not_the_barcodes_problem(self):
        """A run inside the target is the genome's; no barcode removes it."""
        self.assertEqual(al._run_across("AAAAACGT" + "GGGG", 8, 12), 0)
        self.assertEqual(al._run_across("ACGTA" + "AAAG", 5, 9), 4)


class TestEveryMemberHasItsOwnName(LibraryFixture):
    """The name is what the vendor prints and what every join keys on.

    A site with more than one observed haplotype makes several members at one
    coordinate with one allele. Naming them all <chrom>_<start>_alt gave a delivered
    pool 219 members under 207 names -- twelve rows sharing a name with a different
    molecule -- and nothing caught it, because only the barcode was checked for
    uniqueness.
    """

    def test_two_haplotypes_at_one_site_get_different_names(self):
        rows = [_flank(fid="a", hap="hap1", found="yes", variants="chr1_110_A_C"),
                _flank(fid="b", hap="hap2", found="yes", variants="chr1_111_G_T")]
        seqs = {"a": INTEGRANT, "b": INTEGRANT[:-1] + "G"}
        _res, out, _m, _t = self._run(rows, seqs)
        names = sorted(r["candidate_id"] for r in out)
        self.assertEqual(len(set(names)), 2, names)
        self.assertEqual(names, ["chr1_100_alt_hap1", "chr1_100_alt_hap2"])

    def test_a_lone_member_keeps_the_plain_name(self):
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, out, _m, _t = self._run(rows, {"a": INTEGRANT})
        self.assertEqual(out[0]["candidate_id"], "chr1_100_alt")


class TestExtendingAnAlreadyOrderedPool(LibraryFixture):
    """A follow-up order must extend the ordered pool, not compete with it.

    Measured on a real pair of independently designed pools: 174 integrants were in
    both and NONE shared a barcode, and the closest pair across the pools was Hamming 3
    where the spec is 5. Neither mixable nor demultiplexable against one map.
    """

    def _ordered(self, rows_out):
        p = os.path.join(self.dir, "ordered.csv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Name,Sequence,Length_nt\n")
            for r in rows_out:
                fh.write("%s,%s,%d\n" % (r["candidate_id"], r["reverse_oligo"],
                                         len(r["reverse_oligo"])))
        return p

    def test_a_returning_molecule_keeps_the_barcode_it_was_ordered_under(self):
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, first, _m, _t = self._run(rows, {"a": INTEGRANT})
        ordered = self._ordered(first)
        rows2 = rows + [_flank(fid="b", chrom="chr2", hap="hap1", found="yes",
                               variants="chr2_110_A_C")]
        seqs2 = {"a": INTEGRANT, "b": "TTA" + "AAAACCCCGGGGTTTTAAAA" + "AGG" + "CCGTAC"}
        _res2, out2, msgs, _t2 = self._run(rows2, seqs2, reserve_paths=[ordered])
        keep = [r for r in out2 if r["integrant"] == INTEGRANT][0]
        self.assertEqual(keep["barcode"], first[0]["barcode"],
                         "a molecule already in a freezer was relabelled")
        new = [r for r in out2 if r["integrant"] != INTEGRANT][0]
        self.assertNotEqual(new["barcode"], first[0]["barcode"])
        self.assertGreaterEqual(al._hamming(new["barcode"], first[0]["barcode"]),
                                al.DEFAULT_MIN_DISTANCE)
        self.assertTrue(any("kept the barcode they were ordered under" in m
                            for m in msgs), msgs)
        self.assertIn("ALREADY-ORDERED", keep["notes"])
        self.assertNotIn("ALREADY-ORDERED", new["notes"])
        self.assertNotIn(new["barcode"], {first[0]["barcode"]})

    def test_a_new_member_does_not_take_a_barcode_already_spoken_for(self):
        """Dropping `reserved=` from build()'s call to the generator left every other
        assertion in this class green: one reserved barcode and a hash-derived 14-mer
        land ~10 apart by chance, so nothing could see whether the generator had been
        told. Reserve the draw it WOULD make, under a different molecule, and it has to
        pick something else."""
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, plain, _m, _t = self._run(rows, {"a": INTEGRANT})
        taken = plain[0]["barcode"]

        other = "TTA" + "AAAACCCCGGGGTTTTAAAA" + "AGG" + "CCGTAC"
        p = os.path.join(self.dir, "ordered.csv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Name,Sequence\nelsewhere,%s\n"
                     % (al.DEFAULT_REVERSE_HEAD + al._revcomp(other) + taken
                        + al.DEFAULT_REVERSE_TAIL))
        _res2, out2, _m2, _t2 = self._run(rows, {"a": INTEGRANT}, reserve_paths=[p])
        self.assertEqual(len(out2), 1)
        self.assertNotEqual(out2[0]["barcode"], taken,
                            "a barcode already on another molecule was handed out again")
        self.assertGreaterEqual(al._hamming(out2[0]["barcode"], taken),
                                al.DEFAULT_MIN_DISTANCE)

    def test_the_reserved_set_really_displaces_a_draw(self):
        """The distance assertion above passes WITHOUT the reserved set: one barcode and
        a hash-derived 14-mer land ~10 apart by chance, so it cannot see whether the
        generator was told about the reservation at all. This can: reserve the draw the
        generator would otherwise have made, and require a different one.
        """
        names = ["only"]
        would = al.barcodes(1, al.DEFAULT_BARCODE_LENGTH, al.DEFAULT_AVOID, names)
        instead = al.barcodes(1, al.DEFAULT_BARCODE_LENGTH, al.DEFAULT_AVOID, names,
                              reserved=[would[0]])
        self.assertNotEqual(instead[0], would[0],
                            "the generator re-used a barcode it was told was taken")
        self.assertGreaterEqual(al._hamming(instead[0], would[0]),
                                al.DEFAULT_MIN_DISTANCE)

    def test_an_adopted_barcode_that_fails_only_at_its_junctions_is_flagged(self):
        """The other half of the adopted-barcode NOTE. A barcode can be fine in
        isolation and wrong against THIS integrant -- that is the whole reason the
        generator takes a context, and nothing covered it."""
        bad = None
        for cand in ("TTCGATCGATCGAT", "ACGATCGATCGATC", "GATCGATCGATCGA"):
            if (al._barcode_ok(cand, al.DEFAULT_AVOID, al.DEFAULT_GC_LO,
                               al.DEFAULT_GC_HI, al.DEFAULT_MAX_HOMOPOLYMER)
                    and not al._junction_ok(cand, al._revcomp(INTEGRANT),
                                            al.DEFAULT_REVERSE_TAIL, al.DEFAULT_AVOID,
                                            al.DEFAULT_MAX_HOMOPOLYMER)):
                bad = cand
                break
        self.assertIsNotNone(bad, "no fixture barcode isolates the junction rule")
        p = os.path.join(self.dir, "ordered.csv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Name,Sequence\nx,%s\n"
                     % (al.DEFAULT_REVERSE_HEAD + al._revcomp(INTEGRANT) + bad
                        + al.DEFAULT_REVERSE_TAIL))
        _res, out, msgs, _t = self._run([_flank(fid="a", hap="hap1", found="yes")],
                                        {"a": INTEGRANT}, reserve_paths=[p])
        self.assertEqual(out[0]["barcode"], bad, "it must still be kept")
        note = [m for m in msgs if "does not meet" in m]
        self.assertTrue(note, msgs)
        self.assertIn("junctions it makes with THIS integrant", note[0])

    def test_an_order_of_another_shape_is_refused_not_mis_sliced(self):
        p = os.path.join(self.dir, "bad.csv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Name,Sequence\nx,ACGTACGTACGTACGTACGTACGTACGT\n")
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        with self.assertRaises(al.LibraryError) as cm:
            self._run(rows, {"a": INTEGRANT}, reserve_paths=[p])
        self.assertIn("geometry", str(cm.exception))


class TestTheDistanceActuallyAchievedIsAudited(LibraryFixture):
    """The header promises two-error correction; the file must earn it."""

    def test_a_pool_whose_barcodes_came_too_close_is_refused(self):
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, out, _m, _t = self._run(rows, {"a": INTEGRANT})
        close = dict(out[0])
        close["candidate_id"] = "other"
        close["integrant"] = INTEGRANT[:-1] + "G"
        close["barcode"] = out[0]["barcode"][:-1] + (
            "A" if out[0]["barcode"][-1] != "A" else "C")
        msgs = []
        with self.assertRaises(al.LibraryError) as cm:
            al._check([out[0], close], al.DEFAULT_AVOID, msgs.append,
                      min_distance=al.DEFAULT_MIN_DISTANCE)
        self.assertIn("Hamming 1 apart", str(cm.exception))

    def test_a_duplicate_name_is_refused(self):
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, out, _m, _t = self._run(rows, {"a": INTEGRANT})
        twin = dict(out[0])
        twin["integrant"] = INTEGRANT[:-1] + "G"
        twin["barcode"] = "ACGTACGTACGTAC"
        with self.assertRaises(al.LibraryError) as cm:
            al._check([out[0], twin], al.DEFAULT_AVOID, lambda m: None)
        self.assertIn("candidate_id", str(cm.exception))


class TestAnAdoptedBarcodeIsNotWavedThrough(LibraryFixture):
    """A barcode kept from an already-ordered pool never passes through ``barcodes()``,
    so it meets none of the constraints THIS run was asked for -- only whatever the
    earlier order was built to. Keeping it is right: the molecule is already in a
    freezer, and re-barcoding would orphan that order's sequencing data. Shipping it in
    silence under a header that states the constraints unconditionally is not.
    """

    def _ordered(self, bc, target=INTEGRANT):
        p = os.path.join(self.dir, "ordered.csv")
        oligo = (al.DEFAULT_REVERSE_HEAD + al._revcomp(target) + bc
                 + al.DEFAULT_REVERSE_TAIL)
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Name,Sequence,Length_nt\n")
            fh.write("prev,%s,%d\n" % (oligo, len(oligo)))
        return p

    def _run_with(self, bc):
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        return self._run(rows, {"a": INTEGRANT},
                         reserve_paths=[self._ordered(bc)])

    def test_a_homopolymer_run_is_reported(self):
        _res, out, msgs, _t = self._run_with("ACGTAAAAGTCGTA")
        self.assertEqual(out[0]["barcode"], "ACGTAAAAGTCGTA", "it must still be kept")
        self.assertTrue([m for m in msgs if "NOTE" in m and "homopolymer" in m], msgs)

    def test_a_forbidden_site_is_reported(self):
        _res, out, msgs, _t = self._run_with("ATCGTCTCAGTACT")
        self.assertEqual(out[0]["barcode"], "ATCGTCTCAGTACT")
        self.assertTrue([m for m in msgs if "NOTE" in m and "forbidden site" in m], msgs)

    def test_a_barcode_that_is_fine_says_nothing(self):
        clean = al.barcodes(1, 14, al.DEFAULT_AVOID, ["x"],
                            contexts=[(al._revcomp(INTEGRANT),
                                       al.DEFAULT_REVERSE_TAIL)])[0]
        _res, out, msgs, _t = self._run_with(clean)
        self.assertEqual(out[0]["barcode"], clean)
        self.assertFalse([m for m in msgs if "NOTE" in m and "already-ordered" in m], msgs)
class TestWhatTheBuildMustNotDieOn(LibraryFixture):
    """Three ways the build used to abort or silently drop, found in review.

    Each one is a REGRESSION against 2.10.2 introduced by this release's own fixes, so
    each is pinned here: a pool that merely warned before must not now produce nothing.
    """

    def test_a_site_against_the_constant_handle_is_a_note_not_a_death(self):
        """DEFAULT_REVERSE_HEAD ends ...GATCT, so an integrant ending TTAATTA completes
        PacI across that boundary. The barcode is 30+ nt away and no draw moves it, so
        raising "the generator is meant to reject such a draw" was both wrong and fatal.
        """
        integ = "ACGAAAACCCCGGGGTTTTAAAATG" + "TTAATTA"
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, out, msgs, _t = self._run(rows, {"a": integ})
        self.assertEqual(len(out), 1, "the build died on a site no barcode can remove")
        self.assertIn("TTAATTAA", out[0]["reverse_oligo"])
        self.assertTrue([m for m in msgs if "NOTE" in m and "no barcode can remove" in m],
                        msgs)

    def test_a_site_spanning_the_barcode_is_still_a_hard_error(self):
        """The half that must stay fatal: the generator should have rejected the draw."""
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, out, _m, _t = self._run(rows, {"a": INTEGRANT})
        row = dict(out[0])
        # rc(INTEGRANT) ends in T; a barcode starting TAATTAA completes PacI across the
        # boundary -- touching the barcode, so a different barcode removes it
        self.assertTrue(al._revcomp(row["integrant"]).endswith("T"))
        row["barcode"] = "TAATTAACGTACGT"
        row["reverse_oligo"] = (al.DEFAULT_REVERSE_HEAD
                                + al._revcomp(row["integrant"])
                                + row["barcode"] + al.DEFAULT_REVERSE_TAIL)
        self.assertIn("TTAATTAA", row["reverse_oligo"])
        with self.assertRaises(al.LibraryError) as cm:
            al._check([row], al.DEFAULT_AVOID, lambda m: None,
                      reverse_head=al.DEFAULT_REVERSE_HEAD,
                      reverse_tail=al.DEFAULT_REVERSE_TAIL)
        self.assertIn("spanning its barcode", str(cm.exception))

    def test_two_molecules_that_cannot_be_told_apart_by_haplotype_still_get_names(self):
        """Two guides on one coordinate, same allele, same haplotype label. This used to
        abort the whole library in _check after all the work was done."""
        a = _flank(fid="a", hap="hap1", found="yes")
        b = _flank(fid="b", hap="hap1", found="yes")
        b["target_strand"] = "-"
        b["row_id"] = "2"
        _res, out, _m, _t = self._run([a, b],
                                      {"a": INTEGRANT, "b": INTEGRANT[:-1] + "G"})
        ids = [r["candidate_id"] for r in out]
        self.assertEqual(len(set(ids)), 2, ids)


class TestTheReferenceGateFlags(LibraryFixture):

    REF_SEQ = "ACG" + "AAAACCCCGGGGTTTTAAAC" + "TGG" + "GATTAC"

    def _rows(self):
        return ([_flank(fid="r", hap="ref", found="no", variants=""),
                 _flank(fid="h", hap="hap1", found="yes")],
                {"r": self.REF_SEQ, "h": INTEGRANT})

    def _scores(self, value="0.5"):
        p = os.path.join(self.dir, "ref.tsv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tStart_coordinate_(highest_CRISPR_BULGE)\t"
                     "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)\n")
            fh.write("chr1\t99\t%s\n" % value)
        return p

    def test_ref_min_score_zero_keeps_the_gate_on(self):
        """`if ref_min:` read 0 as "no table", skipped the row for want of a table that
        WAS supplied, and so reproduced the very defect the gate exists to fix."""
        rows, seqs = self._rows()
        _res, out, _m, _t = self._run(rows, seqs, ref_scores_path=self._scores("0.5"),
                                      ref_min_score=0)
        self.assertEqual(sorted(r["allele"] for r in out),
                         ["alternative", "reference"],
                         "--ref-min-score 0 silently dropped the reference counterpart")

    def test_include_non_bearing_includes_a_non_bearing_reference(self):
        """The flag asks for exactly these rows; judging is what it turns off."""
        rows, seqs = self._rows()
        _res, out, _m, _t = self._run(rows, seqs, bearing_only=False)
        self.assertEqual(sorted(r["allele"] for r in out),
                         ["alternative", "reference"],
                         "--include-non-bearing dropped the row it was asked for")


class TestARefScoreTableThatJoinsNothing(LibraryFixture):
    """A table that matches no site is a BROKEN JOIN, not a verdict of "all low".

    It drops every reference counterpart, so the pool ships with no internal control at
    any site -- and it looks identical to a pool whose references really did score low:
    exit 0, header says 0 reference, and oligo_library_check's D9 passes because having
    no reference members satisfies it. Both tools green, no control in the freezer.
    """

    REF_SEQ = "ACG" + "AAAACCCCGGGGTTTTAAAC" + "TGG" + "GATTAC"

    def _rows(self):
        return ([_flank(fid="r", hap="ref", found="no", variants=""),
                 _flank(fid="h", hap="hap1", found="yes")],
                {"r": self.REF_SEQ, "h": INTEGRANT})

    def _scores(self, chrom="chr1", pos="99", value="0.5"):
        p = os.path.join(self.dir, "ref.tsv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tStart_coordinate_(highest_CRISPR_BULGE)\t"
                     "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)\n")
            fh.write("%s\t%s\t%s\n" % (chrom, pos, value))
        return p

    def test_a_table_about_another_run_is_refused_not_silently_obeyed(self):
        rows, seqs = self._rows()
        with self.assertRaises(al.LibraryError) as cm:
            self._run(rows, seqs, ref_scores_path=self._scores(pos="99999999"))
        msg = str(cm.exception)
        self.assertIn("matched NONE", msg)
        self.assertIn("join failure", msg)
        self.assertIn("chr1:100", msg, "it must name what it actually compared")

    def test_a_chr_prefix_mismatch_joins_instead_of_dropping_everything(self):
        """`1` against `chr1` matched nothing and read as "every reference scored low"."""
        rows, seqs = self._rows()
        _res, out, _m, _t = self._run(rows, seqs, ref_scores_path=self._scores(chrom="1"))
        self.assertEqual(sorted(r["allele"] for r in out),
                         ["alternative", "reference"])

    def test_a_partial_join_warns_rather_than_passing_in_silence(self):
        rows, seqs = self._rows()
        for i, c in enumerate(("chr2", "chr3")):
            rows.append(_flank(fid="r%d" % i, chrom=c, hap="ref", found="no",
                               variants=""))
            seqs["r%d" % i] = self.REF_SEQ[:-1] + "ACGT"[i]
        _res, _out, msgs, _t = self._run(rows, seqs, ref_scores_path=self._scores())
        self.assertTrue([m for m in msgs if "matched only 1 of 3" in m], msgs)

    def test_the_gate_and_its_threshold_are_written_into_the_header(self):
        """--ref-scores is worth 12 members on the delivered pool; a header that records
        only --scores left the one input that changed WHO IS IN THE POOL off the file."""
        rows, seqs = self._rows()
        _res, _out, _m, text = self._run(rows, seqs, ref_scores_path=self._scores())
        self.assertIn("Reference gate: ref.tsv", text)
        self.assertIn("0.0002", text)
        _res, _out, _m, text = self._run(rows, seqs)
        self.assertIn("Reference gate: OFF", text)


class TestWhichMemberOfACollapsedGroupKeepsTheRow(LibraryFixture):
    """Two candidates with one integrant are one molecule, and the surviving ROW is the
    only thing that says what it IS. Taking whichever was read first put the guide's own
    REFERENCE on-target into a delivered pool labelled `alternative` at a paralogous
    locus, requiring a variant 27 people carry -- true of one identity of that molecule,
    false of the one that holds in everybody."""

    def test_the_reference_identity_survives_not_the_alternative_one(self):
        rows = [_flank(fid="a", chrom="chr9", start="500", hap="hap1",
                       variants="chr9_505_A_G"),
                _flank(fid="b", chrom="chr3", start="700", hap="ref", variants="")]
        _res, out, _m, _t = self._run(rows, {"a": INTEGRANT, "b": INTEGRANT})
        self.assertEqual(len(out), 1, "one molecule, one oligo")
        self.assertEqual(out[0]["allele"], "reference")
        self.assertEqual(out[0]["chrom"], "chr3")

    def test_the_collapsed_identity_is_named_with_its_allele_in_notes(self):
        rows = [_flank(fid="a", chrom="chr9", start="500", hap="hap1",
                       variants="chr9_505_A_G"),
                _flank(fid="b", chrom="chr3", start="700", hap="ref", variants="")]
        _res, out, _m, _t = self._run(rows, {"a": INTEGRANT, "b": INTEGRANT})
        self.assertIn("chr9:500(chr9_505_A_G)", out[0]["notes"],
                      "chrom:start alone does not say WHICH allele it stood for")

    def test_input_order_still_decides_when_neither_is_a_reference(self):
        rows = [_flank(fid="a", chrom="chr9", start="500"),
                _flank(fid="b", chrom="chr3", start="700")]
        _res, out, _m, _t = self._run(rows, {"a": INTEGRANT, "b": INTEGRANT})
        self.assertEqual(out[0]["chrom"], "chr9")


class TestTheLengthLineDescribesThePoolNotTheCandidates(LibraryFixture):
    """Counted at the length test it ran BEFORE the reference gate and before dedup, so
    the transcript named lengths no member in the file has and contradicted the
    mixed-length WARNING printed two lines later from the rows themselves."""

    REF_SEQ = "ACG" + "AAAACCCCGGGGTTTTAAAC" + "TGG" + "GATTAC"

    def test_a_candidate_the_gate_drops_is_not_in_the_distribution(self):
        rows = [_flank(fid="h", hap="hap1", found="yes"),
                _flank(fid="r", chrom="chr5", hap="ref", found="no", variants="")]
        # the reference row is 31 nt and scores BELOW the gate, so it is dropped after
        # the length test counted it
        seqs = {"h": INTEGRANT, "r": self.REF_SEQ[:-1]}
        p = os.path.join(self.dir, "ref.tsv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tStart_coordinate_(highest_CRISPR_BULGE)\t"
                     "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)\n")
            fh.write("chr5\t99\t0.00001\n")
        _res, out, msgs, _t = self._run(rows, seqs, ref_scores_path=p)
        self.assertEqual(len(out), 1)
        self.assertFalse([m for m in msgs if "31nt" in m],
                         "a dropped candidate was counted in the pool's lengths: %s"
                         % msgs)

    def test_the_distribution_and_the_mixed_length_warning_agree(self):
        rows = [_flank(fid="h"), _flank(fid="s", chrom="chr5", start="900")]
        _res, _out, msgs, _t = self._run(rows, {"h": INTEGRANT, "s": INTEGRANT[:-1]})
        dist = [m for m in msgs if "not the nominal" in m]
        warn = [m for m in msgs if "not all one length" in m]
        self.assertTrue(dist and warn, msgs)
        self.assertIn("31nt=1", dist[0])
        self.assertIn("(31, 32)", warn[0])


class TestAvoidReplacesTheDefaultsAndSaysSo(LibraryFixture):
    """"--avoid" reads as "also avoid this". It REPLACES, so a pool cloned by BsmBI
    Golden Gate and built with --avoid EcoRI=GAATTC is never checked for BsmBI."""

    def test_dropping_a_default_site_is_announced(self):
        _res, _out, msgs, _t = self._run([_flank()], {"r1_hap1": INTEGRANT},
                                         avoid={"EcoRI": "GAATTC"})
        note = [m for m in msgs if "--avoid REPLACES" in m]
        self.assertTrue(note, msgs)
        self.assertIn("BsmBI", note[0])

    def test_the_default_set_says_nothing(self):
        _res, _out, msgs, _t = self._run([_flank()], {"r1_hap1": INTEGRANT})
        self.assertFalse([m for m in msgs if "REPLACES" in m], msgs)


class TestAReservedPoolThatAdoptsNothing(LibraryFixture):
    """From a vendor order the barcode is recovered BY POSITION, so a file whose tBC is
    not --barcode-length slices into the target: the derived integrant matches no
    member, every returning molecule quietly draws a SECOND barcode, and the only sign
    is a number nobody computes."""

    def _vendor(self, bc_len):
        path = os.path.join(self.dir, "vendor.csv")
        bc = "ACGTACGTACGTAC"[:bc_len]
        oligo = (al.DEFAULT_REVERSE_HEAD + al._revcomp(INTEGRANT) + bc
                 + al.DEFAULT_REVERSE_TAIL)
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write("Name,Sequence\nm1,%s\n" % oligo)
        return path

    def test_a_tbc_of_the_wrong_length_no_longer_passes_in_silence(self):
        _res, _out, msgs, _t = self._run([_flank()], {"r1_hap1": INTEGRANT},
                                         reserve_paths=[self._vendor(9)])
        warn = [m for m in msgs if "none of the" in m and "reserved" in m]
        self.assertTrue(warn, msgs)
        self.assertIn("not 14 nt", warn[0])

    def test_a_matching_pool_adopts_and_says_nothing(self):
        _res, out, msgs, _t = self._run([_flank()], {"r1_hap1": INTEGRANT},
                                        reserve_paths=[self._vendor(14)])
        self.assertFalse([m for m in msgs if "none of the" in m], msgs)
        self.assertEqual(out[0]["barcode"], "ACGTACGTACGTAC")
        self.assertIn("ALREADY-ORDERED", out[0]["notes"],
                      "the file must say per-molecule which are already in a freezer")


class TestMinScoreDoesNotWaveThroughTheUnscored(LibraryFixture):
    """float("nan") < threshold is False, so every member with no score row sailed
    through under a header reading "FILTERED at crispr_bulge >= 0.4" with nothing
    compared and nothing said."""

    def _scores(self):
        p = os.path.join(self.dir, "s.tsv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("chrom\tvariant_set\tcrispr_bulge\n")
            fh.write("chr1\tchr1_110_A_C\t0.9\n")
        return p

    def test_an_alternative_with_no_score_is_skipped_with_the_reason(self):
        rows = [_flank(fid="h"), _flank(fid="x", chrom="chr4", start="400",
                                        variants="chr4_404_T_G")]
        _res, out, msgs, _t = self._run(rows, {"h": INTEGRANT, "x": INTEGRANT[:-1]},
                                        scores_path=self._scores(), min_score=0.4)
        self.assertEqual([r["chrom"] for r in out], ["chr1"])
        self.assertTrue([m for m in msgs if "no-crispr_bulge-score-to-compare" in m],
                        msgs)

    def test_a_reference_counterpart_is_kept_and_counted_not_silently_passed(self):
        ref_seq = "ACG" + "AAAACCCCGGGGTTTTAAAC" + "TGG" + "GATTAC"
        rows = [_flank(fid="h"), _flank(fid="r", hap="ref", found="no", variants="")]
        p = os.path.join(self.dir, "ref.tsv")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("Chromosome\tStart_coordinate_(highest_CRISPR_BULGE)\t"
                     "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)\n")
            fh.write("chr1\t99\t0.5\n")
        _res, out, msgs, _t = self._run(rows, {"h": INTEGRANT, "r": ref_seq},
                                        scores_path=self._scores(), min_score=0.4,
                                        ref_scores_path=p)
        self.assertEqual(sorted(r["allele"] for r in out),
                         ["alternative", "reference"],
                         "--min-score must not destroy the internal controls")
        self.assertTrue([m for m in msgs if "reference-has-no-crispr_bulge-row" in m],
                        msgs)


class TestOnlyThePapersPresetClaimsThePapersGeometry(LibraryFixture):

    def test_a_run_with_no_nominal_length_does_not_print_3_plus_20_plus_3_plus_6(self):
        _res, _out, _m, text = self._run([_flank()], {"r1_hap1": INTEGRANT},
                                         integrant_length=0)
        self.assertNotIn("THE GEOMETRY IS THE PAPER'S", text)
        self.assertIn("NO NOMINAL GEOMETRY WAS DECLARED", text)
        self.assertNotIn("integrant is 0 nt", text)

    def test_another_length_says_it_is_not_the_papers(self):
        r = _flank()
        r["window_spec"], r["pad_downstream"] = "up3+down10", "10"   # 3 + 23 + 10 = 36
        _res, _out, _m, text = self._run([r], {"r1_hap1": INTEGRANT},
                                         integrant_length=32 + 4)
        self.assertIn("declared its own", text)


class TestABarcodeFollowsTheMoleculeAcrossAWindowChange(LibraryFixture):
    """The reserved ledger was keyed on the INTEGRANT, and an integrant is a sequence:
    it changes the moment the window does. Widening the downstream flank from 6 to 13 nt
    for a prime-editing RTT arm (van Bauer, 2026-12-29) grows every aligned integrant by
    7, so a sequence-keyed ledger matches NOTHING and all 227 members draw fresh
    barcodes -- orphaning whatever reads the earlier order already produced.

    The site and its variant set survive the window change, so that is what a barcode
    follows. Not candidate_id: a wider window can split one haplotype into two and
    renumber hap1..hapN, moving the name where the molecule did not move.
    """

    WIDE = INTEGRANT + "GATTAC"          # the same site, cut 6 nt wider

    def _ordered(self, rows_out):
        """The v4-shaped reserved pool: this tool's own TSV, with coordinates."""
        p = os.path.join(self.dir, "ordered.tsv")
        cols = ["candidate_id", "allele", "barcode", "integrant", "integrant_length",
                "reverse_oligo", "target_found", "is_control", "chrom", "target_start",
                "target_strand", "variants"]
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows_out:
                fh.write("\t".join(str(r.get(c, "-")) for c in cols) + "\n")
        return p

    def test_the_same_site_cut_wider_keeps_its_barcode(self):
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, first, _m, _t = self._run(rows, {"a": INTEGRANT})
        ordered = self._ordered(first)

        _res2, out2, msgs, _t2 = self._run(rows, {"a": self.WIDE},
                                           reserve_paths=[ordered])
        self.assertEqual(out2[0]["integrant"], self.WIDE, "the fixture must re-cut")
        self.assertNotEqual(out2[0]["integrant"], first[0]["integrant"])
        self.assertEqual(out2[0]["barcode"], first[0]["barcode"],
                         "a molecule already in a freezer was relabelled by a re-cut")
        self.assertIn("ALREADY-ORDERED(by site)", out2[0]["notes"])
        self.assertTrue([m for m in msgs if "matched on their SITE" in m], msgs)

    def test_a_different_variant_set_at_the_same_site_draws_a_new_barcode(self):
        """A haplotype the wider window SPLIT is genuinely a different molecule."""
        rows = [_flank(fid="a", hap="hap1", found="yes", variants="chr1_110_A_C")]
        _res, first, _m, _t = self._run(rows, {"a": INTEGRANT})
        ordered = self._ordered(first)

        split = [_flank(fid="a", hap="hap1", found="yes",
                        variants="chr1_110_A_C,chr1_136_G_T")]
        _res2, out2, _m2, _t2 = self._run(split, {"a": self.WIDE},
                                          reserve_paths=[ordered])
        self.assertNotEqual(out2[0]["barcode"], first[0]["barcode"],
                            "a different variant set must not inherit a barcode")
        self.assertNotIn("ALREADY-ORDERED", out2[0]["notes"])

    def test_the_sequence_key_still_wins_where_it_matches(self):
        """Same window: every member must match on the integrant, none on the site."""
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, first, _m, _t = self._run(rows, {"a": INTEGRANT})
        _res2, out2, msgs, _t2 = self._run(rows, {"a": INTEGRANT},
                                           reserve_paths=[self._ordered(first)])
        self.assertEqual(out2[0]["barcode"], first[0]["barcode"])
        self.assertIn("ALREADY-ORDERED:", out2[0]["notes"])
        self.assertNotIn("by site", out2[0]["notes"])
        self.assertFalse([m for m in msgs if "matched on their SITE" in m], msgs)

    def test_a_vendor_order_offers_no_site_key_and_none_is_invented(self):
        """A Name,Sequence CSV carries no coordinates and no variant set. The sequence
        key still works from it; the site key must simply not exist, not be guessed."""
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, first, _m, _t = self._run(rows, {"a": INTEGRANT})
        vendor = os.path.join(self.dir, "vendor.csv")
        with io.open(vendor, "w", encoding="utf-8") as fh:
            fh.write("Name,Sequence\n%s,%s\n"
                     % (first[0]["candidate_id"], first[0]["reverse_oligo"]))
        _res2, out2, _m2, _t2 = self._run(rows, {"a": self.WIDE},
                                          reserve_paths=[vendor])
        self.assertNotEqual(out2[0]["barcode"], first[0]["barcode"],
                            "a site key was invented from a pool that has no sites")
        self.assertNotIn("ALREADY-ORDERED", out2[0]["notes"])

    def test_an_unaligned_target_never_matches_by_site(self):
        """It has no coordinates -- chrom holds its id. Two different Caliper
        nominations must not collide on an empty site key."""
        rows = [_flank(fid="a", hap="hap1", found="yes")]
        _res, first, _m, _t = self._run(rows, {"a": INTEGRANT})
        ordered = self._ordered(first + [{
            "candidate_id": "caliper_x", "allele": "unspecified",
            "barcode": "ACGTACGTACGTAC", "integrant": "A" * 41,
            "integrant_length": "41", "reverse_oligo": "-",
            "target_found": "unaligned", "is_control": "-",
            "chrom": "caliper_x", "target_start": "-", "target_strand": "-",
            "variants": "-"}])
        extras = os.path.join(self.dir, "x.csv")
        with io.open(extras, "w", encoding="utf-8") as fh:
            fh.write("id,sequence\ncaliper_y,%s\n" % ("C" * 41))
        _res2, out2, _m2, _t2 = self._run(rows, {"a": self.WIDE},
                                          reserve_paths=[ordered],
                                          extra_targets_path=extras)
        y = [r for r in out2 if r["candidate_id"] == "caliper_y"][0]
        self.assertNotEqual(y["barcode"], "ACGTACGTACGTAC",
                            "an unaligned target inherited another one's barcode")


class TestTheWindowMustMatchTheGeometryAsked(LibraryFixture):
    """extract-flanks records the window it cut at -- window_spec, pad_upstream,
    pad_downstream -- and nothing read any of them.

    So nuclease flanks (3/6) handed to the prime-editing preset (which wants 3/13) built
    a pool of 32-mers, shipped it under a header promising a 13 nt RTT homology arm, and
    explained every off-nominal member with "an indel or a bulge MOVES the target span,
    so this is the genome, not an error". That is true of a scattering and false of a
    wholesale mismatch -- and the wholesale case is the quietest, because when every
    member is wrong by the same amount the mixed-length WARNING never fires either.

    It refuses now: the output is oligos a lab orders, and there is no reading under
    which every member being 7 nt short is what was meant.
    """

    def _at(self, up, down, fid="r1_hap1"):
        r = _flank(fid=fid)
        r["window_spec"] = "up%s+down%s" % (up, down)
        r["pad_upstream"], r["pad_downstream"] = str(up), str(down)
        return r

    def test_nuclease_flanks_with_the_prime_editing_preset_are_refused(self):
        with self.assertRaises(al.LibraryError) as cm:
            self._run([self._at(3, 6)], {"r1_hap1": INTEGRANT},
                      preset_name="absolve-seq-pe", integrant_length=39)
        msg = str(cm.exception)
        self.assertIn("up3+down6", msg, "it must name the window it was given")
        self.assertIn("13 nt beyond the PAM", msg, "and the one it wanted")
        self.assertIn("7 nt off", msg, "and by how much")
        self.assertIn("prime-editing", msg, "and how to fix it")

    def test_the_other_direction_is_refused_too(self):
        """Prime-editing flanks into the nuclease preset is the same mistake."""
        with self.assertRaises(al.LibraryError) as cm:
            self._run([self._at(3, 13)], {"r1_hap1": INTEGRANT + "GATTACA"},
                      preset_name="absolve-seq", integrant_length=32)
        self.assertIn("up3+down13", str(cm.exception))

    def test_a_matching_window_builds(self):
        for up, down, length, seq in ((3, 6, 32, INTEGRANT),
                                      (3, 13, 39, INTEGRANT + "GATTACA")):
            with self.subTest(window="up%d+down%d" % (up, down)):
                _res, out, _m, _t = self._run([self._at(up, down)], {"r1_hap1": seq},
                                              integrant_length=length)
                self.assertEqual(len(out), 1)

    def test_a_flanks_file_that_records_no_window_is_not_refused(self):
        """An older flanks file has no window columns. Silence is not a mismatch."""
        r = _flank()
        r["window_spec"] = r["pad_upstream"] = r["pad_downstream"] = ""
        _res, out, _m, _t = self._run([r], {"r1_hap1": INTEGRANT},
                                      preset_name="absolve-seq-pe", integrant_length=39)
        self.assertEqual(len(out), 1)

    def test_the_escape_hatch_the_message_names_actually_works(self):
        """It says "or pass --integrant-length 32 to build at the window you have"."""
        _res, out, _m, _t = self._run([self._at(3, 6)], {"r1_hap1": INTEGRANT},
                                      preset_name="absolve-seq-pe", integrant_length=32)
        self.assertEqual(len(out), 1)


class TestTheOrderItself(LibraryFixture):
    """The .tsv is the record; what a vendor takes is two columns. Turning one into the
    other was the last step of the job and the only one left to the reader."""

    def test_it_writes_one_row_per_member_of_reverse_oligo(self):
        out = os.path.join(self.dir, "order.csv")
        t, f = self._write([_flank(), _flank(fid="b", chrom="chr5", start="900")],
                           {"r1_hap1": INTEGRANT, "b": INTEGRANT[:-1] + "T"})
        lib = os.path.join(self.dir, "lib.tsv")
        msgs = []
        al.build(t, f, lib, log=msgs.append, vendor_csv=out)
        import csv as _csv
        rows = list(_csv.DictReader(io.open(out, encoding="utf-8")))
        body = self._parse(io.open(lib, encoding="utf-8").read())
        self.assertEqual([r["Name"] for r in rows], [b["candidate_id"] for b in body])
        self.assertEqual([r["Sequence"] for r in rows], [b["reverse_oligo"] for b in body])
        self.assertEqual([int(r["Length_nt"]) for r in rows],
                         [len(b["reverse_oligo"]) for b in body])

    def test_the_forward_oligo_is_not_in_it_and_the_transcript_says_so(self):
        """It is ONE primer for the whole pool. Listing it per member orders it N times."""
        out = os.path.join(self.dir, "order.csv")
        t, f = self._write([_flank()], {"r1_hap1": INTEGRANT})
        msgs = []
        al.build(t, f, os.path.join(self.dir, "lib.tsv"), log=msgs.append, vendor_csv=out)
        text = io.open(out, encoding="utf-8").read()
        self.assertNotIn(al.DEFAULT_FIVE_PRIME, text)
        said = [m for m in msgs if "forward oligo is NOT in it" in m]
        self.assertTrue(said, msgs)
        self.assertIn("ordered ONCE", said[0])

    def test_no_vendor_csv_is_written_unless_asked(self):
        _res, _out, msgs, _t = self._run([_flank()], {"r1_hap1": INTEGRANT})
        self.assertFalse([m for m in msgs if "to order ->" in m], msgs)


class TestTheHeaderStatesItsUnits(LibraryFixture):

    def test_the_two_coordinate_conventions_and_the_carrier_denominator(self):
        _res, _out, _m, text = self._run([_flank()], {"r1_hap1": INTEGRANT})
        self.assertIn("COLUMN CONVENTIONS", text)
        self.assertIn("1-BASED", text)
        self.assertIn("0-BASED", text)
        self.assertIn("n_carriers", text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
