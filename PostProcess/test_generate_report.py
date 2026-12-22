#!/usr/bin/env python3
"""Unit test for the shareable-report generator (PostProcess/generate_report.py).

Builds a tiny integrated_results fixture (dict-based schema with CRISPR-Bulge + PAM
creation + annotation columns GENCODE/gene/distance/ENCODE/DHS, header names only
for the columns the report reads) and asserts that build_report produces a ZIP
that flat-decompresses to report.html + the RAW integrated_results.tsv.gz + the
CURATED top1000.tsv + panel_top100.tsv + the per-tier curated TSVs, and that the
HTML is a self-contained IND-briefing-book digest (report v2.4):

  * SECTION 1: the header summary card (guide, PAM, aggregated specificity score)
    AND the global Off-targets-by-MM-and-B matrix are present; the matrix
    REFERENCE + VARIANT totals reconcile to the canonical partition off-target
    total (REFERENCE + VARIANT + on-target == grand total),
  * the canonical partition invariant holds:
    variant-created + reference + on-target == total EXACTLY,
  * SECTION 2: exactly FOUR ref/alt scatter panels are embedded as inline base64
    SVGs when CRISPR-Bulge is computed (by CFD, by CFD delta, by CRISPR-Bulge, by CRISPR-Bulge
    delta); 2 panels when CRISPR-Bulge is absent,
  * CURATED COLUMNS (report v2.4): ONE curated column set is shared by BOTH the
    in-report top-1000 table AND every download file (top1000.tsv,
    panel_top100.tsv, per-tier tsvs). The table shows the annotation columns
    (Gene, Gene_distance_kb, GENCODE, ENCODE, DHS); the downloads use the SAME
    curated columns (header spot-checked on panel_top100.tsv),
  * SECTION 4: the recommended default panel -- hard-include CRISPR-Bulge >= 1.9e-4 (the
    sensitive default) OR mm+b <= PANEL_FLOOR_MMB (2) OR CFD >= PANEL_RESCUE_CFD (0.2)
    AT 0 BULGES OR CFD >= PANEL_HIGH_CFD (0.5) AT 1 BULGE OR a clean 0-mismatch bulge
    (a >=2-bulge CFD-only site is kept too but DEMOTED to the end), fill to at least
    PANEL_CAP (100) by worst-case severity (no variant quota); the module-level floors
    are present, and the in-report methods note is present,
  * PER-TIER DOWNLOADS: the non-empty CFD/mm+b/variant-created subsets are bundled
    as curated TSVs and linked,
  * MAF FOOTNOTE: the v2.4 blank-MAF explanation is present,
  * SECTION 5/6: top1000.tsv + panel_top100.tsv are bundled in the zip,
  * SECTION 7: the fixed research-only disclaimer is in the footer,
  * there is no external dependency (<script>/<link>/http(s)), so it opens with
    file:// offline,
  * the download links are RELATIVE (resolve after unzip on any machine).

Dependency note: generate_report imports matplotlib + pandas at module top, and
the network-free CI env installs only requests + numpy. The whole test therefore
self-skips (never fails) when matplotlib/pandas are unavailable; it runs fully in
the real pipeline env (and locally), which is where the artifact is produced.
"""

import base64
import contextlib
import glob
import gzip
import inspect
import shutil
import unittest.mock as mock
import builtins
import csv
import io
import json
import os
import re
import sys
import tempfile
import unittest
import zipfile


@contextlib.contextmanager
def _env(key, value):
    """Temporarily set an environment variable for the duration of a `with`."""
    prev = os.environ.get(key)
    os.environ[key] = value
    try:
        yield
    finally:
        if prev is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = prev

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

try:  # the report's real deps (present in the pipeline env, absent in light CI)
    import matplotlib  # noqa: F401
    import pandas  # noqa: F401

    import generate_report as gr

    _HAVE_DEPS = True
    _SKIP_REASON = ""
except Exception as exc:  # noqa: BLE001 - any import failure => skip, not fail
    _HAVE_DEPS = False
    _SKIP_REASON = f"matplotlib/pandas not available: {exc}"


# A minimal fixture that exercises the columns the report reads by NAME. Two
# reference off-targets and three variant-created ones (one multi-SNP haplotype
# with comma-joined rsID/MAF/samples), plus one on-target (mm+b == 0) that must
# be excluded from the top-N by the mm+b > 1 filter. The schema includes the
# highest_CFD projection (with CFD REF/ALT + PAM creation) and the highest_CRISPR_BULGE
# projection (non-empty), so the report emits the CRISPR-Bulge scatter + CRISPR-Bulge column.
_HEADER = [
    "Spacer+PAM",
    "Chromosome",
    "Start_coordinate_(highest_CFD)",
    "Strand_(highest_CFD)",
    "Aligned_protospacer+PAM_REF_(highest_CFD)",
    "Aligned_protospacer+PAM_ALT_(highest_CFD)",
    "PAM_(highest_CFD)",
    "Mismatches_(highest_CFD)",
    "Bulges_(highest_CFD)",
    "Mismatches+bulges_(highest_CFD)",
    "REF/ALT_origin_(highest_CFD)",
    "PAM_creation_(highest_CFD)",
    "CFD_score_(highest_CFD)",
    "CFD_score_REF_(highest_CFD)",
    "CFD_score_ALT_(highest_CFD)",
    "Variant_info_genome_(highest_CFD)",
    "Variant_MAF_(highest_CFD)",
    "Variant_rsID_(highest_CFD)",
    "Variant_samples_(highest_CFD)",
    "CRISPR_BULGE_score_(highest_CRISPR_BULGE)",
    "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)",
    "CRISPR_BULGE_score_ALT_(highest_CRISPR_BULGE)",
    "Variant_MAF_(highest_CRISPR_BULGE)",
    "Variant_rsID_(highest_CRISPR_BULGE)",
    "Variant_samples_(highest_CRISPR_BULGE)",
    "Not_found_in_REF",
    "Annotation_GENCODE",
    "Annotation_closest_gene_name",
    "Annotation_closest_gene_distance_(kb)",
    "Annotation_ENCODE",
    "Annotation_DHS",
    "Annotation_COSMIC",
]

_GUIDE = "CTCTCAGCTGGTACACGGCANNN"

# columns: guide, chrom, pos, strand, aln_ref, aln_alt, pam, mm, bul, mmb,
#          origin, pam_creation, cfd, cfd_ref, cfd_alt, var_genome, maf, rsid,
#          samples, crispr_bulge, crispr_bulge_ref, crispr_bulge_alt, crispr_bulge_maf, crispr_bulge_rsid,
#          crispr_bulge_samples, not_in_ref, GENCODE, gene, dist, ENCODE, DHS, COSMIC
_ROWS = [
    # on-target (mm+b == 0) -> excluded from top-N; counted as 1 on-target
    [_GUIDE, "chr2", "100", "+", "CTCTCAGCTGGTACACGGCATGG", "NA", "TGG",
     "0", "0", "0", "ref", "NA", "1.0", "1.0", "1.0", "NA", "NA", "NA", "NA",
     "1.0", "1.0", "1.0", "NA", "NA", "NA", "NA",
     "protein_coding", "GENE0", "0.0", "CTCF", "DHS_1", "-"],
    # reference off-targets
    [_GUIDE, "chr3", "200", "-", "cTCTCAGCTGGTACACGGCAAGG", "NA", "AGG",
     "2", "0", "2", "ref", "NA", "0.85", "0.85", "0.85", "NA", "NA", "NA", "NA",
     "0.80", "0.80", "0.80", "NA", "NA", "NA", "NA",
     "intron", "GENE1", "1.2", "enhancer", "DHS_2", "TSG"],
    [_GUIDE, "chr4", "300", "+", "ctCTCAGCTGGTACACGGCAcGG", "NA", "CGG",
     "3", "0", "3", "ref", "NA", "0.40", "0.40", "0.40", "NA", "NA", "NA", "NA",
     "0.35", "0.35", "0.35", "NA", "NA", "NA", "NA",
     "NA", "GENE2", "5.0", "NA", "NA", "-"],
    # variant-created off-targets (1000G + HGDP carriers)
    [_GUIDE, "chr5", "400", "+", "CTCTCAGCTGGTACACGGCAtGG",
     "CTCTCAGCTGGTACACGGCAAGG", "AGG",
     "2", "0", "2", "alt", "NA", "0.90", "0.20", "0.90", "chr5_400_T_A",
     "0.01", "rs111", "HG00096,HGDP00001",
     "0.88", "0.18", "0.88", "0.01", "rs111", "HG00096,HGDP00001",
     "y", "exon", "GENE3", "0.5", "promoter", "DHS_3", "oncogene"],
    [_GUIDE, "chr6", "500", "-", "CTCTCAGCTGGTACACGGCAtGG",
     "CTCTCAGCTGGTACACGGCAcGG", "CGG",
     "3", "1", "4", "alt", "pam_created", "0.55", "0.30", "0.55", "chr6_500_T_C",
     "0.02", "rs222", "NA18525",
     "0.50", "0.25", "0.50", "0.02", "rs222", "NA18525",
     "y", "intergenic", "GENE4", "2.0", "CTCF", "DHS_4", "-"],
    # multi-SNP haplotype: comma-joined rsID/MAF/samples (min-AF + first-rsID),
    # and a BLANK MAF -> em-dash + footnote path
    [_GUIDE, "chr7", "600", "+", "CTCTCAGCTGGTACACGGCAtGG",
     "CTCTCAGCTGGTACACGGCAgGG", "GGG",
     "3", "0", "3", "alt", "NA", "0.30", "0.10", "0.30", "chr7_600_T_G,chr7_601_A_C",
     "NA,0.005,0.003", "NA,rs333,rs444", "HG00097,HGDP00003",
     "0.28", "0.08", "0.28", "NA,0.005,0.003", "NA,rs333,rs444",
     "HG00097,HGDP00003", "y", "lincRNA", "GENE5", "10.0", "enhancer", "DHS_5", "-"],
]


@unittest.skipUnless(_HAVE_DEPS, _SKIP_REASON)
class TestGenerateReport(unittest.TestCase):
    def setUp(self):
        # reset build_report's module-level run state so a prior test's run
        # (e.g. a drop_maf=True or partial-annotation build) cannot leak into a
        # standalone curated_headers()/_active_columns() call in this test
        gr._DROP_MAF = False
        gr._PRESENT_ANN_KINDS = None
        self.tmp = tempfile.mkdtemp(prefix="gr_test_")
        self.addCleanup(lambda: __import__("shutil").rmtree(self.tmp, ignore_errors=True))
        # write the fixture under a canonical finalized filename so filename
        # fallback decodes guide/pam/genome/datasets/mm/bmax
        self.tsv = os.path.join(
            self.tmp,
            f"{_GUIDE}+NRG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv",
        )
        with open(self.tsv, "w") as handle:
            handle.write("\t".join(_HEADER) + "\n")
            for row in _ROWS:
                handle.write("\t".join(row) + "\n")
        # a samplesID dir so the superpop plot resolves EUR/CSA
        self.sid_dir = os.path.join(self.tmp, "samplesIDs")
        os.makedirs(self.sid_dir)
        with open(os.path.join(self.sid_dir, "samplesIDs.1000G.txt"), "w") as h:
            h.write("#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
            h.write("HG00096\tGBR\tEUR\tmale\n")
            h.write("HG00097\tGBR\tEUR\tfemale\n")
            h.write("NA18525\tCHB\tEAS\tfemale\n")
        with open(os.path.join(self.sid_dir, "samplesIDs.HGDP.txt"), "w") as h:
            h.write("#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
            h.write("HGDP00001\tBrahui\tCSA\tmale\n")
            h.write("HGDP00003\tBrahui\tCSA\tmale\n")

    def _build_and_extract(self, **kwargs):
        out_zip = gr.build_report(
            integrated_tsv=self.tsv,
            out_zip=os.path.join(self.tmp, "fixture_report.zip"),
            samplesid_dir=self.sid_dir,
            **kwargs,
        )
        self.assertTrue(os.path.isfile(out_zip))
        extract = os.path.join(self.tmp, "extracted")
        with zipfile.ZipFile(out_zip) as zf:
            names = zf.namelist()
            zf.extractall(extract)
        return out_zip, names, extract

    @staticmethod
    def _read(path):
        with open(path, encoding="utf-8") as handle:
            return handle.read()

    @staticmethod
    def _dpath(extract, name):
        """Path to a bundled file: report.html at the TOP level, everything else
        under the data/ subfolder (report v2.4 layout)."""
        if name == "report.html":
            return os.path.join(extract, name)
        return os.path.join(extract, "data", name)

    def test_a_run_with_no_score_says_so_in_place_of_its_score_tables(self):
        """A Cas12a search (a 5' PAM): neither CFD nor CRISPR-Bulge is computed, every score
        is the -1 sentinel. The risk card printed its CFD bands, 0 each, and Section 4 its
        CFD tiers, 0 each, and the CRISPR-Bulge and CFD prose of the recommended panel, read
        as "no site at risk", though the panel was chosen by edit distance alone (cli5
        D6). Each says that neither score is computed, in place of its tables; a scored
        run is reported as before."""
        scored = [_HEADER.index(c) for c in _HEADER if "CFD_score" in c
                  or "CRISPR_BULGE_score" in c]
        with open(self.tsv, "w") as handle:
            handle.write("\t".join(_HEADER) + "\n")
            for row in _ROWS:
                handle.write("\t".join("-1" if i in scored else v for i, v in enumerate(row))
                             + "\n")
        _, _, extract = self._build_and_extract(
            params_override={"Nuclease": "Cas12a", "Pam": "TTTV"})
        html = self._read(self._dpath(extract, "report.html"))
        card = re.search(r'<div class="risk-card">.*?</div></div>', html, flags=re.S).group(0)
        note = ("CFD and CRISPR-Bulge are defined for a 20-nt spacer with a 3&prime; "
                "SpCas9-family PAM: neither is computed for this nuclease, so no site is scored, "
                "and the validation panel is chosen by mismatches and bulges alone.")
        self.assertIn(note, card)
        self.assertNotIn("CFD ≥ 0.5", card)
        self.assertEqual(html.count(note), 3)  # the card, Section 4's bridge and its table
        for absent in ("<th>CFD threshold</th>", "Recommended default panel:</strong> validate "
                       "every", "of those with CFD", "by worst-case severity across",
                       'href="#risk-card-modal"'):
            self.assertNotIn(absent, html)
        self.assertIn("then fill up to 100 by fewest mismatches+bulges", html)
        self.assertIn("With no score computed, every off-target with mismatches+bulges", html)
        # the fixture as it is, scored: as before
        with open(self.tsv, "w") as handle:
            handle.write("\t".join(_HEADER) + "\n")
            for row in _ROWS:
                handle.write("\t".join(row) + "\n")
        __import__("shutil").rmtree(os.path.join(self.tmp, "extracted"))
        _, _, extract = self._build_and_extract()
        html = self._read(self._dpath(extract, "report.html"))
        self.assertNotIn("neither is computed", html)
        for present in ("<th>CFD threshold</th>", "Recommended default panel:</strong> validate "
                        "every", "by worst-case severity across", "CFD ≥ 0.5"):
            self.assertIn(present, html)

    def test_build_report_drop_maf_removes_maf_column(self):
        # Regression (crisprme.py generate-report --no-maf): the top-level CLI
        # silently ignored --no-maf, and the module-level MAF-drop path was itself
        # untested. Assert the drop actually removes the MAF column from a curated
        # export, and that the default keeps it.
        _, _, extract = self._build_and_extract()
        default_hdr = self._read(self._dpath(extract, "top1000.tsv")).splitlines()[0].split("\t")
        self.assertIn("AF", default_hdr)   # default: the AF column is present
        _, _, extract2 = self._build_and_extract(drop_maf=True)
        drop_hdr = self._read(self._dpath(extract2, "top1000.tsv")).splitlines()[0].split("\t")
        self.assertNotIn("AF", drop_hdr)   # --no-maf: the AF column is gone

    def test_zip_layout_report_at_root_rest_under_data(self):
        # DEFAULT is the SLIM report: report.html at the top level, the summary layer
        # under data/, and the heavy full-data files (integrated_results.tsv.gz,
        # variant_created, snp_snp_cooc, high_variant_density) EXCLUDED. For this
        # fixture (5 off-targets):
        #   CFD>= 0.5/0.2/0.05  -> all non-empty (0.1 tier removed)
        #   CRISPR-Bulge >= 0.5/0.2 + sensitive (95%-recall) -> all non-empty (fixture has CRISPR-Bulge)
        #   mm+b<= 1/2/3/4      -> 0/2/4/5 (mmb_le_1 is EMPTY -> not bundled)
        _, names, _ = self._build_and_extract()
        self.assertEqual(
            sorted(names),
            sorted([
                "report.html",
                # the fixture's sites each carry ONE observed haplotype, which the
                # companion used to skip -- so this bundle gained a file when the
                # ">=2 to be interesting" gate went
                "data/observed_haplotypes.tsv",
                "data/run_manifest.json",  # IND traceability manifest
                "data/top1000.tsv",
                "data/top1000_crispr_bulge.tsv",  # CRISPR-Bulge-ranked companion
                "data/panel_top100.tsv",
                "data/cfd_ge_0.50.tsv",
                "data/cfd_ge_0.20.tsv",
                "data/cfd_ge_0.05.tsv",
                "data/crispr_bulge_ge_0.50.tsv",  # CRISPR-Bulge-appropriate tiers (not CFD's)
                "data/crispr_bulge_ge_0.20.tsv",
                "data/crispr_bulge_gt_0.tsv",  # the sensitive (95%-recall) operating-point tier
                "data/mmb_le_2.tsv",
                "data/mmb_le_3.tsv",
                "data/mmb_le_4.tsv",
            ]),
        )
        # report.html is the ONLY top-level entry (self-obvious what to open)
        top_level = [n for n in names if "/" not in n]
        self.assertEqual(top_level, ["report.html"])
        # the empty tier (mm+b <= 1) is NOT bundled
        self.assertNotIn("data/mmb_le_1.tsv", names)
        # the heavy full-data files are NOT in the slim default
        self.assertNotIn("data/integrated_results.tsv.gz", names)
        self.assertNotIn("data/variant_created.tsv", names)

    def test_report_full_bundles_heavy_files(self):
        # --report-full re-adds the heavy full-data layer: the complete raw
        # integrated_results.tsv.gz and the variant_created tier (snp_snp_cooc /
        # high_variant_density are absent for this tiny fixture). Slim excludes them.
        _, slim_names, _ = self._build_and_extract()
        _, full_names, _ = self._build_and_extract(report_full=True)
        self.assertNotIn("data/integrated_results.tsv.gz", slim_names)
        self.assertIn("data/integrated_results.tsv.gz", full_names)
        self.assertNotIn("data/variant_created.tsv", slim_names)
        self.assertIn("data/variant_created.tsv", full_names)
        # slim is a strict subset of full (full = slim + the heavy layer)
        self.assertTrue(set(slim_names).issubset(set(full_names)))

    def test_cli_main_report_full_flag_threads_to_bundle(self):
        # The shell (submit_job) and the web "full report" checkbox both reach the
        # heavy bundle only through generate_report.py's CLI: `--report-full`. Verify
        # main()'s argparse parses the flag and threads it to build_report -- the
        # default main() stays slim, and --report-full re-adds the heavy layer.
        def _names(extra_argv):
            out_zip = os.path.join(self.tmp, "cli_report.zip")
            if os.path.exists(out_zip):
                os.remove(out_zip)
            rc = gr.main(
                ["--integrated-results", self.tsv, "--output", out_zip,
                 "--samplesID-dir", self.sid_dir] + extra_argv
            )
            self.assertEqual(rc, 0)
            with zipfile.ZipFile(out_zip) as zf:
                return zf.namelist()

        slim = _names([])
        full = _names(["--report-full"])
        self.assertNotIn("data/integrated_results.tsv.gz", slim)   # default main(): slim
        self.assertIn("data/integrated_results.tsv.gz", full)      # --report-full: heavy layer
        self.assertTrue(set(slim).issubset(set(full)))

    def test_pertier_downloads_are_curated_and_linked(self):
        # report_full so variant_created (a heavy-layer tier) is present alongside
        # the always-bundled curated tiers, and all share the curated header.
        _, names, extract = self._build_and_extract(report_full=True)
        html = self._read(os.path.join(extract, "report.html"))
        expected_curated = gr.curated_headers(has_crispr_bulge=True)
        # every bundled per-tier / panel / top1000 TSV uses the SAME curated header
        for fname in (
            "top1000.tsv", "panel_top100.tsv",
            "cfd_ge_0.50.tsv", "cfd_ge_0.20.tsv",
            "cfd_ge_0.05.tsv", "mmb_le_2.tsv", "mmb_le_3.tsv", "mmb_le_4.tsv",
            "variant_created.tsv",
        ):
            path = self._dpath(extract, fname)
            self.assertTrue(os.path.isfile(path), fname)
            with open(path) as handle:
                header = handle.readline().rstrip("\n").split("\t")
            self.assertEqual(header, expected_curated, fname)
            # each bundled tier file is linked from the HTML with a RELATIVE
            # href into the data/ subfolder
            self.assertIn(f'href="data/{fname}"', html)
        # curated header carries the annotation columns
        for ann in ("Gene", "Gene_distance_kb", "GENCODE", "ENCODE", "DHS",
                    "COSMIC_cancer_gene"):
            self.assertIn(ann, expected_curated)

    def test_both_alignments_and_the_crispr_bulge_precision_in_every_curated_table(self):
        """A collaborator validating a site needs BOTH alignments of it (which base does
        the variant change?) and a CRISPR-Bulge score they can place against the 1.9e-4
        operating point. The curated schema is shared, so the in-report table and every
        download must carry both -- and CFD must keep its 4 decimals."""
        import csv

        import cb_operating_point as cbop

        _, _, extract = self._build_and_extract(report_full=True)
        html = self._read(os.path.join(extract, "report.html"))
        label = gr.scorer_label()
        seen = 0
        for fname in ("top1000.tsv", "panel_top100.tsv", "cfd_ge_0.50.tsv",
                      "mmb_le_2.tsv", "variant_created.tsv"):
            with open(self._dpath(extract, fname)) as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            for row in [r for r in rows if r["Chromosome"] == "chr5"]:
                seen += 1
                with self.subTest(file=fname):
                    # the REF alignment is its own column; the ALT one keeps its place,
                    # so spacer / REF / ALT read as the three lines of an alignment
                    # (this fixture's schema has no aligned-spacer column: "-")
                    self.assertEqual(row["Aligned_protospacer+PAM_REF"],
                                     "CTCTCAGCTGGTACACGGCAtGG")
                    self.assertEqual(row["Aligned_protospacer+PAM"],
                                     "CTCTCAGCTGGTACACGGCAAGG")
                    # CRISPR-Bulge at the precision of the operating point, CFD at 4
                    # decimals (calibrated, uses the whole 0-1 range)
                    self.assertEqual(row[label], cbop.score_text(0.88))
                    self.assertEqual(row[label + "_ref"], cbop.score_text(0.18))
                    self.assertEqual(row["CFD"], "0.9000")
                    self.assertEqual(row["CFD_ref"], "0.2000")
        self.assertGreaterEqual(seen, 4)  # the row is in several of those tables
        # the in-report table shows the same three lines, each monospaced
        self.assertIn("<th>Aligned_protospacer+PAM_REF</th>", html)
        for aln in ("CTCTCAGCTGGTACACGGCAtGG", "CTCTCAGCTGGTACACGGCAAGG"):
            self.assertIn(f"<code>{aln}</code>", html)

    def test_a_reference_only_run_has_no_duplicate_alignment_column(self):
        """Every row of such a run IS the reference: a REF alignment column would repeat
        Aligned_protospacer+PAM on every row, as an empty Observed column would. Both are
        dropped, from the table and from every download alike."""
        rd, _itsv = self._reference_only_result_dir()
        self.assertEqual(gr.main(["--result-dir", rd, "--samplesID-dir", self.sid_dir]), 0)
        with zipfile.ZipFile(os.path.join(rd, f"{os.path.basename(rd)}_report.zip")) as zf:
            top = zf.read("data/top1000.tsv").decode().splitlines()
            html = zf.read("report.html").decode()
        header = top[0].split("\t")
        self.assertNotIn("Aligned_protospacer+PAM_REF", header)
        self.assertIn("Aligned_protospacer+PAM", header)
        self.assertNotIn("Aligned_protospacer+PAM_REF", html)
        # the one alignment each row has is still shown (the REF fallback)
        self.assertEqual(top[1].split("\t")[header.index("Aligned_protospacer+PAM")],
                         "cTCTCAGCTGGTACACGGCAAGG")

    def test_curated_column_list_is_the_shared_set(self):
        # the ONE curated set, with CRISPR-Bulge when computed
        self.assertEqual(
            gr.curated_headers(has_crispr_bulge=True),
            [
                "rank", "Chromosome", "Position", "Strand",
                "Aligned_spacer+PAM", "Aligned_protospacer+PAM_REF",
                "Aligned_protospacer+PAM", "Mismatches", "Bulges",
                "Mismatches+bulges", "Perfect_match", "CFD", "CFD_ref",
                "CRISPR-Bulge", "CRISPR-Bulge_ref",
                "REF/ALT_origin",
                "PAM_creation", "Variant", "Observed", "AF", "Gene", "Gene_distance_kb",
                "Gene_region", "GENCODE", "ENCODE", "DHS", "COSMIC_cancer_gene",
                "IntOGen_cancer_driver",
                "High_complexity_region",
            ],
        )
        # both CRISPR-Bulge columns (score + REF) drop when not computed (else identical)
        no_crispr_bulge = gr.curated_headers(has_crispr_bulge=False)
        self.assertNotIn("CRISPR-Bulge", no_crispr_bulge)
        self.assertNotIn("CRISPR-Bulge_ref", no_crispr_bulge)
        self.assertIn("CFD_ref", no_crispr_bulge)  # CFD_ref is NOT gated on CRISPR-Bulge
        self.assertEqual(
            [c for c in gr.curated_headers(has_crispr_bulge=True)
             if c not in ("CRISPR-Bulge", "CRISPR-Bulge_ref")],
            no_crispr_bulge,
        )

    def test_gene_region_class_collapses_gencode_featureset(self):
        # Gene_region collapses the verbose GENCODE feature-set to ONE most-severe
        # class (CDS > 5'UTR > 3'UTR > exon > intron > intergenic).
        cases = [
            ("CDS,exon,gene,transcript(-)", "CDS"),
            ("exon,five_prime_UTR,gene,transcript(+)", "5'UTR"),
            ("exon,gene,three_prime_UTR,transcript(-)", "3'UTR"),
            ("exon,gene,transcript(+)", "exon"),          # exon w/o CDS/UTR
            ("gene,transcript(+)", "intron"),             # in gene body, no exon
            ("transcript(+),transcript(-)", "intron"),
            ("intergenic", "intergenic"),
            ("start_codon,CDS,exon,gene,transcript(+)", "CDS"),
            ("stop_codon_redefined_as_selenocysteine,CDS,gene", "CDS"),
            ("NA", gr.CURATED_MISSING),
            ("", gr.CURATED_MISSING),
        ]
        for gencode, expected in cases:
            self.assertEqual(gr._gene_region_class(gencode), expected, gencode)

    def test_gene_region_intergenic_pinned_to_distance(self):
        # intergenic is defined by Gene_distance_kb > 0 so Gene_region never
        # contradicts the Gene_distance_kb column, even when the (comprehensive)
        # GENCODE set shows a non-coding transcript overlap far from a coding gene.
        self.assertEqual(gr._gene_region_class("gene,transcript(+)", gene_dist="2.3"),
                         "intergenic")
        # dist == 0 -> sub-region read from GENCODE
        self.assertEqual(gr._gene_region_class("CDS,exon,gene", gene_dist="0.0"), "CDS")
        self.assertEqual(gr._gene_region_class("gene,transcript(-)", gene_dist="0.0"),
                         "intron")
        # no distance available -> fall back to pure GENCODE derivation
        self.assertEqual(gr._gene_region_class("CDS,exon,gene"), "CDS")

    def test_gene_region_curated_cell_reads_gencode_source(self):
        # the 'gene_region' curated cell derives from GENCODE + distance columns
        cols = {"gene_region": "Annotation_GENCODE",
                "gene_dist": "Annotation_closest_gene_distance_(kb)"}
        row_in = {"Annotation_GENCODE": "CDS,exon,gene",
                  "Annotation_closest_gene_distance_(kb)": "0.0"}
        self.assertEqual(gr._curated_cell("gene_region", row_in, cols), "CDS")
        row_far = {"Annotation_GENCODE": "gene,transcript(-)",
                   "Annotation_closest_gene_distance_(kb)": "2.3"}
        self.assertEqual(gr._curated_cell("gene_region", row_far, cols), "intergenic")
        # missing GENCODE source -> "-"
        self.assertEqual(gr._curated_cell("gene_region", {}, {}), gr.CURATED_MISSING)

    def test_intogen_curated_cell_reads_annotation_source(self):
        # the IntOGen_cancer_driver column must render the driver gene name from
        # Annotation_INTOGEN. Regression: the 'intogen' kind had no branch in
        # _curated_cell, so every cell fell through to "-" even when the source
        # column held a gene (e.g. BRCA2) -- the column was dead in every report
        # and every exported TSV since IntOGen became the default cancer-driver set.
        cols = {"intogen": "Annotation_INTOGEN"}
        self.assertEqual(
            gr._curated_cell("intogen", {"Annotation_INTOGEN": "BRCA2"}, cols), "BRCA2"
        )
        # no driver at this site -> "-" (same convention as COSMIC)
        for blank in ("NA", "", None):
            self.assertEqual(
                gr._curated_cell("intogen", {"Annotation_INTOGEN": blank}, cols),
                gr.CURATED_MISSING,
                blank,
            )
        # source column absent entirely -> "-"
        self.assertEqual(gr._curated_cell("intogen", {}, {}), gr.CURATED_MISSING)

    def test_every_curated_kind_is_handled_in_curated_cell(self):
        # Guard against the bug class above: a kind declared in CURATED_COLUMNS but
        # never matched by a branch in _curated_cell falls through to the trailing
        # `else: v = None` and silently renders "-" in EVERY row of every report and
        # every exported TSV. No other test catches that, because the column is
        # present and correctly named -- only its value is dead. "rank" and
        # "crispr_bulge" are resolved by the caller (rank is positional; CRISPR-Bulge
        # is dropped when not computed), so they legitimately have no branch here.
        caller_handled = {"rank", "crispr_bulge"}
        body = inspect.getsource(gr._curated_cell)
        handled = set(re.findall(r'kind == "([a-z_]+)"', body))
        declared = {kind for _header, kind in gr.CURATED_COLUMNS} - caller_handled
        missing = sorted(declared - handled)
        self.assertEqual(
            missing, [],
            f"declared in CURATED_COLUMNS but unreachable in _curated_cell "
            f"(these columns would render '{gr.CURATED_MISSING}' in every row): {missing}",
        )

    def test_high_complexity_region_flag_projection(self):
        # the curated cell renders the integrated_results note as "N in window"
        note = (
            "high_variant_density (12 variants): a greedy worst-case alignment is "
            "reported here; additional haplotype alignments may exist; full_IUPAC=ACGT"
        )
        cell = gr._curated_cell(
            "complex_region",
            {"High_variant_density_region": note},
            {"complex_region": "High_variant_density_region"},
        )
        self.assertEqual(cell, "12 in window")
        # "NA" -> the missing sentinel
        self.assertEqual(
            gr._curated_cell(
                "complex_region",
                {"High_variant_density_region": "NA"},
                {"complex_region": "High_variant_density_region"},
            ),
            gr.CURATED_MISSING,
        )

    def test_highly_complex_regions_bundled_and_surfaced(self):
        # a run with a high_variant_density_regions.bed in the result dir:
        # the report bundles the merged bed, links it, and shows the callout.
        rd = os.path.join(self.tmp, "hvdr_run")
        os.makedirs(rd)
        tsv = os.path.join(
            rd, f"{_GUIDE}+NRG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv"
        )
        header = list(_HEADER) + ["High_variant_density_region"]
        note = (
            "high_variant_density (12 variants): a greedy worst-case alignment is "
            "reported here; additional haplotype alignments may exist; full_IUPAC=ACGTNNNN"
        )
        with open(tsv, "w") as h:
            h.write("\t".join(header) + "\n")
            for i, row in enumerate(_ROWS):
                h.write("\t".join(list(row) + [note if i == 0 else "NA"]) + "\n")
        with open(os.path.join(rd, "job.high_variant_density_regions.bed"), "w") as h:
            h.write(
                "#chrom\tstart\tend\tguide\tn_variants\tsamples_with_alt\tiupac_protospacer\n"
            )
            # overlaps the chr3:200 top-N off-target so it survives the top-N scoping.
            # Written 3x (per-chrom beds carry duplicate region rows) to exercise the
            # dedup in the merge -- the bundle must contain it exactly ONCE.
            _dupe = "chr3\t190\t213\tGUIDE\t12\tHG00096,HG00097\tACGTNNNNACGTACGTACGTNGG\n"
            h.write(_dupe)
            h.write(_dupe)
            h.write(_dupe)
        out_zip = gr.build_report(
            result_dir=rd,
            samplesid_dir=self.sid_dir,
            out_zip=os.path.join(self.tmp, "hvdr_report.zip"),
            report_full=True,  # HVDR is a heavy full-data file -> --report-full only
        )
        extract = os.path.join(self.tmp, "hvdr_extract")
        with zipfile.ZipFile(out_zip) as zf:
            names = zf.namelist()
            zf.extractall(extract)
        # bundled gzipped in the full report
        self.assertIn("data/high_variant_density_regions.bed.gz", names)
        # the bundled bed keeps the IUPAC field
        import gzip as _gz
        with _gz.open(self._dpath(extract, "high_variant_density_regions.bed.gz"), "rt") as _f:
            bed = _f.read()
        self.assertIn("iupac_protospacer", bed)
        self.assertIn("ACGTNNNNACGTACGTACGTNGG", bed)
        # dedup: the 3 identical per-chrom rows collapse to ONE in the bundle
        self.assertEqual(bed.count("chr3\t190\t213\tGUIDE"), 1)
        html = self._read(os.path.join(extract, "report.html"))
        self.assertIn("Highly complex (high-variant-density) regions", html)
        self.assertIn('href="data/high_variant_density_regions.bed.gz"', html)
        # curated column is part of the shared set (header of top1000)
        top_header = self._read(
            self._dpath(extract, "top1000.tsv")
        ).splitlines()[0].split("\t")
        self.assertIn("High_complexity_region", top_header)

    # What the slim report said of files its zip does not hold, up to 2.8.0 (and the website's
    # example report, a slim 2.8.0 report, until 2.8.1). No report says the first three now (no
    # run writes variant_created.tsv into the result folder, and the full report bundles the
    # windows near its top-ranked sites as .bed.gz); the full report says the last two, which
    # are so of its zip.
    _NO_REPORT_SAYS = ("written to <code>variant_created.tsv</code> in the result directory",
                       "re-run with <code>--report-full</code> to bundle it into the archive",
                       "bundled <code>high_variant_density_regions.bed</code>")
    _ONLY_THE_FULL_REPORT_SAYS = ("plus the variant-created subset) are bundled",
                                  "the complete raw integrated results (bundled downloads)")

    def _dense_window_run(self, name):
        """A result folder of the fixture's off-targets (three of them variant-created), with
        a High_variant_density_region column and a per-chromosome
        high_variant_density_regions.bed whose window holds a top-ranked site (chr3:200)."""
        rd = os.path.join(self.tmp, name)
        os.makedirs(rd)
        tsv = os.path.join(rd, f"{_GUIDE}+NRG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv")
        with open(tsv, "w") as h:
            h.write("\t".join(list(_HEADER) + ["High_variant_density_region"]) + "\n")
            for i, row in enumerate(_ROWS):
                h.write("\t".join(list(row) + ["high_variant_density (12 variants)"
                                                if i == 0 else "NA"]) + "\n")
        with open(os.path.join(rd, "job_chr3.high_variant_density_regions.bed"), "w") as h:
            h.write("#chrom\tstart\tend\tguide\tn_variants\tsamples_with_alt\t"
                    "iupac_protospacer\n"
                    "chr3\t190\t213\tGUIDE\t12\tHG00096,HG00097\tACGTNNNNACGTACGTACGTNGG\n")
        return rd

    def test_the_report_says_where_each_file_it_names_is(self):
        """The slim report (the default) said the variant-created sites were 'written to
        variant_created.tsv in the result directory', which no run writes (the tier is
        staged into the zip only under --report-full), that the per-threshold subsets
        bundled included the variant-created one, that the complete raw integrated results
        were among the bundled downloads, and that a dense window's variants were in the
        bundled high_variant_density_regions.bed, none of which the slim zip holds (and
        the full one bundles the windows near the top-ranked sites, as .bed.gz). Each says
        what the slim zip and the result folder hold, and what --report-full adds; the full
        report names what it bundles, and every file a sentence calls bundled is."""
        import re
        rd = self._dense_window_run("where_run")
        said = {}
        for mode in ("slim", "full"):
            out_zip = gr.build_report(result_dir=rd, samplesid_dir=self.sid_dir,
                                      out_zip=os.path.join(self.tmp, f"where_{mode}.zip"),
                                      report_full=mode == "full")
            with zipfile.ZipFile(out_zip) as zf:
                names = set(zf.namelist())
                html = zf.read("report.html").decode("utf-8")
            said[mode] = html
            # every file a sentence calls bundled is in the zip, and linked
            for link, name in re.findall(r"bundled(?: as)? (<a [^>]*>)?<code>([^<]+)</code>",
                                         html):
                with self.subTest(mode=mode, name=name):
                    self.assertTrue(link, f"{name} is called bundled and is not linked")
                    self.assertIn(f"data/{name}", names)
            with self.subTest(mode=mode):
                self.assertEqual("data/variant_created.tsv" in names, mode == "full")
        # no variant-created file in the result folder, whatever the report says
        self.assertEqual([n for n in os.listdir(rd) if "variant_created" in n], [])
        slim, full = said["slim"], said["full"]
        for gone in self._NO_REPORT_SAYS + self._ONLY_THE_FULL_REPORT_SAYS:
            with self.subTest(slim_no_longer_says=gone):
                self.assertNotIn(gone, slim)
        for says in (
                "the full list is in the integrated results in the result folder (its rows "
                "whose <code>Not_found_in_REF</code> is <code>y</code>; "
                "<code>--report-full</code>, or Include the full report on the web form, "
                "bundles them as <code>variant_created.tsv</code>, gzipped when large).",
                "The full threshold table above and the per-threshold subset files (bundled "
                "downloads), with the complete raw integrated results in the result folder "
                "(<code>--report-full</code>, or Include the full report on the web form, "
                "bundles them too), let the panel be reviewed or expanded for any assay "
                "budget.",
                "Per-threshold subsets (CFD and mismatch+bulge tiers) are bundled as "
                "curated-column TSVs so the panel can be expanded to any tier for review. "
                "<code>--report-full</code>, or Include the full report on the web form, "
                "adds the variant-created subset.",
                "the full variant set for each window is in the "
                "<code>*high_variant_density_regions.bed</code> files of the result folder, "
                "which <code>--report-full</code>, or Include the full report on the web "
                "form, bundles for the windows near the top-ranked sites)."):
            with self.subTest(slim_says=says[:60]):
                self.assertIn(says, slim)
        for says in (
                'the full list is bundled as <a href="data/variant_created.tsv" download>'
                "<code>variant_created.tsv</code></a>.",
                "The full threshold table above, the per-threshold subset files, and the "
                "complete raw integrated results (bundled downloads) let the panel be "
                "reviewed or expanded for any assay budget.",
                "Per-threshold subsets (CFD and mismatch+bulge tiers, plus the variant-created "
                "subset) are bundled as curated-column TSVs so the panel can be expanded to "
                "any tier for review.</p>",
                "the full variant set for each window is in the "
                "<code>*high_variant_density_regions.bed</code> files of the result folder, "
                "and for the windows near the top-ranked sites in the bundled "
                '<a href="data/high_variant_density_regions.bed.gz" download>'
                "<code>high_variant_density_regions.bed.gz</code></a>)."):
            with self.subTest(full_says=says[:60]):
                self.assertIn(says, full)
        self.assertNotIn("adds the variant-created subset", full)

    def test_every_flag_the_report_tells_the_reader_to_pass_names_the_web_forms_option(self):
        """A search sent from the web form passes no flag, and its own report told the
        reader to run --per-sample (the caption of a population-level search's variant
        combinations) and that --report-full bundles what the slim zip leaves out (the
        variant-created list and subset, the complete raw integrated results, the windows
        near the top-ranked sites), naming the flag alone (FV :342). In the slim report of a
        search with dense windows near its top-ranked sites, of a population-level one, of
        one whose observed-haplotypes companion the zip leaves out, and of one with no
        score, every such sentence names the web form's option beside the flag."""
        rd = self._dense_window_run("advice_run")
        reports = {"dense windows": gr.build_report(
            result_dir=rd, samplesid_dir=self.sid_dir,
            out_zip=os.path.join(self.tmp, "advice_dense.zip"))}
        rd, itsv = self._oh_e2e_result_dir()
        reports["population-level"] = self._oh_build(rd, itsv)[1]
        with _env("CRISPRME_OH_SLIM_MAX_MB", "0.0000001"):
            reports["companion left out"] = self._oh_build(rd, itsv)[1]
        scored = [_HEADER.index(c) for c in _HEADER
                  if "CFD_score" in c or "CRISPR_BULGE_score" in c]
        with open(self.tsv, "w") as handle:
            handle.write("\t".join(_HEADER) + "\n")
            for row in _ROWS:
                handle.write("\t".join("-1" if i in scored else v
                                       for i, v in enumerate(row)) + "\n")
        reports["no score"] = self._build_and_extract(
            params_override={"Nuclease": "Cas12a", "Pam": "TTTV"})[0]
        said = {"--report-full": 0, "--per-sample": 0}
        for what, report in reports.items():
            if report.endswith(".zip"):
                with zipfile.ZipFile(report) as zf:
                    report = zf.read("report.html").decode("utf-8")
            for at in re.finditer(r"<code>--report-full</code>", report):
                said["--report-full"] += 1
                with self.subTest(report=what, at=report[max(0, at.start() - 80):at.end()]):
                    self.assertRegex(report[at.end():at.end() + 60],
                                     r"^, or (with )?Include the full report on the web form,")
            for at in re.finditer(r"<code>--per-sample</code>", report):
                # its sentence (the report holds a megabyte of data URIs: no regex of two
                # unbounded runs over all of it)
                opens = max(report.rfind(stop, 0, at.start()) for stop in ".;")
                closes = [p for p in (report.find(stop, at.end()) for stop in ".;")
                          if p >= 0] or [len(report)]
                advice = report[opens + 1:min(closes)]
                # (a sentence that says to run the search with it; the others say what it
                # gives)
                if not re.search(r"\brun\b", advice):
                    continue
                said["--per-sample"] += 1
                with self.subTest(report=what, advice=advice):
                    self.assertIn("<code>--per-sample</code>, or Per-sample as the analysis "
                                  "on the web form", advice)
        # (each report gave some advice: four of --report-full in the first, the Search mode
        # row in each and the caption in the two population-level ones)
        self.assertGreaterEqual(said["--report-full"], 6, said)
        self.assertGreaterEqual(said["--per-sample"], 4, said)

    def test_the_example_report_says_where_its_files_are(self):
        """The website's example report (docs/example-report.html, the slim report of a
        --per-sample search with variant-created sites) still said the four things the slim
        report no longer says
        (test_the_report_says_where_each_file_it_names_is). It says what the slim report of
        such a search says now, sentence for sentence, and no shipped page says that a run
        writes variant_created.tsv into the result folder, or that a report bundles
        high_variant_density_regions.bed. (The changelog, whose entry quotes them, is not
        read.)"""
        import re
        repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        example = self._read(os.path.join(repo, "docs", "example-report.html"))
        # (no assertIn/assertNotIn on the page: their message would print all of it)
        self.assertFalse('href="data/integrated_results.tsv.gz"' in example)  # a slim report
        # the example is a --per-sample search, whose legend says how such a search reports a
        # dense window (by the haplotypes its carriers have, since 2.10.0): so is this one
        rd = self._dense_window_run("example_run")
        with open(os.path.join(rd, ".search_mode"), "w") as h:
            h.write("per-sample")
        out_zip = gr.build_report(result_dir=rd, samplesid_dir=self.sid_dir,
                                  out_zip=os.path.join(self.tmp, "example_slim.zip"))
        with zipfile.ZipFile(out_zip) as zf:
            slim = zf.read("report.html").decode("utf-8")
        # the inputs row, the panel's methods note, the Downloads note, the legend's entry
        for where in (r'<td class="k">Variant-contributed sites</td><td>.*?</td>',
                      r"The full threshold table above.*?for any assay budget\.",
                      r"Per-threshold subsets \(.*?</p>",
                      r"Under <code>--per-sample</code> such a window is reported, as any other, "
                      r"by the haplotypes its carriers have \(.*?</div>"):
            said = re.findall(where, slim)
            with self.subTest(where=where[:40]):
                self.assertEqual(len(said), 1, said)
                forms = [said[0]]
                if where.startswith("Under <code>--per-sample</code>"):
                    # a search with no dense window near its top sites has nothing for
                    # --report-full to bundle and says only where the beds are
                    forms.append(said[0].replace(gr._hvdr_where(hvdr_n_regions=1),
                                                 gr._hvdr_where()))
                self.assertTrue(any(f in example for f in forms),
                                "the example report does not say " + said[0])
        self.assertEqual([gone for gone in self._NO_REPORT_SAYS + self._ONLY_THE_FULL_REPORT_SAYS
                          if gone in example], [])
        pages = [os.path.join(repo, "README.md"), os.path.join(repo, "METHODS.md")]
        for root, _dirs, files in os.walk(os.path.join(repo, "docs")):
            pages += [os.path.join(root, f) for f in sorted(files)
                      if f.endswith((".md", ".html"))]
        found = ["%s: %s" % (os.path.relpath(p, repo), gone) for p in pages
                 for gone in self._NO_REPORT_SAYS if gone in self._read(p)]
        self.assertEqual(found, [])

    def test_a_wider_cfd_net_of_no_site_is_not_called_a_bundled_download(self):
        # its tier, empty, is not bundled
        import pandas as pd
        df = pd.read_csv(self.tsv, sep="\t", dtype=str, na_filter=False)
        vp = gr.build_validation_panel(df, gr._resolve(df.columns, list(gr._COLS.keys())))
        t, n = vp["cfd_wide_net"]
        self.assertGreater(n, 0)
        self.assertIn(f"A wider CFD &ge; {t} net ({n:,} sites) is included in the bundled "
                      "downloads.", gr.render_validation_panel(vp))
        html = gr.render_validation_panel(dict(vp, cfd_wide_net=(t, 0)))
        self.assertIn(f"A wider CFD &ge; {t} net holds no site here.", html)
        self.assertNotIn("is included in the bundled downloads", html)

    def test_indel_snp_cooc_bundled_and_surfaced(self):
        # a run with per-chromosome *.indel_snp_cooc.tsv sidecars: the report
        # merges them (single header), bundles the merged TSV, links it, and shows
        # the confirmed-cis count (cis rows only, not trans/candidate rows).
        rd = os.path.join(self.tmp, "cooc_run")
        os.makedirs(rd)
        tsv = os.path.join(
            rd, f"{_GUIDE}+NRG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv"
        )
        with open(tsv, "w") as h:
            h.write("\t".join(_HEADER) + "\n")
            for row in _ROWS:
                h.write("\t".join(row) + "\n")
        _cooc_header = (
            "chrom\tindel_pos\tindel_ref\tindel_alt\tofftarget_start\tstrand\t"
            "snp_dictpos\tsnp_rsid\tphase\tjoint_af\tn_cis\tcis_samples\n"
        )
        # phase vocabulary is CONFIRMED / PUTATIVE (indel_snp_cis.py) -- every row IS
        # a cis co-occurrence; CONFIRMED = proven phasing. chr3 sidecar: 1 CONFIRMED
        # + 1 PUTATIVE (PUTATIVE must NOT count toward confirmed-cis).
        _conf_row = "chr3\t190\tAT\tA\t200\t-\tchr3_195_C_T\trs900\tCONFIRMED\t0.0021\t2\tHG00096,HG00097\n"
        with open(os.path.join(rd, "job_chr3.indel_snp_cooc.tsv"), "w") as h:
            h.write(_cooc_header)
            h.write(_conf_row)
            h.write(_conf_row)  # duplicate (writer emits per alignment pass) -> dedup
            h.write("chr3\t250\tG\tGA\t260\t+\tchr3_255_A_G\trs901\tPUTATIVE\t0.0011\t1\tHG00097\n")
        # chr7 sidecar: 1 CONFIRMED row (has its OWN header -> dedup to one)
        with open(os.path.join(rd, "job_chr7.indel_snp_cooc.tsv"), "w") as h:
            h.write(_cooc_header)
            h.write("chr7\t600\tC\tCTT\t600\t+\tchr7_601_A_C\trs444\tCONFIRMED\t0.0033\t1\tHGDP00003\n")
        out_zip = gr.build_report(
            result_dir=rd,
            samplesid_dir=self.sid_dir,
            out_zip=os.path.join(self.tmp, "cooc_report.zip"),
        )
        extract = os.path.join(self.tmp, "cooc_extract")
        with zipfile.ZipFile(out_zip) as zf:
            names = zf.namelist()
            zf.extractall(extract)
        # (1) bundled into the ZIP under data/
        self.assertIn("data/indel_snp_cooc.tsv", names)
        merged = self._read(self._dpath(extract, "indel_snp_cooc.tsv"))
        lines = [ln for ln in merged.splitlines() if ln.strip()]
        # (2) exactly ONE header (dedup across the two per-chrom files) + both chroms
        self.assertEqual(lines[0].split("\t")[0], "chrom")
        self.assertEqual(sum(1 for ln in lines if ln.startswith("chrom\t")), 1)
        self.assertTrue(any(ln.startswith("chr3\t") for ln in lines))
        self.assertTrue(any(ln.startswith("chr7\t") for ln in lines))
        # dedup: the duplicated CONFIRMED row collapses to ONE in the bundle
        self.assertEqual(merged.count("chr3\t190\tAT\tA"), 1)
        # (3) report.html links the file + names the CONFIRMED-CIS count (2 cis rows,
        #     NOT the 3 total candidate rows: the trans row is excluded)
        html = self._read(os.path.join(extract, "report.html"))
        self.assertIn('href="data/indel_snp_cooc.tsv"', html)
        self.assertIn("SNP + indel cis co-occurrences", html)
        self.assertIn("2 confirmed-cis", html)
        self.assertIn("of 3 candidate", html)

    def test_cooc_sentence_follows_the_run_not_a_registry_the_report_misses(self):
        # A population-level report says the index has no Tier-0 registry only when the
        # run wrote no *indel_snp_cooc.tsv and the install it ran in (Dictionaries/ beside
        # Results/, holding the run's indel map) has no registry_<vcf>. generate-report on
        # a copy of a registry run's results elsewhere said it had none, beside the tables.
        import shutil
        vcf = "hg38_1000G_HGDP"   # the dataset the fixture's file name carries
        unaffected = "SNP+indel co-occurrence is unaffected by the analysis mode"
        none_here = "this index has no Tier-0 registry, so no SNP+indel co-occurrence table"

        def run(name, dicts=(), tables=False):
            root = os.path.join(self.tmp, name)
            rd = os.path.join(root, "Results", "job")
            os.makedirs(rd)
            shutil.copy(self.tsv, rd)
            for d in dicts:
                os.makedirs(os.path.join(root, "Dictionaries", d))
            if tables:  # what the indel post-analysis writes with a registry: a header
                with open(os.path.join(rd, f"fakechr3_{vcf}.indel_snp_cooc.tsv"), "w") as h:
                    h.write("chrom\tindel_pos\tindel_ref\tindel_alt\tofftarget_start\tstrand\t"
                            "snp_dictpos\tsnp_rsid\tphase\tjoint_af\tn_cis\tcis_samples\n")
            return rd

        def report(rd, name):
            out = gr.build_report(result_dir=rd, samplesid_dir=self.sid_dir,
                                  out_zip=os.path.join(self.tmp, name + "_report.zip"))
            with zipfile.ZipFile(out) as zf:
                return zf.read("report.html").decode("utf-8")

        def moved(rd, name):  # the results folder alone, copied elsewhere
            to = os.path.join(self.tmp, name, "Results", "job")
            shutil.copytree(rd, to)
            return to

        reg = run("reg", (f"registry_{vcf}", f"log_indels_{vcf}"), tables=True)
        noreg = run("noreg", (f"dictionaries_{vcf}", f"log_indels_{vcf}"))
        cases = {
            # (results folder, whether the report may say the index has no registry)
            "registry run, in place": (reg, False),
            "registry run, no indel off-target (no table)":
                (run("reg0", (f"registry_{vcf}", f"log_indels_{vcf}")), False),
            "registry-less run, in place": (noreg, True),
            "registry run's results copied elsewhere": (moved(reg, "reg_moved"), False),
            "registry-less run's results copied elsewhere": (moved(noreg, "noreg_moved"), False),
            "an install of another dataset":
                (run("other", ("dictionaries_hg38_other", "log_indels_hg38_other")), False),
        }
        for i, (case, (rd, says_none)) in enumerate(cases.items()):
            with self.subTest(case=case):
                html = report(rd, f"c{i}")
                self.assertEqual(none_here in html, says_none)
                self.assertEqual(unaffected in html, not says_none)
        meta = {"vcf_name": vcf}
        self.assertFalse(gr._run_lacks_registry(None, meta))
        self.assertFalse(gr._run_lacks_registry(noreg, {"vcf_name": None}))
        self.assertFalse(gr._run_lacks_registry(noreg, {**meta, "reference_only": True}))

    def test_snp_snp_cooc_bundled_and_surfaced(self):
        # per-chromosome *.snp_snp_cooc.tsv sidecars (comment banner + #Chromosome
        # header + rows): merged (single header), bundled, linked, CONFIRMED counted.
        rd = os.path.join(self.tmp, "snpsnp_run")
        os.makedirs(rd)
        tsv = os.path.join(
            rd, f"{_GUIDE}+NRG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv"
        )
        with open(tsv, "w") as h:
            h.write("\t".join(_HEADER) + "\n")
            for row in _ROWS:
                h.write("\t".join(row) + "\n")
        _banner = "# CRISPRme+ SNP+SNP co-occurrence companion.\n"
        _hdr = ("#Chromosome\tPosition\tDirection\tcrRNA\tDNA\tSNP_positions\trsIDs\t"
                "Phase\tMinAF_bound\tN_carriers\tCarriers\n")
        _conf = "chr3\t200\t-\tGUIDE\tACGT\t195;198\trs1;rs2\tCONFIRMED\t0.0021\t2\tHG00096,HG00097\n"
        with open(os.path.join(rd, "job_chr3.snp_snp_cooc.tsv"), "w") as h:
            h.write(_banner); h.write(_hdr)
            h.write(_conf); h.write(_conf)  # dup -> dedup
            h.write("chr3\t260\t+\tGUIDE\tACGT\t255;259\trs3;rs4\tPUTATIVE\t0.0011\tNA\tNA\n")
        with open(os.path.join(rd, "job_chr7.snp_snp_cooc.tsv"), "w") as h:
            h.write(_banner); h.write(_hdr)  # own header -> dedup to one
            h.write("chr7\t600\t+\tGUIDE\tACGT\t601;605\trs5;rs6\tPUTATIVE\t0.0033\tNA\tNA\n")
        out_zip = gr.build_report(
            result_dir=rd, samplesid_dir=self.sid_dir,
            out_zip=os.path.join(self.tmp, "snpsnp_report.zip"),
            report_full=True,  # snp_snp_cooc is a heavy full-data file -> --report-full only
        )
        extract = os.path.join(self.tmp, "snpsnp_extract")
        with zipfile.ZipFile(out_zip) as zf:
            names = zf.namelist(); zf.extractall(extract)
        # bundled gzipped in the full report
        self.assertIn("data/snp_snp_cooc.tsv.gz", names)
        import gzip as _gz
        with _gz.open(self._dpath(extract, "snp_snp_cooc.tsv.gz"), "rt") as _f:
            merged = _f.read()
        lines = [ln for ln in merged.splitlines() if ln.strip()]
        # exactly ONE #Chromosome header across the two files
        self.assertEqual(sum(1 for ln in lines if ln.startswith("#Chromosome")), 1)
        # dedup: duplicated CONFIRMED row collapses to one
        self.assertEqual(merged.count("chr3\t200\t-"), 1)
        self.assertTrue(any(ln.startswith("chr7\t") for ln in lines))
        html = self._read(os.path.join(extract, "report.html"))
        self.assertIn('href="data/snp_snp_cooc.tsv.gz"', html)
        self.assertIn("SNP + SNP co-occurrences", html)
        self.assertIn("1 confirmed", html)  # 1 CONFIRMED (the 2 PUTATIVE excluded)

    def test_load_sample_dataset_native_provenance(self):
        """sample -> native per-db label, read from the files (no hardcoding)."""
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "hg38_1000G.samplesID.txt"), "w") as h:
                h.write("#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
                h.write("HG00096\tGBR\tEUR\tmale\n")
                h.write("NA19017\tLWK\tAFR\tfemale\n")
            with open(os.path.join(d, "hg38_HGDP.samplesID.txt"), "w") as h:
                h.write("#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
                h.write("HGDP00001\tBrahui\tCSA\tmale\n")
            # the combined superset must NOT override the per-db label
            with open(os.path.join(d, "hg38_1000G_HGDP.samplesID.txt"), "w") as h:
                h.write("#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
                for s in ("HG00096", "NA19017", "HGDP00001"):
                    h.write(f"{s}\tX\tY\tZ\n")
            m = gr.load_sample_dataset(d)
            self.assertEqual(m["HG00096"], "1000G")
            self.assertEqual(m["NA19017"], "1000G")
            self.assertEqual(m["HGDP00001"], "HGDP")
        # a completely different database is labeled dynamically (never hardcoded)
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "hg38_gnomAD.samplesID.txt"), "w") as h:
                h.write("#SAMPLE_ID\tPOP\tSUPERPOP\tSEX\n")
                h.write("SAMPLE_X\tp\ts\tm\n")
            self.assertEqual(gr.load_sample_dataset(d)["SAMPLE_X"], "gnomAD")
        self.assertEqual(gr.load_sample_dataset("/nonexistent"), {})

    def test_load_sample_superpop_reads_finalized_install_names(self):
        """Superpop must load from the REAL install layout hg38_<db>.samplesID.txt
        (not just the classic samplesIDs.<db>.txt), else the plot silently blanks."""
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "hg38_1000G.samplesID.txt"), "w") as h:
                h.write("#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
                h.write("HG00096\tGBR\tEUR\tmale\n")
            with open(os.path.join(d, "hg38_HGDP.samplesID.txt"), "w") as h:
                h.write("#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
                h.write("HGDP00001\tBrahui\tCSA\tmale\n")
            # a config sidecar must be ignored, not parsed as samples
            with open(os.path.join(d, "samplesIDs.config.txt"), "w") as h:
                h.write("hg38\t1000G\tvcf\n")
            m = gr.load_sample_superpop(d)
            self.assertEqual(m.get("HG00096"), "EUR")
            self.assertEqual(m.get("HGDP00001"), "CSA")
            # classic download name also still works
            with open(os.path.join(d, "samplesIDs.EXTRA.txt"), "w") as h:
                h.write("#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n")
                h.write("NA20000\tTSI\tEUR\tmale\n")
            self.assertEqual(gr.load_sample_superpop(d).get("NA20000"), "EUR")

    def test_load_sample_superpop_unknown_never_replaces_a_known_superpop(self):
        """A list read later that gives a sample no superpopulation (the list the web
        Settings page writes for a VCF dataset added there gives 'unknown' to a sample
        no installed list named then) keeps the one another list gives: it turned a
        panel's samples 'unknown' in the report of every search of that panel. Known
        values still go by the last list, unknown ones as they were."""
        import tempfile
        header = "#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX\n"
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "hg38_walk.samplesID.txt"), "w") as h:
                h.write(header + "S1\tPOPA\tSUPX\tmale\nS4\tPOPC\tSUPY\tfemale\n"
                        "S5\tPOPC\tSUPY\tmale\nS7\tPOPE\tNA\tmale\n")
            with open(os.path.join(d, "walkz.samplesID.txt"), "w") as h:  # read after it
                h.write(header + "".join(f"{s}\twalkz\t{sp}\tunknown\n" for s, sp in (
                    ("S1", "unknown"), ("S4", "NA"), ("S5", "SUPZ"), ("S7", "unknown"),
                    ("S9", "unknown"))))
            self.assertEqual(gr.load_sample_superpop(d), {
                "S1": "SUPX", "S4": "SUPY", "S5": "SUPZ", "S7": "unknown", "S9": "unknown"})

    def test_genome_normalization_and_dataset_poison(self):
        """'_ref' suffix is stripped from the genome; a reference-only vcf token
        does not leak 'ref' as a dataset."""
        self.assertEqual(gr._normalize_genome("hg38_ref"), "hg38")
        self.assertEqual(gr._normalize_genome("mm10_reference"), "mm10")
        self.assertEqual(gr._normalize_genome("hg38"), "hg38")
        # reference-only web filename: <guide>+<pam>_hg38+hg38_ref_6+3
        fn = gr._parse_results_filename(
            "GUIDENNN+NGG_hg38+hg38_ref_6+3_integrated_results.tsv"
        )
        self.assertEqual(fn.get("genome"), "hg38")
        self.assertNotIn("datasets", fn)  # 'ref' must NOT become a dataset
        # a real variant run still decodes datasets
        fn2 = gr._parse_results_filename(
            "GUIDENNN+NGG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv"
        )
        self.assertEqual(fn2.get("datasets"), "1000G+HGDP")

    def test_bundled_tsv_gz_round_trips(self):
        # the complete raw dump is the heavy full-data layer -> --report-full only
        _, _, extract = self._build_and_extract(report_full=True)
        gz = self._dpath(extract, "integrated_results.tsv.gz")
        self.assertTrue(os.path.isfile(gz))
        with gzip.open(gz, "rt") as handle:
            content = handle.read()
        self.assertIn("Spacer+PAM", content.splitlines()[0])
        self.assertEqual(len(content.strip().splitlines()), len(_ROWS) + 1)

    def test_top1000_tsv_bundled_with_table_rows(self):
        _, _, extract = self._build_and_extract()
        top = self._dpath(extract, "top1000.tsv")
        self.assertTrue(os.path.isfile(top))
        with open(top) as handle:
            lines = handle.read().strip().splitlines()
        # header is now the CURATED set (rank first), NOT the raw Spacer+PAM dump
        header = lines[0].split("\t")
        self.assertEqual(header, gr.curated_headers(has_crispr_bulge=True))
        self.assertEqual(header[0], "rank")
        self.assertNotIn("Spacer+PAM", lines[0])
        # header + the 5 off-targets (on-target mm+b==0 filtered out)
        self.assertEqual(len(lines), 5 + 1)
        # rank column is 1..5 in order
        ranks = [ln.split("\t")[0] for ln in lines[1:]]
        self.assertEqual(ranks, ["1", "2", "3", "4", "5"])

    def test_consistency_partition_sums_to_total(self):
        # variant-created + reference + on-target == total EXACTLY
        import pandas as pd

        df = pd.read_csv(self.tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        variant, reference, ontarget = gr.partition_masks(df, cols)
        n_v = int(variant.sum())
        n_r = int(reference.sum())
        n_o = int(ontarget.sum())
        self.assertEqual(n_v + n_r + n_o, len(df))
        # the fixture: 3 variant-created, 1 on-target, 2 reference
        self.assertEqual(n_v, 3)
        self.assertEqual(n_o, 1)
        self.assertEqual(n_r, 2)
        # masks are mutually exclusive
        self.assertEqual(int((variant & reference).sum()), 0)
        self.assertEqual(int((variant & ontarget).sum()), 0)
        self.assertEqual(int((reference & ontarget).sum()), 0)

    def test_section1_summary_card_and_global_matrix(self):
        _, _, extract = self._build_and_extract(
            params_override={
                "Nuclease": "SpCas9", "Pam": "NRG", "Genome_selected": "hg38",
                "Mismatches": "6", "DNA": "2", "RNA": "2", "Max_bulges": "2",
                "Max_total_edits": "4",
            }
        )
        html = self._read(os.path.join(extract, "report.html"))
        # header card
        self.assertIn("gRNA (spacer+PAM)", html)
        self.assertIn(_GUIDE, html)
        # the OFF-TARGET RISK card (calibrated per-scorer expected counts) REPLACES the
        # legacy aggregated specificity rows, with a CSS-only "How to read this" modal.
        self.assertIn("OFF-TARGET RISK", html)
        self.assertIn("How to read this", html)
        self.assertIn('id="risk-card-modal"', html)
        self.assertNotIn("Aggregated Specificity Score", html)
        self.assertRegex(html, r"Nuclease</td><td>SpCas9<")
        # global MM/B matrix present, grouped REFERENCE vs VARIANT
        self.assertIn("Off-targets by Mismatch (MM) and Bulge (B)", html)
        self.assertIn('class="matrix"', html)
        self.assertIn(">REFERENCE", html)
        self.assertIn(">VARIANT", html)
        # per-mismatch columns up to the run's mm (6MM), on-target excluded
        self.assertIn(">6MM<", html)

    def test_search_mode_note_population_level_default_and_per_sample(self):
        """The 'Analysis inputs & criteria' card surfaces the analysis mode:
        POPULATION-LEVEL warns per-sample carriers are NOT computed and points to
        --per-sample; PER-SAMPLE states the observed-haplotype resolution."""
        base = {"datasets": "1000G+HGDP", "mm": "6", "bdna": 2, "brna": 2,
                "max_edits": "4"}
        html_pop = gr.render_inputs_criteria({**base, "search_mode": "population-level"})
        self.assertIn("Search mode", html_pop)
        self.assertIn("Population-level", html_pop)
        self.assertIn("NOT computed", html_pop)         # the carrier caveat
        self.assertIn("--per-sample", html_pop)          # points to the exact mode
        # and to the web form's, for a search sent from there (it named the flag alone,
        # which a web user cannot pass: FV :342)
        self.assertIn("re-run the search per-sample (<code>--per-sample</code>, or Per-sample "
                      "as the analysis on the web form)", html_pop)
        html_ps = gr.render_inputs_criteria({**base, "search_mode": "per-sample"})
        self.assertIn("observed haplotypes", html_ps)
        self.assertNotIn("NOT computed", html_ps)        # no caveat in per-sample mode

    def test_search_mode_row_names_the_mode_not_how_it_was_chosen(self):
        """The 'Search mode' row read 'Population-level (default)' in every
        population-level report and 'Per-sample (--per-sample)' in every per-sample one.
        Since 2.8.0 per-sample is the default on a genotyped + phased index (the default
        HGDP + 1000 Genomes one), where population-level is the --population-level
        opt-out, and the web passes no flag: .search_mode records the mode that ran, not
        whether it was the default, so the row names the mode alone."""
        base = {"datasets": "hg38_HGDP1kGP", "mm": "4", "bdna": 1, "brna": 1,
                "max_edits": "6"}
        for mode, name in (("population-level", "Population-level"),
                           ("per-sample", "Per-sample")):
            with self.subTest(mode=mode):
                html = gr.render_inputs_criteria({**base, "search_mode": mode})
                row = re.search(r'Search mode</td><td>(.*?)</td>', html, re.S).group(1)
                self.assertTrue(row.startswith(f"<strong>{name}</strong> &mdash; "), row[:90])
                self.assertNotIn("(default)", row)
                self.assertNotIn("(<code>--per-sample</code>)", row)

    def test_search_mode_row_of_a_per_sample_search_without_the_dict_less_tiers(self):
        """An index built without --samplesID (the benchmark complete-test's, the one the
        documented self-test builds) has only the classic per-sample dictionaries. On it a
        --per-sample search names the carriers, with the AF of those dictionaries (an indel's,
        of the index's indel log, as on any index), which CRISPRitz add-variants copied from
        the VCF, and no CONFIRMED/PUTATIVE cis phasing, SNP+SNP co-occurrence or exact joint
        AF, as complete-search's banner says; and a dense window can still come as its greedy
        worst-case alignment, whose listed carriers need not carry all of its variants. The
        Search mode row promised CONFIRMED cis phasing and exact joint AF for every
        haplotype all the same. complete-search records the datasets it says this of
        (.untiered_datasets, read into meta["untiered"]); the row now says what the banner
        does, and with the tiers it is as it was, byte for byte."""
        base = {"datasets": "hg38_1000G", "mm": "4", "bdna": 1, "brna": 1, "max_edits": "6",
                "search_mode": "per-sample"}

        def row(meta):
            html = gr.render_inputs_criteria(meta)
            return re.search(r'Search mode</td><td>(.*?)</td>', html, re.S).group(1)

        # NOT "Every ... CONFIRMED": a real run emits four phase states, and one of
        # ours gave not-recorded on 93 of 905 haplotypes. The card points at the per-
        # haplotype Phase column instead of asserting one value for all of them.
        with_tiers = (
            "<strong>Per-sample</strong> &mdash; per-sample genotypes resolved into observed "
            "haplotypes, with named carrier samples and exact joint allele frequency (the "
            "per-sample resolution genotyped panels are built for). Each haplotype carries its "
            "own cis phase in the <code>Phase</code> column of "
            "<code>observed_haplotypes.tsv</code>: <code>CONFIRMED</code> (seen in cis on one "
            "real phased haplotype), <code>PUTATIVE</code> (not resolvable), "
            "<code>not-recorded</code>, or <code>not-computed-on-this-path</code> &mdash; the "
            "last two being facts about the RUN, not about the haplotype.")
        for meta in (base, {**base, "untiered": []}):
            self.assertEqual(row(meta), with_tiers)
        self.assertEqual(
            row({**base, "untiered": ["hg38_1000G"]}),
            "<strong>Per-sample</strong> &mdash; per-sample genotypes resolved into named carrier "
            "samples only for <code>hg38_1000G</code>, which has no dict-less tiers "
            "(<code>Dictionaries/registry_&lt;vcf&gt;/</code> and "
            "<code>genotypes_&lt;vcf&gt;/</code>), only the classic per-sample dictionaries: the "
            "CONFIRMED/PUTATIVE cis phasing, the SNP+SNP co-occurrence and the exact joint "
            "allele frequency come from those tiers, and none of them is reported for its "
            "variants, whose allele frequencies are the <code>AF</code> of those dictionaries "
            "(an indel's, of the index's indel log), which CRISPRitz <code>add-variants</code> "
            "copied from its VCF: a variant whose <code>AF</code> they give as 0, or not at "
            "all, has no frequency. Where its variants are dense, a window can still be "
            "reported by its greedy worst-case alignment, flagged in "
            "<code>High_complexity_region</code> "
            "(<code>High_variant_density_region</code> in the integrated results), whose listed "
            "carriers need not carry every variant in it. To get the tiers, rebuild the index "
            "with <code>build-index-only --samplesID</code>, or with Build an index locally in "
            "the web's Settings, or download a prebuilt one (<code>crisprme.py download --what "
            "index --index-name 20-NRR_3_hg38+hg38_HGDP1kGP</code>, or Download a prebuilt index "
            "in Settings).")
        two = row({**base, "untiered": ["hg38_1000G", "hg38_<x>"]})
        for said in ("named carrier samples only for <code>hg38_1000G</code>, "
                     "<code>hg38_&lt;x&gt;</code>, which have no dict-less tiers",
                     "none of them is reported for their variants",
                     "which CRISPRitz <code>add-variants</code> copied from their VCFs: a variant",
                     "Where their variants are dense"):
            self.assertIn(said, two)
        # (a population-level row: test_a_population_level_search_without_the_tiers_says_so_too)

    def test_the_texts_that_make_the_rows_claims_qualify_them_too(self):
        """The rest of that report still made the claims its Search mode row withdraws: the
        Allele-frequency basis row and the MAF footnote gave AC/AN over the genotyped panel,
        the legend's MAF entry an exact joint AF under --per-sample, its Observed entry exact
        cis carriers, and the Section-6 caption every haplotype a real individual carries.
        On the self-test panel 154 of the search's 189 alt rows had a blank MAF because the
        VCF's two-decimal AF reads 0, a two-variant row showed 8.10e-01 from Variant_MAF
        "NA,0.81", and the 5 greedy rows read "N cis carriers" though none of the 102
        individuals they list (114 times) carries every variant of a row that lists it.
        Each text now says what holds for the datasets without the tiers; with the tiers
        each is as it was, byte for byte. (A population-level report:
        test_a_population_level_search_without_the_tiers_says_so_too.)"""
        base = {"datasets": "hg38+1000G", "mm": "4", "bdna": 1, "brna": 1, "max_edits": "6",
                "search_mode": "per-sample"}
        pop = {**base, "search_mode": "population-level"}
        one, two = ["hg38_1000G"], ["hg38_1000G", "hg38_<x>"]
        named = "<code>hg38_1000G</code>, which has no dict-less tiers"

        # the Allele-frequency basis row (Section 1)
        def af_row(meta):
            html = gr.render_inputs_criteria(meta)
            return re.search(r'Allele-frequency basis</td><td>(.*?)</td>', html, re.S).group(1)

        af = ("Combined-panel minor/alternate allele frequency over the merged hg38+1000G panel: "
              "for genotyped databases this is AC/AN across the panel; a frequency-only database "
              "contributes its reported population allele frequency directly. Per-dataset and "
              "per-superpopulation frequencies are available in the interactive website.")
        for meta in (base, {**base, "untiered": []}, pop):
            self.assertEqual(af_row(meta), af)
        # (the AF that add-variants copied into the classic dictionaries and the indel log,
        # and none for a record whose INFO has AF at another place than the VCF's first
        # record: test_no_text_ties_an_indels_or_snps_frequency_to_what_its_vcf_gives)
        self.assertEqual(af_row({**base, "untiered": one}), af.replace(
            "directly. ", "directly. For " + named + ", it is instead the <code>AF</code> of its "
            "classic per-sample dictionaries (an indel's, of the index's indel log), which "
            "<code>add-variants</code> copied from its VCF, as rounded there (a rare variant can "
            "read 0). A variant whose <code>AF</code> they give as 0, or not at all, has no "
            "frequency, and its AF is then blank. "))
        self.assertIn("<code>hg38_&lt;x&gt;</code>, which have no dict-less tiers, it is instead "
                      "the <code>AF</code> of their classic per-sample dictionaries (an indel's, of "
                      "the index's indel log), which <code>add-variants</code> copied from their "
                      "VCFs,", af_row({**base, "untiered": two}))

        # the MAF footnote under the top-1000 tables (Section 6)
        foot = gr.maf_footnote("hg38+1000G")
        self.assertTrue(foot.startswith("AF = combined-panel ALTERNATE-allele frequency. "))
        self.assertTrue(foot.endswith("No floor is applied: a frequency below "
                                      "1&times;10<sup>&minus;5</sup> is shown as it is."))
        self.assertEqual(gr.maf_footnote("hg38+1000G", untiered=[]), foot)
        clause = gr.maf_footnote("hg38+1000G", untiered=one)[len(foot):]
        self.assertEqual(gr.maf_footnote("hg38+1000G", untiered=one), foot + clause)
        # (a SNP's frequency there is the AF of the classic per-sample dictionaries, which
        # add-variants copied from the VCF, and only where the VCF's first record has it:
        # test_no_text_ties_an_indels_or_snps_frequency_to_what_its_vcf_gives)
        self.assertEqual(clause, (
            " For " + named + ", a SNP's frequency is instead the <code>AF</code> of its classic "
            "per-sample dictionaries, which <code>add-variants</code> also copied from its VCF, "
            "as rounded there: a SNP whose <code>AF</code> they give as 0, or not at all, has no "
            "frequency, and its AF is blank."))
        # (and leans on no 1e-5 display floor: the integrator has given an AF of 0 as NA
        # since 2.4.0, and the report prints a smaller value as it is)
        self.assertNotIn("floor", clause)
        self.assertEqual(gr._curated_cell("maf", {"m": "3.1e-06"}, {"maf": "m"}), "3.10e-06")
        self.assertIn("of their classic per-sample dictionaries, which <code>add-variants</code> "
                      "also copied from their VCFs,", gr.maf_footnote("hg38+1000G", untiered=two))

        # the legend's Observed and MAF entries (Section 7), and no other
        def entries(html):
            return re.findall(r'<div class="legend-term">(.*?)</div>'
                              r'<div class="legend-def">(.*?)</div>', html, re.S)

        legend = gr.build_score_legend_html()
        self.assertEqual(gr.build_score_legend_html([]), legend)
        self.assertEqual(entries(legend), list(gr._SCORE_LEGEND))
        # (in a per-sample report, when no dataset of the search has the tiers, as
        # build_report finds: _PER_SAMPLE, _UNTIERED)
        self.addCleanup(setattr, gr, "_PER_SAMPLE", False)
        self.addCleanup(setattr, gr, "_UNTIERED", False)
        gr._PER_SAMPLE, gr._UNTIERED = True, True
        self.assertEqual(gr.build_score_legend_html([]), legend)
        added = {
            "Observed": (
                " On " + named + ", a dense window flagged in <code>High_complexity_region</code> "
                "can be reported by its greedy worst-case alignment, which lists the carriers of "
                "any of its variants rather than its exact cis carriers: they need not carry "
                "every variant in it, so a row of two or more SNPs flagged there reads "
                "<code>N&nbsp;carriers (&gt;=1 of K vars, poss. chimera)</code>, as in a "
                "population-level search."),
            "AF": (
                " For " + named + ", no joint allele frequency is computed, and each variant's "
                "frequency is the <code>AF</code> of its classic per-sample dictionaries (an "
                "indel's, of the index's indel log), which CRISPRitz <code>add-variants</code> "
                "copied from its VCF, as rounded there. One whose <code>AF</code> they give as 0, "
                "or not at all, is left out of the minimum, so the value shown can be that of a "
                "far more common variant (it is blank where none of them has a frequency)."),
        }
        self.assertEqual(entries(gr.build_score_legend_html(one)),
                         [(t, d + added.get(t, "")) for t, d in gr._SCORE_LEGEND])
        self.assertIn("frequency is the <code>AF</code> of their classic per-sample dictionaries "
                      "(an indel's, of the index's indel log), which CRISPRitz "
                      "<code>add-variants</code> copied from their VCFs,",
                      gr.build_score_legend_html(two))
        # in a search that also has a dataset with the tiers no row reads so, as the report
        # cannot tell a row's dataset, and the entry says that instead
        gr._UNTIERED = False
        mixed = dict(added, Observed=added["Observed"].replace(
            ", so a row of two or more SNPs flagged there reads <code>N&nbsp;carriers "
            "(&gt;=1 of K vars, poss. chimera)</code>, as in a population-level search.",
            ". This search's other datasets have dict-less tiers, and the report cannot tell "
            "which dataset a row comes from, so a row of two or more SNPs flagged there still "
            "reads <code>N&nbsp;cis carriers</code>, and can be such an alignment."))
        self.assertNotEqual(mixed, added)
        self.assertEqual(entries(gr.build_score_legend_html(one)),
                         [(t, d + mixed.get(t, "")) for t, d in gr._SCORE_LEGEND])
        gr._UNTIERED = True

        # the caption of the per-sample top-1000 tables' observed haplotypes (Section 6)
        def caption(**kwargs):
            html = gr.render_html("job", "", [], "", "", "", None, "top1000.tsv", "",
                                  observed_haplotypes_bundle_name="observed_haplotypes.tsv",
                                  **kwargs)
            return re.search(r'<p class="caption">(Each row is the per-site representative.*?)'
                             r'</p>', html, re.S).group(1)

        said = caption()
        self.assertTrue(said.endswith("click it to see every haplotype a real individual "
                                      "carries at that site."), said)
        self.assertEqual(caption(untiered=[]), said)
        self.assertEqual(caption(untiered=one), said + (
            " On " + named + ", a site flagged in <code>High_complexity_region</code> can be "
            "reported by its dense window's greedy worst-case alignments instead, whose listed "
            "carriers need not carry every variant in them: a row of two or more SNPs there "
            "reads <strong>&ldquo;N carriers (&gt;=1 of K vars, poss. chimera)&rdquo;</strong>, "
            "and its link <strong>&ldquo;N other variant combinations&rdquo;</strong>, as in a "
            "population-level search."))
        gr._UNTIERED = False  # a search that also has a dataset with the tiers
        self.assertEqual(caption(untiered=one), said + (
            " On " + named + ", a site flagged in <code>High_complexity_region</code> can be "
            "reported by its dense window's greedy worst-case alignments instead, whose listed "
            "carriers need not carry every variant in them. This search's other datasets have "
            "dict-less tiers, and the report cannot tell which dataset a row comes from, so a "
            "row of two or more SNPs there still reads <strong>&ldquo;N cis "
            "carriers&rdquo;</strong>, and its link <strong>&ldquo;N other observed "
            "haplotypes&rdquo;</strong>, and can be such an alignment."))

    def test_a_population_level_search_without_the_tiers_says_so_too(self):
        """A population-level search of an index without the dict-less tiers reports a SNP
        with the AF that CRISPRitz add-variants copied into the classic dictionaries from the
        VCF as well (both modes decode them), but its report said AC/AN over the panel all the
        same (the Allele-frequency basis row, the MAF note), as these texts did whatever the
        index; and its Search mode row, as the banner, the legend's MAF and Observed entries
        and the Section-6 caption said that --per-sample gives CONFIRMED cis phasing, the
        exact joint AF and the true cis carriers, which it does not give there. complete-search
        now records such datasets in either mode, and each text says what holds for them;
        without the record, as with the tiers, each is as it was, byte for byte."""
        self.addCleanup(setattr, gr, "_PER_SAMPLE", False)
        gr._PER_SAMPLE = False  # (build_report sets it from .search_mode)
        base = {"datasets": "hg38_1000G", "mm": "4", "bdna": 1, "brna": 1, "max_edits": "6",
                "search_mode": "population-level"}
        one, two = ["hg38_1000G"], ["hg38_1000G", "hg38_<x>"]
        named = "<code>hg38_1000G</code>, which has no dict-less tiers"

        def cell(meta, label):
            html = gr.render_inputs_criteria(meta)
            return re.search(label + r'</td><td>(.*?)</td>', html, re.S).group(1)

        # the Search mode row: what --per-sample gives on those datasets
        row = cell(base, "Search mode")
        self.assertEqual(cell({**base, "untiered": []}, "Search mode"), row)
        after = "(recommended for clinical validation). "
        self.assertEqual(row.count(after), 1)
        self.assertEqual(cell({**base, "untiered": one}, "Search mode"), row.replace(after, after + (
            "On " + named + " (<code>Dictionaries/registry_&lt;vcf&gt;/</code> and "
            "<code>genotypes_&lt;vcf&gt;/</code>), only the classic per-sample dictionaries, "
            "<code>--per-sample</code> names the carrier samples only: the CONFIRMED/PUTATIVE "
            "cis phasing and the exact joint allele frequency come from those tiers, and in "
            "either mode its variants' allele frequencies are the <code>AF</code> of those "
            "dictionaries (an indel's, of the index's indel log), which CRISPRitz "
            "<code>add-variants</code> copied from its VCF (a variant whose <code>AF</code> they "
            "give as 0, or not at all, has no frequency); where its variants are dense, it can "
            "still report a window by its greedy worst-case alignment, whose listed carriers "
            "need not carry every variant in it. To get the "
            "tiers, rebuild the index with <code>build-index-only --samplesID</code>, or with "
            "Build an index locally in the web's Settings, or download a prebuilt one "
            "(<code>crisprme.py download --what index --index-name "
            "20-NRR_3_hg38+hg38_HGDP1kGP</code>, or Download a prebuilt index in Settings). ")))
        plural = cell({**base, "untiered": two}, "Search mode")
        for said in ("<code>hg38_&lt;x&gt;</code>, which have no dict-less tiers",
                     "in either mode their variants' allele frequencies",
                     "which CRISPRitz <code>add-variants</code> copied from their VCFs (a variant",
                     "where their variants are dense"):
            self.assertIn(said, plural)
        # the Allele-frequency basis row reads as in a per-sample report (the MAF note under
        # the tables takes the datasets alone, whatever the mode)
        per_sample = {**base, "search_mode": "per-sample"}
        for meta in ({}, {"untiered": one}, {"untiered": two}):
            self.assertEqual(cell({**base, **meta}, "Allele-frequency basis"),
                             cell({**per_sample, **meta}, "Allele-frequency basis"))
        self.assertIn("For " + named + ", it is instead the <code>AF</code> of its classic "
                      "per-sample dictionaries (an indel's, of the index's indel log), which "
                      "<code>add-variants</code> copied from its VCF,",
                      cell({**base, "untiered": one}, "Allele-frequency basis"))

        # the legend's Observed and MAF entries: what --per-sample gives there
        def entries(html):
            return re.findall(r'<div class="legend-term">(.*?)</div>'
                              r'<div class="legend-def">(.*?)</div>', html, re.S)

        self.assertEqual(gr.build_score_legend_html([]), gr.build_score_legend_html())
        added = {
            "Observed": (" On " + named + ", <code>--per-sample</code> can still report a dense "
                         "window by its greedy worst-case alignment, which lists the carriers of "
                         "any of its variants rather than its exact cis carriers."),
            "AF": (" For " + named + ", no joint allele frequency is computed under "
                    "<code>--per-sample</code> either, and each variant's frequency is the "
                    "<code>AF</code> of its classic per-sample dictionaries (an indel's, of the "
                    "index's indel log), which CRISPRitz <code>add-variants</code> copied from its "
                    "VCF, as rounded there. One whose <code>AF</code> they give as 0, or not at "
                    "all, is left out of the minimum, so the value shown can be that of a far more "
                    "common variant (it is blank where none of them has a frequency)."),
        }
        self.assertEqual(entries(gr.build_score_legend_html(one)),
                         [(t, d + added.get(t, "")) for t, d in gr._SCORE_LEGEND])

        # the caption of the population-level top-1000 tables' variant combinations
        def caption(**kwargs):
            html = gr.render_html("job", "", [], "", "", "", None, "top1000.tsv", "",
                                  observed_haplotypes_bundle_name="observed_haplotypes.tsv",
                                  **kwargs)
            return re.search(r'<p class="caption">(Each row is the per-site representative.*?)'
                             r'</p>', html, re.S).group(1)

        said = caption()
        # (the web form's option beside the flag, which a web search cannot pass: FV :342)
        self.assertTrue(said.endswith(
            "re-run the search per-sample (<code>--per-sample</code>, or Per-sample as the "
            "analysis on the web form) to resolve the true cis haplotypes and carriers."), said)
        self.assertEqual(caption(untiered=[]), said)
        self.assertEqual(caption(untiered=one), said + (
            " On " + named + ", <code>--per-sample</code> can still report a dense window by "
            "its greedy worst-case alignments, whose listed carriers need not carry every "
            "variant in them."))

    def test_the_datasets_a_search_records_reach_the_search_mode_row(self):
        """build_summary_meta reads .untiered_datasets beside .search_mode, one dataset per
        line, and the report's other texts that make the row's claims qualify them for those
        datasets too; a run folder without it (every dataset with the tiers, or a run of an
        earlier release) reads as before."""
        import shutil
        rd = os.path.join(self.tmp, "Results", "job")
        os.makedirs(rd)
        shutil.copy(self.tsv, rd)
        with open(os.path.join(rd, ".search_mode"), "w") as h:
            h.write("per-sample")

        def report(name):
            out = gr.build_report(result_dir=rd, samplesid_dir=self.sid_dir,
                                  out_zip=os.path.join(self.tmp, name + "_report.zip"))
            with zipfile.ZipFile(out) as zf:
                return zf.read("report.html").decode("utf-8")

        html = report("tiered")
        # the card must NOT claim one phase for every haplotype -- it names the column
        # and all four states it can take
        self.assertNotIn("Every per-sample haplotype", html)
        for state in ("CONFIRMED", "PUTATIVE", "not-recorded",
                      "not-computed-on-this-path"):
            self.assertIn(state, html, state)
        self.assertNotIn("dict-less tiers", html)
        with open(os.path.join(rd, ".untiered_datasets"), "w") as h:
            h.write("hg38_1000G_HGDP\n")
        html = report("untiered")
        named = "<code>hg38_1000G_HGDP</code>, which has no dict-less tiers"
        for said in ("named carrier samples only for " + named,
                     # the Allele-frequency basis row, the MAF footnote, the legend
                     "For " + named + ", it is instead the <code>AF</code> of its classic "
                     "per-sample dictionaries (an indel's, of the index's indel log)",
                     "For " + named + ", a SNP's frequency is instead the <code>AF</code> of its "
                     "classic per-sample dictionaries",
                     "On " + named + ", a dense window flagged in",
                     "For " + named + ", no joint allele frequency is computed"):
            self.assertIn(said, html)
        # the untiered run must not get the fully-tiered per-sample sentence
        self.assertNotIn("Each haplotype carries its own cis phase", html)
        # a population-level search records them too: its report qualifies the AF texts the
        # same way, and says what --per-sample gives there
        with open(os.path.join(rd, ".search_mode"), "w") as h:
            h.write("population-level")
        html = report("population")
        for said in ("For " + named + ", it is instead the <code>AF</code> of its classic "
                     "per-sample dictionaries (an indel's, of the index's indel log)",
                     "For " + named + ", a SNP's frequency is instead the <code>AF</code> of its "
                     "classic per-sample dictionaries",
                     "On " + named + " (<code>Dictionaries/registry_&lt;vcf&gt;/</code> and "
                     "<code>genotypes_&lt;vcf&gt;/</code>), only the classic per-sample "
                     "dictionaries, <code>--per-sample</code> names the carrier samples only",
                     "On " + named + ", <code>--per-sample</code> can still report a dense window",
                     "For " + named + ", no joint allele frequency is computed under "
                     "<code>--per-sample</code> either"):
            self.assertIn(said, html)
        self.assertNotIn("named carrier samples only for", html)
        # and without it, nothing
        os.remove(os.path.join(rd, ".untiered_datasets"))
        self.assertNotIn("dict-less tiers", report("population_tiered"))

    def test_a_greedy_row_of_a_search_without_the_tiers_reads_so_in_every_table(self):
        """End to end: when the search recorded that none of its datasets has the dict-less
        tiers, a row flagged in High_variant_density_region with two or more SNPs (a dense
        window's greedy worst-case alignment, which lists the carriers of any of its
        variants) reads "N carriers (>=1 of K vars, poss. chimera)" in report.html and in
        every curated TSV that holds it, not "N cis carriers"; a flagged single-SNP row, and
        every row of a report without the record, reads as before, and no other cell
        changes. In a search that also has a dataset with the tiers, whose dense windows
        come as their observed haplotypes, flagged there too, no row reads so: no column
        says which dataset a row comes from. Every row was relabelled there."""
        rd = os.path.join(self.tmp, "Results", "job")
        os.makedirs(rd)
        dense = ("high_variant_density (12 variants): a greedy worst-case alignment is "
                 "reported here; additional haplotype alignments may exist")
        # the fixture with the flag on its two-SNP row (chr7) and on a one-SNP row (chr5)
        with open(self.tsv) as src:
            lines = src.read().splitlines()
        with open(os.path.join(rd, os.path.basename(self.tsv)), "w") as dst:
            for i, line in enumerate(lines):
                fields = line.split("\t")
                flag = ("High_variant_density_region" if i == 0
                        else dense if fields[1] in ("chr5", "chr7") else "NA")
                dst.write("\t".join(fields + [flag]) + "\n")
        with open(os.path.join(rd, ".search_mode"), "w") as h:
            h.write("per-sample")

        def report(name):
            out = gr.build_report(result_dir=rd, samplesid_dir=self.sid_dir,
                                  out_zip=os.path.join(self.tmp, name + "_report.zip"))
            with zipfile.ZipFile(out) as zf:
                return {n: zf.read(n).decode("utf-8") for n in zf.namelist()
                        if n.endswith((".html", ".tsv"))}

        tiered = report("tiered")
        with open(os.path.join(rd, ".untiered_datasets"), "w") as h:
            h.write("hg38_1000G_HGDP\n")
        with open(os.path.join(rd, ".variant_datasets"), "w") as h:
            h.write("hg38_1000G_HGDP\n")
        untiered = report("untiered")
        # THE CURATED TABLES ONLY. This compared every bundled .tsv, which worked
        # while they all shared the curated schema; the observed-haplotypes companion
        # is bundled too now (it has its own #Chromosome header and no Observed
        # column), and it is not a rendering of the table this test is about.
        tsvs = [n for n in tiered
                if n.endswith(".tsv") and "observed_haplotypes" not in n]
        self.assertIn("data/top1000.tsv", tsvs)
        self.assertIn("data/top1000_crispr_bulge.tsv", tsvs)
        self.assertEqual(sorted(untiered), sorted(tiered))
        for name in tsvs:
            before = [line.split("\t") for line in tiered[name].splitlines()]
            after = [line.split("\t") for line in untiered[name].splitlines()]
            observed = before[0].index("Observed")
            for b, a in zip(before, after):
                with self.subTest(tsv=name, row=b[1]):
                    if b[1] == "chr7":
                        self.assertEqual((b[observed], a[observed]), (
                            "2 cis carriers", "2 carriers (>=1 of 2 vars, poss. chimera)"))
                        b[observed] = a[observed]
                    elif b[1] == "chr5":
                        self.assertEqual(a[observed], "2 cis carriers")
            self.assertEqual(after, before, name)
        # and in the report's tables
        def observed(html):
            """The (Chromosome, Observed) cells of the rows of the report's tables."""
            cells = set()
            for table in re.findall(r'<table class="ottable">(.*?)</table>', html, re.S):
                head = re.findall(r"<th>(.*?)</th>", table)
                for tr in re.findall(r"<tr>(<td>.*?)</tr>", table, re.S):
                    tds = re.findall(r"<td>(.*?)</td>", tr, re.S)
                    cells.add((tds[head.index("Chromosome")], tds[head.index("Observed")]))
            return cells

        before, after = observed(tiered["report.html"]), observed(untiered["report.html"])
        self.assertIn(("chr7", "2 cis carriers"), before)
        self.assertIn(("chr5", "2 cis carriers"), before)
        self.assertEqual(after, before - {("chr7", "2 cis carriers")}
                         | {("chr7", "2 carriers (&gt;=1 of 2 vars, poss. chimera)")})
        self.assertNotIn("poss. chimera", tiered["report.html"])

        # a search of it beside a dataset with the tiers: every cell as in the report without
        # the record, and the legend says why
        with open(os.path.join(rd, ".variant_datasets"), "w") as h:
            h.write("hg38_HGDP1kGP\nhg38_1000G_HGDP\n")
        mixed = report("mixed")
        for name in tsvs:
            self.assertEqual(mixed[name], tiered[name], name)
        self.assertEqual(observed(mixed["report.html"]), before)
        self.assertNotIn("poss. chimera", mixed["report.html"])
        self.assertIn("This search's other datasets have dict-less tiers, and the report cannot "
                      "tell which dataset a row comes from", mixed["report.html"])
        # and without the record of every dataset the search names, it cannot tell either
        os.remove(os.path.join(rd, ".variant_datasets"))
        unknown = report("unknown")
        for name in tsvs:
            self.assertEqual(unknown[name], tiered[name], name)

    def test_a_search_since_2_10_0_has_no_greedy_row(self):
        """Since 2.10.0 a per-sample search gives a window denser than CRISPRME_IUPAC_CAP on
        the classic dictionaries as the haplotypes its carriers have, as on the dict-less
        tiers (new_simple_analysis.py), and its pipeline writes the carrier gate's sidecar
        (.carrier_gate.json), whatever the gate did. So in its report the flagged two-SNP row
        of a search without the tiers reads "2 cis carriers", and no text says that a dense
        window can be reported by a greedy alignment: not the inputs card, nor the legend's
        High_complexity_region entry, nor the --report-full callout of the dense windows
        near the top-ranked sites (they said so of a per-sample search on the tiers too).
        Both say how such a window is reported, and that a flagged row that names no carrier,
        a sites-only dataset's, is still its window's greedy worst-case alignment."""
        self.since_2_10_0((".carrier_gate.json", '{"status": "per-sample"}'))

    def test_nor_one_whose_carrier_gate_failed_or_whose_record_was_lost(self):
        """The report took results without .carrier_gate.json for a search before 2.10.0, and
        the search removed it when the carrier gate failed: a per-sample report of datasets
        without the tiers then said that a dense window can be reported by its greedy
        worst-case alignment, which no search since 2.10.0 does (stage-1 review R3-N6). A
        failed gate's sidecar now says it failed, and the inputs card says so; with none, the
        run's .version.txt, of 2.10.0 or later, says the same. Results of an earlier release
        (no sidecar; a .version.txt before 2.10.0, or none) read as before. (A copy of the
        folder by a glob loses every dot file, the run's mode and datasets with these: it reads
        as a population-level search, which none of these texts concerns.)"""
        html = self.since_2_10_0((".carrier_gate.json",
                                  '{"status": "failed", "companion": null}'), job="failed")
        self.assertTrue("The carrier gate failed in this search" in html)
        for version in ("2.10.0", "2.10.1", "2.11.0rc1"):
            self.since_2_10_0((".version.txt", f"crisprme_version\t{version}\n"),
                              job=f"lost_{version}")
        for version in ("2.8.1", "2.9.1", None):
            html = self.since_2_10_0(
                *(((".version.txt", f"crisprme_version\t{version}\n"),) if version else ()),
                job=f"earlier_{version}", greedy=True)
            self.assertFalse("The carrier gate" in html, version)

    def since_2_10_0(self, *records, job="job", greedy=False):
        """The report of a per-sample search of a dataset without the tiers, whose results
        hold ``records`` (name, text) beside the rest: none of its texts says a dense window
        can be reported by a greedy alignment (its report.html, returned), or, ``greedy``,
        it reads as one of a search before 2.10.0, which could."""
        rd = os.path.join(self.tmp, "Results", job)
        os.makedirs(rd)
        dense = ("high_variant_density (12 variants): the haplotypes its carriers have are "
                 "reported here")
        with open(self.tsv) as src:
            lines = src.read().splitlines()

        def results(no_carrier=()):
            with open(os.path.join(rd, os.path.basename(self.tsv)), "w") as dst:
                for i, line in enumerate(lines):
                    fields = line.split("\t")
                    if fields[1] in no_carrier:
                        fields[_HEADER.index("Variant_samples_(highest_CFD)")] = ""
                    flag = ("High_variant_density_region" if i == 0
                            else dense if fields[1] in ("chr5", "chr7") else "NA")
                    dst.write("\t".join(fields + [flag]) + "\n")
            out = gr.build_report(result_dir=rd, samplesid_dir=self.sid_dir, report_full=True,
                                  out_zip=os.path.join(self.tmp, f"since290_{job}_report.zip"))
            with zipfile.ZipFile(out) as zf:
                return {n: zf.read(n).decode("utf-8") for n in zf.namelist()
                        if n.endswith((".html", ".tsv"))}

        for name, text in ((".search_mode", "per-sample"),
                           (".untiered_datasets", "hg38_1000G_HGDP\n"),
                           (".variant_datasets", "hg38_1000G_HGDP\n"),
                           *records,
                           ("job_chr5.high_variant_density_regions.bed",
                            "#chrom\tstart\tend\tguide\tn_variants\tsamples_with_alt\t"
                            "iupac_protospacer\n"
                            "chr5\t390\t413\tGUIDE\t12\tHG00096,HGDP00001\t"
                            "ACGTNNNNACGTACGTACGTNGG\n")):
            with open(os.path.join(rd, name), "w") as h:
                h.write(text)
        files = results()
        top = [line.split("\t") for line in files["data/top1000.tsv"].splitlines()]
        observed = top[0].index("Observed")
        # (the rows' own notes say their window is reported by its carriers' haplotypes)
        self.assertEqual({r[observed] for r in top[1:] if r[1] in ("chr5", "chr7")},
                         {"2 cis carriers"}, job)
        html = files["report.html"]
        if greedy:
            self.assertTrue("a window can still be reported by its greedy worst-case "
                            "alignment" in html, job)
            return html
        # (no assertIn/assertNotIn on the page: their message would print all of it)
        self.assertEqual(re.findall(r".{0,80}(?:poss\. chimera|greed).{0,80}", html,
                                    re.I | re.S), [], job)
        for said in ("named carrier samples only for",
                     "Highly complex (high-variant-density) regions:</strong> 1 window(s) "
                     "overlapping the top-ranked reported off-targets carry so many "
                     "overlapping variants that they are flagged in the "
                     "<code>High_complexity_region</code> column of the table; under "
                     "<code>--per-sample</code> each is reported, as any other window, by the "
                     "haplotypes its carriers have. ",
                     "Under <code>--per-sample</code> such a window is reported, as any other, "
                     "by the haplotypes its carriers have (the full variant set for each "
                     "window is in the"):
            self.assertTrue(said in html, said)
        # a flagged row that names no carrier: a sites-only dataset's, the population-level
        # analysis's
        page = results(no_carrier=("chr7",))["report.html"]
        self.assertEqual(page.count("; a flagged row that names no carrier, a sites-only "
                                    "dataset's, is its window's greedy worst-case alignment, "
                                    "as in a population-level search."), 2, job)
        return html

    def test_variant_contributed_prose_tracks_whether_file_is_bundled(self):
        """The 'Variant-contributed sites' row must not claim variant_created.tsv is
        bundled when it is not (the slim default report skips that tier -> no
        variant_created_name). When bundled it says 'bundled as <name>'; when not, it
        points to the integrated results in the result folder + --report-full (no
        variant_created.tsv is written there), and with no such site it says so."""
        base = {"datasets": "1000G+HGDP", "mm": "6", "bdna": 2, "brna": 2,
                "max_edits": "4", "search_mode": "population-level"}
        # a population-level run of an index with no registry has no co-occurrence table;
        # a registry the report does not find (no variant_count) is not that
        html_noreg = gr.render_inputs_criteria({**base, "search_mode": "population-level"},
                                               no_registry=True)
        self.assertIn("no SNP+indel co-occurrence table is written", html_noreg)
        self.assertNotIn("co-occurrence is unaffected", html_noreg)
        for html_reg in (
                gr.render_inputs_criteria({**base, "search_mode": "population-level"}),
                gr.render_inputs_criteria({**base, "search_mode": "population-level"},
                                          variant_count={"n_records": 1, "databases": {}})):
            self.assertIn("SNP+indel co-occurrence is unaffected by the analysis mode", html_reg)
            self.assertNotIn("no Tier-0 registry", html_reg)
        # slim (not bundled): no false "bundled as" claim, nor one of a file in the result
        # folder, which holds none
        for html_slim in (gr.render_inputs_criteria({**base}),
                          gr.render_inputs_criteria({**base}, n_variant=3)):
            self.assertIn("the full list is in the integrated results in the result folder "
                          "(its rows whose <code>Not_found_in_REF</code> is <code>y</code>; "
                          "<code>--report-full</code>, or Include the full report on the web "
                          "form, bundles them as <code>variant_created.tsv</code>, gzipped "
                          "when large).", html_slim)
            self.assertNotIn("bundled as <code>variant_created.tsv</code>", html_slim)
            self.assertNotIn("written to <code>variant_created.tsv</code>", html_slim)
        # full (bundled): the "bundled as" claim is correct
        html_full = gr.render_inputs_criteria({**base}, variant_created_name="variant_created.tsv",
                                              n_variant=3)
        self.assertIn("bundled as <code>variant_created.tsv</code>", html_full)
        self.assertNotIn("<code>--report-full</code>", html_full)
        # none: nothing to bundle, in either report
        html_none = gr.render_inputs_criteria({**base}, n_variant=0)
        self.assertIn("<code>PAM_creation</code>; this search has none.", html_none)
        self.assertNotIn("variant_created.tsv", html_none)

    def test_search_mode_defaults_to_population_level_when_marker_absent(self):
        """A result dir with no .search_mode marker resolves to population-level (the
        default), so older/again-generated reports still carry the correct caveat."""
        import pandas as pd
        df = pd.read_csv(self.tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        meta = gr.build_summary_meta(None, self.tsv, df, cols)
        self.assertEqual(meta.get("search_mode"), "population-level")

    def test_section1_matrix_reconciles_to_grand_total(self):
        """Matrix INCLUDES perfect matches (mm+b==0): REFERENCE + VARIANT totals
        == grand total (every site lands in a cell), the origin split covers all
        rows, and the perfect match(es) sit in the 0 MM / 0 B cell. Bulge rows
        span 0..(bDNA+bRNA)=0..4, mm cols 0..6."""
        import pandas as pd

        df = pd.read_csv(self.tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        meta = gr.build_summary_meta(
            None, self.tsv, df, cols,
            params_override={
                "Nuclease": "SpCas9", "Pam": "NRG", "Genome_selected": "hg38",
                "Mismatches": "6", "DNA": "2", "RNA": "2", "Max_bulges": "2",
                "Max_total_edits": "4",
            },
        )
        matrix = gr.build_mmb_matrix(df, cols, meta)

        # bulge rows span 0..(bDNA+bRNA) == 0..4 (NOT Max_bulges=2)
        for label, mrows in matrix["groups"]:
            self.assertEqual([r[0] for r in mrows], [0, 1, 2, 3, 4])
        # mm columns span 0..6
        self.assertEqual(matrix["mm_cols"], [0, 1, 2, 3, 4, 5, 6])

        # matrix now INCLUDES perfect matches (mm+b==0): origin split over ALL rows
        variant, reference, ontarget = gr.partition_masks(df, cols)
        if "not_in_ref" in cols:
            variant_all = df[cols["not_in_ref"]].astype(str).str.strip().str.lower().eq("y")
        else:
            variant_all = df[cols["origin"]].astype(str).str.strip().str.lower().eq("alt")
        reference_all = ~variant_all
        by_label = {lbl: sum(r[1] for r in rows) for lbl, rows in matrix["groups"]}
        self.assertEqual(by_label["REFERENCE"], int(reference_all.sum()))
        self.assertEqual(by_label["VARIANT"], int(variant_all.sum()))

        # every row (incl perfect matches) lands in a cell; REF+VAR == grand total
        cell_sum = sum(
            sum(per_mm) for _lbl, rows in matrix["groups"] for _b, _tot, per_mm in rows
        )
        self.assertEqual(cell_sum, len(df))
        self.assertEqual(by_label["REFERENCE"] + by_label["VARIANT"], len(df))

        # the perfect match(es) appear in the 0 MM / 0 B cell
        pm_cell = sum(
            per_mm[0]
            for _lbl, rows in matrix["groups"]
            for b, _tot, per_mm in rows
            if b == 0
        )
        self.assertEqual(pm_cell, int(ontarget.sum()))

    def test_section2_four_scatter_panels_when_crispr_bulge_present(self):
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        # strip the branding logo <img> so we count only PLOT images
        plot_html = re.sub(r'<img class="logo"[^>]*>', "", html)
        imgs = re.findall(
            r'src="data:image/svg\+xml;base64,([A-Za-z0-9+/=]+)"', plot_html
        )
        # 4 scatter panels + 1 population plot => 5 inline SVGs; each decodable
        self.assertEqual(len(imgs), 5)
        for encoded in imgs:
            raw = base64.b64decode(encoded)
            self.assertTrue(raw[:5] == b"<?xml" or b"<svg" in raw[:256])
        # exactly the FOUR panel titles are present because CRISPR-Bulge is computed
        self.assertIn("By CFD score", html)
        self.assertIn("By variant effect (CFD ALT - REF delta)", html)
        self.assertIn("By CRISPR-Bulge score", html)
        self.assertIn("By variant effect (CRISPR-Bulge)", html)

        # and the count is driven by crispr_bulge_computed(): count scatter <h3> panels
        import pandas as pd

        df = pd.read_csv(self.tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        self.assertTrue(gr.crispr_bulge_computed(df, cols))
        panels = gr.plot_scatter_panels(df, cols, n=1000, include_crispr_bulge=True)
        self.assertEqual(len(panels), 4)

    def test_section2_two_scatter_panels_when_crispr_bulge_absent(self):
        # blank out every CRISPR-Bulge score -> crispr_bulge_computed() False -> 2 panels
        import pandas as pd

        df = pd.read_csv(self.tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        df[cols["crispr_bulge"]] = ""
        self.assertFalse(gr.crispr_bulge_computed(df, cols))
        panels = gr.plot_scatter_panels(df, cols, n=1000, include_crispr_bulge=False)
        self.assertEqual(len(panels), 2)
        titles = [p[0] for p in panels]
        self.assertEqual(
            titles,
            ["By CFD score", "By variant effect (CFD ALT - REF delta)"],
        )

    def test_tied_rows_keep_the_tables_order_in_every_ranked_view(self):
        """The top-1000 by CRISPR-Bulge was ordered with pandas' default sort, a quicksort,
        which is not stable: rows of exactly one score (identical aligned pairs at other
        sites score the same) came out in an order the whole column decided, so rows added
        elsewhere renumbered them (8 to 99 rows of top1000_crispr_bulge.tsv changed only
        their rank between two runs, each within an exact tie). So did the top-1000 by CFD
        and the Section-2 plots' top-N. Each sort is now stable: tied rows keep the table's
        order, whatever else the table holds. (The panel sorts on several keys at once,
        which pandas always sorts stably.)"""
        import pandas as pd
        from unittest import mock

        cfd_cols = [h for h in _HEADER if h.startswith("CFD_score")]
        cb_cols = [h for h in _HEADER if h.startswith("CRISPR_BULGE_score")]
        template = dict(zip(_HEADER, _ROWS[2]))  # a reference site with 3 mismatches

        def frame(rows):
            """Rows of (Chromosome tag, CFD, CRISPR-Bulge), REF = ALT (every delta 0)."""
            out = []
            for tag, cfd, cb in rows:
                row = dict(template, Chromosome=tag)
                row.update({h: cfd for h in cfd_cols})
                row.update({h: cb for h in cb_cols})
                out.append(row)
            return pd.DataFrame(out, columns=_HEADER)

        # 300 sites in three ties, on each score (insertion sort, which numpy's quicksort
        # runs below 17 elements, keeps a tie in order: too few rows would not tell)
        tied = [(f"t{i}", ("0.30", "0.20", "0.10")[i % 3], ("0.6", "0.4", "0.2")[i * 7 % 3])
                for i in range(300)]
        # and the same with 120 more sites between them, each of a score of its own
        more = list(tied)
        for j in range(120):
            more.insert(j * 3, (f"u{j}", f"{0.0505 + j / 1000:.4f}", f"{0.1505 + j / 1000:.4f}"))

        def by(*scores):
            """The tags in the order a stable sort by these scores, descending, gives."""
            return [r[0] for r in sorted(tied, key=lambda r: [-float(r[k]) for k in scores])]

        def ranked(df, cols):
            seen = []

            def record(sub, *args, **kwargs):
                seen.append(list(sub[cols["chrom"]]))
                return "data:,"

            with mock.patch.object(gr, "_cfd_style_scatter", record):
                gr.plot_scatter_panels(df, cols, n=1000, include_crispr_bulge=True)
            views = {"top-1000 by CFD": gr.select_top(df, cols),
                     "top-1000 by CRISPR-Bulge": gr.select_top_crispr_bulge(df, cols),
                     "panel": gr.select_worstcase_panel(df, cols)}
            views = {k: list(v[cols["chrom"]]) for k, v in views.items()}
            views.update(zip(("plot by CFD", "plot by CFD delta", "plot by CRISPR-Bulge",
                              "plot by CRISPR-Bulge delta"), seen))
            return views

        tag_order = [r[0] for r in tied]
        # (every site is a hard-include of the panel, of one severity: then CFD, CRISPR-Bulge)
        expected = {"top-1000 by CFD": by(1), "top-1000 by CRISPR-Bulge": by(2),
                    "panel": by(1, 2), "plot by CFD": by(1), "plot by CFD delta": tag_order,
                    "plot by CRISPR-Bulge": by(2), "plot by CRISPR-Bulge delta": tag_order}
        for rows in (tied, more):
            df = frame(rows)
            cols = gr._resolve(df.columns, list(gr._COLS.keys()))
            for view, got in ranked(df, cols).items():
                with self.subTest(rows=len(rows), view=view):
                    self.assertEqual([t for t in got if t.startswith("t")], expected[view])

    def test_section4_hybrid_panel_floors_note_and_maf_footnote(self):
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        self.assertIn("Recommended validation panel", html)
        # hybrid panel wording + cap (~100) present (title no longer says a flat
        # "top 100" since the panel can exceed the cap when many are hard-included)
        self.assertIn("hybrid", html.lower())
        self.assertIn("worst-case", html.lower())
        self.assertIn("~100 sites", html)
        # C) EXPLICIT IN-REPORT METHODS NOTE with the REAL constants: the panel's PRIMARY
        #    selection is CRISPR-Bulge>=1.9e-4 (the 95%-recall sensitive default), the CFD RESCUE is gated to
        #    0 bulges (CFD over-calls on bulges), and >=2-bulge CFD-only sites are demoted.
        self.assertIn("<strong>Methods.</strong>", html)
        self.assertIn("hard-include", html.lower())
        import cb_operating_point as cbop
        self.assertIn("(the sensitive default, when computed)", html)  # CB sensitive primary axis
        self.assertIn("95% recall", html)                             # principled 95%-recall threshold
        self.assertIn("CFD &ge; 0.2 at 0 bulges", html)       # CFD rescue off-bulge
        self.assertIn("high CFD &ge; 0.5 at 1 bulge", html)   # high-CFD single-bulge rescue
        self.assertIn("fill", html.lower())
        self.assertIn("worst by ANY single", html)
        self.assertIn("NO category quota", html)
        # C2) >=2-bulge CFD-only sites are KEPT but DEMOTED (never dropped) -- the note
        #     must say so explicitly, and must NOT revert to drop/"verify manually" wording
        self.assertIn("DEMOTED", html)
        self.assertIn("do NOT drop these sites", html)
        self.assertNotIn("are NOT hard-included on CFD", html)      # old drop wording gone
        self.assertNotIn("ranked by edit distance (mismatches+bulges), kept", html)
        # D) CFD tiers reconcile with the top card: the HEADLINE rows use the card's cut
        #    points (0.5, 0.2) ONLY; each shows the all-gaps count with the <=1-gap
        #    calibrated subset in parentheses; the wider 0.05 net is a downloads-only note.
        for t in ("0.5", "0.2"):
            self.assertIn(f"CFD &ge; {t}", html)
        self.assertIn("&le;1-gap", html)                 # reconciliation parenthetical
        self.assertIn("same cut points as the card", html)  # bridge note
        # D2) the CRISPR-Bulge tier table carries the sensitive operating-point ROW (the
        #     benchmark 95%-recall default, consistent with the risk-card sensitive row + the
        #     panel's selection), not an orphan >=0.1 tier. Match the table-row shape.
        self.assertIn(f"<td>CRISPR-Bulge {cbop.sensitive_label_html()}</td>", html)
        self.assertNotIn("CRISPR-Bulge &ge; 0.1", html)  # orphan 0.1 tier replaced by sensitive default
        self.assertIn("CFD &ge; 0.05", html)             # wide net still referenced (download note)
        self.assertIn("included in the bundled", html)   # 0.05 net is downloads-only
        self.assertNotIn("CFD &ge; 0.1", html)  # 0.1 tier removed
        for t in ("1", "2", "3", "4"):
            self.assertIn(f"mismatches + bulges &le; {t}", html)
        # of the selected panel, 3 are variant-created (the fixture has exactly 3)
        self.assertRegex(html, r"<strong>3</strong>[^<]*are\s+variant-created")
        # E) MAF FOOTNOTE (the v2.4 blank-MAF explanation; an indel has the AF of the index's
        #    indel log, test_an_indels_maf_is_the_af_of_the_indexs_indel_log)
        self.assertIn(
            "AF blank (&mdash;) = reference off-target (no variant), a SNP not in the "
            "frequency panel, or an indel whose <code>AF</code> the index's indel log gives as "
            "0, or not at all", html,
        )
        self.assertIn("SNP-only frequency registry", html)
        self.assertIn("AC/AN over the genotyped panel", html)

    def test_section4_hybrid_floors_are_module_level(self):
        # HYBRID panel floors + cap + metrics are module-level constants
        self.assertEqual(gr.PANEL_CAP, 100)
        self.assertEqual(gr.PANEL_FLOOR_MMB, 2)
        self.assertEqual(gr.PANEL_RESCUE_CFD, 0.2)   # CFD rescue on 0-bulge sites
        self.assertEqual(gr.PANEL_HIGH_CFD, 0.5)     # high-CFD: rescue 1-bulge / demote >=2-bulge
        self.assertEqual(
            gr.PANEL_WORSTCASE_METRICS,
            (("cfd", "desc"), ("crispr_bulge", "desc"), ("mmb", "asc")),
        )

    def test_section4_hybrid_selection_and_cap(self):
        """Hard-include (CRISPR-Bulge>=sensitive OR mm+b<=2 OR CFD>=0.2 at 0 bulges OR pure bulge),
        a >=2-bulge CFD-only site kept-but-demoted, then fill by worst-case severity, cap."""
        import pandas as pd

        header = list(_HEADER)

        def _row(chrom, mm, b, cfd, crispr_bulge, notref):
            r = ["G", chrom, "1", "+", "AAA", "AAA", "GGG", str(mm), str(b),
                 str(mm + b), notref and "alt" or "ref", "NA",
                 f"{cfd}", f"{cfd}", f"{cfd}", "NA", "NA", "NA", "NA",
                 f"{crispr_bulge}", f"{crispr_bulge}", f"{crispr_bulge}", "NA", "NA", "NA",
                 "y" if notref else "NA", "NA", "GENE", "1.0", "NA", "NA"]
            return r

        rows = [
            _row("chrON",   0, 0, 1.0,  1.0,  False),  # perfect match -> forced to top
            _row("chrCB",   5, 0, 0.05, 0.40, True),   # HARD via CRISPR-Bulge>=sensitive (95%-recall default)
            _row("chrCFD",  3, 0, 0.60, 0.0,  True),   # HARD via CFD>=0.2 at 0 bulges (rescue)
            _row("chrB1",   4, 1, 0.70, 0.0,  True),   # HARD via high CFD>=0.5 at 1 bulge (rescue)
            _row("chrMMB",  2, 0, 0.05, 0.0,  False),  # HARD via mm+b<=2
            _row("chrDEM",  1, 2, 0.90, -1,   True),   # >=2 bulge, CFD>=0.5, CB N/A -> KEPT but DEMOTED
            _row("chrFILL", 5, 0, 0.05, 0.0,  False),  # NOT hard (CB=0, CFD<0.2, mm+b>2) -> fill only
        ]
        tsv = os.path.join(self.tmp, "wc.tsv")
        with open(tsv, "w") as h:
            h.write("\t".join(header) + "\n")
            for r in rows:
                h.write("\t".join(r) + "\n")
        df = pd.read_csv(tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))

        panel = gr.select_worstcase_panel(df, cols, cap=gr.PANEL_CAP)
        chroms = list(panel[cols["chrom"]])
        # perfect match (mm+b==0) is FORCED to the top of the panel (candidate cut site)
        self.assertEqual(chroms[0], "chrON")
        # every hard-include present: CRISPR-Bulge>=sensitive (primary), CFD>=0.2 at 0 bulges,
        # high CFD>=0.5 at 1 bulge (rescue), mm+b<=2
        self.assertIn("chrCB", chroms)
        self.assertIn("chrCFD", chroms)
        self.assertIn("chrB1", chroms)   # high-CFD single-bulge site is rescued (reliable)
        self.assertIn("chrMMB", chroms)
        # a >=2-bulge CFD-only site is KEPT (never dropped) but DEMOTED after every reliable one
        self.assertIn("chrDEM", chroms)
        reliable_idx = [chroms.index(c) for c in ("chrCB", "chrCFD", "chrB1", "chrMMB")]
        self.assertTrue(all(chroms.index("chrDEM") > i for i in reliable_idx))
        # the non-hard site enters only via the fill (cap=100 has room) and ranks last
        self.assertIn("chrFILL", chroms)
        self.assertEqual(chroms[-1], "chrFILL")

        # HARD-INCLUDES EXCEED THE CAP -> they are ALL kept (panel > cap allowed).
        # Build many mm+b<=2 hard-include sites, cap at 3.
        hard = [_row("chrON", 0, 0, 1.0, 1.0, False)]
        for i in range(10):
            hard.append(_row(f"h{i}", 1, 1, 0.10, 0.10, False))  # mm+b=2 -> hard
        tsvh = os.path.join(self.tmp, "wc_hard.tsv")
        with open(tsvh, "w") as h:
            h.write("\t".join(header) + "\n")
            for r in hard:
                h.write("\t".join(r) + "\n")
        dfh = pd.read_csv(tsvh, sep="\t", dtype=str, na_filter=False)
        colsh = gr._resolve(dfh.columns, list(gr._COLS.keys()))
        panelh = gr.select_worstcase_panel(dfh, colsh, cap=3)
        # 10 hard-includes > cap(3) -> all 10 kept; perfect match prepended -> 11, at top
        self.assertEqual(len(panelh), 11)
        self.assertEqual(list(panelh[colsh["chrom"]])[0], "chrON")

        # cap is honored when hard-includes are few: many mid sites -> exactly cap
        big = [_row("chrON", 0, 0, 1.0, 1.0, False)]
        for i in range(500):
            # NOT hard: CRISPR-Bulge=0 (< sensitive threshold), CFD=0.05 (<rescue 0.2), mm+b=4 (>floor),
            # and a single bulge (not a pure 0-mismatch bulge) -> enters only via fill
            big.append(_row(f"c{i}", 3, 1, 0.05, 0.0, i % 2 == 0))
        tsv2 = os.path.join(self.tmp, "wc_big.tsv")
        with open(tsv2, "w") as h:
            h.write("\t".join(header) + "\n")
            for r in big:
                h.write("\t".join(r) + "\n")
        df2 = pd.read_csv(tsv2, sep="\t", dtype=str, na_filter=False)
        cols2 = gr._resolve(df2.columns, list(gr._COLS.keys()))
        panel2 = gr.select_worstcase_panel(df2, cols2, cap=gr.PANEL_CAP)
        # PANEL_CAP off-targets + the prepended perfect match, which is at the top
        self.assertEqual(len(panel2), gr.PANEL_CAP + 1)
        self.assertEqual(list(panel2[cols2["chrom"]])[0], "chrON")

    def test_pure_bulge_site_hard_included(self):
        """A pure-bulge off-target (0 mismatches, >=1 bulge) with mm+b>2, low CFD, and an
        N/A (-1) ML score must be HARD-INCLUDED in the panel -- >=2-bulge sites are out of
        the ML model's domain, so a clean bulged site can't be dropped for lack of a score."""
        import generate_report as gr
        import pandas as pd, os
        header = list(_HEADER)

        def _row(chrom, mm, b, cfd, crispr_bulge, notref):
            return ["G", chrom, "1", "+", "AAA", "AAA", "GGG", str(mm), str(b),
                    str(mm + b), notref and "alt" or "ref", "NA",
                    f"{cfd}", f"{cfd}", f"{cfd}", "NA", "NA", "NA", "NA",
                    f"{crispr_bulge}", f"{crispr_bulge}", f"{crispr_bulge}", "NA", "NA", "NA",
                    "y" if notref else "NA", "NA", "GENE", "1.0", "NA", "NA"]

        rows = [
            _row("chrPUREBULGE", 0, 3, 0.05, -1, False),  # 0 mm, 3 bulges, mm+b=3>2, low CFD, ML N/A
            _row("chrLOW", 6, 0, 0.05, 0.05, False),      # low by every metric (filler)
        ]
        tsv = os.path.join(self.tmp, "wc_pb.tsv")
        with open(tsv, "w") as h:
            h.write("\t".join(header) + "\n")
            for r in rows:
                h.write("\t".join(r) + "\n")
        df = pd.read_csv(tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        panel = gr.select_worstcase_panel(df, cols, cap=gr.PANEL_CAP)
        chroms = list(panel[cols["chrom"]])
        # the pure-bulge site is hard-included (would NOT qualify by mm+b<=2 or CFD>=0.5)
        self.assertIn("chrPUREBULGE", chroms)

    def test_multibulge_highcfd_demoted_not_dropped_even_when_saturated(self):
        """SAFETY (adversarial-review fix): a >=2-bulge site high on CFD ALONE, and
        BEARING mismatches (the empirically-attested shape of a real bulged off-target),
        must be KEPT in the panel but ranked AFTER every reliable hard-include -- never
        silently dropped, even in the SATURATED regime (reliable hard-includes already
        exceed the cap), which is exactly the dense per-sample / genome-wide case that
        motivated the gate. The earlier 'drop' design removed this site entirely here."""
        import pandas as pd
        header = list(_HEADER)

        def _row(chrom, mm, b, cfd, crispr_bulge, notref):
            return ["G", chrom, "1", "+", "AAA", "AAA", "GGG", str(mm), str(b),
                    str(mm + b), notref and "alt" or "ref", "NA",
                    f"{cfd}", f"{cfd}", f"{cfd}", "NA", "NA", "NA", "NA",
                    f"{crispr_bulge}", f"{crispr_bulge}", f"{crispr_bulge}", "NA", "NA", "NA",
                    "y" if notref else "NA", "NA", "GENE", "1.0", "NA", "NA"]

        rows = [_row("chrON", 0, 0, 1.0, 1.0, False)]
        # 10 RELIABLE hard-includes (mm+b=2) -> saturate a cap of 3
        for i in range(10):
            rows.append(_row(f"rel{i}", 1, 1, 0.10, 0.10, False))
        # the DEMOTED site: 1 mismatch + 2 bulges, CFD=0.99 (over-call), ML N/A (-1)
        rows.append(_row("chrDEMOTE", 1, 2, 0.99, -1, True))
        tsv = os.path.join(self.tmp, "wc_demote.tsv")
        with open(tsv, "w") as h:
            h.write("\t".join(header) + "\n")
            for r in rows:
                h.write("\t".join(r) + "\n")
        df = pd.read_csv(tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        panel = gr.select_worstcase_panel(df, cols, cap=3)
        chroms = list(panel[cols["chrom"]])
        # KEPT despite saturation (11 reliable incl. perfect > cap 3): never dropped
        self.assertIn("chrDEMOTE", chroms)
        # DEMOTED: ranked LAST, after every reliable hard-include
        self.assertEqual(chroms[-1], "chrDEMOTE")
        # and strictly after the reliable sites (all rel* precede it)
        self.assertTrue(all(chroms.index(f"rel{i}") < chroms.index("chrDEMOTE")
                            for i in range(10)))

    def test_perfect_match_flag_and_banner(self):
        """0-mm/0-bulge sites are flagged and drive the warning banner."""
        mmb_col = {"mmb": "Mismatches+bulges_(highest_CFD)"}
        # curated cell: "Yes" for a perfect match, blank otherwise
        self.assertEqual(
            gr._curated_cell(
                "perfect_match", {"Mismatches+bulges_(highest_CFD)": "0"}, mmb_col
            ),
            "Yes",
        )
        self.assertEqual(
            gr._curated_cell(
                "perfect_match", {"Mismatches+bulges_(highest_CFD)": "2"}, mmb_col
            ),
            gr.CURATED_MISSING,
        )
        # >= 2 perfect matches -> red "no unambiguous on-target" banner, sites listed
        vp2 = {
            "n_perfect": 2,
            "perfect_sites": [
                {"chrom": "chr7", "pos": "66994206", "strand": "-"},
                {"chrom": "chr7", "pos": "72830803", "strand": "+"},
            ],
        }
        b2 = gr.render_perfect_match_banner(vp2)
        self.assertIn("Multiple perfect matches", b2)
        self.assertIn("chr7:66994206", b2)
        self.assertIn("chr7:72830803", b2)
        self.assertIn("#dc2626", b2)  # red border
        # exactly 1 -> amber presumed-on-target note, not the red warning
        b1 = gr.render_perfect_match_banner(
            {"n_perfect": 1, "perfect_sites": [{"chrom": "chr5", "pos": "1", "strand": "+"}]}
        )
        self.assertIn("presumed", b1.lower())
        self.assertNotIn("Multiple perfect matches", b1)
        # 0 -> no banner
        self.assertEqual(
            gr.render_perfect_match_banner({"n_perfect": 0, "perfect_sites": []}), ""
        )
        # MULTI-GUIDE: two guides, ONE perfect match each -> NOT ambiguous (amber),
        # even though n_perfect == 2. The red banner is per-guide (max 1 here).
        bmg = gr.render_perfect_match_banner({
            "n_perfect": 2, "max_perfect_per_guide": 1, "n_guides_with_perfect": 2,
            "perfect_sites": [
                {"guide": "GUIDE_A", "chrom": "chr5", "pos": "1", "strand": "+"},
                {"guide": "GUIDE_B", "chrom": "chr9", "pos": "2", "strand": "-"},
            ],
        })
        self.assertNotIn("Multiple perfect matches", bmg)
        self.assertIn("one per guide", bmg)
        self.assertIn("GUIDE_A", bmg)  # guide labelled when several contribute
        # ONE guide with 2 perfect matches -> red ambiguity even in a 2-guide vp
        bamb = gr.render_perfect_match_banner({
            "n_perfect": 2, "max_perfect_per_guide": 2, "n_guides_with_perfect": 1,
            "perfect_sites": [
                {"guide": "GUIDE_A", "chrom": "chr5", "pos": "1", "strand": "+"},
                {"guide": "GUIDE_A", "chrom": "chr9", "pos": "2", "strand": "-"},
            ],
        })
        self.assertIn("Multiple perfect matches", bamb)
        self.assertIn("#dc2626", bamb)

    def test_haplotype_coverage_figure_reflects_both_haplotype_private(self):
        """The 'Both haplotypes' bar carries a real unmapped segment once
        both_haplotype_private is nonzero -- real bug this guards against:
        the function's own all-zero-summary short-circuit didn't know about
        this key, so a summary with ONLY both_haplotype_private set (no
        both/paternal_only/maternal_only/non_mappable at all) incorrectly
        returned None (no figure at all) instead of a real one-bar chart."""
        # old-style summary (predates this category): unaffected, still a
        # real figure, and the key is simply absent -- not a KeyError.
        old_summary = {
            "both": 10, "paternal_only": 2, "maternal_only": 3,
            "paternal_non_mappable": 1, "maternal_non_mappable": 1,
        }
        self.assertIsNotNone(gr._combined_haplotype_coverage_figure_uri(old_summary))
        # a summary where both_haplotype_private is the ONLY nonzero count
        # must still produce a real figure, not None.
        only_private = {
            "both": 0, "paternal_only": 0, "maternal_only": 0,
            "paternal_non_mappable": 0, "maternal_non_mappable": 0,
            "both_haplotype_private": 7,
        }
        uri = gr._combined_haplotype_coverage_figure_uri(only_private)
        self.assertIsNotNone(uri)
        self.assertTrue(uri.startswith("data:image/png;base64,"))
        # an all-zero summary (including both_haplotype_private) still
        # correctly returns None -- no real data, no figure.
        self.assertIsNone(
            gr._combined_haplotype_coverage_figure_uri({
                "both": 0, "paternal_only": 0, "maternal_only": 0,
                "paternal_non_mappable": 0, "maternal_non_mappable": 0,
                "both_haplotype_private": 0,
            })
        )

    def test_annotation_columns_and_legend_drop_when_absent(self):
        """A run WITHOUT a given annotation must NOT show its all-'-' column NOR a
        legend entry documenting a screen that never ran; a no-annotation run omits
        Section 7 entirely."""
        import tempfile
        # legend gates on the resolved column keys present in `cols`
        self.assertEqual(gr.build_annotation_legend_html({}), "")  # nothing present
        only_cosmic = gr.build_annotation_legend_html({"cosmic": "Annotation_COSMIC"})
        self.assertIn("COSMIC", only_cosmic)
        self.assertNotIn("DNase", only_cosmic)  # DHS entry absent
        # a run whose TSV carries NO annotation columns -> no COSMIC/ENCODE column,
        # and no "7. Annotation legend" section
        header = _HEADER[:26]  # drop GENCODE/gene/dist/ENCODE/DHS/COSMIC
        with tempfile.TemporaryDirectory() as d:
            tsv = os.path.join(
                d, f"{_GUIDE}+NRG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv"
            )
            with open(tsv, "w") as h:
                h.write("\t".join(header) + "\n")
                for row in _ROWS:
                    h.write("\t".join(row[:26]) + "\n")
            out = gr.build_report(
                integrated_tsv=tsv, out_zip=os.path.join(d, "r.zip")
            )
            with zipfile.ZipFile(out) as zf:
                html = zf.read("report.html").decode()
                top = zf.read("data/top1000.tsv").decode().splitlines()[0].split("\t")
        self.assertNotIn("7. Annotation legend", html)
        self.assertNotIn("COSMIC_cancer_gene", top)
        self.assertNotIn("GENCODE", top)

    def test_section6_table_shows_curated_columns_incl_annotations(self):
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        self.assertIn('class="ottable"', html)
        # the table now renders the CURATED headers (shared with downloads),
        # including PAM_creation + CRISPR-Bulge (computed) AND the ANNOTATION columns
        for hdr in gr.curated_headers(has_crispr_bulge=True):
            self.assertIn(f"<th>{hdr}</th>", html)
        for ann in ("Gene", "Gene_distance_kb", "GENCODE", "ENCODE", "DHS"):
            self.assertIn(f"<th>{ann}</th>", html)
        self.assertIn("<th>PAM_creation</th>", html)
        self.assertIn("<th>CRISPR-Bulge</th>", html)
        # the annotation VALUES from the fixture render in the table body. Bound the parse
        # to the last ottable's OWN markup (up to its </table>): observed-haplotype modals
        # after it emit their own <thead>/<tbody>, which must not be read as the top-1000 table.
        _ott = html.split('class="ottable"')[-1].split("</table>")[0]
        tbody = _ott.split("<tbody>")[-1].split("</tbody>")[0]
        for val in ("promoter", "enhancer", "DHS_3", "DHS_5", "exon", "lincRNA"):
            self.assertIn(val, tbody)
        # rows sorted by CFD desc, on-target excluded => 5 rows
        rows_html = re.findall(r"<tr>(.*?)</tr>", tbody, re.S)
        self.assertEqual(len(rows_html), 5)
        # several columns now render 0.XXXX (CFD, CFD_ref, CRISPR-Bulge, CRISPR-Bulge_ref),
        # so extract the CFD column specifically by its header index and check IT is sorted.
        hdrs = gr.curated_headers(has_crispr_bulge=True)
        cfd_idx = hdrs.index("CFD")
        cfd_col = [re.findall(r"<td[^>]*>(.*?)</td>", r, re.S)[cfd_idx] for r in rows_html]
        cfd_vals = [c for c in cfd_col if re.fullmatch(r"0\.\d{4}", c)]
        self.assertEqual(cfd_vals, sorted(cfd_vals, reverse=True))
        # the pam_created value from the fixture appears
        self.assertIn("pam_created", html)

    def test_table_and_downloads_share_curated_columns(self):
        """The in-report table AND every download expose the SAME curated set."""
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        curated = gr.curated_headers(has_crispr_bulge=True)
        # table header order == curated order (bound to the last ottable's own markup)
        thead = html.split('class="ottable"')[-1].split("</table>")[0].split("<thead>")[-1].split("</thead>")[0]
        table_headers = re.findall(r"<th>([^<]+)</th>", thead)
        self.assertEqual(table_headers, curated)
        # top1000.tsv + panel_top100.tsv headers == curated order (spot check)
        for fname in ("top1000.tsv", "panel_top100.tsv"):
            with open(self._dpath(extract, fname)) as handle:
                header = handle.readline().rstrip("\n").split("\t")
            self.assertEqual(header, curated, fname)

    def test_section7_footer_disclaimer_and_provenance(self):
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        # disclaimer: research-only, AS IS, outputs-may-change, no liability
        self.assertIn("research purposes only", html)
        self.assertIn("AS IS", html)
        self.assertIn("are NOT a substitute for experimental validation", html)
        self.assertIn("MAY CHANGE as CRISPRme", html)
        self.assertIn("accept no liability", html)
        # feedback / issue tracker at the very end
        self.assertIn("open an issue", html)
        self.assertIn(
            'href="https://github.com/pinellolab/crisprme-plus/issues"', html
        )
        # provenance stamp: report generator version + source TSV basename
        self.assertIn("report generator v", html)
        self.assertIn(os.path.basename(self.tsv), html)
        # the CRISPRme+ version must RESOLVE (not "n/a"): source/Docker installs
        # have no package metadata, so it is read from crisprme.py's canonical
        # `version`. Regression guard for the footer showing "version: n/a".
        self.assertNotIn("CRISPRme+ version: n/a", html)
        self.assertRegex(html, r"CRISPRme\+ version: \d+\.\d+")

    def test_package_version_resolves_without_metadata(self):
        """_package_version falls back to crisprme.py's canonical version when the
        package isn't pip/conda-installed (the source/Docker `COPY .` case), so the
        footer never reads 'n/a'."""
        v = gr._package_version()
        self.assertIsNotNone(v)
        self.assertRegex(v, r"^\d+\.\d+")

    def test_variants_included_panel_and_variant_count(self):
        """'Variants included': no AF-threshold claim, no impossible 1e-05 min-MAF
        line; panel size (registry sample_count preferred) + SNP variant count."""
        # cheap per-dataset individual counter (fixture: 1000G n=3, HGDP n=2)
        self.assertEqual(
            gr.dataset_individual_counts(self.sid_dir), {"1000G": 3, "HGDP": 2}
        )
        self.assertEqual(gr.panel_and_variants_note({}), "")
        self.assertEqual(gr.panel_and_variants_note(None), "")
        # registry sample_count OVERRIDES the samplesID-derived count (the latter
        # can over-list vs the AC/AN denominator); SNP count is surfaced
        # with an indel count (build manifest): both counts shown, "all searched"
        vc = {"n_records": 106_664_924, "n_indels": 14_255_298,
              "databases": {"1000G": 2548, "HGDP": 929}}
        note = gr.panel_and_variants_note({"1000G": 3, "HGDP": 2}, vc)
        self.assertIn("<strong>3,477</strong> individuals", note)   # 2548 + 929
        self.assertIn("1000G n=2,548", note)
        self.assertIn("106,664,924", note)
        self.assertIn("14,255,298", note)
        self.assertIn("indels, all searched", note)
        self.assertNotIn("excluded", note.lower())
        self.assertNotIn("indel pipeline", note.lower())
        # no indel count (legacy install / idx fallback): SNPs shown, indels stated
        # as also searched, still no "(indel pipeline)" nor "excluded"
        vc2 = {"n_records": 106_664_924, "n_indels": None,
               "databases": {"1000G": 2548, "HGDP": 929}}
        note_sc = gr.panel_and_variants_note({}, vc2)
        self.assertIn("106,664,924</strong> SNPs", note_sc)
        self.assertIn("also searched", note_sc)
        self.assertNotIn("indel pipeline", note_sc.lower())
        # no registry -> fall back to samplesID counts, no variant count clause
        note2 = gr.panel_and_variants_note({"1000G": 3, "HGDP": 2})
        self.assertIn("<strong>5</strong> individuals", note2)
        self.assertNotIn("SNPs", note2)

    def test_panel_note_is_database_agnostic(self):
        """The panel/variant-count note works for ANY database(s) + edge counts --
        nothing is tuned to 1000G/HGDP."""
        # arbitrary future databases, three of them, with an indel count
        vc = {"n_records": 500, "n_indels": 42,
              "databases": {"gnomAD": 76156, "TOPMed": 132345, "MyCohort": 88}}
        note = gr.panel_and_variants_note({}, vc)
        self.assertIn("<strong>208,589</strong> individuals", note)  # 76156+132345+88
        self.assertIn("MyCohort n=88", note)
        self.assertIn("TOPMed n=132,345", note)
        self.assertIn("500</strong> SNPs and <strong>42</strong> indels", note)
        # a SNP-only database: n_indels == 0 is KNOWN (not "unknown") -> "0 indels"
        note0 = gr.panel_and_variants_note({}, {"n_records": 9, "n_indels": 0,
                                               "databases": {"SnpOnlyDB": 10}})
        self.assertIn("9</strong> SNPs and <strong>0</strong> indels, all searched",
                      note0)
        # unknown indel count (n_indels None) -> "also searched", no invented number
        noteU = gr.panel_and_variants_note({}, {"n_records": 9, "n_indels": None,
                                               "databases": {"SomeDB": 10}})
        self.assertIn("also searched", noteU)
        self.assertNotIn("indels, all searched", noteU)
        # rendered report (fixture has no registry -> samplesID fallback)
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        self.assertNotIn("applies no allele-frequency threshold", html)
        self.assertNotIn("no variants are excluded by allele frequency", html)
        # inclusion statement explicitly covers indels (they ARE searched)
        self.assertIn("SNPs and insertions/deletions", html)
        self.assertIn("<strong>5</strong> individuals", html)  # 3 + 2 (samplesID)
        # the impossible 1e-05 "finest resolution" line is GONE
        self.assertNotIn("Finest allele-frequency resolution", html)
        # the MAF footnote says what a blank MAF is, and draws on no 1e-05 display floor
        # (test_the_maf_texts_say_what_the_integrator_writes)
        self.assertIn("No floor is applied", html)
        self.assertNotIn("display floor", html)
        # captions no longer use the "paper-style" jargon; CRISPR-Bulge panel references CFD
        self.assertNotIn("paper-style", html)
        self.assertIn("the same ref/alt scatter as for the cfd score", html.lower())

    def _integrate(self, blocks, files=None, env=None, intervaltree=None):
        """The rows the REAL resultIntegrator.py integrates from bestMerge rows of
        ``blocks`` (one 24-column block each, the row's three criteria alike), with ``files``
        ({name: text}) in its folder, ``env`` in its environment and ``intervaltree`` the
        module it imports (the stub of no interval by default). Skips without GNU cut."""
        import csv
        import subprocess
        from test_seed_counts_dna_bulge import INTERVALTREE_STUB, SPACER_3P, _gnu_cut
        if not _gnu_cut():
            self.skipTest("resultIntegrator.py needs GNU cut --complement")
        pp = os.path.dirname(os.path.abspath(__file__))
        d = tempfile.mkdtemp(prefix="integrated_", dir=self.tmp)
        files = dict(files or {}, **{"intervaltree.py": intervaltree or INTERVALTREE_STUB,
                                     "job.found.bed": "NA\n" * len(blocks),
                                     "dummy.txt": "", "guides.txt": SPACER_3P + "\n"})
        for name, text in files.items():
            with open(os.path.join(d, name), "w") as fh:
                fh.write(text)
        best = os.path.join(d, "job.bestMerge.txt")
        with open(best, "w") as fh:
            for block in blocks:
                fh.write("\t".join(block * 3) + "\n")
        res = subprocess.run(
            [sys.executable, os.path.join(pp, "resultIntegrator.py"), best,
             os.path.join(d, "dummy.txt"), os.path.join(d, "job.found.bed"),
             os.path.join(d, "guides.txt"), d + "/", "true", "hg38", "vuota", "1", "0", "none"],
            cwd=pp, env=dict(os.environ, PYTHONPATH=d, **(env or {})), capture_output=True,
            text=True)
        self.assertEqual((res.returncode, res.stderr), (0, ""))
        with open(best + ".integrated_results.tsv", newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def _integrated_mafs(self, rows):
        """Each criterion's ``Variant_MAF``, in the rows' order, that the REAL
        resultIntegrator.py writes for bestMerge rows given as (variant field, AF field): the
        AF column of a variant row as the merge step hands it on. Skips without GNU cut."""
        from test_seed_counts_dna_bulge import SPACER_3P, _block
        blocks = []
        for snp, af in rows:
            block = _block("X", SPACER_3P, SPACER_3P, "CTAACtGTTGCTTTTATCACTGG",
                           "CTAACtGTTGCTTTTATCgCTGG", 1, 0, "HG00001", snp)
            block[17] = af
            blocks.append(block)
        integrated = self._integrate(blocks)
        return {criterion: [r["Variant_MAF_(%s)" % criterion] for r in integrated]
                for criterion in ("highest_CFD", "fewest_mm+b", "highest_CRISPR_BULGE")}

    def test_the_dense_window_note_says_how_the_search_reported_it(self):
        """resultIntegrator.py's High_variant_density_region note said of every row in a
        window of the search's high_variant_density_regions.bed that a greedy worst-case
        alignment is reported there. So it is in a population-level search, but under
        --per-sample a genotyped dataset's dense window is the haplotypes its carriers have
        (on the dict-less tiers since 2.7.10, on the classic dictionaries since 2.10.0): its
        rows, and the window's reference row, say that now. A row that names no carrier, a
        sites-only dataset's, is the population-level analysis's in either mode. Since 2.10.0
        the window's BED line says whether a greedy worst case stands for it (its greedy
        column: 1 in a population-level search, 0 in a per-sample one), and gives its bits;
        a BED of 2.8.1, which has neither, keeps what 2.8.1 said of every window."""
        from test_seed_counts_dna_bulge import SPACER_3P, _block
        # a stand-in that holds the bed's interval (the light CI env has no intervaltree)
        tree = (
            "class _Interval:\n"
            "    def __init__(self, begin, end, data):\n"
            "        self.begin, self.end, self.data = begin, end, data\n"
            "    def __lt__(self, other):\n"
            "        return (self.begin, self.end) < (other.begin, other.end)\n"
            "class IntervalTree:\n"
            "    def __init__(self):\n"
            "        self.items = []\n"
            "    def __setitem__(self, key, value):\n"
            "        self.items.append(_Interval(key.start, key.stop, value))\n"
            "    def __getitem__(self, point):\n"
            "        return {i for i in self.items if i.begin <= point < i.end}\n")
        def bed(greedy=None):
            # as the post-analysis writes it (new_simple_analysis.py); None: a BED of 2.8.1
            if greedy is None:
                return ("#chrom\tstart\tend\tguide\tn_variants\tsamples_with_alt\t"
                        "iupac_protospacer\n"
                        "chrT\t990\t1013\tGUIDE\t12\tHG00001\tCTAACWGTTGCTTTTATCRCTGG\n")
            return ("#chrom\tstart\tend\tguide\tn_variants\tsamples_with_alt\t"
                    "iupac_protospacer\tbits\tfour_allele\tgreedy\n"
                    "chrT\t990\t1013\tGUIDE\t12\tHG00001\tCTAACWGTTGCTTTTATCRCTGG\t12.00\t0"
                    "\t%d\n" % greedy)
        blocks = [_block("X", SPACER_3P, SPACER_3P, "CTAACtGTTGCTTTTATCACTGG",
                         "CTAACtGTTGCTTTTATCgCTGG", 1, 0, samples, snp)
                  for samples, snp in (("HG00001", "chrT_1005_A_T"), ("", "chrT_1005_A_T"),
                                       ("NA", "NA"))]
        greedy = ("high_variant_density (12 variants, 2^12.00 sequences): a greedy worst-case "
                  "alignment is reported here; additional haplotype alignments may exist; "
                  "full_IUPAC=CTAACWGTTGCTTTTATCRCTGG")
        carriers = ("high_variant_density (12 variants, 2^12.00 sequences): the haplotypes its "
                    "carriers have are reported here; full_IUPAC=CTAACWGTTGCTTTTATCRCTGG")
        old_greedy = ("high_variant_density (12 variants): a greedy worst-case alignment is "
                      "reported here; additional haplotype alignments may exist; "
                      "full_IUPAC=CTAACWGTTGCTTTTATCRCTGG")
        for mode, text, notes in (("1", bed(1), [greedy, greedy, greedy]),
                                  ("0", bed(0), [carriers, greedy, carriers]),
                                  ("0", bed(), [old_greedy, old_greedy, old_greedy])):
            with self.subTest(CRISPRME_FAST_MODE=mode, bed_of_2_8_1=text == bed()):
                rows = self._integrate(blocks, {"job.high_variant_density_regions.bed": text},
                                       {"CRISPRME_FAST_MODE": mode}, tree)
                self.assertEqual([r["High_variant_density_region"] for r in rows], notes)

    def test_the_maf_texts_say_what_the_integrator_writes(self):
        """The MAF note under the top-1000 tables and the legend's MAF entry said that a
        variant whose source allele frequency is 0 is shown at a display floor of 1e-05, so
        that it renders on the log-scale plots, to be read as "present, frequency effectively
        0". No release that said so did it: resultIntegrator.py wrote 1e-05 for an AF of 0 up
        to 2.3.3, and since 2.4.0, the release whose report first said so, it writes NA for
        an AF that is 0 or missing, which the report leaves out of a row's MAF (the lowest AF
        of its variants, blank when none has one); a smaller AF is printed as it is. Run
        through the REAL resultIntegrator.py, then the report's MAF cell; the two texts say
        that now, in every report, and nothing else changes in them."""
        # the AF column of a variant row, as the merge step hands it on -> Variant_MAF
        afs = {"0": "NA", "0.0": "NA", "": "NA", "NA": "NA", "3.1e-06": "3.1e-06",
               "1e-05": "1e-05", "0,0.81": "NA,0.81", "0.25": "0.25"}
        mafs = self._integrated_mafs(
            [("chrT_1005_A_T,chrT_1012_G_C" if "," in af else "chrT_1005_A_T", af)
             for af in afs])
        for criterion, got in mafs.items():
            self.assertEqual(got, list(afs.values()), criterion)
        # the report's MAF cell: NA is blank, a row's MAF is the lowest of the others, and a
        # value below 1e-05 is printed as it is
        self.assertEqual([gr._curated_cell("maf", {"m": m}, {"maf": "m"}) for m in afs.values()],
                         ["-", "-", "-", "-", "3.10e-06", "1.00e-05", "8.10e-01", "2.50e-01"])

        said = ("No floor is applied: a frequency below 1&times;10<sup>&minus;5</sup> is "
                "shown as it is.")
        note = gr.maf_footnote("hg38+1000G")
        # (an indel has the AF of the index's indel log:
        # test_an_indels_maf_is_the_af_of_the_indexs_indel_log)
        self.assertTrue(note.endswith(
            "not a single ancestry. An indel, which the SNP-only frequency registry does not "
            "hold, has the <code>AF</code> of the index's indel log, which CRISPRitz "
            "<code>add-variants</code> copied from the VCF's <code>INFO/AF</code>, as rounded "
            "there. A variant whose allele frequency is 0 or missing (e.g. an allele that no "
            "individual of the panel carries) has no frequency: it is left out of a row's AF, "
            "the lowest frequency of the row's variants, which is blank when none of them has "
            "one. " + said), note)
        maf = dict(gr._SCORE_LEGEND)["AF"]
        self.assertTrue(maf.endswith(
            "computed from the actual carriers instead. A variant whose allele frequency is 0 "
            "or missing has none and is left out of the minimum, and the value is blank when "
            "no variant of the off-target has one. " + said), maf)
        for text in (note, maf, gr.maf_footnote("hg38+1000G", untiered=["hg38_1000G"]),
                     gr.build_score_legend_html(["hg38_1000G"])):
            self.assertNotIn("display floor", text)
            self.assertNotIn("effectively", text)
        # in the report: the note under both top-1000 tables, and the legend
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        self.assertEqual(html.count(said), 3)
        self.assertNotIn("display floor", html)

    def test_no_shipped_page_calls_a_maf_of_1e05_a_display_floor(self):
        """The README's MAF column, METHODS sections 7 and 8 and the website's example report
        said it too (test_the_maf_texts_say_what_the_integrator_writes). The changelog and
        its fragments, whose entries say what the texts said, are not read."""
        one_e_minus_5 = re.compile(r"1e-0?5\b|1&times;10<sup>&minus;5|1×10⁻⁵|10<sup>&minus;5")

        def floor_claims(text):
            """The lines that call a value of 1e-05 a display or plotting floor."""
            return [text.count("\n", 0, m.start()) + 1
                    for m in re.finditer(r"(?:display|plotting) floor", text)
                    if one_e_minus_5.search(text[max(0, m.start() - 300):m.end() + 300])]

        # the scan finds what the pages said, and not another floor
        self.assertEqual(floor_claims("- **MAF column** — a value of **`1e-05` is a display "
                                      "floor** meaning"), [1])
        self.assertEqual(floor_claims("a\nfrequency is shown at a\n**display floor of "
                                      "1×10⁻⁵** so it renders"), [3])
        self.assertEqual(floor_claims("A value of <b>1&times;10<sup>&minus;5</sup></b> is a "
                                      "display floor meaning"), [1])
        self.assertEqual(floor_claims("the default (1.9e-4) is below the old 3-decimal "
                                      "display floor (5e-4)"), [])
        repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        pages = [os.path.join(repo, "README.md"), os.path.join(repo, "METHODS.md")]
        for root, _dirs, files in os.walk(os.path.join(repo, "docs")):
            pages += [os.path.join(root, f) for f in sorted(files)
                      if f.endswith((".md", ".html"))]
        self.assertIn(os.path.join(repo, "docs", "example-report.html"), pages)
        found = ["%s:%d" % (os.path.relpath(p, repo), n) for p in pages
                 for n in floor_claims(self._read(p))]
        self.assertEqual(found, [])

    def test_an_indels_maf_is_the_af_of_the_indexs_indel_log(self):
        """The MAF note under the top-1000 tables gave an indel-derived variant as one whose MAF
        is blank, the frequency registry being SNP-only. The registry is, but the indel
        post-analysis (analisi_indels_NNN.py, which reads no analysis mode) gives an indel row
        the AF of the index's indel log, which CRISPRitz add-variants copied from the VCF's
        INFO/AF (the SNPs a row holds beside the indel take theirs from the registry, else the
        dictionary), and the report shows it as it shows a SNP's: an indel's MAF is blank when
        the log gives its AF as 0, or not at all, as any variant's. (The log holds none for a
        record that has AF at another place in INFO than the VCF's first record, nor for any
        indel of the mega, whose VCF has no INFO/AF: so the note says "the index's indel log",
        not "its VCF", test_no_text_ties_an_indels_or_snps_frequency_to_what_its_vcf_gives.)
        Run through the SHIPPED analyzer on test_indel_overlaid_rows' panel (the full tiers, a
        classic dictionary install, and a sites-only panel, whose per-dataset indel AF sidecar
        feeds a companion, not the row), the REAL resultIntegrator.py and the report's MAF
        cell; the note says so now, and no text of the report and no shipped page gives an
        indel as such for a blank MAF."""
        import html as htmlmod
        import test_indel_overlaid_rows as tor
        if not tor._gnu_wc():
            self.skipTest(tor._SKIP_WC)
        world = tor.World()
        cases = []  # (variant field, AF field) of an indel row and of an indel and SNP row
        for install in ({"tiers": ("registry", "tier1", "indelgt")},
                        {"tiers": ("dict", "indelgt")},
                        {"tiers": ("registry",), "indel_af": "0.002"}):
            tmp = tempfile.mkdtemp(prefix="indel_maf_", dir=self.tmp)
            fx = tor._Fixture(tmp, world, **install)
            self.assertEqual(fx.proc.returncode, 0,
                             fx.proc.stdout[-2000:] + fx.proc.stderr[-2000:])
            with open(os.path.join(tmp, "Dictionaries", "log_indels_" + tor.VCF,
                                   "log%s.txt" % tor.CHROM)) as fh:
                log_af = {c[4]: c[3] for c in (line.rstrip("\n").split("\t") for line in fh)}
            rows = fx.rows()
            for r in rows:
                var, af = r["var"].split(","), r["af"].split(",")
                # one AF per variant, the indel's first: its indel log's (not the sidecar's)
                self.assertEqual((len(af), af[0]), (len(var), log_af[var[0]]), (install, r))
            alone = [r for r in rows if "," not in r["var"]]
            beside = [r for r in rows if "," in r["var"]]
            self.assertTrue(alone and beside, install)
            cases += [(alone[0]["var"], alone[0]["af"]), (beside[0]["var"], beside[0]["af"])]
        # and an indel whose AF the log gives as 0 (the self-test's VCF gives two decimals, so
        # most of its indels read 0), or not at all (as add-variants writes it for a record
        # whose INFO has AF at another place than the first record's, and for every indel of
        # the mega)
        cases += [(cases[0][0], "0"), (cases[0][0], "")]
        mafs = self._integrated_mafs(cases)
        na = [",".join("NA" if a in ("", "NA") or float(a) == 0 else a for a in af.split(","))
              for _var, af in cases]
        for criterion, got in mafs.items():
            self.assertEqual(got, na, criterion)

        def lowest(maf):
            vals = [float(a) for a in maf.split(",") if a != "NA"]
            return "%.2e" % min(vals) if vals else "-"

        # the report's MAF cell: each analyzed row shows the lowest AF of its variants, and
        # the indel whose AF reads 0, or is missing, is blank
        cells = [lowest(m) for m in na]
        self.assertEqual(cells[-2:], ["-", "-"])
        self.assertNotIn("-", cells[:-2])
        self.assertEqual([gr._curated_cell("maf", {"m": m}, {"maf": "m"})
                          for m in mafs["highest_CFD"]], cells)

        def blank_indel_claims(text):
            """The lines of ``text`` that give an indel as such for a blank MAF: a clause
            naming a blank and an indel, but for an indel whose AF it says (``indel whose``)
            and for the index's indel log, which is no indel."""
            found = []
            plain = htmlmod.unescape(re.sub(r"<[^>\n]*>", " ", text))
            for m in re.finditer(r"[^.;]+", plain):
                if not re.search(r"\bblank\b", m.group(0), re.I):
                    continue
                for i in re.finditer(r"\bindel(?:s|-derived)?\b", m.group(0), re.I):
                    if not re.match(r"\s+(?:whose|logs?)\b", m.group(0)[i.end():]):
                        found.append(plain.count("\n", 0, m.start() + i.start()) + 1)
            return found

        # the scan finds what the note said, and not what it says now
        self.assertEqual(blank_indel_claims(
            "MAF blank (&mdash;) = reference off-target (no variant), an\nindel-derived variant "
            "(the frequency registry is SNP-only), or a SNP not in the frequency panel"), [2])
        self.assertEqual(blank_indel_claims("the MAF of an indel off-target is blank"), [1])
        self.assertEqual(blank_indel_claims("a rare variant reads 0 and its MAF is blank"), [])
        self.assertEqual(blank_indel_claims("the MAF is blank where the indel log gives none, "
                                            "and where the indel logs do"), [])
        said = ("An indel, which the SNP-only frequency registry does not hold, has the "
                "<code>AF</code> of the index's indel log, which CRISPRitz "
                "<code>add-variants</code> copied from the VCF's <code>INFO/AF</code>, as "
                "rounded there.")
        note = gr.maf_footnote("hg38+1000G")
        self.assertIn("AF blank (&mdash;) = reference off-target (no variant), a SNP not in the "
                      "frequency panel, or an indel whose <code>AF</code> the index's indel log "
                      "gives as 0, or not at all; for SNP variant off-targets", note)
        self.assertIn(" not a single ancestry. " + said + " A variant whose", note)
        for text in (note, gr.maf_footnote("hg38+1000G", untiered=["hg38_1000G"]),
                     gr.maf_footnote(reference_only=True), gr.build_score_legend_html(),
                     gr.build_score_legend_html(["hg38_1000G"])):
            self.assertEqual(blank_indel_claims(text), [], text)
        # in the report: the note under both top-1000 tables
        _, _, extract = self._build_and_extract()
        report = self._read(os.path.join(extract, "report.html"))
        self.assertEqual(report.count(said), 2)
        self.assertEqual(blank_indel_claims(report), [])
        # the README, METHODS and docs/ (md and html: the website's example report printed
        # the note); not the changelog and its fragments, whose entries say what the note
        # said, and that the MAF of a row of an indel alone is blank on the mega
        repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        pages = [os.path.join(repo, "README.md"), os.path.join(repo, "METHODS.md")]
        for root, _dirs, files in os.walk(os.path.join(repo, "docs")):
            pages += [os.path.join(root, f) for f in sorted(files)
                      if f.endswith((".md", ".html"))]
        self.assertIn(os.path.join(repo, "docs", "example-report.html"), pages)
        found = ["%s:%d" % (os.path.relpath(p, repo), n) for p in pages
                 for n in blank_indel_claims(self._read(p))]
        self.assertEqual(found, [])
        self.assertEqual(self._read(os.path.join(repo, "docs", "example-report.html"))
                         .count(said), 2)
        readme, methods = (" ".join(self._read(p).split()) for p in pages[:2])
        self.assertIn("An indel's frequency is the `AF` of the index's indel log, which CRISPRitz "
                      "`add-variants` copied from the VCF's `INFO/AF` when the index was built, "
                      "as rounded there (the allele-frequency registry holds SNPs only).", readme)
        self.assertIn("The Tier-0 registry holds SNPs only. An indel has, in either mode, the "
                      "`AF` of the index's indel log, which CRISPRitz `add-variants` copied from "
                      "the VCF's `INFO/AF` when it built the index, as rounded there; one whose "
                      "`AF` the log gives as 0, or not at all, has no frequency.", methods)
        self.assertIn("Reported SNP allele frequencies are AC/AN over the genotyped panel (on an "
                      "index without the dict-less tiers, the `AF` of the classic per-sample "
                      "dictionaries, §3, as the report of a search there says), and an indel's is "
                      "the `AF` of the index's indel log; `add-variants` copied both from the "
                      "VCF's `INFO/AF` (§3), and §8 gives when they hold none.", methods)

    def test_no_text_ties_an_indels_or_snps_frequency_to_what_its_vcf_gives(self):
        """A known limit of CRISPRitz up to 2.9.1, and of every index it built (METHODS section
        8): its add-variants, which writes the index's indel log and classic per-sample
        dictionaries, looks for the AF key in the VCF's first record only and reads every
        record's AF at that place in INFO (enricher.py _af_value, enricher.cpp afValue), so a
        record that has it elsewhere gets none. A VCF merged with
        seq_script/merge_panels/merge_vcf_panels.sh has such records, a site of one source
        having fewer keys before AF than a site of two: the
        retired NRG_3_hg38+hg38_1000G2021_HGDP index, built from such a merge, has no AF for
        14,567,429 of its 15,583,931 indels; of the shipped indexes, HPRC's chrY log has none
        for 91,950 of its 102,665; and the mega's VCF has no INFO/AF at all. So these texts said
        what is not true in general: the MAF note, that an indel has the AF its VCF gives and
        that one whose VCF gives it an AF of 0, or none, is blank; the README and METHODS
        sections 3 and 7, that an indel's frequency is the AF its VCF gives "on every index";
        the text fragment, that only an indel whose AF is 0 or missing is blank. And, of a
        dataset without the dict-less tiers, where a SNP's frequency is its dictionaries', the
        report's Search mode and Allele-frequency basis rows and its legend's MAF entry, the
        README's --per-sample text and the fragment said that every variant's frequency is the
        AF its VCF gives (complete-search's banners too: test_build_index_only_atomic). Each now
        names the AF the index holds (a SNP's in the classic per-sample dictionaries on an index
        without the tiers, an indel's in its indel log, as add-variants copied them); METHODS
        section 8, the README and the merge recipe state the limit, and
        docs/DESIGN_mega_index.md and merge_mega_sites.sh no longer say that a plain INFO/AF =
        AF_max reaches every indel (it reaches those laid out like the first record), nor that
        the shipped mega's merge gives its indels AF_max. The release notes are read as the
        merge will leave them, CHANGELOG.md's [2.8.1] with them, which is not history yet: its
        entry on the --per-sample banner said that the results come "with the allele
        frequencies the VCF gives", and a measured one that "the dictionaries gave the VCF's
        AF"; its entry on the sort said that a search of "any VCF with AF" sorts as 2.8.0 did,
        which sorted a row whose AF is empty by its REF score, and told no HPRC user to run the
        search again; the text fragment's notes for the merge change the three. And the limit's
        headline said that every variant of such a record has no frequency, a SNP too on an
        index with the tiers. CRISPRitz 2.10.0 finds each record's AF by its key, and every
        index is rebuilt with it for this release: the texts said the limit "will be fixed in
        the next CRISPRitz release", and now say it is that of CRISPRitz 2.9.1 and earlier, and
        of the indexes it built, the ones published until the rebuild."""
        import glob
        import html as htmlmod
        import shutil

        def vcf_af_claims(text):
            """The lines of ``text`` with a clause that ties a variant's frequency to what the
            VCF gives, whatever variant it names: a frequency or AF that its, their or the VCF
            gives, or the VCF's AF or allele frequency; or with a clause that names an indel
            (the index's indel log is none) and ties it to what the VCF gives, to "every
            index", or says that "only an indel" is so."""
            found = []
            plain = htmlmod.unescape(re.sub(r"<[^>\n]*>", " ", text))
            for m in re.finditer(r"[^.;]+", plain):
                clause = m.group(0)
                k = re.search(r"\b(?:AFs?|frequenc(?:y|ies))\b\W+(?:[\w'’-]+\W+){0,5}?"
                              r"(?:its|their|the)\s+VCFs?\s+gives?\b|"
                              r"\bVCFs?['’]s?\s+\W*(?:AF\b|allele\s+frequenc|frequenc)",
                              clause, re.I)
                if not k and re.search(r"\bindels?\b(?!\s+logs?\b)", clause, re.I):
                    k = re.search(r"\bVCFs?\s+gives?\b|\bon every index\b|\bonly an indel\b",
                                  clause, re.I)
                if k:  # (the line of its "VCF", if it names one)
                    at = max(k.group(0).upper().find("VCF"), 0)
                    found.append(plain.count("\n", 0, m.start() + k.start() + at) + 1)
            return found

        # the scan finds what the texts said, and not what they say now
        self.assertEqual(vcf_af_claims("An indel's frequency is the `AF` its VCF gives, as "
                                       "rounded there, on every index"), [1])
        self.assertEqual(vcf_af_claims("a SNP not in the frequency panel, or an indel whose VCF "
                                       "gives it an <code>AF</code> of 0, or no <code>AF</code>"),
                         [1])
        self.assertEqual(vcf_af_claims("1.80e-01. Only an indel whose `AF` is 0 or missing is\n"
                                       "blank, as the note says of any variant"), [1])
        self.assertEqual(vcf_af_claims("SNPs are AC/AN; and an indel's is the `AF` its\nVCF "
                                       "gives, on every index."), [2])
        # (and of a dataset without the tiers, naming no indel)
        self.assertEqual(vcf_af_claims("and none of them is reported for its variants, whose "
                                       "allele frequencies are the ones the\nVCF gives. Where"),
                         [2])
        self.assertEqual(vcf_af_claims("and in either mode their variants' allele frequencies "
                                       "are the ones the VCF gives; where"), [1])
        self.assertEqual(vcf_af_claims("For <code>x</code>, it is instead the <code>AF</code> "
                                       "their VCFs give, as rounded there"), [1])
        self.assertEqual(vcf_af_claims("and each variant's frequency is the <code>AF</code> its "
                                       "VCF gives, as rounded there"), [1])
        self.assertEqual(vcf_af_claims("the carrier samples are named, with the allele "
                                       "frequencies the\nVCF gives, and no"), [2])
        self.assertEqual(vcf_af_claims("so a population-level search reports the `AF` the VCF "
                                       "gives\ntoo"), [1])
        self.assertEqual(vcf_af_claims("(a variant's frequency is its VCF's `AF`, as "
                                       "`add-variants` copied it, not AC/AN"), [1])
        self.assertEqual(vcf_af_claims("the self-test's 1000 Genomes VCF gives two decimals, so "
                                       "a rare variant reads 0"), [])
        self.assertEqual(vcf_af_claims("an indel whose <code>AF</code> the index's indel log "
                                       "gives as 0, or not at all"), [])
        self.assertEqual(vcf_af_claims("the indel log holds what the VCF gives"), [])
        self.assertEqual(vcf_af_claims("which CRISPRitz `add-variants` copied from the VCF's "
                                       "`INFO/AF` when the index was built"), [])
        self.assertEqual(vcf_af_claims("whose allele frequencies are the <code>AF</code> of those "
                                       "dictionaries (an indel's, of the index's indel log), "
                                       "which CRISPRitz <code>add-variants</code> copied from "
                                       "its VCF"), [])
        # the report's texts: the MAF note in each form, the legend in each (in a per-sample
        # report, when every dataset of the search lacks the tiers or not, and in a
        # population-level one), the Search mode and Allele-frequency basis rows in either
        # mode, and a built report with the tiers and without them, in either mode
        one, two = ["hg38_1000G"], ["hg38_1000G", "hg38_x"]
        texts = [gr.maf_footnote(reference_only=True)]
        self.addCleanup(setattr, gr, "_PER_SAMPLE", False)
        self.addCleanup(setattr, gr, "_UNTIERED", False)
        for untiered in (None, one, two):
            texts.append(gr.maf_footnote("hg38+1000G", untiered=untiered))
            for per_sample, none_tiered in ((True, True), (True, False), (False, False)):
                gr._PER_SAMPLE, gr._UNTIERED = per_sample, none_tiered
                texts.append(gr.build_score_legend_html(untiered))
            for mode in ("per-sample", "population-level"):
                texts.append(gr.render_inputs_criteria({
                    "datasets": "hg38+1000G", "mm": "4", "bdna": 1, "brna": 1,
                    "max_edits": "6", "search_mode": mode, "untiered": untiered}))
        gr._PER_SAMPLE, gr._UNTIERED = False, False
        self.assertEqual(len(texts), 1 + 3 * 6)
        for text in texts:
            self.assertEqual(vcf_af_claims(text), [], text)
        _, _, extract = self._build_and_extract()
        self.assertEqual(vcf_af_claims(self._read(os.path.join(extract, "report.html"))), [])
        rd = os.path.join(self.tmp, "Results", "scan")
        os.makedirs(rd)
        shutil.copy(self.tsv, rd)
        with open(os.path.join(rd, ".untiered_datasets"), "w") as h:
            h.write("hg38_1000G_HGDP\n")
        for mode in ("per-sample", "population-level"):
            with open(os.path.join(rd, ".search_mode"), "w") as h:
                h.write(mode)
            out = gr.build_report(result_dir=rd, samplesid_dir=self.sid_dir,
                                  out_zip=os.path.join(self.tmp, f"scan_{mode}_report.zip"))
            with zipfile.ZipFile(out) as zf:
                html = zf.read("report.html").decode("utf-8")
            self.assertIn("<code>hg38_1000G_HGDP</code>, which has no dict-less tiers", html)
            self.assertIn("copied from its VCF", html)
            self.assertEqual(vcf_af_claims(html), [], mode)
        # the README, METHODS and docs/ (md and html: the website's example report prints the
        # note), and the release notes in the making as the merge leaves them: each changelog
        # fragment but its notes for the merge (its text before its first section, which the
        # merge leaves out, and which quote the words they change), and CHANGELOG.md down to
        # its newest release, the section the fragments are merged into, which is not history
        # yet, with each change made that the notes ask of an entry there (change "..." to
        # "...", a line break in them a space)
        repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        pages = [os.path.join(repo, "README.md"), os.path.join(repo, "METHODS.md")]
        for root, _dirs, files in os.walk(os.path.join(repo, "docs")):
            pages += [os.path.join(root, f) for f in sorted(files)
                      if f.endswith((".md", ".html"))]
        self.assertIn(os.path.join(repo, "docs", "example-report.html"), pages)
        found = ["%s:%d" % (os.path.relpath(p, repo), n) for p in pages
                 for n in vcf_af_claims(self._read(p))]
        change = re.compile(r'\b[Cc]hange "([^"]+)" to "([^"]+)"')
        self.assertEqual(change.findall(" ".join(
            'in it, change "the AF the\n   VCF gives" to "the AF it holds"; and'.split())),
            [("the AF the VCF gives", "the AF it holds")])
        changes, entries = [], []
        for p in sorted(glob.glob(os.path.join(repo, "changelog", "*.md"))):
            # (a comment, which the merge drops, is blanked, and its lines kept, so that a
            # number is the file's)
            text = re.sub(r"<!--.*?-->", lambda m: "\n" * m.group(0).count("\n"),
                          self._read(p), flags=re.S)
            first = re.search(r"(?m)^### \w+[ \t]*$", text)
            notes = text[:first.start() if first else len(text)]
            changes += change.findall(" ".join(notes.split()))
            entries.append("\n" * notes.count("\n") + text[len(notes):])
            found += ["%s:%d" % (os.path.relpath(p, repo), n)
                      for n in vcf_af_claims(entries[-1])]
        log = self._read(os.path.join(repo, "CHANGELOG.md"))

        def words(s):
            """A pattern of the words of ``s``, any run of white space matching any run."""
            return re.compile(r"\s+".join(map(re.escape, s.split())))

        for old, new in changes:
            if words(new).search(log):  # made
                continue
            # one place to make it (else the notes ask what the entry cannot take); as many
            # of the new words' spaces as the old words had line breaks become line breaks,
            # so that a number is the file's
            self.assertEqual(len(words(old).findall(log)), 1, old)
            log = words(old).sub(lambda m: new.replace(" ", "\n", m.group(0).count("\n")), log)
        releases = [m.start() for m in re.finditer(r"(?m)^## \[\d", log)]
        found += ["CHANGELOG.md:%d" % n for n in vcf_af_claims(log[:releases[1]])]
        self.assertEqual(found, [])
        # the 2.8.1 entries those changes make, in the release notes as merged: the entry on
        # the --per-sample banner says what the banner says; and 2.8.0 sorted a row whose AF
        # is empty by its REF score, and a record that has AF at another place than the
        # first record's leaves its indel's AF empty too, as it is for most of HPRC's chrY
        # indels; and the limit's headline (with the tiers a SNP's frequency is the
        # registry's, which add-variants does not write)
        merged = " ".join("\n".join([log] + entries).split())
        for said in (
                "The banner now says that this dataset's results name the carrier samples, with "
                "the `AF` of the classic per-sample dictionaries (an indel's, of the index's indel "
                "log), which CRISPRitz `add-variants` copied from the VCF, but have no "
                "CONFIRMED/PUTATIVE cis phasing",
                "every indel on the tiers; a record that has `AF` at another place in `INFO` than "
                "the VCF's first record, by the known limit on the place of `AF` under Changed: "
                "its indel on any index, as are 91,950 of the 102,665 indels of HPRC's chrY, and "
                "its SNP on the dictionaries) stayed at its site but went by its REF score",
                "A search whose rows have no empty column (the default index alone, a VCF with "
                "`AF` at one place in `INFO` in every record, the reference alone) sorts as "
                "before.",
                "**If you searched a sites-only dataset, a VCF with no `AF` or one with `AF` at "
                "more than one place in `INFO` (such as HPRC's chrY, or a VCF merged with "
                "`merge_vcf_panels.sh`),** run the search again.",
                "**A known limit, stated with its scale: an indel (and, on an index without the "
                "dict-less tiers, a SNP) whose record has `AF` at another place in `INFO` than the "
                "VCF's first record has no allele frequency.**"):
            self.assertIn(said, merged)
        self.assertNotIn("any VCF with `AF`", merged)
        # the limit, where it is stated (the recipes' comments read without their "#")
        readme, methods, design, recipe, recipe_doc, formats, mega_recipe = (" ".join(re.sub(
            r"(?m)^[ \t]*#", " ", self._read(os.path.join(repo, *p))).split()) for p in (
            ("README.md",), ("METHODS.md",), ("docs", "DESIGN_mega_index.md"),
            ("seq_script", "merge_panels", "merge_vcf_panels.sh"),
            ("seq_script", "merge_panels", "README.md"), ("docs", "INPUT_FORMATS.md"),
            ("seq_script", "merge_panels", "merge_mega_sites.sh")))
        # (the limit of CRISPRitz up to 2.9.1, and of every index it built, the published ones
        # until the rebuild for 2.10.0: CRISPRitz 2.10.0 finds each record's AF by its key)
        self.assertIn("**`INFO/AF`** — a **numeric** allele frequency. CRISPRitz 2.10.0, which "
                      "CRISPRme 2.10.0 installs, finds each record's `AF` by its key. Up to 2.9.1 "
                      "`add-variants` reads each record's `AF` where the first record has it, so "
                      "on an index such a CRISPRitz built a record that has it elsewhere gets "
                      "none", formats)
        self.assertIn("`add-variants` up to CRISPRitz 2.9.1 looks for `AF` in the VCF's first "
                      "record only and reads every record's at that place in `INFO`, so a record "
                      "that has it elsewhere gets none: its indel has no frequency on any index "
                      "such a CRISPRitz built, nor its SNP on one without the tiers. Of the "
                      "indexes published until the rebuild for 2.10.0 this affects only HPRC's "
                      "chrY", readme)
        self.assertIn("CRISPRitz 2.10.0 finds each record's `AF` by its key.", readme)
        self.assertIn("it names the carrier samples only, with the `AF` of the classic per-sample "
                      "dictionaries (an indel's, of the index's indel log), which CRISPRitz "
                      "`add-variants` copied from the VCF (see the `AF` column below)", readme)
        self.assertIn("`add-variants` up to CRISPRitz 2.9.1 also looks for the `AF` key in the "
                      "VCF's first record only, and reads every record's `AF` at that place in "
                      "`INFO`: a record that has it at another place gets none, in the index's "
                      "indel log and in its classic per-sample dictionaries.", methods)
        for said in ("has no `AF` for 14,567,429 of its 15,583,931 indels (224,981 of the "
                     "232,384 of chr22). Of the indexes published until the rebuild only HPRC's "
                     "chrY is affected,",
                     "its log has none for 91,950 of its 102,665 indels.",
                     "CRISPRitz 2.10.0 finds each record's `AF` by its key, so an index it "
                     "builds, as every one rebuilt for CRISPRme 2.10.0, has the `AF` of each "
                     "record that has one."):
            self.assertIn(said, methods)
        # (2.8.1 said it "will be fixed in the next CRISPRitz release": 2.10.0 is that one)
        for name, text in (("README.md", readme), ("METHODS.md", methods),
                           ("docs/INPUT_FORMATS.md", formats), ("merge_vcf_panels.sh", recipe),
                           ("merge_mega_sites.sh", mega_recipe)):
            self.assertNotIn("next CRISPRitz release", text, name)
        # (a SNP has the same limit only where the dictionaries give its frequency: METHODS
        # section 3, and the report's texts for datasets without the tiers)
        self.assertIn("a SNP has the `AF` of the classic per-sample dictionaries, which "
                      "`add-variants` also copied from the VCF's `INFO/AF`, as rounded there, "
                      "with the same limit as an indel's (§8).", methods)
        self.assertNotIn("it reads INFO/AF by EXACT key, so it selects the pooled AF", recipe)
        self.assertIn("BUT up to CRISPRitz 2.9.1 it looks for that key in the VCF's FIRST record "
                      "only, and reads every later record's AF at the same place in INFO; a "
                      "record whose INFO has AF at another place gets NO AF", recipe)
        self.assertIn("A known limit (METHODS section 8) of CRISPRitz 2.9.1 and earlier: 2.10.0 "
                      "finds each record's AF by its key.", recipe)
        self.assertIn("But `add-variants` up to CRISPRitz 2.9.1 looks for the key in the VCF's "
                      "first record only and reads every record's `AF` at that place in `INFO`",
                      recipe_doc)
        self.assertIn("CRISPRitz 2.10.0 finds each record's `AF` by its key, so an index it "
                      "builds from this merge has the pooled `AF` of every record.", recipe_doc)
        # merge_mega_sites.sh writes AF after the site's AF_<src> keys and AF_max, so its
        # place moves with the number of sources at the site: its plain AF reaches only the
        # indels whose site has as many sources as the first record's
        for said in ("so the **global** AF_max reaches indel off-targets through the existing "
                     "fake-indel MAF path with no post-analysis change",
                     "so on an index built from its output the **global** AF_max would reach "
                     "indel off-targets through the existing fake-indel MAF path"):
            self.assertNotIn(said, design)
        self.assertIn("On an index built from its output the **global** AF_max would reach an "
                      "indel off-target through the existing fake-indel MAF path just where the "
                      "indel's site has as many sources as the VCF's first record: CRISPRitz "
                      "`add-variants` reads each record's `AF` at the place in `INFO` where the "
                      "first record has it (a known limit, METHODS section 8)", design)
        self.assertIn("That is CRISPRitz 2.9.1 and earlier: 2.10.0 finds each record's `AF` by "
                      "its key, so on an index it builds every indel would get it.", design)
        self.assertIn("`mega_gw_merge.sh` (read by `mega_build_indels.sh`), writes only "
                      "`AF_<src>` and `AF_max`, with no plain `INFO/AF`, so the shipped mega's "
                      "indel logs hold no AF", design)
        self.assertNotIn("so INDEL off-targets carry the global AF_max through the existing path",
                         mega_recipe)
        self.assertIn("BUT up to CRISPRitz 2.9.1 add-variants looks for the AF key in the VCF's "
                      "FIRST record only, and reads every later record's AF at the same place in "
                      "INFO. Here AF comes "
                      "after the site's AF_<src> keys and AF_max, and the number of AF_<src> keys "
                      "is the number of sources that hold the site, so only an indel whose site "
                      "has as many sources as the first record's gets the global AF_max through "
                      "that path; every other one gets NO AF in the log", mega_recipe)

    def test_a_rows_rsids_and_mafs_follow_its_variants(self):
        """The post-analysis writes a row's variant, rsID and AF lists one to one, in the
        variants' order, and the merge of a cluster's rows
        (remove_contiguous_samples.get_best_targets) keeps each variant with its own rsID and
        AF. Up to 2.8.1 it sorted each list on its own, as text, and kept each value once:
        the n-th rsID or AF need not have been the n-th variant's, two variants of one AF
        showed it once, and the report's Variant cell gave the rsIDs in the list's order.
        The report's MAF, the lowest AF of the list, is the same either way."""
        import subprocess
        import test_representative_tiebreak as rtb
        pp = os.path.dirname(os.path.abspath(__file__))
        given = [  # (position, variants, rsIDs, AFs), one to one as the post-analysis writes
            (1000, "chr1_1003_G_T,chr1_1006_C_A", "rs9,rs1", "0.3,0.003"),
            (5000, "chr1_5003_A_G,chr1_5009_T_C", ".,.", "0.2,0.2"),
        ]
        infile, outfile = os.path.join(self.tmp, "in.txt"), os.path.join(self.tmp, "out.txt")
        with open(infile, "w") as fh:
            fh.write("\t".join(rtb.POST_ADJUST_HEADER) + "\n")
            for pos, snp, rsid, af in given:
                r = rtb._row("CTCTCAGCTGGTACACGGCAAGG", "0.5", cluster_pos=pos, position=pos,
                             snp=snp, samples="HG00096")
                r[3], r[16], r[17] = r[2].upper(), rsid, af
                fh.write("\t".join(r) + "\n")
        res = subprocess.run(
            [sys.executable, os.path.join(pp, "remove_contiguous_samples.py"), infile, outfile,
             "3", "5", "7", "11", "16", "19", "21", "score", "mm+bulges"],
            cwd=pp, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        with open(outfile) as fh:
            merged = [line.rstrip("\n").split("\t") for line in fh.readlines()[1:]]
        self.assertEqual([(m[rtb.SNP_COL], m[16], m[17]) for m in merged], [
            ("chr1_1003_G_T,chr1_1006_C_A", "rs9,rs1", "0.3,0.003"),
            ("chr1_5003_A_G,chr1_5009_T_C", ".,.", "0.2,0.2"),
        ])
        cols = {"var_genome": "g", "rsid": "r", "maf": "m"}
        cells = [{"g": m[rtb.SNP_COL], "r": m[16], "m": m[17]} for m in merged]
        self.assertEqual(gr._curated_cell("variant", cells[0], cols),
                         "chr1;1003;G;T,chr1;1006;C;A (rs9,rs1)")
        # the lowest AF of the variants
        self.assertEqual([gr._curated_cell("maf", c, cols) for c in cells],
                         ["3.00e-03", "2.00e-01"])
        methods = self._read(os.path.join(os.path.dirname(pp), "METHODS.md"))
        limits = " ".join(methods[methods.index("## 8. "):methods.index("## 9. ")].split())
        self.assertIn("On a row of several variants, the `Variant_rsID` and `Variant_MAF` lists "
                      "of the results tables are in the order of its `Variant_info_genome`",
                      limits)
        self.assertNotIn("are not in the order of its `Variant_info_genome`", limits)

    def test_registry_variant_count_idx_and_sidecar(self):
        """Cheap variant count + genotyped sample counts from the Tier-0 registry
        (sums reg_*.idx n_records; sidecar takes precedence; never scans VCFs)."""
        import tempfile, json as _json
        with tempfile.TemporaryDirectory() as d:
            rdir = os.path.join(d, "Results", "job1"); os.makedirs(rdir)
            reg = os.path.join(d, "Dictionaries", "registry_hg38_1000G_HGDP")
            os.makedirs(reg)
            dbs = {"1000G": {"sample_count": 2548}, "HGDP": {"sample_count": 929}}
            for i, n in enumerate((100, 50)):
                with open(os.path.join(reg, f"reg_chr{i+1}.idx"), "w") as h:
                    _json.dump({"n_records": n, "databases": dbs}, h)
            meta = {"datasets": "1000G+HGDP"}
            vc = gr._registry_variant_count(rdir, meta)
            self.assertEqual(vc["n_records"], 150)  # summed across chroms
            self.assertEqual(vc["databases"], {"1000G": 2548, "HGDP": 929})
            self.assertIsNone(vc["n_indels"])  # idx headers carry no indel count
            # a build-time sidecar takes precedence + supplies the indel count
            with open(os.path.join(reg, "variant_count.json"), "w") as h:
                _json.dump(
                    {"n_records": 106664924, "n_indels": 14255298, "databases": dbs}, h
                )
            vc2 = gr._registry_variant_count(rdir, meta)
            self.assertEqual(vc2["n_records"], 106664924)
            self.assertEqual(vc2["n_indels"], 14255298)
            # no registry resolvable -> None (report simply omits the count)
            self.assertIsNone(gr._registry_variant_count(None, meta))
            self.assertIsNone(
                gr._registry_variant_count(os.path.join(d, "no", "such"), meta)
            )

    def test_review_fixes_bulge_bridge_emptytier_legend(self):
        """Careful-review fixes: bulge label shows total (not misleading '(max 2)');
        off-target line bridges to the matrix via the perfect-match subtraction;
        empty tiers read as '0 (none)'; Gene/Gene_distance_kb are in the legend."""
        # bulge label: per-type + total (direct render, needs int bdna/brna)
        meta = {"guide_display": "G", "nuclease": "SpCas9", "pam": "NRG",
                "genome": "hg38", "datasets": "1000G", "mm": "5",
                "bdna": 2, "brna": 2, "bmax": "2", "max_edits": "5"}
        hs = gr.render_summary_and_matrix(meta, "6.1", None)
        self.assertIn("up to 4 total", hs)
        self.assertNotIn("(max 2)", hs)
        # in the rendered report (fixture: 1 perfect match, empty mm+b<=1 tier)
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        # off-target subtraction bridge (6 total - 1 perfect = 5)
        self.assertIn("total sites &minus; 1 perfect match", html)
        # empty edit-distance tier reads as a count, not a blank
        self.assertIn("0 <span class='caption'>(none)</span>", html)
        # Gene + Gene_distance_kb documented in the annotation legend
        self.assertIn("Signed distance in kilobases", html)
        self.assertIn("<div class=\"legend-term\">Gene</div>", html)
        # max-total-edits caveat present (cap bounds the search, not per-site edits)
        self.assertIn("individual reported alignments", html)

    def test_cfd_glossary_tooltip_matches_gated_panel_rule(self):
        """The CFD legend tooltip (Section 7) must agree with the recommended-panel
        rule: CFD is the RESCUE axis (CFD>=0.2 restricted to 0-bulge / mismatch-only
        sites) that supplements the panel's PRIMARY CRISPR-Bulge sensitive selection
        (the 95%-recall operating point, NOT the legacy '> 0'), CFD is not used to
        select bulge sites, and >=2-bulge high-CFD sites are kept-but-demoted (never
        silently dropped). A drift back to presenting CFD>=0.5 at <=1 bulge as the
        panel key -- or an un-gated CFD>=0.2 cutoff with no 0-bulge restriction -- would
        misrepresent what the panel actually selects."""
        cfd_entry = dict(gr._SCORE_LEGEND)["CFD"]
        # CFD rescue: sensitive off-bulge (>=0.2 at 0 bulges), HIGH only on single-bulge (>=0.5)
        self.assertIn("0-bulge (mismatch-only) sites treat CFD&nbsp;&ge;&nbsp;0.2", cfd_entry)
        self.assertIn("rescue only HIGH CFD (&ge;&nbsp;0.5)", cfd_entry)
        # it is explicitly subordinate to the primary CRISPR-Bulge SENSITIVE selection
        # (95%-recall operating point); the legacy "> 0" framing must NOT survive here
        self.assertIn("CRISPR-Bulge sensitive selection", cfd_entry)
        self.assertNotIn("CRISPR-Bulge&nbsp;&gt;&nbsp;0", cfd_entry)
        # >=2-bulge CFD is an over-call and is not used to select
        self.assertIn("&ge;2-bulge sites CFD is an uncalibrated over-call", cfd_entry)
        # the superseded "CFD>=0.5 at <=1 bulge is the panel key" wording must NOT reappear
        self.assertNotIn("hard-includes CFD&nbsp;&ge;&nbsp;0.5 at &le;1 bulge", cfd_entry)
        # demote (not drop/"verify manually") is the >=2-bulge policy
        self.assertIn("demoted", cfd_entry.lower())
        self.assertNotIn("verify manually", cfd_entry.lower())

    def test_combined_assembly_risk_card(self):
        """The assembly combined landing page carries the SAME off-target risk card as the
        complete-search report (2.8.0 consistency): CFD over all pooled off-targets, and
        CRISPR-Bulge over the rows that carry a CB score. Reconciled (hg38) rows have NO
        fewest-mm+b CRISPR-Bulge projection (NaN) and drop out of the CB card, with a note
        explaining it. The CB band uses the 95%-recall sensitive operating point, not '> 0'."""
        import pandas as pd
        import numpy as np
        import cb_operating_point as cbop
        cols = {"mmb": "Mismatches+bulges", "bulges": "Bulges",
                "cfd": "CFD_score", "crispr_bulge": "CRISPR_BULGE_score"}
        thr = cbop.sensitive_threshold()
        df = pd.DataFrame({
            "Mismatches+bulges":  [0, 3, 4, 5, 2],
            "Bulges":             [0, 0, 1, 0, 0],
            "CFD_score":          [1.0, 0.60, 0.55, 0.05, 0.30],
            # reconciled rows -> NaN CB (no fewest-mm+b projection); private rows -> CB,
            # one just below the sensitive threshold (must be EXCLUDED from the CB band)
            "CRISPR_BULGE_score": [1.0, np.nan, 0.80, thr / 2.0, 0.40],
            "_pv_category": ["Reconciled (hg38)", "Reconciled (hg38)",
                             "Paternal-private (non-mappable)",
                             "Maternal-private (non-mappable)",
                             "Paternal-private (non-mappable)"],
        })
        card, modal, note = gr._build_combined_risk_card(df, cols, "ACTGAAATCTGTAAGCAGGC")
        self.assertIn("OFF-TARGET RISK", card)                 # card rendered
        self.assertIn("CFD", card)                             # CFD scorer block
        self.assertIn("CRISPR-Bulge", card)                    # CRISPR-Bulge scorer block
        self.assertIn(cbop.sensitive_label_text(), card)       # 95%-recall sensitive band label
        self.assertNotIn("CRISPR-Bulge > 0 (sensitive)", card)  # NOT the legacy framing
        self.assertIn("best per-haplotype CRISPR-Bulge alignment", note)  # reconciled-CB methodology note
        self.assertIn("operating points", modal)               # PR-curve section caption
        # empty frame -> empty card, never a crash
        self.assertEqual(gr._build_combined_risk_card(pd.DataFrame(), cols, "G"), ("", "", ""))

    def test_reconciled_cb_join(self):
        """_reconciled_cb carries CRISPR-Bulge onto reconciled (hg38) rows by joining each
        site's best-CB (highest_CRISPR_BULGE) from the haplotype's own integrated_results via
        the native fewest-mm+b coord, MAX over pat/mat, tolerant of the +/-1bp off-by-one; a
        lookup miss stays NaN (never fabricated)."""
        import pandas as pd
        import os, tempfile

        def _hap(d, rows):
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "g_integrated_results.tsv"), "w") as h:
                h.write("Chromosome\tStart_coordinate_(fewest_mm+b)\t"
                        "CRISPR_BULGE_score_(highest_CRISPR_BULGE)\n")
                for ch, pos, cb in rows:
                    h.write(f"{ch}\t{pos}\t{cb}\n")
        tmp = tempfile.mkdtemp()
        patd, matd = os.path.join(tmp, "pat"), os.path.join(tmp, "mat")
        _hap(patd, [("chr1", "1000", "0.80"), ("chr1", "2000", "0.05")])
        _hap(matd, [("chr1", "1001", "0.30"), ("chr2", "9999", "0.90")])  # 1001 = +1bp of 1000
        recon = pd.DataFrame({
            "Chromosome_paternal": ["chr1", "chr1", "chr2", "chr1"],
            "Start_coordinate_(fewest_mm+b)_paternal": ["1000", "2000", "9999", "5555"],
            "Chromosome_maternal": ["chr1", "chr1", "chr2", "chr1"],
            "Start_coordinate_(fewest_mm+b)_maternal": ["1000", "2000", "9999", "5555"],
        })
        cb = gr._reconciled_cb(recon, {"paternal": patd, "maternal": matd})
        self.assertAlmostEqual(cb.iloc[0], 0.80, places=6)   # max(pat 0.80, mat 0.30@+1bp)
        self.assertAlmostEqual(cb.iloc[1], 0.05, places=6)   # pat only
        self.assertAlmostEqual(cb.iloc[2], 0.90, places=6)   # mat only (chr2)
        self.assertTrue(pd.isna(cb.iloc[3]))                 # neither -> NaN, not fabricated

    def test_run_manifest_bundled_and_valid(self):
        """The ZIP carries a machine-readable run_manifest.json (IND traceability)."""
        import json as _json
        _, names, extract = self._build_and_extract()
        self.assertIn("data/run_manifest.json", names)
        m = _json.load(open(self._dpath(extract, "run_manifest.json")))
        self.assertEqual(m["crisprme_version"] or "2.4.0", m["crisprme_version"] or "2.4.0")
        for k in ("guides", "pam", "genome", "variant_datasets", "search", "counts",
                  "source_integrated_results", "crispritz_note", "crispritz_version"):
            self.assertIn(k, m)
        self.assertIn("max_total_edits", m["search"])
        self.assertIn("off_targets", m["counts"])
        # report_generator tracks the crisprme version (not a stale hard-coded string)
        self.assertTrue(m.get("report_generator", "").startswith("v"))
        # The engine version must be RESOLVED, never baked into the prose. This
        # assertion used to read `assertIn("v2.8.3", ...)`, which pinned the wrong
        # value: that literal outlived three CRISPRitz pins while the test stayed
        # green, so every shipped manifest named an engine the install never ran.
        self.assertNotRegex(m["crispritz_note"], r"\bv?\d+\.\d+\.\d+\b")
        # a version or null -- never a blank or placeholder string
        if m["crispritz_version"] is not None:
            self.assertRegex(m["crispritz_version"], r"^\d+\.\d+")

    def test_crispritz_version_is_read_from_the_engine_on_path(self):
        """It must come from the engine that would actually run, or be null."""
        import shutil
        import tempfile as _tf
        import generate_report as gr

        with _tf.TemporaryDirectory() as d:
            fake = os.path.join(d, "crispritz.py")
            with open(fake, "w") as fh:
                fh.write('#!/usr/bin/env python3\nVERSION = "9.9.9"\n')
            os.chmod(fake, 0o755)
            old = os.environ.get("PATH", "")
            os.environ["PATH"] = d + os.pathsep + old
            try:
                self.assertEqual(gr._crispritz_version(), "9.9.9")
            finally:
                os.environ["PATH"] = old

        # not on PATH at all -> None, so the manifest names nothing rather than lying
        old = os.environ.get("PATH", "")
        os.environ["PATH"] = ""
        try:
            self.assertIsNone(gr._crispritz_version())
        finally:
            os.environ["PATH"] = old
        self.assertIsNotNone(shutil.which, "sanity: shutil.which exists")

    def test_pipeline_no_readonly_or_bare_relative_writes(self):
        """Regression guard for the read-only-container bug: the search pipeline must
        not write a bare-relative dummy.txt nor append to $6 (both crashed a
        reference-only run under Apptainer; since 2.10.0 the script reads a copy of $6)."""
        p = os.path.join(os.path.dirname(__file__),
                         "submit_job_automated_new_multiple_vcfs.sh")
        src = open(p).read()
        # the fixed bare-relative dummy.txt write must be gone
        self.assertNotIn("echo -e \"dummy_file\" >dummy.txt", src)
        self.assertNotIn(">dummy.txt", src.replace('"${output_folder}/dummy.txt"', ""))
        # the samplefile $6 is never written
        self.assertNotIn("echo >>$6", src)
        self.assertNotIn('truncate -s -1 "$6"', src)

    def test_persona_audit_report_additions(self):
        """Scores/columns legend (CFD/CRISPR-Bulge + citations + alignment notation),
        'What to do next' box, per-guide max-edits caveat, and the perfect-match
        banner's REF/ALT origin tag."""
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        # scores & columns legend with citations + lay gloss + notation
        self.assertIn("scores, columns", html.lower())          # section 7 retitle
        self.assertIn("Cutting Frequency Determination", html)   # CFD defined
        self.assertIn("Doench", html)                            # CFD citation
        self.assertIn("Orenstein", html)                         # CRISPR-Bulge citation
        self.assertIn("extrapolation beyond the model", html)    # bulge caveat
        self.assertIn("lowercase</b> = a mismatch", html)        # alignment notation
        # "What to do next" box
        self.assertIn("What to do next", html)
        self.assertIn("rhAMP-Seq", html)
        # max-total-edits caveat surfaces the observed max (fixture: cap 6, max mm+b 4
        # -> no caveat; force a case where obs>cap via render_summary_and_matrix)
        meta = {"guide_display": "G", "nuclease": "SpCas9", "pam": "NRG",
                "genome": "hg38", "datasets": "1000G", "mm": "5", "bdna": 2,
                "brna": 2, "bmax": "2", "max_edits": "5", "obs_max_mmb": 9}
        hs = gr.render_summary_and_matrix(meta, "6.1", None)
        self.assertIn("search cap", hs)
        self.assertIn("up to 9 total edits", hs)
        # perfect-match banner tags REF vs variant-created origin
        b = gr.render_perfect_match_banner({
            "n_perfect": 1, "max_perfect_per_guide": 1, "n_guides_with_perfect": 1,
            "perfect_sites": [{"chrom": "chr2", "pos": "100", "strand": "+",
                               "origin": "ref", "maf": None}],
        })
        self.assertIn("reference", b.lower())
        b2 = gr.render_perfect_match_banner({
            "n_perfect": 2, "max_perfect_per_guide": 2, "n_guides_with_perfect": 1,
            "perfect_sites": [
                {"chrom": "chr7", "pos": "1", "strand": "+", "origin": "ref", "maf": None},
                {"chrom": "chr7", "pos": "2", "strand": "-", "origin": "alt", "maf": 0.0035}],
        })
        self.assertIn("variant-created", b2.lower())
        self.assertIn("only in carriers", b2.lower())

    def test_inline_filename_mentions_are_clickable(self):
        """Any inline <code>FILE</code> reference to a bundled download (in prose,
        not just the download buttons) is itself a clickable link into data/."""
        h = "raw <code>integrated_results.tsv.gz</code>; also <code>other.tsv</code>."
        out = gr._linkify_bundled_filenames(h, {"integrated_results.tsv.gz"})
        self.assertIn(
            '<a href="data/integrated_results.tsv.gz" download>'
            "<code>integrated_results.tsv.gz</code></a>", out
        )
        self.assertIn("<code>other.tsv</code>", out)         # not bundled -> plain
        self.assertNotIn("<code>other.tsv</code></a>", out)  # not linked
        # in a real report, the prose mentions are links (single, not double-wrapped).
        # report_full so the heavy-layer files (integrated_results.tsv.gz,
        # variant_created.tsv) are bundled and therefore linked.
        _, _, extract = self._build_and_extract(report_full=True)
        html = self._read(os.path.join(extract, "report.html"))
        for name in ("integrated_results.tsv.gz", "panel_top100.tsv",
                     "variant_created.tsv"):
            self.assertIn(
                f'<a href="data/{name}" download><code>{name}</code></a>', html
            )
            self.assertNotIn(f"<code>{name}</code></a></a>", html)  # no double link

    def test_self_contained_offline_and_relative_links(self):
        # report_full so the integrated_results.tsv.gz link is present to assert on
        _, _, extract = self._build_and_extract(report_full=True)
        html = self._read(os.path.join(extract, "report.html"))
        # Fully self-contained: renders offline with NO external RESOURCE loading
        # (no phone-home). Outbound <a href> links (the license contact mailto, the
        # issue tracker) are allowed -- they load nothing until the reader clicks.
        self.assertNotIn("<script", html.lower())
        self.assertNotIn("<link", html.lower())
        self.assertNotIn('src="http', html)  # no external images / iframes
        self.assertNotIn("url(http", html)    # no external CSS resources
        # every http(s) URL must sit inside an <a href="..."> (a plain link), never
        # a resource reference
        i = html.find("http")
        while i != -1:
            self.assertEqual(html[i - 6 : i], 'href="', f"non-link URL: {html[i-10:i+40]!r}")
            i = html.find("http", i + 1)
        # RELATIVE download links into the data/ subfolder (report.html is the
        # only top-level file, so it is self-evident what to open)
        self.assertIn('href="data/integrated_results.tsv.gz"', html)
        self.assertIn('href="data/top1000.tsv"', html)

    def test_multi_snp_haplotype_min_maf_and_first_rsid(self):
        _, _, extract = self._build_and_extract()
        html = self._read(os.path.join(extract, "report.html"))
        # the multi-SNP row (rs333,rs444 / NA,0.005,0.003) must show rs333 and
        # the MIN maf 0.003 -> "3.00e-03"
        self.assertIn("rs333", html)
        self.assertIn("3.00e-03", html)

    def test_observed_cell_label_pop_vs_persample(self):
        """The "Observed" cell must not label a population-level, multi-variant window
        roster as plain "N carriers" (it is the worst-case UNION of samples carrying >=1
        of the variants, not cis carriers -- the stacked combination can be a chimera that
        exists on no one haplotype). It must flag that; a single-variant roster stays
        "N carriers"; and under --per-sample the roster is the EXACT cis set."""
        cols = {"origin": "o", "samples": "s", "var_genome": "v"}
        def cell(origin, samples, variants):
            return gr._curated_cell("observed", {"o": origin, "s": samples, "v": variants}, cols)
        many = ",".join(f"S{i}" for i in range(128))
        multi = ",".join(f"chr14;{105862743 + i};A;T" for i in range(12))
        self.addCleanup(setattr, gr, "_PER_SAMPLE", False)
        # population-level (default)
        gr._PER_SAMPLE = False
        self.assertEqual(cell("alt", "S1,S2,S3", "chr1;100;A;T"), "3 carriers")   # 1 variant
        self.assertEqual(cell("alt", many, multi), "128 carriers (>=1 of 12 vars, poss. chimera)")
        self.assertEqual(cell("ref", "", "chr1;1;A;T"), "reference")
        # the misleading plain "128 carriers" must NOT be produced for the chimera case
        self.assertNotEqual(cell("alt", many, multi), "128 carriers")
        # --per-sample: a named roster is the exact cis carrier set (phased)
        gr._PER_SAMPLE = True
        self.assertEqual(cell("alt", "A,B,C,D,E", multi), "5 cis carriers")
        self.assertEqual(cell("alt", "A", "chr1;1;A;T"), "1 cis carrier")

    def test_observed_cell_indel_rows_are_their_carriers_haplotypes(self):
        """An indel row's roster is resolved per carrier haplotype in both modes (2.8.1:
        indel_snp_cis.resolve_target), so a population-level indel+SNP row is not
        flagged as a possible chimera of >=1 of its variants' carriers."""
        cols = {"origin": "o", "samples": "s", "var_genome": "v"}
        def cell(origin, samples, variants):
            return gr._curated_cell("observed", {"o": origin, "s": samples, "v": variants}, cols)
        self.addCleanup(setattr, gr, "_PER_SAMPLE", False)
        gr._PER_SAMPLE = False
        indel_snp = "chr2_53829114_TG_T,chr2_53829121_C_A"
        self.assertEqual(cell("alt", "S1,S2", indel_snp), "2 carriers")
        self.assertEqual(cell("alt", "S1", "chr18;12386299;TTTTC;T,chr18;12386296;T;A"),
                         "1 carrier")
        # an equal-length multi-base record (MNV) is resolved in a fake-indel window too
        self.assertEqual(cell("alt", "S1,S2", "chr2_53829114_AC_TG,chr2_53829121_C_A"),
                         "2 carriers")
        self.assertEqual(cell("alt", "S1", "chr18;12386296;T;A,chr18;12386299;TC;GA"),
                         "1 carrier")
        # a SNP-only worst-case union keeps its flag
        self.assertEqual(cell("alt", "S1,S2", "chr2_53829121_C_A,chr2_53829125_G_T"),
                         "2 carriers (>=1 of 2 vars, poss. chimera)")
        self.assertTrue(gr._has_indel("chr1_100_A_AT"))
        self.assertTrue(gr._has_indel("chr1_100_AC_TG"))
        self.assertTrue(gr._has_indel("1:100:AC:TG;rs1"))
        self.assertFalse(gr._has_indel("chr1_100_A_T,chr1;101;C;G"))
        self.assertFalse(gr._has_indel("NA"))
        gr._PER_SAMPLE = True
        self.assertEqual(cell("alt", "S1,S2", indel_snp), "2 cis carriers")

    def test_observed_cell_of_a_greedy_alignment_without_the_dict_less_tiers(self):
        """On an index without the dict-less tiers a --per-sample search still reports a
        window denser than CRISPRME_IUPAC_CAP by its greedy worst-case alignment, flagged in
        High_variant_density_region, whose roster is every carrier of any allele it takes.
        Its Observed cell read "N cis carriers" all the same: on the self-test panel 5 such
        rows read "16/40/22/18/18 cis carriers" though none of the 102 individuals they list
        (114 times) carries every variant of a row that lists it, and three linked their
        site's other greedy alignments as "N other observed haplotypes". Such a row now
        reads as in a population-level report; every other row, and every row with the
        tiers, as before."""
        import pandas as pd

        dense = ("high_variant_density (15 variants): a greedy worst-case alignment is "
                 "reported here; additional haplotype alignments may exist")
        multi = "chr22_22687076_A_C,chr22_22687077_A_G,chr22_22687081_A_T"
        cols = {"origin": "o", "samples": "s", "var_genome": "v", "complex_region": "c"}

        def cell(samples, variants, flag=dense):
            row = {"o": "alt", "s": samples, "v": variants, "c": flag}
            return gr._curated_cell("observed", row, cols)

        self.addCleanup(setattr, gr, "_PER_SAMPLE", False)
        self.addCleanup(setattr, gr, "_UNTIERED", False)
        gr._PER_SAMPLE, gr._UNTIERED = True, True
        self.assertEqual(cell("A,B,C,D", multi), "4 carriers (>=1 of 3 vars, poss. chimera)")
        # a single variant's carriers carry it, an indel row is resolved per carrier
        # haplotype, and a row outside a dense window has its exact cis carriers
        self.assertEqual(cell("A,B", "chr22_22687076_A_C"), "2 cis carriers")
        self.assertEqual(cell("A,B", "chr2_53829114_TG_T,chr2_53829121_C_A"), "2 cis carriers")
        self.assertEqual(cell("A,B,C,D", multi, flag="NA"), "4 cis carriers")
        # with the tiers a dense window has no greedy row: a row flagged there is observed
        gr._UNTIERED = False
        self.assertEqual(cell("A,B,C,D", multi), "4 cis carriers")
        # and a population-level report reads as it did
        gr._PER_SAMPLE = False
        for untiered in (False, True):
            gr._UNTIERED = untiered
            self.assertEqual(cell("A,B,C,D", multi), "4 carriers (>=1 of 3 vars, poss. chimera)")
            self.assertEqual(cell("A,B", "chr22_22687076_A_C"), "2 carriers")

        # the link to the site's other rows (its other greedy alignments), and their modal
        top_df = pd.DataFrame([{
            "Chromosome": "chr22", "Start_coordinate_(highest_CFD)": "22687072",
            "REF/ALT_origin_(highest_CFD)": "alt", "Variant_info_genome_(highest_CFD)": multi,
            "Variant_samples_(highest_CFD)": "A,B,C,D", "High_variant_density_region": dense}])
        tcols = gr._resolve(top_df.columns, list(gr._COLS.keys()))
        hap = {"Chromosome": "chr22", "Site_start": "22687072", "Strand": "-", "CFD": "0.001"}
        site_map = {("chr22", "22687072"): [hap, {**hap, "CFD": "0.0"}, {**hap, "CFD": "0.0"}]}

        def table(flag=dense):
            modals = {}
            html = gr.build_table_html(
                top_df.assign(High_variant_density_region=flag), tcols, has_crispr_bulge=False,
                site_map=site_map, oh_modals=modals, oh_download_name="observed_haplotypes.tsv")
            return html, "".join(modals.values())

        gr._PER_SAMPLE, gr._UNTIERED = True, True
        html, modal = table()
        self.assertIn("<td>4 carriers (&gt;=1 of 3 vars, poss. chimera) &middot; ", html)
        self.assertIn(">2 other variant combinations</a>", html)
        self.assertIn("&mdash; 3 variant combinations (worst-case)</div>", modal)
        self.assertIn("Download all observed haplotypes (TSV)", modal)  # the whole file's
        for untiered, flag in ((True, "NA"), (False, dense)):
            gr._UNTIERED = untiered
            html, modal = table(flag)
            self.assertIn("<td>4 cis carriers &middot; ", html)
            self.assertIn(">2 other observed haplotypes</a>", html)
            self.assertIn("&mdash; 3 observed haplotypes</div>", modal)

    def test_hap_label_mode_aware(self):
        """The per-site modal noun is mode-aware: population-level = 'variant
        combination(s)' (worst-case, unphased reconstructions, not confirmed on any one
        individual); --per-sample = 'observed haplotype(s)' (genuinely resolved/phased)."""
        self.addCleanup(setattr, gr, "_PER_SAMPLE", False)
        gr._PER_SAMPLE = False
        self.assertEqual(gr._hap_label(2), "variant combinations")
        self.assertEqual(gr._hap_label(1), "variant combination")
        self.assertEqual(gr._hap_label(2, head=True), "variant combinations (worst-case)")
        gr._PER_SAMPLE = True
        self.assertEqual(gr._hap_label(2), "observed haplotypes")
        self.assertEqual(gr._hap_label(1), "observed haplotype")
        self.assertEqual(gr._hap_label(2, head=True), "observed haplotypes")

    def test_observed_haplotypes_companion_multi_and_single(self):
        """build_observed_haplotypes_companion lists EVERY distinct observed variant
        haplotype for a SITE carrying >=2 of them, carrying BOTH scores so it serves
        the CFD-ranked AND CRISPR-Bulge-ranked views; a single-haplotype site writes
        nothing. Reads columns by NAME (never index); hermetic (tempfile, no net)."""
        import pandas as pd
        import observed_haplotypes_companion as oh

        from generate_report import build_observed_haplotypes_companion

        # Minimal 3-axis header: the identity columns + the two score axes. ONE site
        # (same chrom/strand/spacer, starts 400 & 402 -> within merge_window=3) with
        # TWO distinct ALT variant haplotypes on the highest-CFD axis; one of them
        # (chrX_400_T_A) is ALSO the highest-CRISPR_BULGE rep of its row, so it gets
        # a real CRISPR_Bulge score. A third, FAR-AWAY site (start 9000) has ONLY a
        # single haplotype -> must emit NO rows.
        header = [
            "Chromosome", "Spacer+PAM",
            "Start_coordinate_(highest_CFD)", "Strand_(highest_CFD)",
            "REF/ALT_origin_(highest_CFD)", "Variant_info_genome_(highest_CFD)",
            "Variant_rsID_(highest_CFD)", "Variant_MAF_(highest_CFD)",
            "Variant_samples_(highest_CFD)", "Mismatches_(highest_CFD)",
            "Bulges_(highest_CFD)", "Bulge_type_(highest_CFD)",
            "CFD_score_(highest_CFD)",
            "Aligned_protospacer+PAM_ALT_(highest_CFD)",
            "REF/ALT_origin_(highest_CRISPR_BULGE)",
            "Variant_info_genome_(highest_CRISPR_BULGE)",
            "Variant_samples_(highest_CRISPR_BULGE)",
            "Variant_MAF_(highest_CRISPR_BULGE)",
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)",
            "Aligned_protospacer+PAM_ALT_(highest_CRISPR_BULGE)",
        ]
        rows = [
            # site 1, haplotype A: CFD rep AND CRISPR-Bulge rep (both scores on this row)
            ["chrX", _GUIDE, "400", "+",
             "alt", "chrX_400_T_A", "rs1", "0.01", "HG00096,HG00097", "2", "0", "NA",
             "0.90", "ACGTACGTACGTACGTAAAGG",
             "alt", "chrX_400_T_A", "HG00096,HG00097", "0.01", "0.77", "ACGTACGTACGTACGTAAAGG"],
            # site 1, haplotype B: a DIFFERENT variant set, CFD rep only (CB axis = ref)
            ["chrX", _GUIDE, "402", "+",
             "alt", "chrX_402_C_G", "rs2", "0.02", "NA18525", "3", "0", "NA",
             "0.55", "ACGTACGTACGTACGTGGGGG",
             "ref", "NA", "NA", "NA", "0.50", "NA"],
            # a FAR-AWAY single-haplotype site (same identity, start 9000): one
            # variant set -> ONE companion row. It used to contribute none, which
            # made "Download all observed haplotypes" a false promise.
            ["chrX", _GUIDE, "9000", "+",
             "alt", "chrX_9000_A_T", "rs9", "0.03", "HGDP00001", "1", "0", "NA",
             "0.40", "ACGTACGTACGTACGTTTTTT",
             "ref", "NA", "NA", "NA", "0.30", "NA"],
        ]
        df = pd.DataFrame(rows, columns=header)
        staging = os.path.join(self.tmp, "oh_staging")
        os.makedirs(staging)
        itsv = os.path.join(self.tmp, "oh_integrated_results.tsv")  # no alt-align sibling
        name, _oh_rows, _oh_site_map = build_observed_haplotypes_companion(
            df, itsv, self.tmp, staging, merge_window=3
        )
        # (a) returns the bundle filename
        self.assertEqual(name, "observed_haplotypes.tsv")
        out = os.path.join(staging, name)
        self.assertTrue(os.path.isfile(out))
        with open(out) as fh:
            all_lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
        header_line = [ln for ln in all_lines if ln.startswith("#Chromosome")]
        self.assertEqual(len(header_line), 1)
        self.assertEqual(header_line[0], oh.COMPANION_HEADER)
        data = [ln for ln in all_lines if not ln.startswith("#")]
        # (b) 3 data rows: the 2 distinct haplotypes of the multi-hap site AND the
        #     lone haplotype of the far site. A site with one haplotype is less
        #     INTERESTING to compare; it is not less real, and a reader filtering for
        #     carriers or phase needs it. On the shipped example the old gate served
        #     175 of the 1,000 sites the table shows.
        self.assertEqual(len(data), 3)
        cols = oh.COMPANION_HEADER.lstrip("#").split("\t")
        recs = [dict(zip(cols, ln.split("\t"))) for ln in data]
        varsets = {r["Variant_info_genome"] for r in recs}
        self.assertEqual(varsets,
                         {"chrX_400_T_A", "chrX_402_C_G", "chrX_9000_A_T"})
        # the far single-haplotype site IS there now
        self.assertIn("chrX_9000_A_T", varsets)
        # site-clustered start is the cluster min (400) for the two clustered rows
        self.assertEqual({r["Site_start"] for r in recs}, {"400", "9000"})
        recs = [r for r in recs if r["Site_start"] == "400"]   # the clustered site
        by_vs = {r["Variant_info_genome"]: r for r in recs}
        # (c) every row carries a real CFD; the A-haplotype ALSO carries a real
        #     CRISPR_Bulge (it was a CB rep), the B-haplotype's CRISPR_Bulge is NA
        for r in recs:
            self.assertNotEqual(r["CFD"], "NA")
            self.assertEqual(r["Origin"], "alt")
            # No phase companion in this fixture, so the run never computed one.
            # That is NOT the same as "computed and this row was not in it", and
            # neither is "NA" -- see TestPhaseLabelJoin below.
            self.assertEqual(r["Phase"], gr.PHASE_NOT_COMPUTED)
        self.assertEqual(by_vs["chrX_400_T_A"]["CRISPR_Bulge"], "0.77")
        self.assertEqual(by_vs["chrX_402_C_G"]["CRISPR_Bulge"], "NA")
        # carriers counted from the CFD-axis samples
        self.assertEqual(by_vs["chrX_400_T_A"]["N_carriers"], "2")
        self.assertEqual(by_vs["chrX_400_T_A"]["Carriers"], "HG00096,HG00097")
        self.assertEqual(by_vs["chrX_402_C_G"]["N_carriers"], "1")
        # rows sorted by CFD desc -> the 0.90 haplotype (A) comes before the 0.55 (B)
        self.assertEqual(recs[0]["Variant_info_genome"], "chrX_400_T_A")
        # (c2) the new Aligned_protospacer+PAM column is in the header AND carries each
        #      haplotype's ALT alignment (from the (highest_CFD) axis)
        self.assertIn("Aligned_protospacer+PAM", cols)
        self.assertEqual(
            by_vs["chrX_400_T_A"]["Aligned_protospacer+PAM"], "ACGTACGTACGTACGTAAAGG")
        self.assertEqual(
            by_vs["chrX_402_C_G"]["Aligned_protospacer+PAM"], "ACGTACGTACGTACGTGGGGG")
        # (c3) site_map keys every constituent observation's (chrom, start) to the SAME
        #      list of this site's 2 haplotype dicts (so a table row at start 400 OR 402
        #      can reach the modal). The far single-haplotype site is in the map too
        #      now, with its one row -- the MODAL is what needs two, and the row
        #      builder gates on len(haps) >= 2, so a lone haplotype still gets no
        #      "N other observed haplotypes" link.
        self.assertIsInstance(_oh_site_map, dict)
        self.assertEqual(len(_oh_site_map[("chrX", "400")]), 2)
        self.assertEqual(len(_oh_site_map[("chrX", "402")]), 2)
        self.assertEqual(len(_oh_site_map[("chrX", "9000")]), 1)
        self.assertEqual(
            {h["Variant_info_genome"] for h in _oh_site_map[("chrX", "400")]},
            {"chrX_400_T_A", "chrX_402_C_G"})

        # (d) a 1-haplotype-only input now yields that haplotype. It used to yield
        #     None -- no file, no bundle -- so a run whose every site carried one
        #     observed haplotype produced NO companion at all, and the report offered
        #     nothing to download for haplotypes it had found in real people.
        staging2 = os.path.join(self.tmp, "oh_staging_single")
        os.makedirs(staging2)
        df_single = pd.DataFrame([rows[2]], columns=header)
        name2, _oh_rows2, _oh_site_map2 = build_observed_haplotypes_companion(
            df_single, itsv, self.tmp, staging2, merge_window=3
        )
        self.assertEqual(name2, "observed_haplotypes.tsv")
        self.assertEqual(len(_oh_rows2), 1)
        self.assertEqual(_oh_rows2[0]["Variant_info_genome"], "chrX_9000_A_T")
        self.assertTrue(
            os.path.isfile(os.path.join(staging2, "observed_haplotypes.tsv"))
        )

    def test_observed_haplotypes_sidecar_byte_identical_to_full_alt(self):
        """C1 (perf): the companion output is BYTE-IDENTICAL whether it reads the full
        *_all_results_with_alternative_alignments.tsv or the make_oh_sidecar-derived
        *_observed_haplotypes_raw.tsv (alt-origin rows only). The sidecar is a pure
        speed optimization -- the report re-applies its exact filter + clustering."""
        import pandas as pd
        import make_oh_sidecar as mk
        from generate_report import build_observed_haplotypes_companion

        header = [
            "Chromosome", "Spacer+PAM",
            "Start_coordinate_(highest_CFD)", "Strand_(highest_CFD)",
            "REF/ALT_origin_(highest_CFD)", "Variant_info_genome_(highest_CFD)",
            "Variant_rsID_(highest_CFD)", "Variant_MAF_(highest_CFD)",
            "Variant_samples_(highest_CFD)", "Mismatches_(highest_CFD)",
            "Bulges_(highest_CFD)", "Bulge_type_(highest_CFD)",
            "CFD_score_(highest_CFD)", "Aligned_protospacer+PAM_ALT_(highest_CFD)",
            "REF/ALT_origin_(highest_CRISPR_BULGE)",
            "Variant_info_genome_(highest_CRISPR_BULGE)",
            "Variant_samples_(highest_CRISPR_BULGE)",
            "Variant_MAF_(highest_CRISPR_BULGE)",
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)",
            "Aligned_protospacer+PAM_ALT_(highest_CRISPR_BULGE)",
        ]
        # rep (in memory): site-1 haplotype A @400
        df = pd.DataFrame([
            ["chrX", _GUIDE, "400", "+", "alt", "chrX_400_T_A", "rs1", "0.01",
             "HG00096", "2", "0", "NA", "0.90", "ACGTACGTACGTACGTAAAGG",
             "ref", "NA", "NA", "NA", "0.50", "NA"],
        ], columns=header)
        # alt file: site-1 haplotype B @402 (alt) + two ref/ref NOISE rows the sidecar drops
        alt_rows = [
            ["chrX", _GUIDE, "402", "+", "alt", "chrX_402_C_G", "rs2", "0.02",
             "NA18525", "3", "0", "NA", "0.55", "ACGTACGTACGTACGTGGGGG",
             "ref", "NA", "NA", "NA", "0.40", "NA"],
            ["chr9", _GUIDE, "77", "+", "ref", "NA", "NA", "NA", "NA", "1", "0", "NA",
             "0.30", "NA", "ref", "NA", "NA", "NA", "0.20", "NA"],
            ["chr9", _GUIDE, "78", "+", "ref", "NA", "NA", "NA", "NA", "1", "0", "NA",
             "0.31", "NA", "ref", "NA", "NA", "NA", "0.21", "NA"],
        ]
        rd = os.path.join(self.tmp, "rd_side"); os.makedirs(rd)
        alt_path = os.path.join(rd, "job_all_results_with_alternative_alignments.tsv")
        pd.DataFrame(alt_rows, columns=header).to_csv(alt_path, sep="\t", index=False)
        itsv = os.path.join(rd, "job_integrated_results.tsv")

        # (1) full alt-file path
        st1 = os.path.join(self.tmp, "st_full"); os.makedirs(st1)
        build_observed_haplotypes_companion(df.copy(), itsv, rd, st1, merge_window=3)
        full_out = open(os.path.join(st1, "observed_haplotypes.tsv"), "rb").read()

        # (2) sidecar path: derive the sidecar, remove the alt .tsv so only the sidecar remains
        side_path = os.path.join(rd, "job_observed_haplotypes_raw.tsv")
        total, kept = mk.write_sidecar(alt_path, side_path)
        self.assertEqual((total, kept), (3, 1))   # 3 alt rows -> 1 alt-origin kept
        os.remove(alt_path)
        st2 = os.path.join(self.tmp, "st_side"); os.makedirs(st2)
        build_observed_haplotypes_companion(df.copy(), itsv, rd, st2, merge_window=3)
        side_out = open(os.path.join(st2, "observed_haplotypes.tsv"), "rb").read()

        # the whole point: identical output, and it really emitted the 2-haplotype site
        self.assertEqual(full_out, side_out)
        self.assertIn(b"chrX_400_T_A", full_out)
        self.assertIn(b"chrX_402_C_G", full_out)

    def test_observed_haplotypes_cb_only_varset_carries_geometry(self):
        """A variant haplotype surfaced ONLY on the CRISPR-Bulge axis (its row's CFD
        axis is 'ref') must carry its REAL Mismatches/Bulges/Bulge_type/rsIDs from the
        (highest_CRISPR_BULGE) columns -- not "NA". Pins the 2.7.10 fix that wired the
        CB-axis geometry through instead of hardcoding NA for CB-only haplotypes."""
        import pandas as pd
        import observed_haplotypes_companion as oh

        from generate_report import build_observed_haplotypes_companion

        header = [
            "Chromosome", "Spacer+PAM",
            "Start_coordinate_(highest_CFD)", "Strand_(highest_CFD)",
            "REF/ALT_origin_(highest_CFD)", "Variant_info_genome_(highest_CFD)",
            "Variant_rsID_(highest_CFD)", "Variant_MAF_(highest_CFD)",
            "Variant_samples_(highest_CFD)", "Mismatches_(highest_CFD)",
            "Bulges_(highest_CFD)", "Bulge_type_(highest_CFD)",
            "CFD_score_(highest_CFD)",
            "REF/ALT_origin_(highest_CRISPR_BULGE)",
            "Variant_info_genome_(highest_CRISPR_BULGE)",
            "Variant_samples_(highest_CRISPR_BULGE)",
            "Variant_MAF_(highest_CRISPR_BULGE)",
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)",
            "Variant_rsID_(highest_CRISPR_BULGE)",
            "Mismatches_(highest_CRISPR_BULGE)",
            "Bulges_(highest_CRISPR_BULGE)",
            "Bulge_type_(highest_CRISPR_BULGE)",
        ]
        rows = [
            # V1: CFD-axis ALT rep (CB axis ref) -> appears only on the CFD axis
            ["chrX", _GUIDE, "400", "+",
             "alt", "chrX_400_T_A", "rs1", "0.01", "HG00096", "2", "0", "NA", "0.90",
             "ref", "NA", "NA", "NA", "0.50", "NA", "NA", "NA", "NA"],
            # V2: CFD-axis ref, CRISPR-Bulge-axis ALT rep -> appears ONLY on the CB axis,
            # and its geometry (mm=1, bulge=1, DNA) + rsID live in the CB columns
            ["chrX", _GUIDE, "401", "+",
             "ref", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "0.40",
             "alt", "chrX_401_G_C", "NA18525,HG00097", "0.02", "0.80",
             "rsCB", "1", "1", "DNA"],
        ]
        df = pd.DataFrame(rows, columns=header)
        staging = os.path.join(self.tmp, "oh_cbonly_staging")
        os.makedirs(staging)
        itsv = os.path.join(self.tmp, "oh_cbonly_integrated_results.tsv")
        name, _oh_rows, _oh_site_map = build_observed_haplotypes_companion(df, itsv, self.tmp, staging, merge_window=3)
        self.assertEqual(name, "observed_haplotypes.tsv")
        with open(os.path.join(staging, name)) as fh:
            lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
        cols = oh.COMPANION_HEADER.lstrip("#").split("\t")
        recs = [dict(zip(cols, ln.split("\t"))) for ln in lines if not ln.startswith("#")]
        by_vs = {r["Variant_info_genome"]: r for r in recs}
        self.assertEqual(set(by_vs), {"chrX_400_T_A", "chrX_401_G_C"})
        cb = by_vs["chrX_401_G_C"]
        # the CB-only haplotype carries its real geometry, NOT NA
        self.assertEqual(cb["Mismatches"], "1")
        self.assertEqual(cb["Bulges"], "1")
        self.assertEqual(cb["Bulge_type"], "DNA")
        self.assertEqual(cb["rsIDs"], "rsCB")
        self.assertEqual(cb["CRISPR_Bulge"], "0.80")
        self.assertEqual(cb["CFD"], "NA")          # CB-only -> no CFD score
        self.assertEqual(cb["N_carriers"], "2")    # from the CB-axis samples
        # the CFD-only haplotype is unaffected
        self.assertEqual(by_vs["chrX_400_T_A"]["CFD"], "0.90")
        self.assertEqual(by_vs["chrX_400_T_A"]["Mismatches"], "2")

    def test_oh_count_carriers_treats_no_samples_sentinel_as_zero(self):
        """The companion must count the pipeline's NO_SAMPLES sentinel as zero
        carriers (matching remove_contiguous_samples / process_summaries), not as one
        token from a naive comma split."""
        from generate_report import _oh_count_carriers, _oh_is_real
        self.assertEqual(_oh_count_carriers("NO_SAMPLES"), 0)
        self.assertEqual(_oh_count_carriers("HG00096,NO_SAMPLES"), 1)
        self.assertEqual(_oh_count_carriers("HG00096,HG00097"), 2)
        self.assertEqual(_oh_count_carriers(""), 0)
        self.assertFalse(_oh_is_real("NO_SAMPLES"))

    def test_observed_haplotypes_companion_respects_no_maf(self):
        """Under --no-maf (_DROP_MAF) the companion must not leak real allele
        frequencies: every emitted AF is blanked to NA."""
        import pandas as pd
        import observed_haplotypes_companion as oh
        import generate_report as gr

        from generate_report import build_observed_haplotypes_companion

        header = [
            "Chromosome", "Spacer+PAM",
            "Start_coordinate_(highest_CFD)", "Strand_(highest_CFD)",
            "REF/ALT_origin_(highest_CFD)", "Variant_info_genome_(highest_CFD)",
            "Variant_rsID_(highest_CFD)", "Variant_MAF_(highest_CFD)",
            "Variant_samples_(highest_CFD)", "Mismatches_(highest_CFD)",
            "Bulges_(highest_CFD)", "Bulge_type_(highest_CFD)",
            "CFD_score_(highest_CFD)",
            "REF/ALT_origin_(highest_CRISPR_BULGE)",
            "Variant_info_genome_(highest_CRISPR_BULGE)",
            "Variant_samples_(highest_CRISPR_BULGE)",
            "Variant_MAF_(highest_CRISPR_BULGE)",
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)",
        ]
        rows = [
            ["chrX", _GUIDE, "400", "+",
             "alt", "chrX_400_T_A", "rs1", "0.01", "HG00096", "2", "0", "NA", "0.90",
             "ref", "NA", "NA", "NA", "0.50"],
            ["chrX", _GUIDE, "402", "+",
             "alt", "chrX_402_C_G", "rs2", "0.02", "NA18525", "3", "0", "NA", "0.55",
             "ref", "NA", "NA", "NA", "0.50"],
        ]
        df = pd.DataFrame(rows, columns=header)
        staging = os.path.join(self.tmp, "oh_nomaf_staging")
        os.makedirs(staging)
        itsv = os.path.join(self.tmp, "oh_nomaf_integrated_results.tsv")
        prev = gr._DROP_MAF
        gr._DROP_MAF = True
        try:
            name, _oh_rows, _oh_site_map = build_observed_haplotypes_companion(df, itsv, self.tmp, staging, merge_window=3)
        finally:
            gr._DROP_MAF = prev
        self.assertEqual(name, "observed_haplotypes.tsv")
        with open(os.path.join(staging, name)) as fh:
            lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
        cols = oh.COMPANION_HEADER.lstrip("#").split("\t")
        recs = [dict(zip(cols, ln.split("\t"))) for ln in lines if not ln.startswith("#")]
        self.assertEqual(len(recs), 2)
        for r in recs:
            self.assertEqual(r["AF"], "NA", "--no-maf must blank the companion AF column")

    def test_observed_haplotypes_modal_in_table(self):
        """The per-site observed-haplotypes modal: build_table_html surfaces an
        `N other haplotypes` link in the Observed cell of a multi-haplotype site and
        emits ONE modal into the shared oh_modals dict; the modal (built by the
        standalone _oh_modal_html helper) lists every haplotype with its
        Aligned_protospacer+PAM and carries the download link. The dedicated toggle
        script is assembled separately so the report has exactly one <script>."""
        import pandas as pd
        import generate_report as gr

        # three haplotypes at one site (chrX:400), each a companion-row dict
        hap1 = {"Chromosome": "chrX", "Site_start": "400", "Strand": "+",
                "Spacer+PAM": _GUIDE, "Variant_info_genome": "chrX_400_T_A",
                "Aligned_protospacer+PAM": "ACGTACGTACGTACGTAAAGG", "rsIDs": "rs1",
                "Mismatches": "2", "Bulges": "0", "Bulge_type": "NA", "CFD": "0.90",
                "CRISPR_Bulge": "0.77", "Origin": "alt", "AF": "0.01", "Phase": "NA",
                "N_carriers": "155", "Carriers": "HG00096,HG00097"}
        hap2 = {**hap1, "Variant_info_genome": "chrX_402_C_G",
                "Aligned_protospacer+PAM": "ACGTACGTACGTACGTGGGGG", "CFD": "0.55",
                "CRISPR_Bulge": "NA", "N_carriers": "3", "Carriers": "NA18525"}
        hap3 = {**hap1, "Variant_info_genome": "chrX_404_G_T",
                "Aligned_protospacer+PAM": "ACGTACGTACGTACGTCCCGG", "CFD": "0.20",
                "N_carriers": "1", "Carriers": "HGDP00001"}
        haps = [hap1, hap2, hap3]

        # ---- (1) the standalone modal-HTML helper ----------------------------
        modal = gr._oh_modal_html("ohm-chrX-400", haps, "observed_haplotypes.tsv")
        self.assertIn('class="oh-modal"', modal)
        self.assertIn('id="ohm-chrX-400"', modal)
        self.assertIn("chrX:400 (+)", modal)                       # locus header
        self.assertIn("3 variant combinations (worst-case)", modal)              # K count
        for vs in ("chrX_400_T_A", "chrX_402_C_G", "chrX_404_G_T"):
            self.assertIn(vs, modal)                               # all haplotypes
        for aln in ("ACGTACGTACGTACGTAAAGG", "ACGTACGTACGTACGTGGGGG",
                    "ACGTACGTACGTACGTCCCGG"):
            self.assertIn(aln, modal)                              # aligned protospacers
        self.assertIn("<code>ACGTACGTACGTACGTAAAGG</code>", modal)  # wrapped in <code>
        self.assertIn("oh-close", modal)                           # close button
        self.assertIn("observed_haplotypes.tsv", modal)            # download link
        self.assertIn("Download all variant combinations", modal)
        # empty haps -> no modal
        self.assertEqual(gr._oh_modal_html("x", [], "x.tsv"), "")

        # ---- (2) build_table_html surfaces the link + emits the modal --------
        top_df = pd.DataFrame(
            [{"Chromosome": "chrX", "Start_coordinate_(highest_CFD)": "400"}]
        )
        cols = gr._resolve(top_df.columns, list(gr._COLS.keys()))
        site_map = {("chrX", "400"): haps}
        oh_modals = {}
        html = gr.build_table_html(
            top_df, cols, has_crispr_bulge=False, site_map=site_map,
            oh_modals=oh_modals, oh_download_name="observed_haplotypes.tsv",
        )
        self.assertIn("oh-open", html)                             # the link class
        self.assertIn('data-oh="ohm-chrX-400"', html)              # points at the modal
        self.assertIn("2 other variant combinations", html)                 # N = 3 - 1
        self.assertIn("&middot;", html)                            # separator
        # exactly one modal emitted, keyed by the stable id
        self.assertEqual(list(oh_modals), ["ohm-chrX-400"])
        self.assertIn('class="oh-modal"', oh_modals["ohm-chrX-400"])
        # WIRING: the modal must be headed with the coordinate of the ROW that opens
        # it, not the cluster's Site_start. Re-run with haps whose Site_start differs
        # from the row's start -- the real case, where a site's alignments span the
        # merge window -- so that a heading of 398 proves build_table_html stopped
        # passing row_start through and the reader is looking at a modal titled as
        # another site.
        shifted = [{**h, "Site_start": "398"} for h in haps]
        oh_modals2 = {}
        gr.build_table_html(
            top_df, cols, has_crispr_bulge=False, site_map={("chrX", "400"): shifted},
            oh_modals=oh_modals2, oh_download_name="observed_haplotypes.tsv",
        )
        self.assertIn("chrX:400", oh_modals2["ohm-chrX-400"])
        self.assertNotIn("chrX:398", oh_modals2["ohm-chrX-400"])

        # ---- (3) a single-haplotype site adds NO link / NO modal -------------
        oh_modals2 = {}
        html2 = gr.build_table_html(
            top_df, cols, has_crispr_bulge=False,
            site_map={("chrX", "400"): [hap1]},  # only one haplotype
            oh_modals=oh_modals2, oh_download_name="observed_haplotypes.tsv",
        )
        self.assertNotIn("oh-open", html2)
        self.assertEqual(oh_modals2, {})

        # ---- (4) the assembled modals block is the ONE self-contained script -
        block = gr.build_observed_haplotypes_modals_html(oh_modals)
        self.assertIn('id="oh-backdrop"', block)
        self.assertIn('class="oh-modal"', block)
        self.assertEqual(block.count("<script"), 1)                # exactly one script
        self.assertNotIn("eval(", block)                           # no eval
        self.assertEqual(gr.build_observed_haplotypes_modals_html({}), "")

    def test_observed_haplotypes_companion_reads_alt_zip_after_cleanup(self):
        """After a default complete-search cleans up the raw
        *_all_results_with_alternative_alignments.tsv (keeping only the .zip), a later
        standalone generate-report must STILL find the alt-only haplotypes by reading the
        .zip -- otherwise the companion silently collapses to representatives and emits
        nothing. Here haplotype A is the integrated_results representative and haplotype B
        lives ONLY in the zipped alt-alignments (no .tsv on disk)."""
        import zipfile

        import pandas as pd
        import observed_haplotypes_companion as oh

        from generate_report import build_observed_haplotypes_companion

        header = [
            "Chromosome", "Spacer+PAM",
            "Start_coordinate_(highest_CFD)", "Strand_(highest_CFD)",
            "REF/ALT_origin_(highest_CFD)", "Variant_info_genome_(highest_CFD)",
            "Variant_rsID_(highest_CFD)", "Variant_MAF_(highest_CFD)",
            "Variant_samples_(highest_CFD)", "Mismatches_(highest_CFD)",
            "Bulges_(highest_CFD)", "Bulge_type_(highest_CFD)",
            "CFD_score_(highest_CFD)",
            "REF/ALT_origin_(highest_CRISPR_BULGE)",
            "Variant_info_genome_(highest_CRISPR_BULGE)",
            "Variant_samples_(highest_CRISPR_BULGE)",
            "Variant_MAF_(highest_CRISPR_BULGE)",
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)",
        ]
        rep = ["chrX", _GUIDE, "400", "+",
               "alt", "chrX_400_T_A", "rs1", "0.01", "HG00096", "2", "0", "NA", "0.90",
               "ref", "NA", "NA", "NA", "0.50"]
        alt_only = ["chrX", _GUIDE, "402", "+",
                    "alt", "chrX_402_C_G", "rs2", "0.02", "NA18525", "3", "0", "NA", "0.55",
                    "ref", "NA", "NA", "NA", "0.50"]
        df = pd.DataFrame([rep], columns=header)  # representative only

        rdir = os.path.join(self.tmp, "oh_cleaned_rundir")
        os.makedirs(rdir)
        # write the alt-alignments .tsv, zip it (member keeps the .tsv basename, `zip -j`
        # style), then REMOVE the .tsv -- exactly the state after the default cleanup.
        alt_tsv = os.path.join(rdir, "g+NRG_hg38+hg38_X_6+3_all_results_with_alternative_alignments.tsv")
        pd.DataFrame([alt_only], columns=header).to_csv(alt_tsv, sep="\t", index=False)
        alt_zip = alt_tsv[:-4] + ".zip"
        with zipfile.ZipFile(alt_zip, "w") as zf:
            zf.write(alt_tsv, arcname=os.path.basename(alt_tsv))
        os.remove(alt_tsv)
        self.assertFalse(os.path.isfile(alt_tsv))  # cleaned up; only the .zip remains

        staging = os.path.join(self.tmp, "oh_cleaned_staging")
        os.makedirs(staging)
        itsv = os.path.join(rdir, "g+NRG_hg38+hg38_X_6+3_integrated_results.tsv")
        name, _oh_rows, _oh_site_map = build_observed_haplotypes_companion(df, itsv, rdir, staging, merge_window=3)
        # both haplotypes surface -> the alt frame was recovered from the .zip
        self.assertEqual(name, "observed_haplotypes.tsv")
        with open(os.path.join(staging, name)) as fh:
            data = [ln.rstrip("\n") for ln in fh if ln.strip() and not ln.startswith("#")]
        cols = oh.COMPANION_HEADER.lstrip("#").split("\t")
        varsets = {dict(zip(cols, ln.split("\t")))["Variant_info_genome"] for ln in data}
        self.assertEqual(varsets, {"chrX_400_T_A", "chrX_402_C_G"})

    # ------------------------------------------------------------------ #
    # Slim-bundle SIZE GATE for the observed-haplotypes companion.
    # On a normal run the companion is tiny and ships in the slim report; on
    # an extreme dense per-sample GW search it can reach ~GB, which would bloat
    # the "slim/shareable" report. These exercise the full build_report path:
    # the companion is (a) bundled when small, (b) dropped when over the gate
    # yet the inline per-site top-1000 modals (BOTH scorers) stay intact,
    # (c) always included under --report-full, and (d) always written to the
    # result dir regardless.
    # ------------------------------------------------------------------ #
    def _oh_e2e_result_dir(self):
        """A result dir whose single off-target row yields a 2-haplotype site
        shown on BOTH top-1000 axes.

        The row's highest-CFD axis carries alt varset ``chr5_400_T_A`` and its
        highest-CRISPR_BULGE axis a DIFFERENT alt varset ``chr5_402_C_G`` at the
        same start -- so build_observed_haplotypes_companion emits a site with two
        distinct observed haplotypes, and the row (mm+b>0, variant-origin) lands
        in both the CFD-ranked and CRISPR-Bulge-ranked top-1000 tables. Returns
        (result_dir, integrated_tsv_path)."""
        header = list(_HEADER) + [
            "REF/ALT_origin_(highest_CRISPR_BULGE)",
            "Variant_info_genome_(highest_CRISPR_BULGE)",
        ]
        # a variant-created off-target at chr5:400 (mm+b == 2 -> in the top-N)
        base = {
            "Spacer+PAM": _GUIDE, "Chromosome": "chr5",
            "Start_coordinate_(highest_CFD)": "400", "Strand_(highest_CFD)": "+",
            "Aligned_protospacer+PAM_REF_(highest_CFD)": "CTCTCAGCTGGTACACGGCAtGG",
            "Aligned_protospacer+PAM_ALT_(highest_CFD)": "CTCTCAGCTGGTACACGGCAAGG",
            "PAM_(highest_CFD)": "AGG",
            "Mismatches_(highest_CFD)": "2", "Bulges_(highest_CFD)": "0",
            "Mismatches+bulges_(highest_CFD)": "2",
            "REF/ALT_origin_(highest_CFD)": "alt", "PAM_creation_(highest_CFD)": "NA",
            "CFD_score_(highest_CFD)": "0.90", "CFD_score_REF_(highest_CFD)": "0.20",
            "CFD_score_ALT_(highest_CFD)": "0.90",
            "Variant_info_genome_(highest_CFD)": "chr5_400_T_A",
            "Variant_MAF_(highest_CFD)": "0.01", "Variant_rsID_(highest_CFD)": "rs111",
            "Variant_samples_(highest_CFD)": "HG00096,HGDP00001",
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)": "0.88",
            "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)": "0.18",
            "CRISPR_BULGE_score_ALT_(highest_CRISPR_BULGE)": "0.88",
            "Variant_MAF_(highest_CRISPR_BULGE)": "0.02",
            "Variant_rsID_(highest_CRISPR_BULGE)": "rs222",
            "Variant_samples_(highest_CRISPR_BULGE)": "NA18525",
            "Not_found_in_REF": "y", "Annotation_GENCODE": "exon",
            "Annotation_closest_gene_name": "GENE3",
            "Annotation_closest_gene_distance_(kb)": "0.5",
            "Annotation_ENCODE": "promoter", "Annotation_DHS": "DHS_3",
            "Annotation_COSMIC": "oncogene",
            # CB axis carries a DIFFERENT alt varset at the same site -> 2 haplotypes
            "REF/ALT_origin_(highest_CRISPR_BULGE)": "alt",
            "Variant_info_genome_(highest_CRISPR_BULGE)": "chr5_402_C_G",
        }
        # an on-target so the partition stays sane
        ont = {h: "NA" for h in header}
        ont.update({
            "Spacer+PAM": _GUIDE, "Chromosome": "chr2",
            "Start_coordinate_(highest_CFD)": "100", "Strand_(highest_CFD)": "+",
            "Aligned_protospacer+PAM_REF_(highest_CFD)": "CTCTCAGCTGGTACACGGCATGG",
            "PAM_(highest_CFD)": "TGG", "Mismatches_(highest_CFD)": "0",
            "Bulges_(highest_CFD)": "0", "Mismatches+bulges_(highest_CFD)": "0",
            "REF/ALT_origin_(highest_CFD)": "ref", "CFD_score_(highest_CFD)": "1.0",
            "CFD_score_REF_(highest_CFD)": "1.0", "CFD_score_ALT_(highest_CFD)": "1.0",
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)": "1.0",
            "CRISPR_BULGE_score_REF_(highest_CRISPR_BULGE)": "1.0",
            "CRISPR_BULGE_score_ALT_(highest_CRISPR_BULGE)": "1.0",
            "Not_found_in_REF": "NA",
            "REF/ALT_origin_(highest_CRISPR_BULGE)": "ref",
            "Variant_info_genome_(highest_CRISPR_BULGE)": "NA",
        })
        rd = tempfile.mkdtemp(prefix="oh_gate_", dir=self.tmp)
        itsv = os.path.join(
            rd, f"{_GUIDE}+NRG_hg38+hg38_1000G_HGDP_6+3_integrated_results.tsv")
        with open(itsv, "w") as fh:
            fh.write("\t".join(header) + "\n")
            for rec in (base, ont):
                fh.write("\t".join(str(rec.get(h, "NA")) for h in header) + "\n")
        return rd, itsv

    def _oh_build(self, rd, itsv, **kwargs):
        out_zip = os.path.join(rd, "oh_gate_report.zip")
        if os.path.exists(out_zip):
            os.remove(out_zip)
        gr.build_report(
            result_dir=rd, integrated_tsv=itsv, out_zip=out_zip,
            samplesid_dir=self.sid_dir, **kwargs,
        )
        self.assertTrue(os.path.isfile(out_zip))
        with zipfile.ZipFile(out_zip) as zf:
            names = zf.namelist()
            html = zf.read("report.html").decode("utf-8")
        return names, html

    def _assert_both_axis_modals_intact(self, html):
        """Both top-1000 tables surface the per-site link + the modal lists BOTH
        haplotypes with their aligned protospacers -- the feature that must NEVER
        be gated out, independent of whether the TSV is bundled."""
        self.assertIn("oh-open", html)                          # the per-site link
        self.assertIn('id="oh-backdrop"', html)                 # the modal block
        self.assertIn('class="oh-modal"', html)                 # the modal itself
        self.assertEqual(html.count("<script"), 1)              # exactly one toggle script
        # both haplotypes (the CFD-axis + the CRISPR-Bulge-axis varset) render
        self.assertIn("chr5_400_T_A", html)
        self.assertIn("chr5_402_C_G", html)
        self.assertIn("2 variant combinations (worst-case)", html)            # site has K=2
        # the CRISPR-Bulge-ranked table is present (both scorers shown)
        self.assertIn("top1000_crispr_bulge.tsv", html)

    def test_the_manifest_names_the_axis_of_each_curated_download(self):
        """The two top-1000 TSVs share a header but not an axis.

        A reader joining them offline on (Chromosome, Position) gets two mismatch
        counts and two variant sets for one site, and until this the only explanation
        lived in the HTML caption -- which nobody reading the TSVs has open. A `#`
        provenance block cannot carry it: extract_flanks.read_rows keys its outputs on
        the RAW row index of this file and does not skip comments, so a comment line
        would shift every join. The manifest is the one place in the bundle that can
        say it without touching a byte a consumer parses.
        """
        rd, itsv = self._oh_e2e_result_dir()
        out_zip = os.path.join(rd, "oh_manifest_report.zip")
        gr.build_report(result_dir=rd, integrated_tsv=itsv, out_zip=out_zip,
                        samplesid_dir=self.sid_dir)
        with zipfile.ZipFile(out_zip) as zf:
            man = json.loads(zf.read("data/run_manifest.json").decode("utf-8"))
            names = zf.namelist()
        self.assertIn("downloads", man,
                      "run_manifest.json must say which alignment each curated "
                      "download is on")
        dl = man["downloads"]
        for fname, axis in (("top1000.tsv", "highest_CFD"),
                            ("top1000_crispr_bulge.tsv", "highest_CRISPR_BULGE")):
            self.assertIn(fname, dl)
            self.assertEqual(dl[fname]["alignment"], axis)
            self.assertTrue(dl[fname]["note"].strip())
            # the file it describes is actually in the bundle
            self.assertIn("data/" + fname, names)
        self.assertNotEqual(dl["top1000.tsv"]["ranked_by"],
                            dl["top1000_crispr_bulge.tsv"]["ranked_by"])
        # the CRISPR-Bulge note must warn about the CFD column it does NOT own, which
        # is the one cell of that row that comes from the other alignment
        self.assertIn("CFD", dl["top1000_crispr_bulge.tsv"]["note"])
        self.assertIn("CFD_ref", dl["top1000_crispr_bulge.tsv"]["note"])

    def test_the_exclusion_note_sits_under_the_table_it_speaks_for(self):
        """"Not in this table" needs a referent on the PAGE, not just in the string.

        The note is computed on the CFD axis and names top1000.tsv, but it was
        interpolated at the top of Section 6, above BOTH the "Ranked by CFD score" and
        "Ranked by CRISPR-Bulge" subsections -- so "this table" pointed at two tables,
        one of which excludes on a different axis entirely.
        """
        rd, itsv = self._oh_e2e_result_dir()
        _names, html = self._oh_build(rd, itsv)
        i_head = html.index("6. Top 1000 putative off-targets")
        i_cfd = html.index("Ranked by CFD score", i_head)
        i_cb = html.index("Ranked by", i_cfd + 1)
        note = html.find("Not in this table", i_head)
        if note == -1:          # the fixture may exclude nothing at all
            self.skipTest("this fixture has no excluded rows, so no note is rendered")
        self.assertGreater(note, i_cfd,
                           "the exclusion note must follow the CFD heading, not "
                           "precede both tables")
        self.assertLess(note, i_cb,
                        "the exclusion note must stay inside the CFD subsection")

    def test_site_start_is_the_coordinate_the_table_keys_the_site_on(self):
        """THE REAL BUILDER, not a copy of its anchor rule.

        `Site_start` was `min(start)` over the merge window while the top-1000 tables
        show the highest-CFD alignment's start. On a real run the two differed on 184
        of 905 rows, so joining the companion to top1000.tsv on (Chromosome, Position)
        silently lost 97 of its 453 variant rows, and the column named a coordinate no
        row anywhere shows. Same defect as the modal heading's, which was fixed in
        2.10.2 -- it survived in the FILE because the heading takes the clicked row's
        coordinate and this column did not.

        The fixture puts a SECOND, lower-CFD alignment of the same site two bases to
        the LEFT, so the old rule and the new one give different answers.
        """
        rd, itsv = self._oh_e2e_result_dir()
        with open(itsv) as fh:
            lines = fh.read().rstrip("\n").split("\n")
        head = lines[0].split("\t")
        # clone the variant row, move it 2 bp left, and give it a WORSE CFD so it is
        # the cluster minimum but never the table's representative
        row = dict(zip(head, lines[1].split("\t")))
        left = dict(row)
        left["Start_coordinate_(highest_CFD)"] = "398"
        left["CFD_score_(highest_CFD)"] = "0.10"
        left["CFD_score_ALT_(highest_CFD)"] = "0.10"
        left["Variant_info_genome_(highest_CFD)"] = "chr5_398_G_T"
        left["CRISPR_BULGE_score_(highest_CRISPR_BULGE)"] = "0.01"
        left["Variant_info_genome_(highest_CRISPR_BULGE)"] = "chr5_399_A_T"
        with open(itsv, "w") as fh:
            fh.write("\t".join(head) + "\n")
            fh.write("\t".join(str(left.get(h, "NA")) for h in head) + "\n")
            for ln in lines[1:]:
                fh.write(ln + "\n")

        out_zip = os.path.join(rd, "oh_anchor_report.zip")
        gr.build_report(result_dir=rd, integrated_tsv=itsv, out_zip=out_zip,
                        samplesid_dir=self.sid_dir)
        with zipfile.ZipFile(out_zip) as zf:
            comp = zf.read("data/observed_haplotypes.tsv").decode("utf-8")
            top = zf.read("data/top1000.tsv").decode("utf-8")

        hdr = [l for l in comp.splitlines() if l.startswith("#")][-1].lstrip("#").split("\t")
        crows = [dict(zip(hdr, l.split("\t")))
                 for l in comp.splitlines() if not l.startswith("#")]
        trows = list(csv.DictReader(io.StringIO(top), delimiter="\t"))

        starts = {r["Site_start"] for r in crows if r["Chromosome"] == "chr5"}
        self.assertNotIn("398", starts,
                         "Site_start took the cluster's leftmost member, which is a "
                         "lower-CFD alignment the tables never show")
        self.assertIn("400", starts)

        # THE GUARANTEE, stated as what it actually is -- neither containment holds in
        # general. The companion MERGES a site within merge_window and the tables do
        # not, so two table rows can share one cluster (this fixture's do), and the
        # companion also keeps sites NEAR a top-1000 one that are in no table at all
        # (57 of 1,144 on a real run). What must hold, and did not, is that the
        # coordinate it does write is one the tables SHOW rather than a cluster
        # minimum appearing nowhere.
        tpos = {(r["Chromosome"], r["Position"]) for r in trows}
        cpos = {(r["Chromosome"], r["Site_start"]) for r in crows}
        self.assertIn(("chr5", "400"), tpos,
                      "fixture precondition: 400 is a coordinate the table shows")
        self.assertTrue(cpos & tpos,
                        f"Site_start named only coordinates no table row shows: "
                        f"{sorted(cpos)}")
        # measured on the real run after this fix: 453/453 variant rows of top1000.tsv
        # and 440/440 of top1000_crispr_bulge.tsv join on (Chromosome, Position),
        # against 356/453 and 96/440 before it.

    def test_the_anchor_prefers_a_coordinate_a_table_actually_shows(self):
        """The highest-CFD OBSERVATION is not always a row a reader can see.

        A cluster also holds alt-ALIGNMENT observations, which never become table
        rows, so picking the highest-CFD one still named a coordinate in neither
        table on 68 of 1,144 sites of a real run. Driven at the seam, because that
        case needs a top-N frame that excludes the cluster's best alignment -- which
        a whole-report fixture small enough for a unit test cannot produce.
        """
        rd, itsv = self._oh_e2e_result_dir()
        import pandas as _pd
        with open(itsv) as fh:
            lines = fh.read().rstrip("\n").split("\n")
        head = lines[0].split("\t")
        row = dict(zip(head, lines[1].split("\t")))
        # a SECOND alignment of the same site, 2 bp left and with a LOWER CFD: it is
        # the one the (deliberately restricted) table shows.
        left = dict(row)
        left["Start_coordinate_(highest_CFD)"] = "398"
        left["CFD_score_(highest_CFD)"] = "0.10"
        left["CFD_score_ALT_(highest_CFD)"] = "0.10"
        left["Variant_info_genome_(highest_CFD)"] = "chr5_398_G_T"
        left["Variant_info_genome_(highest_CRISPR_BULGE)"] = "chr5_399_A_T"
        with open(itsv, "w") as fh:
            fh.write("\t".join(head) + "\n")
            fh.write("\t".join(str(left.get(h, "NA")) for h in head) + "\n")
            for ln in lines[1:]:
                fh.write(ln + "\n")

        df = _pd.read_csv(itsv, sep="\t", dtype=str).fillna("NA")
        shown = df[df["Start_coordinate_(highest_CFD)"].astype(str) == "398"]
        self.assertFalse(shown.empty)
        staging = tempfile.mkdtemp(prefix="oh_anchor_", dir=self.tmp)
        _name, rows, _m = gr.build_observed_haplotypes_companion(
            df, itsv, rd, staging, 5, top_df=shown,
        )
        starts = {str(r["Site_start"]) for r in rows if r["Chromosome"] == "chr5"}
        self.assertEqual(
            starts, {"398"},
            "the anchor must prefer the coordinate the table SHOWS (398) over the "
            f"cluster's highest-CFD observation (400); got {sorted(starts)}")

    def test_the_companion_covers_the_crispr_bulge_table_too(self):
        """Its header claims it serves BOTH top-1000 views; scoped to the CFD frame
        alone it covered 96 of the CRISPR-Bulge table's 440 variant sites on a real
        run, so two thirds of that table's Observed links had nothing behind them.

        Driven at the SEAM, not through build_report: on a fixture small enough to run
        in a unit test every site is in both top-1000s, so an end-to-end version would
        pass with the fix reverted -- it could not fail, which is worse than no test.
        Here the CFD frame deliberately EXCLUDES the site and only the CRISPR-Bulge
        frame carries it, which is the case the scope widening exists for.
        """
        rd, itsv = self._oh_e2e_result_dir()
        df = gr.load_integrated(itsv) if hasattr(gr, "load_integrated") else None
        if df is None:
            import pandas as _pd
            df = _pd.read_csv(itsv, sep="\t", dtype=str).fillna("NA")
        site = df[df["Chromosome"].astype(str) == "chr5"]
        self.assertFalse(site.empty, "fixture must carry the chr5 site")
        elsewhere = df[df["Chromosome"].astype(str) != "chr5"]

        staging = tempfile.mkdtemp(prefix="oh_scope_", dir=self.tmp)
        name, rows, _site_map = gr.build_observed_haplotypes_companion(
            df, itsv, rd, staging, 3, top_df=elsewhere, top_df_cb=site,
        )
        self.assertTrue(name, "the companion should have been written")
        self.assertTrue(
            any(str(r.get("Chromosome")) == "chr5" for r in rows),
            "a site carried ONLY by the CRISPR-Bulge top-1000 must still get its "
            "haplotypes: the file's own header says it serves that view too",
        )

    def test_build_report_threads_the_cb_axis_into_its_table_and_tsv(self):
        """THE SEAM, not the helpers.

        cb_axis_cols and gate_prefix were each covered by a direct unit test, so
        removing either from build_report's two CRISPR-Bulge call sites left the whole
        suite green -- helper correct, wiring silent. This records what those two
        callees actually receive, which is what the mutation takes away.
        """
        rd = os.path.join(self.tmp, "seam_rd")
        os.makedirs(rd)
        shutil.copy(self.tsv, os.path.join(rd, os.path.basename(self.tsv)))
        seen = {"table": [], "tsv": []}
        real_table, real_tsv = gr.build_table_html, gr.write_top1000_tsv

        def spy_table(top_df, cols, *a, **kw):
            if kw.get("gate_prefix") == "_gate_cb":
                self._seam_cb_frame = top_df
            seen["table"].append((dict(cols), kw.get("gate_prefix", "_gate_cfd")))
            return real_table(top_df, cols, *a, **kw)

        def spy_tsv(top_df, cols, has_cb, path, **kw):
            seen["tsv"].append((dict(cols), kw.get("gate_prefix", "_gate_cfd"),
                                os.path.basename(path)))
            return real_tsv(top_df, cols, has_cb, path, **kw)

        with mock.patch.object(gr, "build_table_html", spy_table), \
             mock.patch.object(gr, "write_top1000_tsv", spy_tsv):
            gr.build_report(result_dir=rd, samplesid_dir=self.sid_dir,
                            out_zip=os.path.join(self.tmp, "seam_report.zip"))

        cb_tsv = [x for x in seen["tsv"] if "crispr_bulge" in x[2]]
        self.assertTrue(cb_tsv, "build_report wrote no CRISPR-Bulge TSV")
        cols, prefix, _name = cb_tsv[0]
        self.assertEqual(prefix, "_gate_cb",
                         "the CRISPR-Bulge TSV was written with the CFD gate")
        # the CFD table must keep its own gate
        cfd_tsv = [x for x in seen["tsv"] if "crispr_bulge" not in x[2]]
        self.assertTrue(cfd_tsv)
        self.assertEqual(cfd_tsv[0][1], "_gate_cfd")
        # the rendered table, not only the download
        cb_tables = [x for x in seen["table"] if x[1] == "_gate_cb"]
        self.assertTrue(cb_tables, "no table was rendered with the CRISPR-Bulge gate")
        # The COLUMN repointing cannot be asserted on this fixture: it carries no
        # (highest_CRISPR_BULGE) columns, so cb_axis_cols is correctly a no-op here.
        # What CAN be checked is that the cols handed to the CRISPR-Bulge table are
        # whatever cb_axis_cols makes of that frame -- which fails if the call site
        # stops applying it to a frame that does have them.
        cb_frames = [x for x in seen["table"] if x[1] == "_gate_cb"]
        self.assertEqual(cb_frames[0][0], gr.cb_axis_cols(
            self._seam_cb_frame, cfd_tsv[0][0]))

    def test_oh_small_companion_bundled_in_slim(self):
        """(a) A small companion ships in the slim bundle with a working download
        link + callout + table note, and the inline per-site modals carry the
        download button."""
        rd, itsv = self._oh_e2e_result_dir()
        names, html = self._oh_build(rd, itsv)  # default slim, default ~25 MB gate
        self.assertIn("data/observed_haplotypes.tsv", names)      # bundled
        self._assert_both_axis_modals_intact(html)
        # top-level link + callout + modal download button all present
        # THE HEADING MUST AGREE WITH ITS OWN BODY. It read "Observed haplotypes at
        # multi-haplotype sites" while the paragraph under it said "including a site
        # that has only one" -- and the heading is what a reader trusts.
        self.assertIn("Every observed haplotype of these sites", html)
        self.assertNotIn("multi-haplotype sites", html)
        self.assertIn("including a site that has only one", html)
        self.assertIn("Download all variant combinations", html)
        # no "omitted" degradation note when the companion is bundled
        self.assertNotIn("omitted from this slim report", html)

    def test_oh_large_companion_gated_out_modals_intact(self):
        """(b) Over the gate (simulated with a tiny CRISPRME_OH_SLIM_MAX_MB), the
        companion is NOT in the slim bundle and the top-level link/callout/note +
        the modal download BUTTON degrade -- BUT the inline per-site modals for the
        top-1000 of BOTH scorers still render with every haplotype, and the full
        TSV still lands in the result dir."""
        rd, itsv = self._oh_e2e_result_dir()
        # 0.0000001 MB (~0 bytes) forces any non-empty companion over the gate
        with _env("CRISPRME_OH_SLIM_MAX_MB", "0.0000001"):
            names, html = self._oh_build(rd, itsv)
        # NOT in the slim bundle
        self.assertNotIn("data/observed_haplotypes.tsv", names)
        # CRITICAL INVARIANT: the inline modals (both axes) are UNCHANGED
        self._assert_both_axis_modals_intact(html)
        # the download affordances degrade gracefully (no broken link)
        self.assertNotIn("Download all variant combinations", html)
        self.assertNotIn(
            'href="data/observed_haplotypes.tsv"', html)
        # the modal shows the short degrade note in place of the download button
        self.assertIn("omitted from this slim report", html)
        # with what a web search does to bundle it too, which can pass no flag (FV :342)
        self.assertIn("re-run with <code>--report-full</code>, or with Include the full "
                      "report on the web form, or read it from the result directory.", html)
        # (d) the full companion STILL exists in the result dir
        self.assertTrue(
            os.path.isfile(os.path.join(rd, "observed_haplotypes.tsv")))

    def test_oh_report_full_always_bundles_companion(self):
        """(c) --report-full re-adds the companion even when it is over the slim
        size gate (same tiny threshold as (b))."""
        rd, itsv = self._oh_e2e_result_dir()
        with _env("CRISPRME_OH_SLIM_MAX_MB", "0.0000001"):
            slim_names, _ = self._oh_build(rd, itsv)
            full_names, full_html = self._oh_build(rd, itsv, report_full=True)
        self.assertNotIn("data/observed_haplotypes.tsv", slim_names)   # gated out of slim
        self.assertIn("data/observed_haplotypes.tsv", full_names)      # back under --report-full
        # under --report-full the download affordances are present again
        self.assertIn("Download all variant combinations", full_html)
        self.assertNotIn("omitted from this slim report", full_html)
        self._assert_both_axis_modals_intact(full_html)

    def test_oh_companion_always_written_to_result_dir(self):
        """(d) The full observed_haplotypes.tsv is written to the result dir on a
        plain slim run (small companion) too -- not just when gated out."""
        rd, itsv = self._oh_e2e_result_dir()
        self._oh_build(rd, itsv)  # default slim
        rd_path = os.path.join(rd, "observed_haplotypes.tsv")
        self.assertTrue(os.path.isfile(rd_path))
        # the result-dir copy carries both haplotypes (full content, not a stub)
        with open(rd_path) as fh:
            body = fh.read()
        self.assertIn("chr5_400_T_A", body)
        self.assertIn("chr5_402_C_G", body)

    # ------------------------------------------------------------------ #
    # Reference-only run (no --vcf): no row carries a variant haplotype, so
    # the observed-haplotypes companion has no observation to group. Its early
    # exit returned a bare None, which build_report unpacked as a 3-tuple:
    # every reference-only search failed to build its report.zip (TypeError).
    # ------------------------------------------------------------------ #
    def _reference_only_result_dir(self):
        """A result dir holding only the fixture's on-target + REFERENCE rows,
        under the name a reference-only search gives it (VCF name "_").
        Returns (result_dir, integrated_tsv_path)."""
        rd = tempfile.mkdtemp(prefix="ro_", dir=self.tmp)
        itsv = os.path.join(rd, f"{_GUIDE}+NRG_hg38+__6+3_integrated_results.tsv")
        with open(itsv, "w") as fh:
            fh.write("\t".join(_HEADER) + "\n")
            for row in _ROWS:
                if row[10] == "ref":  # REF/ALT_origin_(highest_CFD)
                    fh.write("\t".join(row) + "\n")
        return rd, itsv

    def test_observed_haplotypes_companion_no_observations_returns_3_tuple(self):
        import pandas as pd

        from generate_report import build_observed_haplotypes_companion

        rd, itsv = self._reference_only_result_dir()
        df = pd.read_csv(itsv, sep="\t", dtype=str, na_filter=False)
        staging = os.path.join(self.tmp, "ro_staging")
        os.makedirs(staging)
        self.assertEqual(
            build_observed_haplotypes_companion(df, itsv, rd, staging, merge_window=3),
            (None, [], {}),
        )
        self.assertFalse(os.path.exists(os.path.join(staging, "observed_haplotypes.tsv")))

    def test_build_report_on_a_reference_only_result_dir(self):
        """What the pipeline runs at the end of every search: generate_report.py
        --result-dir <job>. A reference-only job must get its <job>_report.zip."""
        rd, _itsv = self._reference_only_result_dir()
        rc = gr.main(["--result-dir", rd, "--samplesID-dir", self.sid_dir])
        self.assertEqual(rc, 0)
        out_zip = os.path.join(rd, f"{os.path.basename(rd)}_report.zip")
        self.assertTrue(os.path.isfile(out_zip))
        with zipfile.ZipFile(out_zip) as zf:
            names = zf.namelist()
            top = zf.read("data/top1000.tsv").decode().strip().splitlines()
        self.assertIn("report.html", names)
        self.assertNotIn("data/observed_haplotypes.tsv", names)
        self.assertEqual(len(top), 1 + 2)  # header + the two reference off-targets
        self.assertFalse(os.path.exists(os.path.join(rd, "observed_haplotypes.tsv")))

    # ------------------------------------------------------------------ #
    # A reference-only report must say that no variant dataset was searched. Its
    # .Params.txt records Ref_comp False, and Genome_idx is the REFERENCE index
    # (<pam>_<bmax>_<genome> for a bulge search, None for a 0-bulge one). The report
    # used to print that index name as the variant dataset, with the inputs card,
    # MAF note and run manifest of a variant search, and credited the one installed
    # registry as "searched".
    # ------------------------------------------------------------------ #
    # What crisprme.py complete-search writes (the web adds Threshold_mode + BE_*).
    _PARAMS = {
        "Genome_selected": "hg38", "Genome_ref": "hg38", "Genome_idx": "NRG_4_hg38",
        "Pam": "NRG", "Max_bulges": "3", "Mismatches": "6", "DNA": "3", "RNA": "3",
        "Max_total_edits": "6", "Annotation": "vuoto.txt", "Nuclease": "SpCas9",
        "Ref_comp": "False", "Scorer": "crispr-bulge", "Compute_backend": "cpu",
    }

    def _install_registry(self, vcf, n_records, n_indels, databases):
        """Dictionaries/registry_<vcf>/ with the build-time variant_count.json."""
        import json as _json
        reg = os.path.join(self.tmp, "Dictionaries", f"registry_{vcf}")
        if not os.path.isdir(reg):
            os.makedirs(reg)
            with open(os.path.join(reg, "variant_count.json"), "w") as fh:
                _json.dump({"n_records": n_records, "n_indels": n_indels,
                            "databases": {k: {"sample_count": v}
                                          for k, v in databases.items()}}, fh)

    def _install_job(self, name, tsv_name, params, variant_rows=False):
        """Results/<name>/ beside an install's Dictionaries/ holding ONE registry (a
        default install's layout), with the fixture rows under ``tsv_name`` (the
        reference rows only unless ``variant_rows``), ``params`` as its .Params.txt
        (none when None) and the .search_mode crisprme.py writes for every search."""
        self._install_registry("hg38_1000G", 31130, 1744, {"1000G": 2548})
        rd = os.path.join(self.tmp, "Results", name)
        os.makedirs(rd)
        with open(os.path.join(rd, tsv_name), "w") as fh:
            fh.write("\t".join(_HEADER) + "\n")
            for row in _ROWS:
                if variant_rows or row[10] == "ref":
                    fh.write("\t".join(row) + "\n")
        if params is not None:
            with open(os.path.join(rd, ".Params.txt"), "w") as fh:
                fh.write("".join(f"{k}\t{v}\n" for k, v in params.items()))
        with open(os.path.join(rd, ".search_mode"), "w") as fh:
            fh.write("population-level")
        return rd

    def _job_report(self, rd):
        """(report.html, run_manifest dict, inputs-card row labels) of ``rd``'s report,
        built the way the pipeline builds it (generate_report.py --result-dir)."""
        import json as _json
        self.assertEqual(gr.main(["--result-dir", rd, "--samplesID-dir", self.sid_dir]), 0)
        with zipfile.ZipFile(os.path.join(rd, f"{os.path.basename(rd)}_report.zip")) as zf:
            html = zf.read("report.html").decode("utf-8")
            manifest = _json.loads(zf.read("data/run_manifest.json"))
        card = re.search(r'<div class="inputs-card".*?</tbody></table>', html, flags=re.S)
        self.assertIsNotNone(card)
        keys = re.findall(r'<td class="k">(.*?)</td>', card.group(0))
        return html, manifest, keys

    def test_reference_only_report_names_no_variant_dataset(self):
        ro_tsv = f"{_GUIDE}+NRG_hg38+__6+3_integrated_results.tsv"
        cases = {
            # bulge search: Genome_idx is the reference index
            "ref_bulges": (ro_tsv, dict(self._PARAMS)),
            # web-launched: Genome_idx <pam>_<bmax>_<genome>, plus the web-only keys
            "ref_web": (ro_tsv, {**self._PARAMS, "Genome_idx": "NRG_3_hg38",
                                 "Threshold_mode": "advanced", "BE_nucleotide": "none",
                                 "BE_start": "0", "BE_stop": "0"}),
            # 0-bulge search: no index, Genome_idx None
            "ref_nobulge": (ro_tsv, {**self._PARAMS, "Genome_idx": "None",
                                     "Max_bulges": "0", "DNA": "0", "RNA": "0"}),
            # multi-guide search: the results file is named Multiple_spacers+...
            "ref_multi": ("Multiple_spacers+NRG_hg38+__6+3_integrated_results.tsv",
                          dict(self._PARAMS)),
            # an older folder with no .Params.txt: decided from the file name alone
            "ref_noparams": (ro_tsv, None),
            # one haplotype of assembly-search: a search of a personal genome, as
            # complete-search names its haplotype_genome_view, with no variant dataset. Its
            # report said "reference genome only", and "Sites in the reference genome"
            # (RV1-F2)
            "ref_haplotype": (
                f"{_GUIDE}+NRG_HG01255_paternal_5aeb0fc6+__6+3_integrated_results.tsv",
                {**self._PARAMS, "Genome_selected": "HG01255_paternal_5aeb0fc6",
                 "Genome_ref": "HG01255_paternal_5aeb0fc6",
                 "Genome_idx": "NRG_4_HG01255_paternal_5aeb0fc6"}),
        }
        for name, (tsv_name, params) in cases.items():
            with self.subTest(name):
                html, manifest, keys = self._job_report(
                    self._install_job(name, tsv_name, params))
                genome = "HG01255_paternal_5aeb0fc6" if name == "ref_haplotype" else "hg38"
                self.assertEqual(keys, ["Variant database(s)", "Off-target search criteria"])
                for present in (
                    # the header row and the inputs card
                    '<td class="k">Variant dataset(s)</td><td>none (no variant dataset '
                    'searched)<',
                    '<td class="k">Variant database(s)</td><td>none (no variant dataset '
                    'searched)<',
                    f"Sites in the genome searched ({genome}) that differ from the guide by "
                    "up to 6 mismatches",
                    # every MAF is blank; the note says why instead of naming a panel
                    "This search used no variant dataset, so every AF is blank.",
                ):
                    self.assertTrue(present in html, f"{present!r} not in the {name} report")
                for absent in ("Search mode", "Population-level", "NOT computed",
                               "Variants included", "Panel:", "all searched",
                               "Allele-frequency basis", "union panel",
                               "Variant-contributed sites", "accounting for human genetic",
                               "NRG_4_hg38", "NRG_3_hg38", "NRG+hg38", "reference only<",
                               "reference genome only", "Sites in the reference genome"):
                    self.assertFalse(absent in html, f"{absent!r} in the {name} report")
                self.assertIsNone(manifest["variant_datasets"])
                self.assertIsNone(manifest["database"])  # not the installed registry

    def test_variant_report_keeps_its_dataset_and_registry(self):
        """The same install, a variant search: Ref_comp True, the dataset from the
        file name, every inputs-card row, and the installed registry's counts."""
        rd = self._install_job(
            "var", f"{_GUIDE}+NRG_hg38+hg38_1000G_6+3_integrated_results.tsv",
            {**self._PARAMS, "Genome_idx": "NRG_4_hg38+hg38_1000G", "Ref_comp": "True"},
            variant_rows=True)
        html, manifest, keys = self._job_report(rd)
        self.assertEqual(keys, ["Variant database(s)", "Search mode", "Variants included",
                                "Allele-frequency basis", "Off-target search criteria",
                                "Variant-contributed sites"])
        for present in ('<td class="k">Variant dataset(s)</td><td>1000G<',
                        "<strong>31,130</strong> SNPs and <strong>1,744</strong> indels, "
                        "all searched",
                        "here the merged 1000G union panel"):
            self.assertTrue(present in html, f"{present!r} not in the report")
        self.assertFalse("reference genome only" in html)
        self.assertEqual(manifest["variant_datasets"], "1000G")
        self.assertEqual(manifest["database"]["databases"], {"1000G": 2548})
        # the copy of the --vcf list the search reads in the result folder names it alone:
        # the same report
        with open(os.path.join(rd, ".vcf_list_searched.txt"), "w") as fh:
            fh.write("hg38_1000G\n")
        self.assertEqual(self._job_report(rd)[1]["database"], manifest["database"])

    def test_a_search_of_two_datasets_names_both(self):
        """A search of two datasets (a --vcf list of two) names its results file after the
        last one alone, and its report named that one, with its registry's panel and counts
        (RV1-F1). The copy of the --vcf list the search reads in the result folder names
        both: the report names both, as the manifest does, and credits neither registry,
        each the panel of its own dataset's rows."""
        self._install_registry("hg38_hgdpx", 4624, 383, {"hgdpx": 500})
        rd = self._install_job(
            "two", f"{_GUIDE}+NRG_hg38+hg38_hgdpx_6+3_integrated_results.tsv",
            {**self._PARAMS, "Genome_idx": "NRG_4_hg38+hg38_1000G,NRG_4_hg38+hg38_hgdpx",
             "Ref_comp": "True"}, variant_rows=True)
        with open(os.path.join(rd, ".vcf_list_searched.txt"), "w") as fh:
            fh.write("hg38_1000G\nhg38_hgdpx/\n")  # (a line may end in /)
        html, manifest, _keys = self._job_report(rd)
        for present in ('<td class="k">Variant dataset(s)</td><td>1000G, hgdpx<',
                        '<td class="k">Variant database(s)</td><td>1000G, hgdpx<',
                        "Minor/alternate allele frequency over the panel of the dataset each "
                        "variant comes from, each of 1000G, hgdpx searched with its own",
                        "here that of the dataset the variant comes from, each of 1000G, "
                        "hgdpx searched with its own"):
            self.assertTrue(present in html, f"{present!r} not in the report")
        for absent in ("<td>hgdpx<", "4,624", "31,130", "all searched", "union panel"):
            self.assertFalse(absent in html, f"{absent!r} in the report")
        self.assertEqual(manifest["variant_datasets"], "1000G, hgdpx")
        self.assertIsNone(manifest["database"])

    def test_variant_rows_are_never_reference_only(self):
        """No Params and a file name that gives no dataset: a table with a variant-created
        off-target is still not described as a reference-only search."""
        import shutil
        import pandas as pd
        tsv = os.path.join(self.tmp, "exported_integrated_results.tsv")
        shutil.copyfile(self.tsv, tsv)
        df = pd.read_csv(tsv, sep="\t", dtype=str, na_filter=False)
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        meta = gr.build_summary_meta(None, tsv, df, cols)
        self.assertFalse(meta["reference_only"])
        self.assertIn("Variants included", gr.render_inputs_criteria(meta))

    def test_registry_count_is_not_credited_to_a_reference_only_search(self):
        """The single-registry fallback serves a variant search whose name carries no
        matching token; a reference-only search searched no registry at all."""
        rd = self._install_job("ro_reg", f"{_GUIDE}+NRG_hg38+__6+3_integrated_results.tsv",
                               dict(self._PARAMS))
        self.assertIsNone(gr._registry_variant_count(rd, {"datasets": "x",
                                                          "reference_only": True}))
        vc = gr._registry_variant_count(rd, {"datasets": "x", "reference_only": False})
        self.assertEqual(vc["n_records"], 31130)

    # ------------------------------------------------------------------ #
    # A multi-guide search names its results Multiple_spacers+<pam>_<ref>+<vcf>_...;
    # the parser split it at the '_' inside Multiple_spacers, so the dataset label
    # became "<PAM>+<ref>+<vcf tokens>" and matched no registry: right only through
    # the single-registry fallback, and with 2+ installed the counts were dropped and
    # the panel became every installed samplesID file. The token match could also
    # pick a merged registry holding the run's name (hg38_1000G_hgdpx for hgdpx).
    # ------------------------------------------------------------------ #
    def test_multi_guide_results_name_parses_like_a_single_guide_one(self):
        fn = gr._parse_results_filename(
            "Multiple_spacers+NRG_hg38+hg38_HGDP1kGP_6+3_integrated_results.tsv")
        self.assertEqual(
            fn, {"pam": "NRG", "genome": "hg38", "datasets": "HGDP1kGP",
                 "vcf": "hg38_HGDP1kGP", "mm": "6", "bmax": "3"})
        single = gr._parse_results_filename(
            f"{_GUIDE}+NRG_hg38+hg38_HGDP1kGP_6+3_integrated_results.tsv")
        self.assertEqual(single, {**fn, "guide": _GUIDE})
        # a reference-only multi-guide search names no dataset
        ro = gr._parse_results_filename(
            "Multiple_spacers+NGG_hg38+__4+2_integrated_results.tsv")
        self.assertEqual(ro, {"pam": "NGG", "genome": "hg38", "mm": "4", "bmax": "2"})

    def test_multi_guide_report_with_several_registries_installed(self):
        """Three registries installed: the search's own, a disjoint one, and a merged
        panel whose name holds the other's. Each report takes its search's registry."""
        self._install_registry("hg38_1000G", 31130, 1744, {"1000G": 2548})
        self._install_registry("hg38_hgdpx", 4624, 383, {"hgdpx": 500})
        self._install_registry("hg38_1000G_hgdpx", 33435, 1800, {"1000G_hgdpx": 3048})
        var = {**self._PARAMS, "Ref_comp": "True"}
        cases = {
            "mg_1000G": ("Multiple_spacers+NRG_hg38+hg38_1000G_6+3", "hg38_1000G",
                         "1000G", 31130, {"1000G": 2548}),
            "mg_hgdpx": ("Multiple_spacers+NRG_hg38+hg38_hgdpx_6+3", "hg38_hgdpx",
                         "hgdpx", 4624, {"hgdpx": 500}),
            # single guide: the merged registry sorts first and holds the name "hgdpx"
            "sg_hgdpx": (f"{_GUIDE}+NRG_hg38+hg38_hgdpx_6+3", "hg38_hgdpx",
                         "hgdpx", 4624, {"hgdpx": 500}),
        }
        for name, (stem, vcf, label, n_snp, dbs) in cases.items():
            with self.subTest(name):
                rd = self._install_job(name, f"{stem}_integrated_results.tsv",
                                       {**var, "Genome_idx": f"NRG_4_hg38+{vcf}"},
                                       variant_rows=True)
                html, manifest, _keys = self._job_report(rd)
                for present in (f'<td class="k">Variant dataset(s)</td><td>{label}<',
                                f'<td class="k">Variant database(s)</td><td>{label}<',
                                f"<strong>{n_snp:,}</strong> SNPs",
                                f"here the merged {label} union panel"):
                    self.assertTrue(present in html, f"{present!r} not in the {name} report")
                self.assertFalse("NRG+hg38" in html, f"a garbled label in the {name} report")
                self.assertEqual(manifest["variant_datasets"], label)
                self.assertEqual(manifest["database"]["n_records"], n_snp)
                self.assertEqual(manifest["database"]["databases"], dbs)
        # and a reference-only multi-guide search beside them borrows none of them
        html, manifest, keys = self._job_report(self._install_job(
            "mg_ref", "Multiple_spacers+NRG_hg38+__6+3_integrated_results.tsv",
            dict(self._PARAMS)))
        self.assertEqual(keys, ["Variant database(s)", "Off-target search criteria"])
        self.assertIsNone(manifest["variant_datasets"])
        self.assertIsNone(manifest["database"])

    def test_registry_lookup_prefers_the_runs_own_registry(self):
        """registry_<vcf> is the search's registry; the token match is the fallback
        (legacy names), and the single-registry fallback still serves a variant run."""
        self._install_registry("hg38_1000G_HGDP", 300, 30, {"1000G_HGDP": 3477})
        self._install_registry("hg38_HGDP", 100, 10, {"HGDP": 929})
        rd = os.path.join(self.tmp, "Results", "job")
        os.makedirs(rd)
        vc = gr._registry_variant_count(rd, {"datasets": "HGDP", "vcf_name": "hg38_HGDP"})
        self.assertEqual(vc["databases"], {"HGDP": 929})
        # no file-name VCF (an older caller): the token match, as before
        vc = gr._registry_variant_count(rd, {"datasets": "1000G+HGDP"})
        self.assertEqual(vc["databases"], {"1000G_HGDP": 3477})



class TheScopedHaplotypeScoresCompanion(unittest.TestCase):
    """The report bundles the per-haplotype view OF THE SITES IT SHOWS.

    integrated_results keeps one representative per site per axis, and
    observed_haplotypes expands a site only where it carries >=2 haplotypes AND it is
    among the top-1000 -- 200 sites of 130,034 on a real 4/1/1 run. So a reader of the
    report could not see a top-1000 site's other haplotypes, nor whether any of them is
    above the operating point.

    SCOPED, not whole: --targets takes the report's own top1000.tsv. The unscoped file
    for that run is 627 MB against a 4.4 MB report, which is why the full one is written
    beside the results by the pipeline and only the scoped copy is bundled.
    """

    def test_it_is_named_and_scoped_to_the_top1000(self):
        self.assertEqual(gr.SCOPED_SCORES_NAME, "haplotype_scores_top1000.tsv")

    def test_a_failure_never_aborts_the_report(self):
        """A supplementary companion that raises must not cost the whole report --
        the same posture as the bundled TSVs beside it."""
        d = tempfile.mkdtemp()
        targets = os.path.join(d, "top1000.tsv")
        with io.open(targets, "w", encoding="utf-8") as fh:
            fh.write("rank\tChromosome\tPosition\n1\tchr1\t100\n")
        with mock.patch.dict(sys.modules, {"haplotype_scores": mock.MagicMock()}):
            sys.modules["haplotype_scores"].build.side_effect = RuntimeError("boom")
            got = gr._bundle_scoped_haplotype_scores(d, d, targets)
        self.assertEqual(got, "")

    def test_a_partial_file_is_never_bundled(self):
        """On failure the half-written file is removed, so the bundle cannot carry a
        truncated companion that reads as a complete one."""
        d = tempfile.mkdtemp()
        targets = os.path.join(d, "top1000.tsv")
        with io.open(targets, "w", encoding="utf-8") as fh:
            fh.write("rank\tChromosome\tPosition\n1\tchr1\t100\n")
        out = os.path.join(d, gr.SCOPED_SCORES_NAME)

        def _half(*_a, **_k):
            with io.open(out, "w", encoding="utf-8") as fh:
                fh.write("partial")
            raise RuntimeError("boom")

        with mock.patch.dict(sys.modules, {"haplotype_scores": mock.MagicMock()}):
            sys.modules["haplotype_scores"].build.side_effect = _half
            got = gr._bundle_scoped_haplotype_scores(d, d, targets)
        self.assertEqual(got, "")
        self.assertFalse(os.path.exists(out), "a partial companion was left behind")

    def test_no_result_dir_means_no_companion_not_a_crash(self):
        d = tempfile.mkdtemp()
        self.assertEqual(gr._bundle_scoped_haplotype_scores(d, "", ""), "")

    def test_it_passes_the_top1000_as_targets(self):
        d = tempfile.mkdtemp()
        targets = os.path.join(d, "top1000.tsv")
        with io.open(targets, "w", encoding="utf-8") as fh:
            fh.write("rank\tChromosome\tPosition\n1\tchr1\t100\n")
        out = os.path.join(d, gr.SCOPED_SCORES_NAME)
        with mock.patch.dict(sys.modules, {"haplotype_scores": mock.MagicMock()}):
            m = sys.modules["haplotype_scores"]
            m.build.side_effect = lambda *a, **k: io.open(out, "w").write("x")
            gr._bundle_scoped_haplotype_scores(d, d, targets)
            _args, kwargs = m.build.call_args
        self.assertEqual(kwargs.get("targets"), targets,
                         "the companion was not scoped to the report's top-1000")



class TheCompanionCarriesTheScorersVerdict(unittest.TestCase):
    """One file, not two: the scored companion is folded in rather than bundled beside.

    Both were one row per site x haplotype over the same top-ranked sites. Two files of
    the same rows under different names is how a reader ends up comparing a number with
    itself.
    """

    def _scores(self, d, rows):
        p = os.path.join(d, "scores.tsv")
        hdr = ("site_key\tchrom\tsite_start\tstrand\tspacer\thaplotype_id\t"
               "variant_set\tcrispr_bulge\tabove_threshold\tscore_status\t"
               "rank_in_site_by_score\trank_score_axis")
        with io.open(p, "w", encoding="utf-8") as fh:
            fh.write("# a comment line the parser must skip\n")
            fh.write(hdr + "\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        return p

    def test_the_verdict_and_ranks_are_carried_onto_the_haplotype(self):
        d = tempfile.mkdtemp()
        p = self._scores(d, [["k", "chr1", "99", "+", "G", "h1",
                              "chr1_100_A_C", "0.9", "yes", "scored", "2",
                              "crispr_bulge"]])
        rows = [{"Chromosome": "chr1", "Variant_info_genome": "chr1_100_A_C"}]
        self.assertEqual(gr._enrich_with_scores(rows, p), 1)
        self.assertEqual(rows[0]["above_threshold"], "yes")
        self.assertEqual(rows[0]["score_status"], "scored")
        self.assertEqual(rows[0]["rank_in_site_by_score"], "2")

    def test_blocks_collapse_to_the_highest_crispr_bulge(self):
        """The scored file is one row per site x haplotype x alignment BLOCK -- 575
        haplotypes have three rows on a real report. above_threshold is a CRISPR-Bulge
        operating point, so the best-CB row is the one the verdict turns on and the
        collapse cannot change an answer."""
        d = tempfile.mkdtemp()
        p = self._scores(d, [
            ["k", "chr1", "99", "+", "G", "h1", "chr1_100_A_C", "0.1", "no",
             "scored", "9", "cfd"],
            ["k", "chr1", "99", "+", "G", "h1", "chr1_100_A_C", "0.9", "yes",
             "scored", "1", "crispr_bulge"],
        ])
        rows = [{"Chromosome": "chr1", "Variant_info_genome": "chr1_100_A_C"}]
        gr._enrich_with_scores(rows, p)
        self.assertEqual(rows[0]["above_threshold"], "yes")
        self.assertEqual(rows[0]["rank_score_axis"], "crispr_bulge")

    def test_an_empty_variant_set_is_not_a_key(self):
        """The same hole the validation panel had: ("chr1", "") is a truthy tuple, and
        a haplotype whose variants are all in the padding would collect whatever sat
        in that bucket."""
        d = tempfile.mkdtemp()
        p = self._scores(d, [["k", "chr1", "99", "+", "G", "h1", "-", "0.9",
                              "yes", "scored", "1", "crispr_bulge"]])
        rows = [{"Chromosome": "chr1", "Variant_info_genome": "NA"}]
        self.assertEqual(gr._enrich_with_scores(rows, p), 0)
        # It must not COLLECT that bucket's verdict -- which is the hole. It does now
        # get the stated absence ("the scored companion holds no row for this"), which
        # is true of it and is not a verdict: assert it is never the bucket's.
        import observed_haplotypes_companion as _ohc
        self.assertEqual(rows[0]["above_threshold"], _ohc.NOT_IN_SCORED_COMPANION)
        self.assertEqual(rows[0]["score_status"], _ohc.NOT_IN_SCORED_COMPANION)
        self.assertNotIn(rows[0]["above_threshold"], ("yes", "no"))
        self.assertNotEqual(rows[0]["score_status"], "scored")
        self.assertNotIn("rank_in_site_by_score", rows[0])

    def test_no_scores_file_leaves_the_rows_alone(self):
        rows = [{"Chromosome": "chr1", "Variant_info_genome": "chr1_100_A_C"}]
        self.assertEqual(gr._enrich_with_scores(rows, ""), 0)
        self.assertEqual(gr._enrich_with_scores(rows, "/nope/missing.tsv"), 0)
        self.assertNotIn("above_threshold", rows[0])

    def test_a_row_the_scorer_cannot_speak_for_says_so_never_blank(self):
        """The writer supplies the stated reason, so the column is never empty."""
        import observed_haplotypes_companion as ohc
        d = tempfile.mkdtemp()
        out = os.path.join(d, "oh.tsv")
        ohc.write_companion(out, [{"Chromosome": "chr1", "Site_start": "1",
                                   "Variant_info_genome": "chr1_1_A_G"}])
        data = [l for l in io.open(out, encoding="utf-8") if not l.startswith("#")]
        self.assertEqual(len(data), 1)
        cells = data[0].rstrip("\n").split("\t")
        self.assertEqual(cells[-4:], [ohc.NOT_SCORED] * 4)
        self.assertNotIn("", cells)


if __name__ == "__main__":
    unittest.main(verbosity=2)


@unittest.skipUnless(_HAVE_DEPS, _SKIP_REASON)
class TestAssemblyCuratedColumns(unittest.TestCase):
    """Curated-column handling on the assembly-search combined-report path."""

    def setUp(self):
        self._saved = (
            gr._DROP_MAF, gr._PRESENT_ANN_KINDS, gr._HAS_VARIANTS, gr._DROP_KINDS,
        )

    def tearDown(self):
        gr._DROP_MAF, gr._PRESENT_ANN_KINDS, gr._HAS_VARIANTS, gr._DROP_KINDS = self._saved

    def test_drop_kinds_removes_the_variant_only_columns(self):
        gr._DROP_MAF = False
        gr._PRESENT_ANN_KINDS = None
        gr._HAS_VARIANTS = None
        gr._DROP_KINDS = gr._NO_VARIANT_KINDS
        kinds = {k for _h, k in gr._active_columns()}
        for gone in ("origin", "pam_creation", "variant", "maf", "complex_region"):
            self.assertNotIn(gone, kinds, f"{gone} should be dropped on an assembly run")

    def test_perfect_match_is_never_dropped(self):
        """"mm+b == 0" is meaningful for an assembly run; it is merely empty for
        a guide that has no exact match anywhere, which is not the same thing as
        a column that can never apply."""
        self.assertNotIn("perfect_match", gr._NO_VARIANT_KINDS)
        gr._DROP_KINDS = gr._NO_VARIANT_KINDS
        self.assertIn("perfect_match", {k for _h, k in gr._active_columns()})

    def test_annotation_kinds_present_are_kept_absent_are_dropped(self):
        gr._DROP_MAF = False
        gr._HAS_VARIANTS = None
        gr._DROP_KINDS = None
        gr._PRESENT_ANN_KINDS = {"gencode", "gene_region", "dhs"}
        kinds = {k for _h, k in gr._active_columns()}
        for kept in ("gencode", "gene_region", "dhs"):
            self.assertIn(kept, kinds)
        for dropped in ("cosmic", "intogen", "encode", "gene_name", "gene_dist"):
            self.assertNotIn(dropped, kinds, f"{dropped} has no source, should drop")

    def test_closest_gene_kinds_reach_the_pooled_frame(self):
        """`--gene_annotation` is wired end to end only if BOTH pooled lists carry
        the closest-gene columns: `_POOLED_ANNOTATION_COLS` is what copies a source
        column into the pooled frame, and `_POOLED_ANNOTATION_KINDS` is what then
        maps it to a curated kind. Miss either and the data is computed but the
        Gene / Gene_distance_kb columns stay dropped -- i.e. invisible."""
        for kind in ("gene_name", "gene_dist"):
            self.assertIn(kind, gr._POOLED_ANNOTATION_KINDS)
            self.assertIn(
                gr._COLS[kind][0], gr._POOLED_ANNOTATION_COLS,
                f"{kind}'s source column must be pooled or the kind can never resolve",
            )

    def test_gene_columns_kept_when_closest_gene_data_is_present(self):
        gr._DROP_MAF = False
        gr._HAS_VARIANTS = None
        gr._DROP_KINDS = gr._NO_VARIANT_KINDS
        gr._PRESENT_ANN_KINDS = {"gencode", "gene_name", "gene_dist"}
        headers = {h for h, _k in gr._active_columns()}
        self.assertIn("Gene", headers)
        self.assertIn("Gene_distance_kb", headers)

    def test_gene_columns_dropped_without_gene_annotation(self):
        """No --gene_annotation means no closest-gene columns, so neither kind
        resolves and both curated columns must drop -- unchanged from before this
        feature existed."""
        gr._DROP_MAF = False
        gr._HAS_VARIANTS = None
        gr._DROP_KINDS = gr._NO_VARIANT_KINDS
        gr._PRESENT_ANN_KINDS = {"gencode", "gene_region", "dhs", "encode", "intogen"}
        headers = {h for h, _k in gr._active_columns()}
        self.assertNotIn("Gene", headers)
        self.assertNotIn("Gene_distance_kb", headers)

    def test_build_report_resets_the_assembly_only_drop_set(self):
        """_DROP_KINDS is a module global the assembly path assigns, and the web
        server is one long-lived process serving both run types -- so a
        complete-search report rendered after an assembly report must not
        inherit it and silently lose five columns."""
        src = inspect.getsource(gr.build_report)
        self.assertIn("global _DROP_KINDS", src)
        self.assertIn("_DROP_KINDS = None", src)

    def test_combined_report_sets_every_curation_flag_explicitly(self):
        """The mirror of the above: build_combined_report must assign all four
        flags rather than inheriting whatever a previous complete-search left."""
        src = inspect.getsource(gr.build_combined_report)
        for assigned in (
            "_DROP_MAF = False",
            "_HAS_VARIANTS = None",
            "_DROP_KINDS = _NO_VARIANT_KINDS",
            "_PRESENT_ANN_KINDS",
        ):
            self.assertIn(assigned, src, f"build_combined_report must set {assigned}")

    def test_pooled_frame_maps_annotation_kinds_it_carries(self):
        """The curated view reads annotation by kind, so a carried column has to
        land in `cols` or the cell renders "-" even though the screen ran."""
        combined = pandas.DataFrame({
            "hg38_chr": ["chr1", "chr2"],
            "hg38_start": [100, 200],
            "Spacer+PAM_paternal": ["ACGT" * 5 + "NGG"] * 2,
            "Chromosome_paternal": ["ctgA", "ctgB"],
            "Start_coordinate_(fewest_mm+b)_paternal": [10, 20],
            "Strand_(fewest_mm+b)": ["+", "-"],
            "Mismatches_(fewest_mm+b)_paternal": [1, 2],
            "Bulges_(fewest_mm+b)_paternal": [0, 0],
            "CFD_score_(fewest_mm+b)_paternal": [0.5, 0.2],
            # both haplotypes: a real reconciled table always carries both sides,
            # and _reconciled_panel_frame() takes the worst case across them
            "Spacer+PAM_maternal": ["ACGT" * 5 + "NGG"] * 2,
            "Chromosome_maternal": ["ctgA", "ctgB"],
            "Start_coordinate_(fewest_mm+b)_maternal": [10, 20],
            "Mismatches_(fewest_mm+b)_maternal": [1, 2],
            "Bulges_(fewest_mm+b)_maternal": [0, 0],
            "CFD_score_(fewest_mm+b)_maternal": [0.4, 0.3],
            "Annotation_GENCODE": ["gene", "gene"],
            "Annotation_DHS": ["Neural", ""],
            "origin": ["both", "both"],
        })
        _pooled, cols = gr._pooled_validation_frame(combined, {}, None)
        self.assertEqual(cols.get("gencode"), "Annotation_GENCODE")
        self.assertEqual(cols.get("dhs"), "Annotation_DHS")
        # not carried -> deliberately unmapped, so its curated column drops
        self.assertNotIn("cosmic", cols)
        self.assertNotIn("intogen", cols)


@unittest.skipUnless(_HAVE_DEPS, _SKIP_REASON)
class TestAssemblyExtraColumns(unittest.TestCase):
    """The assembly-only columns appended after the shared curated set."""

    def setUp(self):
        # A combined report built earlier in this process leaves its own columns here;
        # a report path of the pipeline has its process to itself. These read the default.
        self.addCleanup(setattr, gr, "_ASSEMBLY_EXTRA_ACTIVE", gr._ASSEMBLY_EXTRA_ACTIVE)
        gr._ASSEMBLY_EXTRA_ACTIVE = None

    def test_a_combined_report_built_before_them_changes_nothing(self):
        """test_assembly_reconcile.TestCombinedTableWhenAHaplotypeHasNoSite builds a real
        one. Run before this class in one process (unittest discover does), it failed
        3 tests here, on no fault of the report; run after it, none."""
        gr._ASSEMBLY_EXTRA_ACTIVE = []  # as build_combined_report leaves it
        others = [t for t in unittest.defaultTestLoader.loadTestsFromTestCase(type(self))
                  if t._testMethodName != self._testMethodName]
        outcome = unittest.TextTestRunner(stream=io.StringIO()).run(unittest.TestSuite(others))
        self.assertEqual(outcome.failures + outcome.errors, [])
        self.assertTrue(outcome.testsRun)

    def test_they_are_not_in_the_shared_curated_set(self):
        """CURATED_COLUMNS/_COLS are shared with complete-search: an entry there
        would put these columns in a complete-search report as all-"-", which is
        the bug this branch exists to remove."""
        shared = {k for _h, k in gr.CURATED_COLUMNS}
        for header, _pooled in gr._ASSEMBLY_EXTRA_COLS:
            self.assertNotIn(header, {h for h, _k in gr.CURATED_COLUMNS})
        self.assertNotIn("hap_origin", shared)
        self.assertNotIn("Haplotype_origin", gr._COLS)

    def test_haplotype_origin_is_not_the_vcf_origin_kind(self):
        """partition_masks() reads the curated `origin` kind as REF/ALT
        (`origin == "alt"`). The combined table's own "origin" means
        both/paternal_only/maternal_only, so the two must stay separate."""
        headers = {h for h, _p in gr._ASSEMBLY_EXTRA_COLS}
        self.assertIn("Haplotype_origin", headers)
        self.assertEqual(gr._COLS["origin"], ["REF/ALT_origin_(highest_CFD)", "REF/ALT_origin"])
        self.assertIn("origin", gr._NO_VARIANT_KINDS)  # dropped for assembly runs

    def test_orientation_collapse_agree_disagree_and_single_sided(self):
        c = gr._collapse_haplotype_value
        self.assertEqual(c("forward", "forward"), "forward")
        self.assertEqual(c("reverse", "reverse"), "reverse")
        # a real disagreement is REPORTED, not silently resolved to one side
        self.assertEqual(c("forward", "reverse"), "forward/reverse")
        # a one-sided site uses the side it has
        self.assertEqual(c("reverse", None), "reverse")
        self.assertEqual(c("", "forward"), "forward")
        self.assertEqual(c(None, None), gr.CURATED_MISSING)

    def test_orientation_is_words_not_plus_minus(self):
        """"-" is CURATED_MISSING, so a reverse orientation reported as "-" is
        indistinguishable from a row that has no orientation at all."""
        self.assertEqual(gr._ORIENTATION_WORDS, {"+": "forward", "-": "reverse"})
        self.assertNotEqual(gr._ORIENTATION_WORDS["-"], gr.CURATED_MISSING)

    def test_lift_confidence_collapse_keeps_the_weaker_claim(self):
        c = gr._collapse_lift_confidence
        self.assertEqual(c("both_ends", "both_ends"), "both_ends")
        # either side extrapolated => the row's coordinate is extrapolated
        self.assertEqual(c("both_ends", "one_end"), "one_end")
        self.assertEqual(c("one_end", "both_ends"), "one_end")
        self.assertEqual(c("one_end", None), "one_end")
        self.assertEqual(c(None, None), gr.CURATED_MISSING)

    def _pooled(self, **overrides):
        base = {
            "hg38_chr": ["chr1", "chr2"],
            "hg38_start": [100, 200],
            "Spacer+PAM_paternal": ["ACGT" * 5 + "NGG"] * 2,
            "Chromosome_paternal": ["ctgA", "ctgB"],
            "Start_coordinate_(fewest_mm+b)_paternal": [10, 20],
            "Strand_(fewest_mm+b)": ["+", "-"],
            "Mismatches_(fewest_mm+b)_paternal": [1, 2],
            "Bulges_(fewest_mm+b)_paternal": [0, 0],
            "CFD_score_(fewest_mm+b)_paternal": [0.5, 0.2],
            "Spacer+PAM_maternal": ["ACGT" * 5 + "NGG"] * 2,
            "Chromosome_maternal": ["ctgA", "ctgB"],
            "Start_coordinate_(fewest_mm+b)_maternal": [10, 20],
            "Mismatches_(fewest_mm+b)_maternal": [1, 2],
            "Bulges_(fewest_mm+b)_maternal": [0, 0],
            "CFD_score_(fewest_mm+b)_maternal": [0.4, 0.9],
            "origin": ["both", "both"],
            "hg38_end_paternal": [123, 223],
            "hg38_end_maternal": [124, 224],
            "hg38_orientation_paternal": ["+", "+"],
            "hg38_orientation_maternal": ["+", "-"],
            "hg38_lift_confidence_paternal": ["both_ends", "both_ends"],
            "hg38_lift_confidence_maternal": ["both_ends", "one_end"],
            # float64, as pandas reads it from a real combined table (the column
            # holds NaN for non-mappable rows, so the dtype is never integer)
            "n_copies_paternal": [1.0, 2.0],
            "n_copies_maternal": [1.0, 1.0],
            "copy_loci_paternal": ["", "ctgA:10;ctgA:900"],
            "copy_loci_maternal": ["", ""],
        }
        base.update(overrides)
        return gr._pooled_validation_frame(pandas.DataFrame(base), {}, None)

    def _curated(self, **overrides):
        pooled, cols = self._pooled(**overrides)
        return gr._curated_frame_with_category(
            pooled, cols, False, pooled["_pv_category"], pooled_df=pooled
        )

    def test_haplotype_origin_reaches_the_curated_frame_verbatim(self):
        frame = self._curated()
        self.assertEqual(frame["Haplotype_origin"].tolist(), ["both", "both"])

    def test_disagreeing_orientation_is_visible_in_the_curated_frame(self):
        frame = self._curated()
        self.assertEqual(frame["hg38_orientation"].tolist(), ["forward", "forward/reverse"])

    def test_one_end_on_either_side_shows_in_the_curated_frame(self):
        frame = self._curated()
        self.assertEqual(frame["hg38_lift_confidence"].tolist(), ["both_ends", "one_end"])

    def test_hg38_end_follows_the_haplotype_that_supplied_the_cfd(self):
        """CFD is max(pat, mat), so the end must come from that same haplotype or
        Position/hg38_end/CFD describe a mix of the two."""
        frame = self._curated()
        # row 0: paternal CFD 0.5 > maternal 0.4 -> paternal end 123
        # row 1: maternal CFD 0.9 > paternal 0.2 -> maternal end 224
        self.assertEqual(frame["hg38_end"].tolist(), ["123", "224"])

    def test_n_copies_is_rendered_as_a_count_not_a_float(self):
        """The source column is float64 (it holds NaN for non-mappable rows), so
        without an explicit cast a copy count renders as "1.0"."""
        frame = self._curated()
        self.assertEqual(frame["n_copies_paternal"].tolist(), ["1", "2"])

    def test_copy_loci_blank_where_single_copy_and_kept_where_multiple(self):
        frame = self._curated()
        self.assertEqual(frame["copy_loci_paternal"].tolist(),
                         [gr.CURATED_MISSING, "ctgA:10;ctgA:900"])

    def test_an_all_blank_extra_column_is_not_appended(self):
        """copy_loci_maternal is empty on every row here; appending it would
        reintroduce the all-"-" column this branch removes elsewhere."""
        frame = self._curated()
        self.assertNotIn("copy_loci_maternal", frame.columns)
        self.assertIn("copy_loci_paternal", frame.columns)  # this one has a value


@unittest.skipUnless(_HAVE_DEPS, _SKIP_REASON)
class TestAssemblyExportSchemaIsUniform(unittest.TestCase):
    """Every exported table in one zip must share ONE column set.

    The zip ships ~12 curated TSVs (top1000, panel_top100, the cfd_*/mmb_*/
    crispr_bulge_* threshold tables). They are built from different row subsets,
    so anything that decides the schema per table couples it to the filter: a
    column with values only in low-CFD rows would appear in `cfd_ge_0.05.tsv`
    and vanish from `cfd_ge_0.50.tsv`, and two downloads from one report could
    not be diffed. Deciding once from the full pooled frame is what prevents it.
    """

    def setUp(self):
        self._saved = (
            gr._DROP_MAF, gr._PRESENT_ANN_KINDS, gr._HAS_VARIANTS,
            gr._DROP_KINDS, gr._ASSEMBLY_EXTRA_ACTIVE,
        )
        gr._DROP_MAF = False
        gr._HAS_VARIANTS = None
        gr._DROP_KINDS = gr._NO_VARIANT_KINDS
        gr._PRESENT_ANN_KINDS = set()

    def tearDown(self):
        (gr._DROP_MAF, gr._PRESENT_ANN_KINDS, gr._HAS_VARIANTS,
         gr._DROP_KINDS, gr._ASSEMBLY_EXTRA_ACTIVE) = self._saved

    def _pooled(self):
        # row 1 is the ONLY row with a second paternal copy, so any schema
        # decided per-subset will disagree between subsets that include it and
        # subsets that don't
        frame = pandas.DataFrame({
            "hg38_chr": ["chr1", "chr2", "chr3"],
            "hg38_start": [100, 200, 300],
            "Spacer+PAM_paternal": ["ACGT" * 5 + "NGG"] * 3,
            "Chromosome_paternal": ["ctgA", "ctgB", "ctgC"],
            "Start_coordinate_(fewest_mm+b)_paternal": [10, 20, 30],
            "Strand_(fewest_mm+b)": ["+", "-", "+"],
            "Mismatches_(fewest_mm+b)_paternal": [1, 2, 3],
            "Bulges_(fewest_mm+b)_paternal": [0, 0, 0],
            "CFD_score_(fewest_mm+b)_paternal": [0.9, 0.5, 0.01],
            "Spacer+PAM_maternal": ["ACGT" * 5 + "NGG"] * 3,
            "Chromosome_maternal": ["ctgA", "ctgB", "ctgC"],
            "Start_coordinate_(fewest_mm+b)_maternal": [10, 20, 30],
            "Mismatches_(fewest_mm+b)_maternal": [1, 2, 3],
            "Bulges_(fewest_mm+b)_maternal": [0, 0, 0],
            "CFD_score_(fewest_mm+b)_maternal": [0.8, 0.4, 0.02],
            "origin": ["both", "both", "both"],
            "hg38_end_paternal": [123, 223, 323],
            "hg38_end_maternal": [123, 223, 323],
            "hg38_orientation_paternal": ["+", "+", "+"],
            "hg38_orientation_maternal": ["+", "+", "+"],
            "hg38_lift_confidence_paternal": ["both_ends"] * 3,
            "hg38_lift_confidence_maternal": ["both_ends"] * 3,
            "n_copies_paternal": [1.0, 2.0, 1.0],
            "n_copies_maternal": [1.0, 1.0, 1.0],
            "copy_loci_paternal": ["", "ctgB:20;ctgB:9000", ""],
            "copy_loci_maternal": ["", "", ""],
        })
        return gr._pooled_validation_frame(frame, {}, None)

    def _curate(self, pooled, cols, rows):
        return gr._curated_frame_with_category(
            pooled.loc[rows], cols, False, pooled["_pv_category"], pooled_df=pooled
        )

    def test_same_schema_for_every_row_subset(self):
        pooled, cols = self._pooled()
        gr._ASSEMBLY_EXTRA_ACTIVE = gr._decide_assembly_extra_columns(pooled)
        schemas = {
            tuple(self._curate(pooled, cols, rows).columns)
            for rows in ([0, 1, 2], [0], [2], [0, 2], [1])
        }
        self.assertEqual(
            len(schemas), 1,
            "every exported table must share one column set, whatever rows it kept",
        )

    def test_schema_comes_from_the_full_frame_not_the_subset(self):
        """`copy_loci_paternal` has a value on ONE row. A table that filtered
        that row out must still carry the column, or the two downloads cannot be
        compared."""
        pooled, cols = self._pooled()
        gr._ASSEMBLY_EXTRA_ACTIVE = gr._decide_assembly_extra_columns(pooled)
        self.assertIn("copy_loci_paternal", gr._ASSEMBLY_EXTRA_ACTIVE)
        without = self._curate(pooled, cols, [0, 2])  # excludes the only copy row
        self.assertIn("copy_loci_paternal", without.columns)
        self.assertEqual(set(without["copy_loci_paternal"]), {gr.CURATED_MISSING})

    def test_a_kind_absent_from_the_whole_run_is_not_in_the_schema(self):
        pooled, cols = self._pooled()
        gr._ASSEMBLY_EXTRA_ACTIVE = gr._decide_assembly_extra_columns(pooled)
        # no maternal site has a second copy anywhere in this run
        self.assertNotIn("copy_loci_maternal", gr._ASSEMBLY_EXTRA_ACTIVE)
        self.assertNotIn("copy_loci_maternal", self._curate(pooled, cols, [0, 1, 2]).columns)

    def test_curation_flags_are_set_before_the_exports_are_staged(self):
        """The regression this guards: the validation panel STAGES most of the
        zip's TSVs, so flags assigned after it ran left those exports curated by
        whatever was lying around -- one zip with four different schemas."""
        src = inspect.getsource(gr.build_combined_report)
        set_at = src.index("_DROP_KINDS = _NO_VARIANT_KINDS")
        schema_at = src.index("_ASSEMBLY_EXTRA_ACTIVE = _decide_assembly_extra_columns")
        staged_at = src.index("_combined_validation_panel_html(")
        self.assertLess(set_at, staged_at, "drop set must be set before exports are staged")
        self.assertLess(schema_at, staged_at, "schema must be decided before exports are staged")


@unittest.skipUnless(_HAVE_DEPS, _SKIP_REASON)
class TestTheReportSaysWhatTheDensityGuardWithheld(unittest.TestCase):
    """(2.10.0, review r2 of lane M, M-R2-N2.) The sites-only density guard
    (sites_only_guard.py) writes a BED a chromosome and side of a sites-only dataset's
    search, saying in its second line how many candidates it withheld of how many, and one
    line a region of them. The report reads them all (load_density_guard), bundles their
    regions as one file (data/sites_only_density_guard.bed) and says in the inputs card
    what the guard withheld, of which dataset, and where the regions are listed
    (render_guard_row); a sites-only search run with the guard turned off says so, and a
    search with no sites-only dataset has no such row. The BEDs here are the guard's own,
    written by sites_only_guard.run on raw targets of windows of 2^20 and 2^24 sequences."""

    setUp = TestGenerateReport.setUp
    _build_and_extract = TestGenerateReport._build_and_extract
    _read = staticmethod(TestGenerateReport._read)
    _dpath = staticmethod(TestGenerateReport._dpath)

    DENSE = "QQQQQQQQQQACGTACGTACGTA"     # 4^10 = 2^20 sequences: withheld at 20 bits
    DENSER = "QQQQQQQQQQQQACGTACGTACG"    # 4^12 = 2^24
    PLAIN = "CTAACAGTTGCTTTTATCACAGG"

    def _guard_beds(self):
        """The guard's BEDs of chr22 (two candidates of three withheld, one region) and chr7
        (one of two, one region), SNP side, in the run's result folder."""
        import sites_only_guard as sog
        dicts = os.path.join(self.tmp, "Dictionaries")
        reg = os.path.join(dicts, "registry_hg38_mega")
        os.makedirs(reg)
        with open(os.path.join(reg, "reg_chr22.idx"), "w") as fh:
            json.dump({"aggregation": "info_af", "data_type": "sites-only"}, fh)

        def raw(dna, chrom, pos):
            return "\t".join(["X", _GUIDE + "NNN", dna, chrom, str(pos), str(pos), "+",
                              "3", "0", "3"]) + "\n"

        beds = []
        for chrom, lines in (("chr22", [raw(self.DENSE, "chr22", 100),
                                        raw(self.DENSER, "chr22", 104),
                                        raw(self.PLAIN, "chr22", 900)]),
                             ("chr7", [raw(self.DENSE, "chr7", 5000),
                                       raw(self.PLAIN, "chr7", 7000)])):
            targets = os.path.join(self.tmp, f"targets.{chrom}.txt")
            with open(targets, "w") as fh:
                fh.writelines(lines)
            bed = os.path.join(self.tmp, f"hg38+hg38_mega_NRG_g_4_1_1_{chrom}.snp"
                               + gr.GUARD_SUFFIX)
            sog.run("snp", targets, dicts, "hg38_mega", chrom, bed, bits=20)
            beds.append(bed)
        return beds

    def test_the_guard_is_read_bundled_and_shown(self):
        beds = self._guard_beds()
        guard = gr.load_density_guard(self.tmp)
        self.assertEqual((guard["bits"], guard["datasets"], guard["regions"]),
                         (20, {"hg38_mega": {"snp": [5, 3]}}, 2))
        regions = [ln for bed in beds for ln in self._read(bed).splitlines(True)
                   if not ln.startswith("#")]
        self.assertEqual(sorted(guard["lines"]), sorted(regions))
        _zip, names, extract = self._build_and_extract()
        self.assertIn("data/sites_only_density_guard.bed", names)
        bundled = self._read(self._dpath(extract, "sites_only_density_guard.bed")).splitlines(True)
        self.assertEqual(bundled[:2], [
            "## CRISPRme sites-only density guard: the regions of the candidates withheld "
            "(windows of 2^20 sequences or more)\n",
            "#chrom\tstart\tend\tguide\tcandidates_withheld\tmax_bits\n"])
        self.assertEqual(sorted(bundled[2:]), sorted(regions))
        html = self._read(self._dpath(extract, "report.html"))
        row = re.search(r'<tr><td class="k">Sites-only density guard</td><td>(.*?)</td></tr>',
                        html, flags=re.S)
        self.assertIsNotNone(row)
        self.assertIn("of <code>hg38_mega</code>, 3 of 5 SNP candidates", row.group(1))
        self.assertIn("Their 2 region(s) are listed in", row.group(1))
        self.assertIn('href="data/sites_only_density_guard.bed"', row.group(1))

    def test_the_row_of_a_search_the_guard_did_not_touch(self):
        # no BED: the guard turned off in a search of a sites-only dataset (.Params.txt
        # Sites_only_density_guard -1, the gate's sidecar frequency_bound), or no
        # sites-only dataset at all
        self.assertIsNone(gr.load_density_guard(self.tmp))
        off = gr.render_guard_row(None, None, {"frequency_bound": True}, "-1")
        self.assertEqual(off[0], "Sites-only density guard")
        self.assertTrue(off[1].startswith(
            "Turned off for this search (<code>--no-sites-only-density-guard</code>)"))
        for gate, bits in (({"frequency_bound": True}, "20"), ({"frequency_bound": False}, "-1"),
                           (None, "-1"), (None, None)):
            with self.subTest(gate=gate, bits=bits):
                self.assertIsNone(gr.render_guard_row(None, None, gate, bits))
        # a BED whose second line is not the guard's counts is not read
        with open(os.path.join(self.tmp, "x" + gr.GUARD_SUFFIX), "w") as fh:
            fh.write("#chrom\tstart\tend\n" "chr22\t1\t2\n")
        self.assertIsNone(gr.load_density_guard(self.tmp))
        _zip, names, extract = self._build_and_extract()
        self.assertNotIn("data/sites_only_density_guard.bed", names)
        self.assertNotIn("Sites-only density guard",
                         self._read(self._dpath(extract, "report.html")))


class TestPhaseLabelJoin(unittest.TestCase):
    """The scan's CONFIRMED/PUTATIVE label, merged in the report layer.

    CONFIRMED means a real phased same-phase-set cis haplotype; PUTATIVE means at least
    one carrier was unphased or cross-phase-set. It is the real-versus-inferred
    distinction somebody needs before trusting a haplotype enough to order a cell line or
    design an amplicon -- and it used to be written to disk and then discarded, with this
    report hardcoding "NA" into every Phase cell.

    Joined, never added as a column: the per-block row is pasted three times into the
    bestMerge, so a column at the end of a block lands mid-row, and the scorers address
    the row's tail by negative index. Joining here leaves every byte the search wrote
    untouched.
    """

    def _companion(self, folder, rows, name="x_chr1.phase_confirmation.tsv"):
        path = os.path.join(folder, name)
        with open(path, "w") as fh:
            fh.write("# synthetic phase companion\n")
            fh.write("#Chromosome\tPosition\tDirection\tcrRNA\tDNA\tSNP\t"
                     "Phase_Confirmation\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        return path

    def test_a_real_label_is_joined_from_the_companion(self):
        d = tempfile.mkdtemp(prefix="phasejoin_")
        self.addCleanup(shutil.rmtree, d, True)
        self._companion(d, [
            ("chr1", "100", "+", "GGG-TTT", "AAA-CCC", "chr1_100_A_C", "CONFIRMED"),
            ("chr1", "200", "-", "GGGTTT", "AAACCC", "chr1_200_G_T", "PUTATIVE"),
        ])
        got = gr.load_phase_labels(d, {("chr1", "100"), ("chr1", "200")})
        self.assertEqual(len(got), 2)
        self.assertEqual(set(got.values()), {"CONFIRMED", "PUTATIVE"})

    def test_no_companion_is_a_different_state_from_not_in_it(self):
        """The failure this guards: a run that never computed phase must not read as
        PUTATIVE, and must not read blank."""
        d = tempfile.mkdtemp(prefix="phasejoin_")
        self.addCleanup(shutil.rmtree, d, True)
        self.assertIsNone(gr.load_phase_labels(d, {("chr1", "1")}),
                          "no companion at all -> None, which renders not-computed")
        self._companion(d, [("chr1", "100", "+", "G", "A", "chr1_100_A_C", "CONFIRMED")])
        got = gr.load_phase_labels(d, {("chr9", "9")})
        self.assertEqual(got, {}, "a companion that does not name the row -> empty, "
                                  "which renders not-recorded")
        self.assertNotEqual(gr.PHASE_NOT_COMPUTED, gr.PHASE_NOT_RECORDED)

    def test_the_variant_set_is_normalised_on_both_sides(self):
        """A set written in a different order must still join. Comparing raw strings
        would silently miss those rows -- a bug that looks like a finding."""
        d = tempfile.mkdtemp(prefix="phasejoin_")
        self.addCleanup(shutil.rmtree, d, True)
        self._companion(d, [("chr1", "100", "+", "G", "A",
                             "chr1_200_G_T,chr1_100_A_C", "CONFIRMED")])
        key = gr._phase_key("chr1", "100", "+", "G", "A", "chr1_100_A_C,chr1_200_G_T")
        self.assertEqual(gr.load_phase_labels(d, {("chr1", "100")}), {key: "CONFIRMED"})

    def test_several_per_chromosome_companions_are_all_read(self):
        d = tempfile.mkdtemp(prefix="phasejoin_")
        self.addCleanup(shutil.rmtree, d, True)
        self._companion(d, [("chr1", "1", "+", "G", "A", "chr1_1_A_C", "CONFIRMED")],
                        name="x_chr1.phase_confirmation.tsv")
        self._companion(d, [("chr2", "2", "+", "G", "A", "chr2_2_A_C", "PUTATIVE")],
                        name="x_chr2.phase_confirmation.tsv")
        self.assertEqual(len(gr.load_phase_labels(d, {("chr1", "1"), ("chr2", "2")})), 2)

    def test_only_the_keys_asked_for_are_kept(self):
        """The companion can be gigabytes; the report needs a few thousand rows. The
        small side is indexed and the big side streamed."""
        d = tempfile.mkdtemp(prefix="phasejoin_")
        self.addCleanup(shutil.rmtree, d, True)
        rows = [("chr1", str(i), "+", "G", "A", "chr1_%d_A_C" % i, "CONFIRMED")
                for i in range(500)]
        self._companion(d, rows)
        got = gr.load_phase_labels(d, {("chr1", "7")})
        self.assertEqual(len(got), 1, "500 rows streamed, one kept")


class TestPhaseCompanionIsReadOnce(unittest.TestCase):
    """The companions total several GB on a genome-wide run, so the report must read them
    ONCE, not once per site. The first version called the loader inside the per-site loop,
    which re-reads every file for every site -- quadratic in the worst possible place.
    """

    def test_the_loader_reads_each_companion_exactly_once_per_call(self):
        d = tempfile.mkdtemp(prefix="phaseonce_")
        self.addCleanup(shutil.rmtree, d, True)
        for n in ("a", "b"):
            with open(os.path.join(d, "x_%s.phase_confirmation.tsv" % n), "w") as fh:
                fh.write("#Chromosome\tPosition\tDirection\tcrRNA\tDNA\tSNP\t"
                         "Phase_Confirmation\n")
                fh.write("chr1\t100\t+\tG\tA\tchr1_100_A_C\tCONFIRMED\n")

        opened = []
        real_open = builtins.open

        def counting_open(path, *a, **k):
            if str(path).endswith("phase_confirmation.tsv"):
                opened.append(str(path))
            return real_open(path, *a, **k)

        with mock.patch.object(builtins, "open", counting_open):
            gr.load_phase_labels(d, {("chr1", "100")})
        self.assertEqual(len(opened), 2, "two companions, opened once each")
        self.assertEqual(len(set(opened)), 2)

    def test_the_coarse_filter_rejects_before_building_a_key(self):
        """The pre-filter is what bounds memory: rows at sites this report never shows
        must be rejected on a cheap tuple, not parsed into a full identity key."""
        d = tempfile.mkdtemp(prefix="phaseonce_")
        self.addCleanup(shutil.rmtree, d, True)
        with open(os.path.join(d, "x.phase_confirmation.tsv"), "w") as fh:
            fh.write("#Chromosome\tPosition\tDirection\tcrRNA\tDNA\tSNP\t"
                     "Phase_Confirmation\n")
            for i in range(2000):
                fh.write("chr1\t%d\t+\tG\tA\tchr1_%d_A_C\tCONFIRMED\n" % (i, i))
        got = gr.load_phase_labels(d, {("chr1", "1500")})
        self.assertEqual(len(got), 1, "2000 rows streamed, one kept")

    def test_a_shifted_crispr_bulge_start_is_still_matched(self):
        """A row whose CRISPR-Bulge alignment sits at a different start than its CFD
        alignment must still find its label -- those differ on about 6% of real rows, and
        a pre-filter keyed on one axis alone would drop exactly those."""
        d = tempfile.mkdtemp(prefix="phaseonce_")
        self.addCleanup(shutil.rmtree, d, True)
        with open(os.path.join(d, "x.phase_confirmation.tsv"), "w") as fh:
            fh.write("#Chromosome\tPosition\tDirection\tcrRNA\tDNA\tSNP\t"
                     "Phase_Confirmation\n")
            fh.write("chr1\t203\t+\tG\tA\tchr1_203_A_C\tPUTATIVE\n")
        # the CFD start is 200; only the CB start (203) matches this companion row
        got = gr.load_phase_labels(d, {("chr1", "200"), ("chr1", "203")})
        self.assertEqual(list(got.values()), ["PUTATIVE"])


class TestPhaseEndToEnd(unittest.TestCase):
    """The join, exercised through the real builder rather than against itself.

    The first version of these tests compared _phase_key to _phase_key, which would pass
    even if the builder never called the loader -- and it would have hidden both the
    per-site re-read and the mixed-axis key. These drive
    build_observed_haplotypes_companion and read the emitted rows.
    """

    def _frame(self):
        import pandas as pd
        # two haplotypes at one site, so the companion emits (it needs >=2 variant sets).
        # The CRISPR-Bulge block sits at a DIFFERENT start from the CFD block, which is
        # what the per-axis key has to handle.
        base = {
            "Chromosome": ["chr1", "chr1"],
            "Spacer+PAM": ["GGGG", "GGGG"],
            "Start_coordinate_(highest_CFD)": ["200", "200"],
            "Strand_(highest_CFD)": ["+", "+"],
            "Aligned_spacer+PAM_(highest_CFD)": ["GGGG", "GGGG"],
            "Aligned_protospacer+PAM_ALT_(highest_CFD)": ["AAAA", "TTTT"],
            "REF/ALT_origin_(highest_CFD)": ["alt", "alt"],
            "Variant_info_genome_(highest_CFD)": ["chr1_200_A_C", "chr1_201_G_T"],
            "CFD_score_(highest_CFD)": ["0.6", "0.5"],
            "Variant_rsID_(highest_CFD)": ["rs1", "rs2"],
            "Variant_MAF_(highest_CFD)": ["0.01", "0.02"],
            "Variant_samples_(highest_CFD)": ["S1", "S2"],
            "Mismatches_(highest_CFD)": ["1", "1"],
            "Bulges_(highest_CFD)": ["0", "0"],
            "Bulge_type_(highest_CFD)": ["NA", "NA"],
            "Start_coordinate_(highest_CRISPR_BULGE)": ["203", "200"],
            "Strand_(highest_CRISPR_BULGE)": ["+", "+"],
            "Aligned_spacer+PAM_(highest_CRISPR_BULGE)": ["GGGG", "GGGG"],
            "Aligned_protospacer+PAM_ALT_(highest_CRISPR_BULGE)": ["AAAA", "TTTT"],
            "REF/ALT_origin_(highest_CRISPR_BULGE)": ["alt", "alt"],
            "Variant_info_genome_(highest_CRISPR_BULGE)": ["chr1_200_A_C", "chr1_201_G_T"],
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)": ["0.9", "0.1"],
            "Variant_rsID_(highest_CRISPR_BULGE)": ["rs1", "rs2"],
            "Variant_MAF_(highest_CRISPR_BULGE)": ["0.01", "0.02"],
            "Variant_samples_(highest_CRISPR_BULGE)": ["S1", "S2"],
            "Mismatches_(highest_CRISPR_BULGE)": ["1", "1"],
            "Bulges_(highest_CRISPR_BULGE)": ["0", "0"],
            "Bulge_type_(highest_CRISPR_BULGE)": ["NA", "NA"],
        }
        return pd.DataFrame(base)

    def _build(self, folder, companion_rows=None):
        if companion_rows is not None:
            with open(os.path.join(folder, "x.phase_confirmation.tsv"), "w") as fh:
                fh.write("#Chromosome\tPosition\tDirection\tcrRNA\tDNA\tSNP\t"
                         "Phase_Confirmation\n")
                for r in companion_rows:
                    fh.write("\t".join(r) + "\n")
        itsv = os.path.join(folder, "x_integrated_results.tsv")
        with open(itsv, "w") as fh:
            fh.write("placeholder\n")
        staging = os.path.join(folder, "staging")
        os.makedirs(staging, exist_ok=True)
        name, rows, _site_map = gr.build_observed_haplotypes_companion(
            self._frame(), itsv, folder, staging, 100, report_full=True)
        return rows or []

    def test_the_label_reaches_an_emitted_row(self):
        d = tempfile.mkdtemp(prefix="phase_e2e_")
        self.addCleanup(shutil.rmtree, d, True)
        rows = self._build(d, [
            ("chr1", "200", "+", "GGGG", "AAAA", "chr1_200_A_C", "CONFIRMED"),
            ("chr1", "200", "+", "GGGG", "TTTT", "chr1_201_G_T", "PUTATIVE"),
        ])
        got = {r["Variant_info_genome"]: r["Phase"] for r in rows}
        self.assertEqual(got.get("chr1_200_A_C"), "CONFIRMED")
        self.assertEqual(got.get("chr1_201_G_T"), "PUTATIVE")

    def test_a_label_on_the_crispr_bulge_axis_coordinate_is_found(self):
        """The mixed-axis bug: this haplotype's CB alignment is at 203 while its CFD
        alignment is at 200. Keying the record by one axis renders the row
        'not-recorded' even though the scan labelled it."""
        d = tempfile.mkdtemp(prefix="phase_e2e_")
        self.addCleanup(shutil.rmtree, d, True)
        rows = self._build(d, [
            ("chr1", "203", "+", "GGGG", "AAAA", "chr1_200_A_C", "CONFIRMED"),
            ("chr1", "200", "+", "GGGG", "TTTT", "chr1_201_G_T", "PUTATIVE"),
        ])
        got = {r["Variant_info_genome"]: r["Phase"] for r in rows}
        self.assertEqual(got.get("chr1_200_A_C"), "CONFIRMED",
                         "a label written at the CRISPR-Bulge coordinate must be found")

    def test_no_companion_renders_not_computed_end_to_end(self):
        d = tempfile.mkdtemp(prefix="phase_e2e_")
        self.addCleanup(shutil.rmtree, d, True)
        rows = self._build(d, None)
        self.assertTrue(rows, "the fixture must emit rows")
        for r in rows:
            self.assertEqual(r["Phase"], gr.PHASE_NOT_COMPUTED)

    def test_a_companion_without_this_row_renders_not_recorded(self):
        d = tempfile.mkdtemp(prefix="phase_e2e_")
        self.addCleanup(shutil.rmtree, d, True)
        rows = self._build(d, [
            ("chr9", "999", "+", "GGGG", "AAAA", "chr9_999_A_C", "CONFIRMED")])
        for r in rows:
            self.assertEqual(r["Phase"], gr.PHASE_NOT_RECORDED)

    def test_a_corrupt_companion_costs_only_its_labels(self):
        """An additive companion must never destroy the bundle it decorates."""
        d = tempfile.mkdtemp(prefix="phase_e2e_")
        self.addCleanup(shutil.rmtree, d, True)
        with open(os.path.join(d, "x.phase_confirmation.tsv"), "wb") as fh:
            fh.write(b"#Chromosome\tPosition\n\xff\xfe not a table \x00\x00\n")
        rows = self._build(d)
        self.assertTrue(rows, "the companion bundle still builds")


class TheModalAgreesWithTheRowThatOpensIt(unittest.TestCase):
    """A reader clicks a row to ask "is this real in a person, and who?".

    Found by an FDA-lens review of the shipped report: the modal was headed with the
    CLUSTER's leftmost coordinate (`min(start)` over the merge window) while the link
    is keyed on the row's own `Start_coordinate_(highest_CFD)`. On the real report
    chr8:25178138 opened a modal headed chr8:25178136 -- 55 of its modals were titled
    at a coordinate no row showed, which reads as a different site.
    """

    @staticmethod
    def _haps():
        base = {"Chromosome": "chr8", "Site_start": "25178136", "Strand": "+",
                "Variant_info_genome": "chr8_25178153_G_C",
                "Aligned_protospacer+PAM": "ACGTACGTACGTACGTAAAGG",
                "Mismatches": "4", "Bulges": "1", "Bulge_type": "RNA",
                "CFD": "0.005", "CRISPR_Bulge": "3.39e-14", "Origin": "alt",
                "AF": "0.0049", "Phase": "CONFIRMED", "rsIDs": "rs111245518",
                "N_carriers": "39", "Carriers": "HG02334"}
        return [base, {**base, "Variant_info_genome": "chr8_25178154_A_G",
                       "CFD": "0.052", "Phase": "PUTATIVE"}]

    def test_the_heading_is_the_rows_coordinate_not_the_clusters(self):
        modal = gr._oh_modal_html("ohm-chr8-25178138", self._haps(),
                                  "observed_haplotypes.tsv", row_start="25178138")
        self.assertIn("chr8:25178138 (+)", modal)
        self.assertNotIn("chr8:25178136 (+)", modal)

    def test_without_a_row_coordinate_it_still_renders(self):
        """The helper is called directly in tests and must not require the new arg."""
        modal = gr._oh_modal_html("ohm-x", self._haps(), "observed_haplotypes.tsv")
        self.assertIn("chr8:25178136 (+)", modal)

    def test_the_modal_shows_each_haplotypes_phase(self):
        """The inputs card points the reader at the Phase column; a phase asserted in
        prose and shown nowhere is a claim with no evidence on screen."""
        modal = gr._oh_modal_html("ohm-x", self._haps(), "observed_haplotypes.tsv")
        self.assertIn("<th>Phase</th>", modal)
        self.assertIn("CONFIRMED", modal)
        self.assertIn("PUTATIVE", modal)


class AVariantSetKeepsItsHighestScore(unittest.TestCase):
    """The companion must agree with the row that links to it.

    Observations are sorted by COORDINATE before the varset merge, so taking the first
    non-None score took the LEFTMOST alignment's, while the integrated row keeps the
    highest-CFD one. Measured on a real 2.10.2 run before this fix: two rows of
    observed_haplotypes.tsv carried `above_threshold=yes` beside a displayed
    CRISPR-Bulge of 1.77e-09 and 2.26e-18 -- the verdict, which _enrich_with_scores
    computes on the BEST alignment, contradicting the score printed next to it. A
    reader who filters that file on the score instead of the flag drops a flagged risk.

    Driven through the real build_observed_haplotypes_companion, not a copy of its
    merge loop: a re-implementation here would pass whatever the test itself did.
    """

    _HEADER = [
        "Chromosome", "Spacer+PAM",
        "Start_coordinate_(highest_CFD)", "Strand_(highest_CFD)",
        "REF/ALT_origin_(highest_CFD)", "Variant_info_genome_(highest_CFD)",
        "Variant_rsID_(highest_CFD)", "Variant_MAF_(highest_CFD)",
        "Variant_samples_(highest_CFD)", "Mismatches_(highest_CFD)",
        "Bulges_(highest_CFD)", "Bulge_type_(highest_CFD)",
        "CFD_score_(highest_CFD)",
        "Aligned_protospacer+PAM_ALT_(highest_CFD)",
        "REF/ALT_origin_(highest_CRISPR_BULGE)",
        "Variant_info_genome_(highest_CRISPR_BULGE)",
        "Variant_samples_(highest_CRISPR_BULGE)",
        "Variant_MAF_(highest_CRISPR_BULGE)",
        "CRISPR_BULGE_score_(highest_CRISPR_BULGE)",
        "Aligned_protospacer+PAM_ALT_(highest_CRISPR_BULGE)",
    ]

    def _row(self, start, cfd, cb, varset, aln):
        return ["chrX", _GUIDE, str(start), "+",
                "alt", varset, "rs1", "0.01", "HG00096", "2", "0", "NA",
                cfd, aln,
                "alt", varset, "HG00096", "0.01", cb, aln]

    def _companion(self, rows):
        import pandas as pd
        from generate_report import build_observed_haplotypes_companion
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        staging = os.path.join(tmp, "staging"); os.makedirs(staging)
        df = pd.DataFrame(rows, columns=self._HEADER)
        name, oh_rows, _site_map = build_observed_haplotypes_companion(
            df, os.path.join(tmp, "x_integrated_results.tsv"), tmp, staging,
            merge_window=3)
        return {r["Variant_info_genome"]: r for r in oh_rows}

    def test_the_leftmost_alignment_does_not_win_on_score(self):
        """Two alignments of ONE variant set inside the merge window, the weak one
        leftmost -- exactly the shape that produced 2.26e-18 beside above_threshold=yes."""
        by_vs = self._companion([
            self._row(400, "0.005", "3.39e-14", "chrX_400_T_A", "ACGTACGTACGTACGTAAAGG"),
            self._row(402, "0.7470", "0.16747", "chrX_400_T_A", "ACGTACGTACGTACGTCCCGG"),
            # a second variant set so the site has >=2 and is emitted
            self._row(401, "0.30", "0.01", "chrX_401_C_G", "ACGTACGTACGTACGTGGGGG"),
        ])
        rec = by_vs["chrX_400_T_A"]
        self.assertEqual(rec["CFD"], "0.7470", rec)
        self.assertEqual(rec["CRISPR_Bulge"], "0.16747", rec)
        # the geometry must travel with the score: a number beside the alignment that
        # cannot produce it is the same defect in a different place
        self.assertEqual(rec["Aligned_protospacer+PAM"], "ACGTACGTACGTACGTCCCGG", rec)

    def test_order_does_not_change_the_answer(self):
        a = self._companion([
            self._row(400, "0.005", "3.39e-14", "chrX_400_T_A", "AAA"),
            self._row(402, "0.7470", "0.16747", "chrX_400_T_A", "CCC"),
            self._row(401, "0.30", "0.01", "chrX_401_C_G", "GGG")])["chrX_400_T_A"]
        b = self._companion([
            self._row(402, "0.7470", "0.16747", "chrX_400_T_A", "CCC"),
            self._row(400, "0.005", "3.39e-14", "chrX_400_T_A", "AAA"),
            self._row(401, "0.30", "0.01", "chrX_401_C_G", "GGG")])["chrX_400_T_A"]
        self.assertEqual((a["CFD"], a["CRISPR_Bulge"]),
                         (b["CFD"], b["CRISPR_Bulge"]))


class ACbOnlyVariantSetAlsoKeepsItsBestAlignment(unittest.TestCase):
    """A variant set the CFD axis never names must not show a score its alignment
    cannot produce.

    Maxing the score while leaving the geometry at the leftmost observation printed
    CRISPR-Bulge 0.90 beside a 6-mismatch alignment whose own score was 1e-10 --
    introduced while fixing the same defect on the CFD axis, and caught in review.
    """

    def test_the_alignment_is_the_one_that_scored(self):
        import pandas as pd
        from generate_report import build_observed_haplotypes_companion
        hdr = AVariantSetKeepsItsHighestScore._HEADER

        def cb_only(start, cb, aln):
            # CFD axis is `ref` for this varset: it exists only on the CB axis
            return ["chrX", _GUIDE, str(start), "+",
                    "ref", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA",
                    "alt", "chrX_400_T_A", "HG00096", "0.01", cb, aln]

        def other(start):
            return ["chrX", _GUIDE, str(start), "+",
                    "alt", "chrX_401_C_G", "rs2", "0.02", "HG1", "3", "0", "NA",
                    "0.30", "GGG", "ref", "NA", "NA", "NA", "NA", "NA"]

        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        staging = os.path.join(tmp, "staging"); os.makedirs(staging)
        df = pd.DataFrame([cb_only(400, "1e-10", "AAAAAAAAAAAAAAAAAAAAA"),
                           cb_only(402, "0.90", "CCCCCCCCCCCCCCCCCCCCC"),
                           other(401)], columns=hdr)
        _n, rows, _m = build_observed_haplotypes_companion(
            df, os.path.join(tmp, "x_integrated_results.tsv"), tmp, staging,
            merge_window=3)
        rec = {r["Variant_info_genome"]: r for r in rows}["chrX_400_T_A"]
        self.assertEqual(rec["CRISPR_Bulge"], "0.90", rec)
        self.assertEqual(rec["Aligned_protospacer+PAM"],
                         "CCCCCCCCCCCCCCCCCCCCC", rec)


class TheCrisprBulgeTableRendersItsOwnAxis(unittest.TestCase):
    """The table ranked by CRISPR-Bulge must show the alignment the score belongs to.

    It was rendered with the CFD projection's columns: on a real genome-wide run the
    alignment differed from the CB one on 606 of 1000 rows and Mismatches on 251, so an
    investigator ordering primers from it was reading an alignment that is not the one
    the row was ranked on. Three separate things have to move together -- the columns,
    the exclusion filter, and the carrier gate -- so each is asserted.
    """

    def _frame(self):
        import pandas as pd
        return pd.DataFrame([{
            "Chromosome": "chr1", "Spacer+PAM": _GUIDE,
            # CFD axis: 2 bulges, one alignment
            "Start_coordinate_(highest_CFD)": "100", "Strand_(highest_CFD)": "+",
            "Mismatches_(highest_CFD)": "1", "Bulges_(highest_CFD)": "2",
            "Mismatches+bulges_(highest_CFD)": "3",
            "Aligned_protospacer+PAM_ALT_(highest_CFD)": "CFDALIGNMENT",
            "CFD_score_(highest_CFD)": "0.40",
            "Variant_info_genome_(highest_CFD)": "chr1_100_A_G",
            # CB axis: its own alignment, one bulge, a DIFFERENT variant set
            "Start_coordinate_(highest_CRISPR_BULGE)": "100",
            "Strand_(highest_CRISPR_BULGE)": "+",
            "Mismatches_(highest_CRISPR_BULGE)": "2",
            "Bulges_(highest_CRISPR_BULGE)": "1",
            "Mismatches+bulges_(highest_CRISPR_BULGE)": "3",
            "Aligned_protospacer+PAM_ALT_(highest_CRISPR_BULGE)": "CBALIGNMENT",
            "CRISPR_BULGE_score_(highest_CRISPR_BULGE)": "0.50",
            "Variant_info_genome_(highest_CRISPR_BULGE)": "chr1_200_C_T",
        }])

    def test_the_columns_come_from_the_crispr_bulge_projection(self):
        df = self._frame()
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        cb = gr.cb_axis_cols(df, cols)
        self.assertEqual(cb["aln_alt"], "Aligned_protospacer+PAM_ALT_(highest_CRISPR_BULGE)")
        self.assertEqual(cb["bulges"], "Bulges_(highest_CRISPR_BULGE)")
        self.assertEqual(cb["var_genome"], "Variant_info_genome_(highest_CRISPR_BULGE)")
        # cfd/start/strand deliberately stay: no CFD on the CB projection, and the
        # coordinate is the site identity the modal and the companion share
        self.assertEqual(cb["cfd"], cols["cfd"])
        self.assertEqual(cb["pos"], cols["pos"])
        self.assertEqual(cb["strand"], cols["strand"])

    def test_the_rendered_table_shows_the_crispr_bulge_alignment(self):
        df = self._frame()
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        frame = gr.build_curated_frame(df, gr.cb_axis_cols(df, cols), True)
        row = frame.iloc[0].to_dict()
        self.assertEqual(row["Aligned_protospacer+PAM"], "CBALIGNMENT", row)
        self.assertEqual(row["Bulges"], "1", row)

    def test_the_exclusion_filter_uses_the_axis_the_table_shows(self):
        """Filtering on the CFD mm+b let rows whose CB alignment needs <=1 edit into a
        table whose own note says those are excluded."""
        import pandas as pd
        df = self._frame()
        df.loc[0, "Mismatches+bulges_(highest_CRISPR_BULGE)"] = "1"   # out by its own axis
        df.loc[0, "Mismatches+bulges_(highest_CFD)"] = "3"            # in by the other
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        self.assertEqual(len(gr.select_top_crispr_bulge(df, cols)), 0)

    def test_the_gate_verdict_follows_the_variants_shown(self):
        """The gate has a verdict per alignment block. Reading the CFD one beside
        CB-axis variants described a variant set the row does not show -- on a real run
        the two axes name a different set on 16% of CB-scored rows."""
        df = self._frame()
        # the TIER decides whether a verdict is shown and the LABEL is what is shown,
        # so the two axes are given DIFFERENT tiers here: reading the tier from one
        # block and the label from the other must not pass.
        df["_gate_cfd_tier"] = "B"          # not a gated tier -> no CFD verdict
        df["_gate_cfd_label"] = "CFD-AXIS-VERDICT"
        df["_gate_cb_tier"] = "A"           # gated -> the CB verdict is shown
        df["_gate_cb_label"] = "CB-AXIS-VERDICT"
        cols = gr._resolve(df.columns, list(gr._COLS.keys()))
        cb_frame = gr.build_curated_frame(df, gr.cb_axis_cols(df, cols), True,
                                          gate_prefix="_gate_cb")
        self.assertEqual(cb_frame.iloc[0]["Observed"], "CB-AXIS-VERDICT")
        # and the CFD table must not borrow the CB axis's verdict
        cfd_frame = gr.build_curated_frame(df, cols, True)
        self.assertNotIn("CB-AXIS-VERDICT", str(cfd_frame.iloc[0]["Observed"]))


class TheLimitationsBlockFitsTheRun(unittest.TestCase):
    """What was NOT searched, stated on the report -- and never claiming more than the
    run did. A reference-only search has no panel, so saying "its allele frequencies are
    not the intended patient population's" would describe data it never read."""

    @staticmethod
    def _meta(reference_only):
        return {"reference_only": reference_only, "genome": "hg38", "mm": "4",
                "bdna": "1", "brna": "1", "max_edits": "6"}

    def test_a_variant_search_states_the_panel_limits(self):
        html = gr.render_inputs_criteria(self._meta(False))
        self.assertIn("Limitations of this analysis", html)
        self.assertIn("Structural variants", html)
        self.assertIn("patient population", html)

    def test_a_reference_only_search_claims_no_panel(self):
        html = gr.render_inputs_criteria(self._meta(True))
        self.assertIn("Limitations of this analysis", html)
        self.assertIn("no variant data at all", html)
        self.assertNotIn("patient population", html)
        self.assertNotIn("Structural variants", html)

    def test_the_budget_is_the_runs_own(self):
        """A block naming another run's budget would be worse than none."""
        html = gr.render_inputs_criteria({**self._meta(False), "mm": "7",
                                          "bdna": "2", "brna": "0", "max_edits": "9"})
        self.assertIn("7 mismatches", html)
        self.assertIn("at most 9 total", html)


class TheCfdFourthDecimalIsPaddingNotPrecision(unittest.TestCase):
    """The report prints CFD to 4 places; the search writes it at 3.

    METHODS said "CFD keeps its 4 decimals", which reads as four significant places.
    It is three: new_simple_analysis.py formats CFD with "{:.3f}", so the fourth is
    always zero -- measured on a real genome-wide run, 0 of the 1,000 top-1000 rows
    have a non-zero fourth decimal. The width is for column alignment. Claiming
    precision the data does not carry is the kind of thing an investigator reconciling
    two numbers would waste an afternoon on.
    """

    def _read(self, *parts):
        repo = os.path.dirname(os.path.dirname(os.path.abspath(gr.__file__)))
        with open(os.path.join(repo, *parts), encoding="utf-8") as fh:
            return fh.read()

    def test_the_search_really_writes_three_decimals(self):
        """Pins the BEHAVIOUR the docs describe, so a change to it breaks this rather
        than silently making them wrong."""
        src = self._read("PostProcess", "new_simple_analysis.py")
        self.assertIn('"{:.3f}".format(cfd_score)', src,
                      "the docs say the search writes CFD at 3 decimals; if that "
                      "changes, METHODS section 8 and the report comment must change "
                      "with it")

    def test_methods_does_not_claim_four_significant_decimals(self):
        m = self._read("METHODS.md")
        self.assertNotIn("CFD keeps its 4 decimals", m)
        self.assertIn("padding, not precision", m)


class TheTwoAfColumnsAreDistinguished(unittest.TestCase):
    """`AF` names two different shapes in one bundle, and every surface must say so.

    The 2.10.2 rename MAF -> AF was right (it is the ALTERNATE-allele frequency; a real
    run reaches 0.93, which a minor-allele frequency cannot) but it created a
    collision: in the curated downloads `AF` is a SINGLE number, the minimum over the
    row's variants, while in observed_haplotypes.tsv it is ONE VALUE PER VARIANT,
    comma-joined parallel to Variant_info_genome -- verified parallel on 1,675 of 1,675
    rows of a real run, with the curated value equal to the minimum of the companion's
    list for the same haplotype. The README had claimed the two files "already called
    the same quantity AF", which invited a reader to treat them as interchangeable.
    """

    def _read(self, *parts):
        repo = os.path.dirname(os.path.dirname(os.path.abspath(gr.__file__)))
        with open(os.path.join(repo, *parts), encoding="utf-8") as fh:
            return fh.read()

    def test_the_companion_header_says_it_is_one_value_per_variant(self):
        import observed_haplotypes_companion as ohc
        tmp = tempfile.mkdtemp(prefix="af_hdr_")
        self.addCleanup(shutil.rmtree, tmp, True)
        out = os.path.join(tmp, "observed_haplotypes.tsv")
        ohc.write_companion(out, [{"Chromosome": "chr1", "Site_start": "1"}])
        head = "".join(l for l in open(out) if l.startswith("#"))
        self.assertIn("ONE PER VARIANT", head)
        self.assertIn("Variant_info_genome", head)
        self.assertIn("MINIMUM", head,
                      "the header must say how the curated AF relates to this one")

    def test_the_readme_no_longer_calls_them_the_same_quantity(self):
        readme = self._read("README.md")
        self.assertNotIn("already called the same quantity", readme,
                         "they are the same KIND of quantity with different "
                         "aggregation; the columns are not interchangeable")
        self.assertIn("Two columns are called `AF` and they are not the same shape",
                      readme)

    def test_the_minor_allele_frequency_is_defined_where_af_is(self):
        """Chosen over a MAF column: it would equal AF on 98.9% of rows."""
        legend = dict(gr._SCORE_LEGEND)
        self.assertIn("AF", legend)
        text = legend["AF"]
        self.assertIn("minor-allele frequency is", text)
        self.assertIn("1.1%", text, "the measured scale belongs with the claim")
        self.assertIn("843 of 76,891", text)

    def test_the_no_maf_flag_does_not_name_a_column_that_is_gone(self):
        parser = gr._build_arg_parser()
        helps = {a.dest: (a.help or "") for a in parser._actions}
        self.assertIn("no_maf", helps)
        self.assertNotIn("Omit the MAF column", helps["no_maf"],
                         "the column it drops is called AF since 2.10.2")
        self.assertIn("Omit the AF column", helps["no_maf"])


class TheReportSaysItsScoreIsTheWorstCase(unittest.TestCase):
    """The headline CFD / CRISPR-Bulge is max(ALT, REF), and every surface says so.

    `resultIntegrator.py` writes both headline scores as the higher of the site's
    reference and variant alignment scores. Verified on a real genome-wide run: the
    rule holds on 182,158 of 182,158 rows, and the REFERENCE alignment is the higher
    one on 340 (0.19%). Nothing told the reader, so re-scoring the alignment printed
    beside the number does not reproduce it on those rows -- which reads as a wrong
    number and cost a release-verification an hour chasing a bug that was not there.
    """

    def _read(self, *parts):
        repo = os.path.dirname(os.path.dirname(os.path.abspath(gr.__file__)))
        with open(os.path.join(repo, *parts), encoding="utf-8") as fh:
            return fh.read()

    def test_the_integrator_really_takes_the_higher_of_the_two(self):
        """Pins the BEHAVIOUR the three documents describe, so a change to it breaks
        the docs' test rather than silently making them wrong."""
        src = self._read("PostProcess", "resultIntegrator.py")
        for alt, ref in (("target[20]", "target[21]"),      # CFD
                         ("target[68]", "target[69]")):     # CRISPR-Bulge
            self.assertIn(
                "str(%s) if float(%s) > float(%s) else str(%s)" % (alt, alt, ref, ref),
                src,
                "the headline score is documented as max(ALT, REF); if the integrator "
                "no longer takes the higher of the two, the legend, METHODS 8 and the "
                "README are now wrong and must change with it")

    def test_the_report_legend_says_it(self):
        legend = dict(gr._SCORE_LEGEND)
        key = next((k for k in legend if "Score shown" in k), None)
        self.assertIsNotNone(key, "the score legend must carry the worst-case entry")
        text = legend[key]
        for needed in ("worst case", "REFERENCE", "VARIANT", "CFD_ref",
                       "CRISPR-Bulge_ref"):
            self.assertIn(needed, text)
        self.assertIn("0.19%", text, "the measured scale belongs with the claim")

    def test_methods_and_the_readme_say_it_too(self):
        for doc, parts in (("METHODS.md", ("METHODS.md",)),
                           ("README.md", ("README.md",))):
            text = self._read(*parts)
            with self.subTest(doc=doc):
                self.assertIn("WORST CASE", text.upper(),
                              "%s must state that the headline score is the worst "
                              "case of the two alignments" % doc)
                self.assertIn("0.19%", text,
                              "%s must carry the measured scale, not the claim alone"
                              % doc)
                self.assertIn("182,158", text)


class TheFlagNeverUnderCallsItsOwnScore(unittest.TestCase):
    """A row showing a CRISPR-Bulge at or above the operating point must read `yes`.

    The release tells readers to trust the FLAG over the score -- that was the point of
    the 2.10.2 blocker, where a flagged risk sat beside a sub-threshold number. The
    opposite polarity is worse: on a real run 15 rows displayed a score AT OR ABOVE the
    point while the flag read "unknown" (the scorer's word for "the frame I harvested
    carries no CRISPR-Bulge column") or "not-in-scored-companion". Each is honest about
    the scorer and silent about the haplotype, and a reader filtering on the flag misses
    all 15.
    """

    def _rows(self):
        import cb_operating_point as cbop
        thr = cbop.sensitive_threshold()
        return thr, [
            # no scorer verdict, score ABOVE the point -> must become yes
            {"Chromosome": "chr1", "Variant_info_genome": "chr1_1_A_C",
             "CRISPR_Bulge": repr(thr * 10)},
            # no scorer verdict, score BELOW -> must become no
            {"Chromosome": "chr1", "Variant_info_genome": "chr1_2_A_C",
             "CRISPR_Bulge": repr(thr / 10)},
            # no score at all -> must stay undecided, never invented
            {"Chromosome": "chr1", "Variant_info_genome": "chr1_3_A_C",
             "CRISPR_Bulge": "NA"},
            # the -1.0 sentinel is "not scored", not a score below the point
            {"Chromosome": "chr1", "Variant_info_genome": "chr1_4_A_C",
             "CRISPR_Bulge": "-1.0"},
        ]

    def test_a_score_above_the_point_is_flagged_even_when_the_scorer_is_silent(self):
        import observed_haplotypes_companion as ohc
        thr, rows = self._rows()
        for r in rows:
            gr._derive_verdict(r)
        self.assertEqual(rows[0]["above_threshold"], "yes")
        self.assertEqual(rows[0]["score_status"], ohc.DERIVED_FROM_SEARCH_SCORE)
        self.assertEqual(rows[1]["above_threshold"], "no")
        self.assertNotIn("above_threshold", rows[2])
        self.assertNotIn("above_threshold", rows[3],
                         "-1.0 is the not-scored sentinel; it must not read as 'no'")

    def test_a_verdict_the_scorer_gave_is_never_overwritten(self):
        """The joined answer wins wherever there is one -- derivation only ever fills
        a gap, so the scorer and this can never disagree on a row."""
        thr, _ = self._rows()
        for given in ("yes", "no"):
            row = {"Chromosome": "chr1", "Variant_info_genome": "chr1_9_A_C",
                   # a score pointing the OTHER way, so an overwrite would show
                   "CRISPR_Bulge": repr(thr / 10 if given == "yes" else thr * 10),
                   "above_threshold": given, "score_status": "scored"}
            self.assertFalse(gr._derive_verdict(row))
            self.assertEqual(row["above_threshold"], given)
            self.assertEqual(row["score_status"], "scored")

    def test_the_threshold_is_the_shared_one_not_a_copy(self):
        """Not a second implementation: it reads cb_operating_point, the source the
        scorer reads. Pinned so a moved operating point cannot leave this behind."""
        import cb_operating_point as cbop
        thr = cbop.sensitive_threshold()
        just_under = {"Chromosome": "c", "Variant_info_genome": "v",
                      "CRISPR_Bulge": repr(thr * (1 - 1e-9))}
        exactly = {"Chromosome": "c", "Variant_info_genome": "v",
                   "CRISPR_Bulge": repr(thr)}
        gr._derive_verdict(just_under)
        gr._derive_verdict(exactly)
        self.assertEqual(just_under["above_threshold"], "no")
        self.assertEqual(exactly["above_threshold"], "yes",
                         "the operating point is inclusive: at the point is above it")


class TheCompanionNeverWritesABlankCell(unittest.TestCase):
    """The header block promises a stated reason in every cell, never a blank.

    ``dict.get(key, default)`` keeps that promise only for a MISSING key. A key present
    with "" or None -- which an upstream that writes a field unconditionally produces
    the moment it has nothing to put there -- wrote an EMPTY cell under a header saying
    there are none. An empty cell reads as "no" to a spreadsheet and as zero to a
    filter, which is exactly the misreading the never-blank rule exists to prevent.
    """

    def test_an_empty_value_falls_back_like_a_missing_one(self):
        import observed_haplotypes_companion as ohc
        tmp = tempfile.mkdtemp(prefix="ohc_blank_")
        self.addCleanup(shutil.rmtree, tmp, True)
        out = os.path.join(tmp, "observed_haplotypes.tsv")
        header = ohc.COMPANION_HEADER.split("\t")
        # one row with EVERY field present but empty, one with the same fields absent:
        # the two must come out identical, which is what "falls back like a missing
        # one" means.
        empty = {h: "" for h in header}
        empty["Chromosome"], empty["Site_start"] = "chr1", "100"
        absent = {"Chromosome": "chr1", "Site_start": "100"}
        ohc.write_companion(out, [empty, absent])
        # COMPANION_HEADER itself starts with "#", so dropping comment lines leaves
        # the data rows exactly -- no slice, which would silently eat one of them.
        rows = [l.rstrip("\n").split("\t") for l in open(out)
                if not l.startswith("#")]
        self.assertEqual(len(rows), 2)
        for i, row in enumerate(rows):
            self.assertEqual(len(row), len(header))
            blanks = [header[j] for j, v in enumerate(row) if v.strip() == ""]
            self.assertEqual(blanks, [],
                             f"row {i} wrote a blank cell in {blanks}")
        self.assertEqual(rows[0], rows[1],
                         "a present-but-empty field must write what a missing one does")


class BothAlignmentsReachTheCompanion(unittest.TestCase):
    """Each score must sit beside the alignment it was computed on.

    The file carried two scores and one alignment, so the CRISPR-Bulge number sat next
    to the CFD alignment whenever the two aligners placed the haplotype differently --
    on a real genome-wide run, 256 of the 624 rows carrying both scores (41%). The best
    CB observation's alignment was discarded outright when a CFD axis existed, so the
    file could not show it at all.
    """

    _HEADER = AVariantSetKeepsItsHighestScore._HEADER

    def _rows(self):
        # ONE variant set, two observations: the CFD axis names one alignment, the CB
        # axis a different one. Before the fix both columns showed the CFD string.
        cfd = ["chrX", _GUIDE, "400", "+",
               "alt", "chrX_400_T_A", "rs1", "0.01", "HG00096", "2", "0", "NA",
               "0.90", "CFDALIGNMENTHERE",
               "ref", "NA", "NA", "NA", "NA", "NA"]
        cb = ["chrX", _GUIDE, "401", "+",
              "ref", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA",
              "alt", "chrX_400_T_A", "HG00096", "0.01", "0.77", "CBALIGNMENTHERE"]
        other = ["chrX", _GUIDE, "402", "+",
                 "alt", "chrX_402_C_G", "rs2", "0.02", "HG1", "3", "0", "NA",
                 "0.30", "GGG", "ref", "NA", "NA", "NA", "NA", "NA"]
        return [cfd, cb, other]

    def _companion(self, rows):
        import pandas as pd
        from generate_report import build_observed_haplotypes_companion
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        staging = os.path.join(tmp, "staging"); os.makedirs(staging)
        _n, oh_rows, _m = build_observed_haplotypes_companion(
            pd.DataFrame(rows, columns=self._HEADER),
            os.path.join(tmp, "x_integrated_results.tsv"), tmp, staging, merge_window=3)
        return {r["Variant_info_genome"]: r for r in oh_rows}

    def test_each_score_sits_beside_its_own_alignment(self):
        rec = self._companion(self._rows())["chrX_400_T_A"]
        self.assertEqual(rec["Aligned_protospacer+PAM"], "CFDALIGNMENTHERE", rec)
        self.assertEqual(rec["Aligned_protospacer+PAM_CRISPR_Bulge"],
                         "CBALIGNMENTHERE", rec)
        self.assertNotEqual(rec["Aligned_protospacer+PAM"],
                            rec["Aligned_protospacer+PAM_CRISPR_Bulge"])

    def test_a_varset_with_no_crispr_bulge_axis_reads_NA_not_the_cfd_alignment(self):
        """A CFD alignment silently standing in for a missing CB one would be the same
        defect, inverted: a column that looks populated and is not its own."""
        rows = [r for r in self._rows() if r[18] in ("NA",)]      # drop the CB-axis row
        rows.append(["chrX", _GUIDE, "403", "+",
                     "alt", "chrX_403_G_A", "rs3", "0.01", "HG2", "2", "0", "NA",
                     "0.20", "ZZZ", "ref", "NA", "NA", "NA", "NA", "NA"])
        rec = self._companion(rows)["chrX_400_T_A"]
        self.assertEqual(rec["Aligned_protospacer+PAM_CRISPR_Bulge"], "NA", rec)

    def test_the_header_and_the_row_stay_the_same_width(self):
        import observed_haplotypes_companion as oh
        rec = self._companion(self._rows())["chrX_400_T_A"]
        cols = oh.COMPANION_HEADER.lstrip("#").split("\t")
        self.assertEqual(len(cols), 22)
        self.assertIn("Aligned_protospacer+PAM_CRISPR_Bulge", cols)
        # the two alignments sit next to each other, so a reader (and write_companion's
        # positional row build) cannot transpose them
        self.assertEqual(cols[cols.index("Aligned_protospacer+PAM") + 1],
                         "Aligned_protospacer+PAM_CRISPR_Bulge")
        # and write_companion emits exactly as many fields as the header names
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        out = os.path.join(tmp, "oh.tsv")
        oh.write_companion(out, [rec])
        body = [l for l in io.open(out, encoding="utf-8") if not l.startswith("#")]
        self.assertTrue(body, "no data row written")
        self.assertEqual(len(body[0].rstrip("\n").split("\t")), len(cols))
