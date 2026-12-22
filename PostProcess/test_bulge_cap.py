#!/usr/bin/env python3
"""Regression tests for the DICT-LESS bulge-cap fixes (v2.3.3).

A real user on the web could not select >0 DNA/RNA bulges with the dict-less index
(NRG_3_hg38+hg38_1000G_HGDP): the bulge dropdown was forced to 0, and the shipped
DNA=2/RNA=2 defaults were clobbered to 0. Root cause: the bulge cap is
``min(reference_term, variant_term)``, and a variant HF tarball ships NO reference-only
index (folder ``NRG_*_hg38`` with no ``+``). So on a genuinely-fresh install the
reference term (``index_max_bulges(..., None)``) returned 0, forcing the min -> 0 even
though the variant index supports bmax=2 AND the raw genome ``Genomes/hg38/`` IS shipped
(so a reference index is buildable on demand, exactly as the search shell already does).

These tests pin the three linked fixes, all pure-stdlib / CI-light:

  (1) BULGE-CAP -- the reference term is now BUILDABLE-aware:
      * ``crisprme.py._installed_index_bulge_cap`` (CLI mirror, no web deps): on a
        dict-less layout (variant index + raw genome, NO reference index) returns 2 for a
        variant search, not 0; and stays 0 when neither an index nor a raw genome exists.
        The VARIANT term stays STRICTLY installed-index-based (never buildable dict-less).
      * ``pages_utils.reference_bulge_capacity`` (web): the same asymmetric behavior.

  (3) 0-BULGE INDEL ROUTING -- ``pool_search_indels.py`` routes the 0-bulge case through
      the SHIPPED indexed indel genome (``-index``), not the raw ``Genomes/<ref>+<vcf>_INDELS/``
      (absent on batteries). Verified by running the script against a batteries layout with
      a FAKE ``crispritz.py`` that records its argv and writes the expected per-chrom
      ``fake<chrom>...targets.txt`` -- so post-processing never tail/head/rm/sed's a missing
      file. Also covers the raw-only fallback (non-batteries install).

Defaults (2) are static literals in pages/main_page.index_page (mms=6, dna=2, rna=2,
slider=4) whose SURVIVAL depends on (1); a targeted check that they are the shipped
literals lives in test_dictless_defaults below (source-level, no Dash import).

``crisprme.py`` is loaded via the truncate-and-exec pattern from test_samplesid_emit
(Bio.Seq + absent-scientific-module stubs). ``pages_utils`` is loaded with TARGETED stubs
for its web-only top-level imports (app, dash, pandas) -- never a catch-all.
"""
import contextlib
import io
import os
import shutil
import struct
import sys
import tempfile
import types
import unittest


# --------------------------------------------------------------------------- #
# Load crisprme.py DEFINITIONS only (no CLI dispatch), Bio.Seq + scientific
# absents stubbed -- identical to test_samplesid_emit._load_crisprme.
# --------------------------------------------------------------------------- #
def _load_crisprme():
    here = os.path.dirname(os.path.abspath(__file__))
    crisprme_py = os.path.join(os.path.dirname(here), "crisprme.py")
    sys.path.insert(0, here)
    with open(crisprme_py) as fh:
        src = fh.read()
    marker = "\nif len(sys.argv) < 2:"
    cut = src.index(marker)  # KeyError-loud if the dispatch shape ever changes
    defs_only = src[:cut]
    mod = types.ModuleType("crisprme_under_test_bulge")
    mod.__file__ = crisprme_py
    code = compile(defs_only, crisprme_py, "exec")
    # Stubs exist ONLY so crisprme.py's top-level imports resolve while we exec its
    # definitions; we remove them again in the finally. They are inserted at THIS module's
    # import time (pytest collection), so a stub left in sys.modules would shadow the real
    # module for any later-collected test and make that test's outcome depend on collection
    # order. The exec'd `mod` keeps its own bindings, so removing the sys.modules entries
    # afterward is safe.
    _inserted = []
    if "Bio.Seq" not in sys.modules:
        _bio = types.ModuleType("Bio")
        _bio_seq = types.ModuleType("Bio.Seq")
        _bio_seq.Seq = object
        _bio.Seq = _bio_seq
        if "Bio" not in sys.modules:
            sys.modules["Bio"] = _bio
            _inserted.append("Bio")
        sys.modules["Bio.Seq"] = _bio_seq
        _inserted.append("Bio.Seq")
    from unittest.mock import MagicMock
    for _m in ("pandas", "scipy", "sklearn", "matplotlib", "seaborn",
               "statsmodels", "intervaltree", "CRISPR_BULGE_score"):
        if _m in sys.modules:
            continue
        try:
            __import__(_m)
        except Exception:
            sys.modules[_m] = MagicMock()
            _inserted.append(_m)
    try:
        exec(code, mod.__dict__)
    finally:
        for _m in _inserted:
            sys.modules.pop(_m, None)
    return mod


# --------------------------------------------------------------------------- #
# Load pages_utils with TARGETED stubs for its web-only top-level imports.
# --------------------------------------------------------------------------- #
def _load_pages_utils():
    from unittest.mock import MagicMock
    # Stubs below exist ONLY so pages_utils's web-only top-level imports resolve; we remove
    # them again in the finally. They are inserted at THIS module's import time (pytest
    # collection), so an incomplete `app`/`dash` stub left in sys.modules would shadow the
    # real module for any later-collected test (e.g. pages.main_page's `from app import URL`)
    # and make that test's outcome depend on collection order. pages_utils binds the names
    # it needs during import, so removing the stubs afterward is safe.
    _inserted = []
    # `from app import operators, current_working_directory`
    if "app" not in sys.modules:
        _app = types.ModuleType("app")
        _app.operators = {}
        _app.current_working_directory = os.getcwd() + "/"
        sys.modules["app"] = _app
        _inserted.append("app")
    # `from dash import html`
    if "dash" not in sys.modules:
        _dash = types.ModuleType("dash")
        _dash.html = MagicMock()
        sys.modules["dash"] = _dash
        _inserted.append("dash")
    # `import pandas as pd` -- present on CI (installed for numpy tests) but stub if absent
    if "pandas" not in sys.modules:
        try:
            __import__("pandas")
        except Exception:
            sys.modules["pandas"] = MagicMock()
            _inserted.append("pandas")
    here = os.path.dirname(os.path.abspath(__file__))
    repo = os.path.dirname(here)
    if repo not in sys.path:
        sys.path.insert(0, repo)
    # import the module object so we can set its module-level current_working_directory
    import importlib
    try:
        pu = importlib.import_module("pages.pages_utils")
    finally:
        for _m in _inserted:
            sys.modules.pop(_m, None)
    return pu


crisprme = _load_crisprme()
pages_utils = _load_pages_utils()


# --------------------------------------------------------------------------- #
# Shared dict-less install fixtures.
# --------------------------------------------------------------------------- #
_PAM_VALUE = "20bp-NRG-SpCas9"
_PAM_LINE = "NNNNNNNNNNNNNNNNNNNNNRG 3\n"  # motif NRG, N=3 index depth
_MOTIF = "NRG"
_REF = "hg38"
_VCF = "hg38_1000G_HGDP"            # dropdown value 1000G_HGDP -> enriched hg38_1000G_HGDP
_DATASET = "1000G_HGDP"
_VARIANT_IDX = f"{_MOTIF}_3_{_REF}+{_VCF}"          # N=3 -> bmax 2
_VARIANT_INDELS = _VARIANT_IDX + "_INDELS"


def _mkfile(path, content="x"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(content)


def _make_dictless_install(root, with_raw_genome=True, with_ref_index=False):
    """The genuinely-fresh dict-less layout: variant index + its _INDELS companion, the
    raw genome Genomes/hg38 (per-chrom .fa), and NO reference-only index -- exactly what a
    variant HF tarball ships. Optionally add the raw genome / a reference index to probe
    the asymmetric cap."""
    os.makedirs(os.path.join(root, "PAMs"), exist_ok=True)
    _mkfile(os.path.join(root, "PAMs", _PAM_VALUE + ".txt"), _PAM_LINE)
    _mkfile(os.path.join(root, "genome_library", _VARIANT_IDX, "TSTgenome.NRG.bin"))
    _mkfile(os.path.join(root, "genome_library", _VARIANT_INDELS,
                         f"{_MOTIF}_3_fakechr22", "TSTgenome.NRG.bin"))
    if with_raw_genome:
        _mkfile(os.path.join(root, "Genomes", _REF, "chr22.fa"), ">chr22\nACGT\n")
    if with_ref_index:  # a reference index that a prior 1-bulge run auto-built (N=2 -> b1)
        _mkfile(os.path.join(root, "genome_library", f"{_MOTIF}_2_{_REF}",
                             "TSTgenome.NRG.bin"))


# --------------------------------------------------------------------------- #
# (1) BULGE-CAP -- CLI mirror _installed_index_bulge_cap
# --------------------------------------------------------------------------- #
class TestCliBulgeCap(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="bulgecap_cli_")
        self._orig_cwd = crisprme.current_working_directory
        crisprme.current_working_directory = self.root + "/"

    def tearDown(self):
        crisprme.current_working_directory = self._orig_cwd
        shutil.rmtree(self.root, ignore_errors=True)

    def test_dictless_variant_search_reaches_bmax2_not_zero(self):
        """THE BUG: dict-less variant search (variant index N=3 + raw genome, NO reference
        index) must reach 2 bulges, not 0. Old code returned min(ref=0, var=2)=0."""
        _make_dictless_install(self.root, with_raw_genome=True, with_ref_index=False)
        cap = crisprme._installed_index_bulge_cap(_MOTIF, _REF, is_variant=True)
        self.assertEqual(cap, 2, "dict-less variant cap must be 2 (min(ref_buildable=2, var=2))")

    def test_reference_only_search_uses_buildable_ceiling(self):
        """A reference-only search with only the raw genome shipped reaches the app
        ceiling (2) because the reference index is buildable on demand."""
        _make_dictless_install(self.root, with_raw_genome=True, with_ref_index=False)
        cap = crisprme._installed_index_bulge_cap(_MOTIF, _REF, is_variant=False)
        self.assertEqual(cap, 2, "reference cap must reflect the buildable-from-raw ceiling")

    def test_variant_term_is_strictly_installed_never_buildable(self):
        """(risk) the VARIANT term must NOT be relaxed to a buildable ceiling: a variant
        index absent (can't be built dict-less) forces the cap to 0 even with a raw
        genome present -- a 2/2 search must NOT try to build a variant index."""
        os.makedirs(os.path.join(self.root, "PAMs"), exist_ok=True)
        _mkfile(os.path.join(self.root, "PAMs", _PAM_VALUE + ".txt"), _PAM_LINE)
        _mkfile(os.path.join(self.root, "Genomes", _REF, "chr22.fa"), ">chr22\nA\n")
        # NO variant index installed
        cap = crisprme._installed_index_bulge_cap(_MOTIF, _REF, is_variant=True)
        self.assertEqual(cap, 0, "variant term must stay installed-only (no buildable relax)")

    def test_no_index_no_raw_genome_is_zero(self):
        """No reference index AND no raw genome -> 0 (only an index-free 0-bulge search)."""
        os.makedirs(os.path.join(self.root, "genome_library"), exist_ok=True)
        cap = crisprme._installed_index_bulge_cap(_MOTIF, _REF, is_variant=False)
        self.assertEqual(cap, 0)

    def test_installed_deeper_reference_index_wins_over_ceiling(self):
        """An already-built DEEPER reference index (N=4 -> b3) is honored above the app
        ceiling: max(installed, buildable)."""
        _mkfile(os.path.join(self.root, "PAMs", _PAM_VALUE + ".txt"), _PAM_LINE)
        _mkfile(os.path.join(self.root, "genome_library", f"{_MOTIF}_4_{_REF}",
                             "TSTgenome.NRG.bin"))
        _mkfile(os.path.join(self.root, "Genomes", _REF, "chr22.fa"), ">c\nA\n")
        cap = crisprme._installed_index_bulge_cap(_MOTIF, _REF, is_variant=False)
        self.assertEqual(cap, 3, "an installed deeper reference index must win")

    def test_a_wider_pamless_index_counts_only_where_the_search_uses_it(self):
        """The search shell takes an all-N index WIDER than the PAM only under
        --prune-pam and for a 3' PAM; the derived default must not come from one the
        search will not use. No raw genome, so the installed index is the only term."""
        _mkfile(os.path.join(self.root, "genome_library", f"NNNNNNNN_4_{_REF}",
                             "TSTgenome.NNNNNNNN.bin"))
        cap = crisprme._installed_index_bulge_cap
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False), 0)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, prune=True), 3)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, prune=True,
                             three_prime=False), 0)
        # ... and only a 3' build: a 5' one stores no 3' flank
        _mkfile(os.path.join(self.root, "genome_library", f"NNNNNNNN_4_{_REF}",
                             ".pam_build"), "28bp-NNNNNNNN-5p 28 -8\n")
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, prune=True), 0)

    def test_an_equal_width_pamless_index_counts_for_the_side_it_was_built_for(self):
        """The search shell takes an all-N index only for a PAM on the side its build's
        PAM file put the PAM, as its .pam_build records, and one without it for a 3'
        build: on the other side the engine finds nothing at all."""
        idx = os.path.join(self.root, "genome_library", f"NNN_4_{_REF}")
        _mkfile(os.path.join(idx, "TSTgenome.NNN.bin"))
        cap = crisprme._installed_index_bulge_cap
        for record, built_three_prime in ((None, True), ("20bp-NNN-NO-PAM 23 3\n", True),
                                          ("23bp-NNN-5p 23 -3\n", False)):
            if record is not None:
                _mkfile(os.path.join(idx, ".pam_build"), record)
            for prune in (False, True):
                for three_prime in (True, False):
                    self.assertEqual(
                        cap(_MOTIF, _REF, is_variant=False, prune=prune,
                            three_prime=three_prime),
                        3 if three_prime == built_three_prime else 0,
                        (record, prune, three_prime))

    def test_a_dedicated_pam_starting_with_n_is_not_pamless(self):
        _mkfile(os.path.join(self.root, "genome_library", f"NNNRRT_4_{_REF}",
                             "TSTgenome.NNNRRT.bin"))
        self.assertEqual(crisprme._installed_index_bulge_cap(
            _MOTIF, _REF, is_variant=False, prune=True), 0)

    def test_an_index_at_index_path_counts(self):
        """A library the search names with --index-path holds the index it reads; given no
        bulges, the search stayed bulge-free with no message."""
        shared = os.path.join(self.root, "shared")
        _mkfile(os.path.join(shared, f"{_MOTIF}_2_{_REF}", "TSTgenome.NRG.bin"))
        _mkfile(os.path.join(shared, f"{_MOTIF}_2_{_REF}+{_VCF}", "TSTgenome.NRG.bin"))
        cap = crisprme._installed_index_bulge_cap
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False), 0)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=True), 0)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, index_path=shared), 1)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=True, index_path=shared), 1)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, index_path="_"), 0)

    def test_under_index_path_that_library_alone_serves_the_reference_and_none_is_built(self):
        """Under --index-path a search reads the reference index from that library alone and
        builds none (it stops when the library holds none): a raw genome, or a reference
        index of the working directory's library, gave a default of 1 bulge to a search that
        then stopped on 'no matching reference index under --index-path' (plan 4.8 RV2-5)."""
        shared = os.path.join(self.root, "shared")
        os.makedirs(shared)
        _mkfile(os.path.join(self.root, "Genomes", _REF, "chr22.fa"), ">chr22\nA\n")
        _mkfile(os.path.join(self.root, "genome_library", f"{_MOTIF}_3_{_REF}",
                             "TSTgenome.NRG.bin"))
        _mkfile(os.path.join(self.root, "genome_library", f"{_MOTIF}_3_{_REF}+{_VCF}",
                             "TSTgenome.NRG.bin"))
        cap = crisprme._installed_index_bulge_cap
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False), 2)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, index_path=shared), 0)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=True, index_path=shared), 0)
        # the library's own reference index serves; a variant index is read from either
        _mkfile(os.path.join(shared, f"{_MOTIF}_2_{_REF}", "TSTgenome.NRG.bin"))
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, index_path=shared), 1)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=True, index_path=shared), 1)

    def test_a_variant_search_that_would_enrich_first_is_refused_up_front(self):
        """Under --index-path with no reference index there that serves the search, the
        search script stops, but after it has enriched the genome with the dataset's
        variants, hours on hg38 (IDX-17 e): complete-search stops first, then. A search with
        nothing to enrich reaches the script's refusal at once (it says what the library
        holds), and one whose library a run builds in is left to the script, which waits."""
        import io
        from unittest import mock
        shared = os.path.join(self.root, "shared")
        os.makedirs(shared)
        vcfs = os.path.join(self.root, "VCFs", _VCF)
        _mkfile(os.path.join(vcfs, "x.chr22.vcf.gz"), "")
        refuse = crisprme._refuse_no_reference_index

        def stop(bulges=1):
            err = io.StringIO()
            with mock.patch.object(sys, "stderr", err):
                try:
                    refuse(shared, _REF, _MOTIF, bulges + 1, False, True, 20, bulges, bulges,
                           [vcfs])
                except SystemExit as exit_:
                    return exit_.code, err.getvalue()
            return None, err.getvalue()

        # the index to download: the published one, of N = 3 for up to 2 bulges (it named
        # the one of the search's N, bulges + 1, and no index of N = 2 is published)
        for bulges, n in ((1, 3), (2, 3), (3, 4)):
            with self.subTest(bulges=bulges):
                code, said = stop(bulges)
                self.assertEqual(code, 1)
                self.assertEqual(said, (
                    f"Error: No reference index under --index-path {shared} serves this search "
                    f"(genome {_REF}, PAM {_MOTIF}, {bulges} DNA and {bulges} RNA bulge(s)), and "
                    f"a search builds none there: it would stop on that after enriching the "
                    f"genome with the dataset's variants (hours on a human genome). Install one "
                    f"in that library (crisprme.py download --what index --index-name "
                    f"20-{_MOTIF}_{n}_{_REF} if it is published, or crisprme.py build-index-only), "
                    f"or run without --index-path, where a search takes an index of the working "
                    f"directory's library, pruned to this PAM where only such a one serves it, "
                    f"and builds one from the genome where none does (a "
                    f"search of the reference genome alone, with --index-path, says what that "
                    f"library holds)\n"))
        # a run building one there: the search script waits for it
        os.makedirs(os.path.join(shared, f"{_MOTIF}_2_{_REF}.lock"))
        self.assertEqual(stop(), (None, ""))
        os.rmdir(os.path.join(shared, f"{_MOTIF}_2_{_REF}.lock"))
        # nothing to enrich: the enriched genome is here
        os.makedirs(os.path.join(self.root, "Genomes", f"{_REF}+{_VCF}"))
        self.assertEqual(stop(), (None, ""))
        os.rmdir(os.path.join(self.root, "Genomes", f"{_REF}+{_VCF}"))
        # an index there that serves it
        _mkfile(os.path.join(shared, f"{_MOTIF}_2_{_REF}", "TSTgenome.NRG.bin"))
        self.assertEqual(stop(), (None, ""))

    def test_a_variant_index_in_the_library_whose_dictionaries_are_elsewhere(self):
        """A dataset whose variant index the --index-path library holds, with no dictionaries
        in the working directory: complete-search said "No prebuilt variant index found"
        while it was there (IDX-17 c); it names the datasets so held, and says where a search
        reads their dictionaries from."""
        shared = os.path.join(self.root, "shared")
        for name in (f"{_MOTIF}_2_{_REF}+{_VCF}", f"20-NRR_3_{_REF}+other",
                     f"{_MOTIF}_2_hg19+third", f"{_MOTIF}_2_{_REF}+{_VCF}_INDELS"):
            os.makedirs(os.path.join(shared, name))
        held = crisprme._variant_index_elsewhere
        self.assertEqual(held(shared, _REF, [_VCF, "other", "third", "none"]), [_VCF, "other"])
        self.assertEqual(held("_", _REF, [_VCF]), [])
        self.assertIn("is in --index-path", open(crisprme.__file__).read())

    def test_a_wider_pamless_index_at_index_path_counts_under_prune(self):
        shared = os.path.join(self.root, "shared")
        _mkfile(os.path.join(shared, f"NNNNNNNN_3_{_REF}", "TSTgenome.N.bin"))
        cap = crisprme._installed_index_bulge_cap
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, index_path=shared), 0)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, prune=True, index_path=shared), 2)

    def test_a_genome_folder_outside_genomes_makes_a_reference_index_buildable(self):
        """--genome may name a folder elsewhere, the shared-mount recipe: the raw-genome
        term looked at cwd/Genomes/<name> alone."""
        outside = os.path.join(self.root, "elsewhere", _REF)
        _mkfile(os.path.join(outside, "chr22.fa"), ">chr22\nA\n")
        cap = crisprme._installed_index_bulge_cap
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False), 0)
        self.assertEqual(cap(_MOTIF, _REF, is_variant=False, genomedir=outside), 2)

    def test_an_index_built_for_a_shorter_guide_serves_fewer_bulges_or_none(self):
        """The derived default bulges must not come from an index that cannot answer the
        guide: a 20-nt N=3 index serves a 21-nt guide at one bulge of each type, and a
        23-nt one at none (index_fit, as the search shell takes it). A longer build, or
        one whose length cannot be read, keeps the name's budget."""
        for built, guide, expected in ((20, 20, 2), (20, 21, 1), (20, 22, 0), (20, 23, 0),
                                       (23, 20, 2), (None, 23, 2), (20, 0, 2)):
            with self.subTest(built=built, guide=guide):
                idx = os.path.join(self.root, "genome_library", f"{_MOTIF}_3_{_REF}")
                shutil.rmtree(idx, ignore_errors=True)
                os.makedirs(idx)
                with open(os.path.join(idx, "NRG_chr1_1.bin"), "wb") as fh:
                    if built:
                        fh.write(struct.pack("=ii", 7, built))
                self.assertEqual(crisprme._installed_index_bulge_cap(
                    _MOTIF, _REF, is_variant=False, guide_len=guide), expected)


# --------------------------------------------------------------------------- #
# A variant search given no --samplesID takes the list a download installs
# --------------------------------------------------------------------------- #
class TestSamplesListForSearch(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="sampleslist_")
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        self._orig_cwd = crisprme.current_working_directory
        crisprme.current_working_directory = self.root + "/"
        self.addCleanup(setattr, crisprme, "current_working_directory", self._orig_cwd)
        self.out = os.path.join(self.root, "out")
        os.makedirs(self.out)
        self.vcfs = os.path.join(self.root, "list_vcf.txt")

    def call(self, *datasets):
        with open(self.vcfs, "w") as fh:
            fh.write("".join(f"{d}\n" for d in datasets))
        err, out = io.StringIO(), io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(out):
            got = crisprme._samples_list_for_search(self.vcfs)
        return got, err.getvalue(), out.getvalue()

    def test_a_dataset_with_its_list_gets_a_listing_of_it(self):
        _mkfile(os.path.join(self.root, "samplesIDs", "ds.samplesID.txt"), "#h\n")
        got, err, out = self.call("ds")
        self.assertEqual(got, ["ds.samplesID.txt"])
        self.assertEqual(err, "")  # (the pre-flight's stderr is shown; none is due here)
        self.assertIn("using ds.samplesID.txt from samplesIDs/", out)
        listing = crisprme._write_samples_list(self.out, got)
        self.assertEqual(listing, os.path.join(self.out, ".list_samplesID.txt"))
        with open(listing) as fh:
            self.assertEqual(fh.read(), "ds.samplesID.txt\n")

    def test_it_writes_nothing_in_the_output_folder(self):
        """The listing went in the output folder before the pre-flight: a refused search
        left it there, and the corrected command was refused as 'not empty'. It goes there
        at the launch now (test_build_index_only_atomic runs that)."""
        _mkfile(os.path.join(self.root, "samplesIDs", "ds.samplesID.txt"), "#h\n")
        self.call("ds")
        self.assertEqual(os.listdir(self.out), [])

    def test_a_panel_with_one_and_one_without_lists_the_one_and_each_once(self):
        _mkfile(os.path.join(self.root, "samplesIDs", "ds.samplesID.txt"), "#h\n")
        got, _, _ = self.call("ds", "mega", "ds")
        self.assertEqual(got, ["ds.samplesID.txt"])

    def test_with_none_it_stays_empty_and_says_what_that_costs(self):
        got, err, _ = self.call("mega")
        self.assertEqual(got, [])
        self.assertIn("using an empty sample set", err)
        self.assertIn("the by-sample and population tables stay empty", err)
        self.assertIn("pass --samplesID", err)
        self.assertEqual(os.listdir(self.out), [])


# --------------------------------------------------------------------------- #
# The pre-flight's refusal of a variant search nothing here can serve or build
# --------------------------------------------------------------------------- #
class TestPreflightNoVariantIndex(unittest.TestCase):
    """The search script stops there too, for the web; this stops a CLI search before the
    pre-flight prints '[OK] ... source VCFs not required' and the run writes anything. The
    rules are the script's (test_index_resolution runs those)."""

    DS = _VCF

    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="novariant_")
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        self._orig_cwd = crisprme.current_working_directory
        crisprme.current_working_directory = self.root + "/"
        self.addCleanup(setattr, crisprme, "current_working_directory", self._orig_cwd)
        for d in (f"registry_{self.DS}", f"log_indels_{self.DS}"):
            os.makedirs(os.path.join(self.root, "Dictionaries", d))
        self.vdir = os.path.join(self.root, "VCFs", self.DS)

    def index(self, name, record=None, guide=None, library="genome_library"):
        folder = os.path.join(self.root, library, name)
        os.makedirs(folder)
        with open(os.path.join(folder, "X_chr1_1.bin"), "wb") as fh:
            fh.write(struct.pack("=ii", 7, guide) if guide else b"")
        if record:
            _mkfile(os.path.join(folder, ".pam_build"), record)

    def check(self, motif="NGG", b=(1, 1), prune=False, three_prime=True, guide=20, path="_"):
        err = io.StringIO()
        try:
            with contextlib.redirect_stderr(err):
                crisprme._refuse_no_variant_index([self.vdir], _REF, motif, b[0], b[1], prune,
                                                  three_prime, guide, path)
        except SystemExit as stop:
            self.assertEqual(stop.code, 1)
            return err.getvalue()
        return None

    def test_another_pam_is_refused_naming_what_is_there_and_what_to_do(self):
        self.index(f"NRG_3_{_REF}+{self.DS}", guide=20)
        said = self.check()
        self.assertIn(f"no variant index here serves this search (genome {_REF}, dataset "
                      f"{self.DS}, PAM NGG, 1 DNA and 1 RNA bulge(s), a 20-nt guide)", said)
        self.assertIn(f"NRG_3_{_REF}+{self.DS} (up to 2 bulge(s) of each type, built for a 20-nt "
                      "guide)", said)
        self.assertIn(f"--index-name 20-NGG_3_{_REF}+{self.DS} if it is published", said)
        self.assertEqual(len(said.splitlines()), 1)

    def test_a_deeper_budget_is_told_the_bulges_there(self):
        self.index(f"NGG_2_{_REF}+{self.DS}")
        self.assertIn("up to 1 bulge(s) of each type: search with no more",
                      self.check(b=(2, 2)))

    def test_a_wider_pam_less_index_is_named_with_what_it_needs(self):
        # (said where a search does not prune by itself: an engine that cannot)
        self.index(f"NNNNNNNN_3_{_REF}+{self.DS}")
        self.assertIn(f"NNNNNNNN_3_{_REF}+{self.DS} serves it pruned to this PAM at leaf time "
                      "(--prune-pam), which the installed CRISPRitz cannot do: install a "
                      "CRISPRitz build that supports --prune-pam", self.check())

    def test_a_variant_index_at_index_path_serves(self):
        # the search script reads one there first, then in genome_library/ (OF-5)
        self.index(f"NGG_2_{_REF}+{self.DS}", guide=20, library="shared")
        self.assertIsNone(self.check(path=os.path.join(self.root, "shared")))

    def test_under_index_path_it_names_the_indexes_of_both_libraries(self):
        self.index(f"NRG_3_{_REF}+{self.DS}", guide=20, library="shared")
        self.index(f"NAG_3_{_REF}+{self.DS}", guide=20)
        said = self.check(path=os.path.join(self.root, "shared"))
        self.assertIn(f"Variant indexes installed for {self.DS}: NRG_3_{_REF}+{self.DS} (up to 2 "
                      f"bulge(s) of each type, built for a 20-nt guide), NAG_3_{_REF}+{self.DS} ",
                      said)
        self.assertNotIn("supplies the reference index only", said)

    def test_a_wider_pam_less_index_at_index_path_is_named_too(self):
        shared = os.path.join(self.root, "shared")
        self.index(f"NNNNNNNN_3_{_REF}+{self.DS}", library="shared")
        self.assertIn(f"NNNNNNNN_3_{_REF}+{self.DS} serves it pruned to this PAM",
                      self.check(path=shared))

    def test_an_index_that_serves_goes_on(self):
        self.index(f"NGG_2_{_REF}+{self.DS}", guide=20)
        self.assertIsNone(self.check())

    def test_a_wider_pam_less_index_goes_on_under_prune(self):
        self.index(f"NNNNNNNN_3_{_REF}+{self.DS}")
        self.assertIsNone(self.check(prune=True))

    def test_an_index_for_another_guide_does_not_serve(self):
        self.index(f"NGG_2_{_REF}+{self.DS}", guide=20)
        self.assertIn("a 23-nt guide", self.check(guide=23))
        self.assertIsNone(self.check(guide=21, b=(1, 0)))

    def test_an_index_of_the_other_side_does_not_serve(self):
        self.index(f"NNN_3_{_REF}+{self.DS}", "23bp-NNN-5p 23 -3\n")
        self.assertIsNotNone(self.check())
        self.assertIsNone(self.check(three_prime=False))

    def test_an_index_a_run_holds_the_lock_of_does_not_serve(self):
        self.index(f"NGG_2_{_REF}+{self.DS}")
        os.makedirs(os.path.join(self.root, "genome_library", f"NGG_2_{_REF}+{self.DS}.lock"))
        self.assertIsNotNone(self.check())

    def test_the_vcfs_can_build_it(self):
        _mkfile(os.path.join(self.vdir, "x.chr1.vcf.gz"))
        self.assertIsNone(self.check())

    def test_the_enriched_genome_can_build_it(self):
        os.makedirs(os.path.join(self.root, "Genomes", f"{_REF}+{self.DS}"))
        self.assertIsNone(self.check())

    def test_no_dictionaries_is_left_to_the_check_that_names_them(self):
        shutil.rmtree(os.path.join(self.root, "Dictionaries", f"registry_{self.DS}"))
        self.assertIsNone(self.check())


# --------------------------------------------------------------------------- #
# (1) BULGE-CAP -- web pages_utils.reference_bulge_capacity
# --------------------------------------------------------------------------- #
class TestWebReferenceBulgeCapacity(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="bulgecap_web_")
        self._orig_cwd = pages_utils.current_working_directory
        pages_utils.current_working_directory = self.root

    def tearDown(self):
        pages_utils.current_working_directory = self._orig_cwd
        shutil.rmtree(self.root, ignore_errors=True)

    def test_raw_genome_present_no_ref_index_gives_buildable_ceiling(self):
        """THE BUG (web): raw genome shipped, no reference index -> capacity 2, not 0.
        (index_max_bulges(...,None)=0 previously forced the dropdown/defaults to 0.)"""
        _make_dictless_install(self.root, with_raw_genome=True, with_ref_index=False)
        self.assertEqual(pages_utils.index_max_bulges(_REF, _PAM_VALUE, None), 0,
                         "sanity: no reference index installed -> installed depth 0")
        self.assertEqual(pages_utils.index_max_bulges(_REF, _PAM_VALUE, _DATASET), 2,
                         "sanity: variant index N=3 -> 2 usable bulges")
        self.assertEqual(pages_utils.reference_bulge_capacity(_REF, _PAM_VALUE), 2,
                         "reference capacity must be the buildable ceiling (2)")

    def test_no_raw_genome_no_index_is_zero(self):
        """No raw genome and no reference index -> 0 (index-free only)."""
        _make_dictless_install(self.root, with_raw_genome=False, with_ref_index=False)
        self.assertEqual(pages_utils.reference_bulge_capacity(_REF, _PAM_VALUE), 0)

    def test_dictless_effective_cap_is_two(self):
        """End-to-end cap the dropdown uses: min(reference_bulge_capacity, variant term)
        = min(2, 2) = 2 on the dict-less install -> dropdown offers 0,1,2 and DNA/RNA=2
        survive (the whole point of the fix)."""
        _make_dictless_install(self.root, with_raw_genome=True, with_ref_index=False)
        ref = pages_utils.reference_bulge_capacity(_REF, _PAM_VALUE)
        var = pages_utils.index_max_bulges(_REF, _PAM_VALUE, _DATASET)
        self.assertEqual(min(ref, var), 2)

    def test_a_wider_pamless_index_counts_for_a_3_prime_pam(self):
        """The web never passes --prune-pam, and the search shell prunes by itself when
        only a WIDER all-N index serves (since 2.10.0): it counts for a 3' PAM, as an
        all-N one of the PAM's width does, and never for a 5' one."""
        _mkfile(os.path.join(self.root, "PAMs", _PAM_VALUE + ".txt"), _PAM_LINE)
        _mkfile(os.path.join(self.root, "PAMs", "TTTV-20bp-X.txt"), "TTTV" + "N" * 20 + " -4\n")
        _mkfile(os.path.join(self.root, "genome_library", f"NNNNNNNN_3_{_REF}",
                             "TSTgenome.NNNNNNNN.bin"))
        self.assertEqual(pages_utils.index_max_bulges(_REF, _PAM_VALUE, None), 2)
        self.assertEqual(pages_utils.index_max_bulges(_REF, "TTTV-20bp-X", None), 0)
        _mkfile(os.path.join(self.root, "genome_library", f"NNN_3_{_REF}",
                             "TSTgenome.NNN.bin"))
        self.assertEqual(pages_utils.index_max_bulges(_REF, _PAM_VALUE, None), 2)

    def _index_built_for(self, name, guide):
        idx = os.path.join(self.root, "genome_library", name)
        os.makedirs(idx, exist_ok=True)
        with open(os.path.join(idx, "NRG_chr1_1.bin"), "wb") as fh:
            fh.write(struct.pack("=ii", 7, guide))

    def test_an_index_built_for_a_shorter_guide_offers_fewer_bulges_or_none(self):
        """The form must not offer bulges on the strength of an index the search does not
        take for this PAM file's guide (index_fit)."""
        _mkfile(os.path.join(self.root, "PAMs", "21bp-NRG-X.txt"), "N" * 21 + "NRG 3\n")
        _mkfile(os.path.join(self.root, "PAMs", "23bp-NRG-X.txt"), "N" * 23 + "NRG 3\n")
        _mkfile(os.path.join(self.root, "PAMs", _PAM_VALUE + ".txt"), _PAM_LINE)
        self._index_built_for(f"NRG_3_{_REF}", 20)
        self.assertEqual(pages_utils.index_max_bulges(_REF, _PAM_VALUE, None), 2)
        self.assertEqual(pages_utils.index_max_bulges(_REF, "21bp-NRG-X", None), 1)
        self.assertEqual(pages_utils.index_max_bulges(_REF, "23bp-NRG-X", None), 0)

    def test_two_pam_files_of_one_motif_read_differently(self):
        """20bp- and 23bp-TTTV-Cas12a read the same in the dropdown, and the first was
        taken for both; a label alone in its motif stays as it was."""
        _mkfile(os.path.join(self.root, "PAMs", "20bp-TTTV-Cas12a.txt"), "TTTV" + "N" * 20 + " -4\n")
        _mkfile(os.path.join(self.root, "PAMs", "23bp-TTTV-Cas12a.txt"), "TTTV" + "N" * 23 + " -4\n")
        _mkfile(os.path.join(self.root, "PAMs", _PAM_VALUE + ".txt"), _PAM_LINE)
        labels = {p["value"]: p["label"] for p in pages_utils.get_available_PAM()}
        self.assertEqual(labels["20bp-TTTV-Cas12a"], "Cas12a · TTTV (20 nt)")
        self.assertEqual(labels["23bp-TTTV-Cas12a"], "Cas12a · TTTV (23 nt)")
        self.assertEqual(labels[_PAM_VALUE], pages_utils.friendly_pam_label(_PAM_VALUE))

    def test_a_dedicated_variant_index_offers_the_pam_files_it_fits(self):
        """The form lists a PAM file of the motif of a panel's index only where the index
        stores enough for its guide: "the index length matches that PAM by construction"
        does not hold, as the name carries no guide length."""
        _mkfile(os.path.join(self.root, "PAMs", "20bp-TTTV-Cas12a.txt"), "TTTV" + "N" * 20 + " -4\n")
        _mkfile(os.path.join(self.root, "PAMs", "23bp-TTTV-Cas12a.txt"), "TTTV" + "N" * 23 + " -4\n")
        _mkfile(os.path.join(self.root, "PAMs", _PAM_VALUE + ".txt"), _PAM_LINE)
        self._index_built_for(f"TTTV_2_{_REF}+{_VCF}", 20)
        values = [p["value"] for p in pages_utils.get_pam_options(_REF, _DATASET)]
        self.assertEqual(values, ["20bp-TTTV-Cas12a"])


# --------------------------------------------------------------------------- #
# (2) DEFAULTS -- static literals in main_page.index_page survive (source check)
# --------------------------------------------------------------------------- #
class TestDictlessDefaults(unittest.TestCase):
    """The intended form defaults are mismatches=6, DNA bulge=2, RNA bulge=2,
    max-total-edits=4. These are static literals in pages/main_page.index_page; assert
    they are present as-shipped (no Dash import needed -- a targeted source scan)."""

    def setUp(self):
        here = os.path.dirname(os.path.abspath(__file__))
        with open(os.path.join(os.path.dirname(here), "pages", "main_page.py")) as fh:
            self.src = fh.read()

    def _dropdown_value(self, comp_id):
        """The `value=<int>` literal of the dcc.Dropdown whose id is `comp_id`."""
        import re
        # find `id="<comp_id>"` then walk back to the nearest `value=<int>` in the block
        m = re.search(rf'value=(\d+),[^)]*?id="{comp_id}"', self.src, re.S)
        self.assertIsNotNone(m, f"could not locate value=... id={comp_id} block")
        return int(m.group(1))

    def test_mismatch_default_is_4(self):
        self.assertEqual(self._dropdown_value("mms"), 4)

    def test_dna_bulge_default_is_1(self):
        self.assertEqual(self._dropdown_value("dna"), 1)

    def test_rna_bulge_default_is_1(self):
        self.assertEqual(self._dropdown_value("rna"), 1)

    def test_max_edits_slider_default_is_6(self):
        import re
        m = re.search(r'id="max-edits-slider".*?value=(\d+)', self.src, re.S)
        self.assertIsNotNone(m, "could not locate the max-edits-slider value")
        self.assertEqual(int(m.group(1)), 6)

    def test_simple_mode_bulge_cap_is_one(self):
        """Simple mode (Advanced closed) fixes the per-type bulge cap at 1, keeping the
        default path in the single-bulge domain."""
        self.assertIn("_SIMPLE_BULGE_CAP = 1", self.src)

    def test_cli_max_total_edits_default_is_6(self):
        """CLI parity: complete-search --max-total-edits default is 6 (4mm + 1 DNA + 1 RNA)."""
        here = os.path.dirname(os.path.abspath(__file__))
        with open(os.path.join(os.path.dirname(here), "crisprme.py")) as fh:
            csrc = fh.read()
        self.assertRegex(csrc, r"max_total_edits\s*=\s*6",
                         "crisprme.py complete-search default max_total_edits must be 6")
        # and the CLI bulge derivation is capped at a single bulge of each type: the default
        # budget, DEFAULT_BULGES, which assembly-search takes too
        self.assertRegex(csrc, r"_SIMPLE_BULGE_CAP\s*=\s*DEFAULT_BULGES\b")
        self.assertRegex(csrc, r"(?m)^DEFAULT_BULGES\s*=\s*1\b")


class TestPruningNotePersisted(unittest.TestCase):
    """The --max-total-edits prune WARN is persisted into Params.txt so it reaches
    .Params.txt -> report.zip (the parent-stdout WARN is NOT captured into the run
    log: log_verbose.txt only redirects the child job)."""

    def setUp(self):
        here = os.path.dirname(os.path.abspath(__file__))
        with open(os.path.join(os.path.dirname(here), "crisprme.py")) as fh:
            self.csrc = fh.read()

    def test_pruning_note_written_to_params(self):
        self.assertIn("Pruning_note", self.csrc,
                      "crisprme.py must persist a Pruning_note key into Params.txt")

    def test_pruning_note_guarded_by_prune_condition(self):
        # guarded by the SAME condition as the stdout WARN -> the guard string
        # occurs at least twice (the WARN and the Params write), so the note is
        # written only when a prune actually happened.
        self.assertGreaterEqual(
            self.csrc.count("if 0 <= max_total_edits < mm + bDNA + bRNA:"), 2,
            "Pruning_note write must be guarded by the same prune condition as the WARN")

    def test_pruning_note_roundtrips_through_report_reader(self):
        # behavioral: generate_report._read_kv_sidecar (the exact reader
        # build_summary_meta uses) parses the persisted kv line back out.
        try:
            here = os.path.dirname(os.path.abspath(__file__))
            if here not in sys.path:
                sys.path.insert(0, here)
            import generate_report
        except Exception as exc:  # heavy deps (pandas/matplotlib) may be absent
            self.skipTest("generate_report import unavailable: %s" % exc)
        d = tempfile.mkdtemp(prefix="prunenote_")
        try:
            msg = ("--max-total-edits 4 is below the requested 6mm + 2 DNA + 2 RNA "
                   "bulges = 10 total edits; alignments needing more than 4 COMBINED "
                   "edits were PRUNED.")
            with open(os.path.join(d, ".Params.txt"), "w") as fh:
                fh.write("Max_total_edits\t4\nPruning_note\t" + msg + "\n")
            kv = generate_report._read_kv_sidecar(os.path.join(d, ".Params.txt"))
            self.assertEqual(kv.get("Pruning_note"), msg)
            self.assertIn("PRUNED", kv["Pruning_note"])
        finally:
            shutil.rmtree(d, ignore_errors=True)


# --------------------------------------------------------------------------- #
# (3) 0-BULGE INDEL ROUTING -- exercise pool_search_indels.search_indels directly.
#
# The script parses sys.argv at module top, then defines search_indels, then runs a
# multiprocessing Pool. We exec ONLY the part up to the Pool (identical truncate-and-exec
# pattern as _load_crisprme) with a controlled argv and os.system monkeypatched to record
# the command -- so the routing decision is tested deterministically, with no Pool (which
# under macOS `spawn` would re-import this test module) and no real crispritz.
# --------------------------------------------------------------------------- #
def _load_pool_search_indels(argv, os_system_sink):
    """Exec pool_search_indels.py's DEFS + globals (argv-driven) but NOT the Pool block.
    Returns the module namespace with search_indels bound; os.system is patched to append
    each command to `os_system_sink` (so the routed crispritz command is captured)."""
    here = os.path.dirname(os.path.abspath(__file__))
    script = os.path.join(here, "pool_search_indels.py")
    with open(script) as fh:
        src = fh.read()
    # THE WHOLE MODULE, which is now safe to exec: the executable body lives behind
    # __main__ and nothing opens a Pool at import. This used to cut the source at
    # "\nchrs = _dataset_chroms(" and exec the prefix, relying on the argv-driven
    # globals running at import time -- the very shape that fork-bombed under spawn.
    # That cut was commented "loud if the script's shape changes", and it was: it is
    # how the restructuring announced itself. Seeding through the module's own
    # _init_worker is also closer to what a real worker does.
    ns = {"__name__": "pool_search_indels_under_test", "__file__": script}
    real_argv = sys.argv
    sys.argv = list(argv)
    try:
        exec(compile(src, script, "exec"), ns)
        ns["_init_worker"](ns["worker_config"](list(argv)))
    finally:
        sys.argv = real_argv

    def _fake_system(cmd):
        os_system_sink.append(cmd)
        return 0

    ns["os"].system = _fake_system
    return ns


class TestIndelZeroBulgeRouting(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="indel_route_")
        self.out = os.path.join(self.root, "out")
        os.makedirs(self.out, exist_ok=True)
        self.guide = os.path.join(self.root, "guides.txt")
        _mkfile(self.guide, "N" * 20 + "\n")
        self.pam = os.path.join(self.root, "pam.txt")
        _mkfile(self.pam, _PAM_LINE)

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def _argv(self, bDNA, bRNA):
        #  1 ref_folder 2 vcf_dir 3 vcf_name 4 guide 5 pam 6 bMax 7 mm 8 bDNA 9 bRNA
        #  10 output_folder 11 true_pam 12 cwd 13 threads 14 max_edits
        return [
            "pool_search_indels.py",
            os.path.join(self.root, "Genomes", _REF),   # ref_folder -> ref_name hg38
            "_", _VCF, self.guide, self.pam,
            "3",                                          # bMax == idx_n
            "6", str(bDNA), str(bRNA),
            self.out,
            _MOTIF,                                       # true_pam == idx_pam
            self.root + "/",                              # current_working_directory
            "1", "4",
        ]

    def _search(self, bDNA, bRNA, chrom="chr22"):
        sink = []
        ns = _load_pool_search_indels(self._argv(bDNA, bRNA), sink)
        ns["search_indels"](chrom)
        self.assertEqual(len(sink), 1, f"expected exactly one crispritz call, got {sink}")
        return sink[0]

    def test_zero_bulge_uses_indexed_genome_when_only_indexed_shipped(self):
        """THE FIX: batteries/dict-less layout ships ONLY the indexed _INDELS genome. A
        0-bulge indel search must route through it with -index (not the absent raw
        Genomes/<ref>+<vcf>_INDELS/), so the per-chrom targets file is produced and the
        combined merge (tail/head/rm/sed) never hits a missing file."""
        _mkfile(os.path.join(self.root, "genome_library", _VARIANT_INDELS,
                             f"{_MOTIF}_3_fakechr22", "TSTgenome.NRG.bin"))
        cmd = self._search("0", "0")
        self.assertIn("genome_library", cmd,
                      f"0-bulge indel search must use the INDEXED genome: {cmd}")
        self.assertIn(_VARIANT_INDELS, cmd)
        self.assertIn(f"{_MOTIF}_3_fakechr22", cmd)
        self.assertIn("-index", cmd, "indexed search must pass -index for 0 bulges")
        self.assertNotIn("/Genomes/", cmd,
                         "0-bulge search must NOT touch the raw Genomes/<ref>+<vcf>_INDELS/")

    def test_bulge_search_still_uses_indexed_genome(self):
        """A >0-bulge indel search likewise uses the indexed genome with -index (unchanged
        behavior, now guarded by isdir checks)."""
        _mkfile(os.path.join(self.root, "genome_library", _VARIANT_INDELS,
                             f"{_MOTIF}_3_fakechr22", "TSTgenome.NRG.bin"))
        cmd = self._search("2", "2")
        self.assertIn("genome_library", cmd)
        self.assertIn(_VARIANT_INDELS, cmd)
        self.assertIn("-index", cmd)
        self.assertIn("-bDNA 2", cmd)
        self.assertIn("-bRNA 2", cmd)

    def test_raw_only_fallback_used_when_no_indexed_genome(self):
        """Fallback: a non-batteries install with ONLY the raw fake-indel genome (no
        indexed one) runs a 0-bulge search against the raw genome (brute-force, no
        -index)."""
        _mkfile(os.path.join(self.root, "Genomes", f"{_REF}+{_VCF}_INDELS",
                             f"fake_{_VCF}_chr22", "fakechr22.fa"), ">f\nA\n")
        cmd = self._search("0", "0")
        self.assertIn(f"{_REF}+{_VCF}_INDELS", cmd)
        self.assertIn("/Genomes/", cmd, "raw fallback must search under Genomes/")
        self.assertNotIn("-index", cmd, "raw fallback must NOT pass -index")

    def test_indexed_preferred_even_when_raw_also_present(self):
        """When BOTH the indexed and the raw indel genome exist, the indexed one is
        preferred (it always serves any bulge depth)."""
        _mkfile(os.path.join(self.root, "genome_library", _VARIANT_INDELS,
                             f"{_MOTIF}_3_fakechr22", "TSTgenome.NRG.bin"))
        _mkfile(os.path.join(self.root, "Genomes", f"{_REF}+{_VCF}_INDELS",
                             f"fake_{_VCF}_chr22", "fakechr22.fa"), ">f\nA\n")
        cmd = self._search("0", "0")
        self.assertIn("genome_library", cmd)
        self.assertIn("-index", cmd)

    def test_missing_both_genomes_still_targets_indexed_path(self):
        """(safety) if neither genome dir exists (should not happen -- the shell guarantees
        the indexed one or errors out first), the routing still targets the indexed -index
        path so the failure is a clear crispritz error, not a raw-genome brute-force on a
        path that also does not exist."""
        cmd = self._search("0", "0")
        self.assertIn("genome_library", cmd)
        self.assertIn("-index", cmd)



# --------------------------------------------------------------------------- #
# A working folder the run cannot write to (skip audit D10)
# --------------------------------------------------------------------------- #
class TestUnwritableWorkingFolder(unittest.TestCase):
    """complete-search, assembly-search and build-index-only ended in a raw OSError traceback
    when a folder of the working directory, or the output folder, could not be created (a
    read-only mount, no write permission); now one line says so and what to do. (crisprme.py
    with no arguments makes no folder: test_complete_search_flags.TestTheHelpMakesNoFolder.)"""

    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="unwritable_")
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        self._orig_cwd = crisprme.current_working_directory
        crisprme.current_working_directory = self.root + "/"
        self.addCleanup(setattr, crisprme, "current_working_directory", self._orig_cwd)
        self._orig_makedirs = crisprme.os.makedirs

        def refuse(path, *args, **kwargs):
            raise OSError(30, "Read-only file system", path)

        crisprme.os.makedirs = refuse
        self.addCleanup(setattr, crisprme.os, "makedirs", self._orig_makedirs)

    def stops(self, call):
        err = io.StringIO()
        with contextlib.redirect_stderr(err), self.assertRaises(SystemExit) as stop:
            call()
        self.assertEqual(stop.exception.code, 1)
        return err.getvalue()

    def test_a_folder_of_the_tree_that_cannot_be_made_stops_in_one_line(self):
        said = self.stops(crisprme.check_crisprme_dirtree)
        self.assertEqual(said, f"Error: cannot create {self.root}/Genomes: Read-only file "
                               "system. Run CRISPRme from a working folder you can write to.\n")

    def test_the_output_folder_too(self):
        said = self.stops(lambda: crisprme._check_output(["--output", "job"]))
        self.assertEqual(said, f"Error: cannot create {self.root}/Results/job: Read-only file "
                               "system. Run CRISPRme from a working folder you can write to.\n")

    def test_a_tree_in_place_needs_nothing_made(self):
        # the read-only use that works: every folder there, an --output elsewhere
        for d in crisprme.CRISPRMEDIRS:
            self._orig_makedirs(os.path.join(self.root, d))
        crisprme.check_crisprme_dirtree()

if __name__ == "__main__":
    unittest.main()
