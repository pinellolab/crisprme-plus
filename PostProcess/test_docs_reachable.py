"""Every document that ships must be reachable from something that ships.

docs/OLIGO_POOL_VIGNETTE.md -- the one page that walks the whole stand-in-assay chain,
search to orderable pool -- was linked from NOTHING for its entire life. `git ls-files |
xargs grep -l` found only the file itself. The tooling it documents was likewise absent
from the README and from the docs site: "oligo_library" appeared 0 times in each. The
code was tested and worked; a stranger simply could not find any of it.

A document nobody can reach is indistinguishable from one that does not exist, and the
cost is invisible -- nothing fails, nothing warns, the page just never gets read. So this
is a test rather than a habit.
"""
import os
import re
import subprocess
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Reached by other means, or deliberately not reached at all. Every entry needs a reason:
# the point of the list is that adding to it is a decision, not a shrug.
ALLOWED_ORPHANS = {
    # Pushed to Hugging Face, where each IS the repo's landing page. Unlinked here on
    # purpose -- the copy that matters is the one on the Hub.
    "docs/hf/README.md",
    "docs/hf/crisprme-data_README.md",
    "docs/hf/crisprme_plus_indices_README.md",
    "docs/hf/crisprme-data-general-index_README.md",
    # Historical, each carrying its own banner saying so. Kept for provenance; a reader
    # should NOT arrive at them from the current docs, which is why they stay unlinked.
    "docs/GW_COOC_SUMMARY_2.5.1.md",
    "docs/TESTING_2.5.2.md",
    "docs/VERSION_GRID_2.5.x.md",
    # A design plan whose own header records that it was implemented in 2.10.0; the
    # shipped behaviour is documented in METHODS, and this is the record of the decision.
    "docs/DESIGN_chimera_aware_prioritization_2.8.0.md",
    # Internal working notes, not user documentation.
    "docs/analyses/coverage_hunt_followups.md",
    "docs/analyses/phasing_importance.md",
}


def tracked():
    out = subprocess.run(["git", "ls-files"], cwd=REPO, capture_output=True, text=True)
    return [p for p in out.stdout.split("\n") if p]


class EveryShippedDocIsReachable(unittest.TestCase):

    def test_no_doc_under_docs_is_an_orphan(self):
        files = tracked()
        docs = [p for p in files if p.startswith("docs/") and p.endswith(".md")]
        self.assertTrue(docs, "no docs found -- the scan itself is broken")
        bodies = {}
        for p in files:
            if p.endswith((".md", ".html", ".py", ".sh", ".yml", ".yaml", ".conf")):
                try:
                    bodies[p] = open(os.path.join(REPO, p), encoding="utf-8",
                                     errors="replace").read()
                except OSError:
                    pass
        orphans = []
        for d in docs:
            if d in ALLOWED_ORPHANS:
                continue
            name = os.path.basename(d)
            if any(name in text for other, text in bodies.items() if other != d):
                continue
            orphans.append(d)
        self.assertEqual(sorted(orphans), [],
                         "shipped but reachable from nothing -- link them or add them to "
                         "ALLOWED_ORPHANS with a reason: %s" % sorted(orphans))

    def test_the_assay_chain_is_named_where_a_user_starts(self):
        """README and the docs site are the two front doors. The pool builder and its
        auditor were absent from both while fully implemented and tested."""
        for front in ("README.md", "docs/index.html"):
            text = open(os.path.join(REPO, front), encoding="utf-8").read()
            with self.subTest(front=front):
                self.assertIn("OLIGO_POOL_VIGNETTE", text,
                              "%s does not link the oligo-pool vignette" % front)
        readme = open(os.path.join(REPO, "README.md"), encoding="utf-8").read()
        for tool in ("oligo_library.py", "oligo_library_check.py"):
            self.assertIn(tool, readme, "README never names %s" % tool)

    def test_the_scan_reads_what_it_claims_to(self):
        """Guard the guard: if the file list comes back empty it proves nothing."""
        files = tracked()
        self.assertGreater(len(files), 100, "git ls-files returned almost nothing")
        self.assertIn("docs/OLIGO_POOL_VIGNETTE.md", files)


if __name__ == "__main__":
    unittest.main(verbosity=2)
