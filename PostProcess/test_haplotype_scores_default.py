#!/usr/bin/env python3
"""The per-haplotype scored companion is written for EVERY run.

WHY IT IS A DEFAULT. A run already produced two per-site views and one per-haplotype
view, and none of them answers "every ALT haplotype, with a score and a reason where
there is none":

  * ``integrated_results.tsv`` keeps ONE representative per site per axis -- the
    highest-scoring haplotype -- so every other real haplotype at that site is
    collapsed out.
  * ``observed_haplotypes.tsv`` expands a site into its haplotypes, but only where it
    carries >= 2 of them AND it is among the report's top-1000. Measured on a real
    4/1/1 SpCas9 NRR run over HGDP+1kGP: 980 haplotypes over **200** sites, where the
    scored companion covers **130,034**.

So the file existed but a user had to know to run a script for it. Now the pipeline
writes it, and the report bundles a top-1000-SCOPED copy (``generate_report``).

WHY THE FULL ONE IS NOT BUNDLED. On that run it is 627 MB, against a 4.4 MB report.
Bundling it would make the shareable artifact unshareable, so it goes beside the
results and the report carries the scoped copy.

These tests read the pipeline script rather than running it: the step is a few lines of
shell inside a job that needs an index, a genome and hours, and what can go wrong with
it is its SHAPE -- that a failure aborts a finished run, that a partial file is left
where a complete one is assumed, that it cannot be turned off on a small machine.
"""

from __future__ import print_function

import io
import os
import re
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PIPELINE = os.path.join(HERE, "submit_job_automated_new_multiple_vcfs.sh")


def _step():
    """The STEP 8a2 block, or "" if it is gone."""
    text = io.open(PIPELINE, encoding="utf-8").read()
    m = re.search(r"# STEP 8a2 - (.*?)# END STEP 8a2", text, re.S)
    return m.group(0) if m else ""


class TheStepExists(unittest.TestCase):
    def test_the_pipeline_has_it(self):
        self.assertTrue(_step(), "STEP 8a2 is not in the pipeline any more")

    def test_it_runs_the_scored_companion_script(self):
        self.assertIn("haplotype_scores.py", _step())

    def test_it_writes_beside_the_results_not_into_the_report(self):
        """627 MB against a 4.4 MB report: bundling it would make the shareable
        artifact unshareable. The report bundles the top-1000-scoped copy instead."""
        step = _step()
        self.assertIn("${output_folder}", step)
        self.assertNotIn("staging", step)


class ItNeverCostsAFinishedRun(unittest.TestCase):
    """The posture every supplementary artifact here has: a search that took hours and
    produced its canonical outputs must not be failed by a companion."""

    def test_it_does_not_exit_on_failure(self):
        self.assertNotIn("exit 1", _step())

    def test_a_failure_is_said_out_loud(self):
        step = _step()
        self.assertIn("WARNING", step)
        self.assertIn("FAILED (non-fatal)", step)

    def test_a_partial_file_is_removed(self):
        """Half a companion is worse than none: the next tool reads it as complete."""
        self.assertRegex(_step(), r"rm -f\s+\"\$\{hs_out\}\"")

    def test_the_not_found_note_never_goes_to_stderr(self):
        """A note is not a failure. The read-only smoke test asserts the job's stderr
        is EMPTY, and an image built before this companion existed has no
        scripts/haplotype_scores.py -- so an informational line on stderr failed a run
        that did nothing wrong. stderr stays for things that actually went wrong."""
        step = _step()
        note = [ln for ln in step.splitlines() if "not found" in ln and "printf" in ln]
        self.assertTrue(note, step)
        self.assertNotIn(">&2", note[0])
        self.assertIn("report.log", step)

    def test_it_checks_the_script_is_there_before_calling_it(self):
        """scripts/ ships beside PostProcess/ in every install, but an assumption that
        fails lands as a bare traceback in report.log on EVERY run."""
        step = _step()
        self.assertIn('[ -f "${hs_script}" ]', step)
        self.assertIn('[ ! -f "${hs_script}" ]', step)


class ItCanBeTurnedOff(unittest.TestCase):
    """1.9 GB peak and ~2 minutes for one guide on a genome-wide 4/1/1 run. Reasonable
    by default, not reasonable everywhere, so it has an off switch -- and the switch is
    opt-OUT, because a user who does not know the file exists is exactly who needs it."""

    def test_the_skip_variable_is_honoured(self):
        self.assertIn("CRISPRME_SKIP_HAPLOTYPE_SCORES", _step())

    def test_the_default_is_on(self):
        self.assertIn('${CRISPRME_SKIP_HAPLOTYPE_SCORES:-0}" != "1"', _step())


class TheReportCarriesTheScopedCopy(unittest.TestCase):
    def test_generate_report_names_it(self):
        src = io.open(os.path.join(HERE, "generate_report.py"), encoding="utf-8").read()
        self.assertIn("haplotype_scores_top1000.tsv", src)

    def test_the_two_are_different_files(self):
        """The bundled one is scoped to the sites the report shows; the one beside the
        results is the whole run. Giving them the same name would make a reader think
        the small one is the whole thing."""
        src = io.open(os.path.join(HERE, "generate_report.py"), encoding="utf-8").read()
        self.assertIn("haplotype_scores_top1000.tsv", src)
        self.assertNotIn('"haplotype_scores.tsv"', src)


if __name__ == "__main__":
    unittest.main(verbosity=2)
