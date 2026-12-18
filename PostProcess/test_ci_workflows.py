#!/usr/bin/env python3
"""What the CI workflows and the documented self-test run, read from their files.

A job that is cancelled before its end, never starts on the change at hand, or skips
what it is there to test, passes for nothing, and the release rule is all-green CI.

Read as text: the CI env has no YAML parser (and YAML 1.1 reads the `on` key as true).
"""
import ast
import json
import os
import re
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
WORKFLOWS = REPO / ".github" / "workflows"


def read(path):
    return Path(path).read_text(encoding="utf-8")


def workflow(name):
    return read(WORKFLOWS / name)


def pull_request_paths(name):
    """The `on: pull_request: paths:` entries of a workflow."""
    lines = workflow(name).splitlines()
    i = lines.index("    paths:", lines.index("  pull_request:", lines.index("on:")))
    paths = []
    for line in lines[i + 1:]:
        entry = line.strip()
        if not entry or entry.startswith("#"):
            continue
        if not entry.startswith("- "):
            break
        paths.append(entry[2:].strip("\"'"))
    return paths


def listed(path, patterns):
    """Whether a path filter matches `path` as GitHub matches it: * stops at a slash, ** does
    not, and **/ may match nothing (fnmatch's * crosses slashes). The filters here use no
    other wildcard."""
    for pattern in patterns:
        rx = "".join({"**/": "(?:.*/)?", "**": ".*", "*": "[^/]*"}.get(part, re.escape(part))
                     for part in re.split(r"(\*\*/|\*\*|\*)", pattern))
        if re.fullmatch(rx, path):
            return True
    return False


def function_based_modules():
    """The test modules whose tests are plain functions run by their own __main__."""
    found = []
    for path in sorted((REPO / "PostProcess").glob("test_*.py")):
        body = ast.parse(read(path)).body
        if any(isinstance(n, ast.FunctionDef) and n.name.startswith("test_") for n in body):
            found.append(path.stem)
    return found


def uncommented(text):
    """``text`` without its comment lines: what a comment names, no job runs (unit-tests.yml's
    paths comment names a dozen test modules)."""
    return "\n".join(ln for ln in text.splitlines() if not ln.lstrip().startswith("#"))


def skipped_tests(case):
    """The names of the tests of TestCase ``case`` that skip, run here, and how many it has:
    a skip of the class, of a method, or one a test asks for as it runs."""
    result = unittest.TestResult()
    unittest.defaultTestLoader.loadTestsFromTestCase(case).run(result)
    return [test.id().rsplit(".", 1)[-1] for test, _why in result.skipped], result.testsRun


@unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
class APullRequestBuildsOneEngine(unittest.TestCase):
    """Before CRISPRitz's tag exists, the image builds of a pull request's CI pass the commit of
    the CRISPRitz branch the release is tested with (docs/RELEASE_CHECKLIST.md, "The engine pin
    of a pull request's CI goes"): docker-multiarch.yml and web-e2e.yml each pass
    `crispritz_ref=<commit>`, under a comment `(remove at release)`, and the CHANGELOG's pin
    entry names that commit. Re-pinned in one workflow and not in the other, the two jobs would
    test two engines; once the tag is pushed both lines go, and every build reads the
    Dockerfile's `ARG crispritz_ref`."""

    PIN = re.compile(r"crispritz_ref=([0-9a-f]+)\b")

    def pins(self):
        return {name: self.PIN.findall(uncommented(workflow(name)))
                for name in ("docker-multiarch.yml", "web-e2e.yml")}

    def test_the_two_workflows_pass_one_commit_or_none(self):
        pins = self.pins()
        found = {sha for shas in pins.values() for sha in shas}
        if not found:
            return   # released: every build reads the Dockerfile's tag
        self.assertEqual(len(found), 1, pins)
        sha = found.pop()
        self.assertRegex(sha, r"^[0-9a-f]{40}$")
        for name, shas in pins.items():
            self.assertEqual(shas, [sha], name)
            lines = workflow(name).splitlines()
            at = next(i for i, ln in enumerate(lines) if "crispritz_ref=" + sha in ln)
            self.assertIn("(remove at release)", lines[at - 1], name)

    def test_the_changelog_names_the_commit(self):
        # by the CRISPRitz branch and the commit: a pull request's head moves with the branch's
        # later commits (CRISPRitz's commits after 4ded5e6 change none of its engine: its docs,
        # and one CI job's runner), the pin does not
        found = {sha for shas in self.pins().values() for sha in shas}
        changelog = read(REPO / "CHANGELOG.md")
        for sha in found:
            self.assertRegex(changelog, r"CRISPRitz feat/\d+\.\d+\.\d+ commit %s\b" % sha[:7])


@unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
class TheUnitTestsJobHasTheTimeToFinish(unittest.TestCase):
    """Its limit was 10 minutes. The hosted job took 523 s of those 600 at aa9c54b, and
    side by side under one load the steps of the trial integration of the fixes after it
    took 413 s against 334 s, which predicts about 640 s: the job would be cancelled, and
    a tag needs it green. Raised to 20 minutes then, it was cancelled at those 20 minutes on
    2.10.0's ca74f63 (pull request #110, run 43439883388), in its second-last step, with no
    step failed: its steps take more than 20 minutes on the hosted runner now, and the limit
    is 45."""

    def test_its_limit_is_at_least_forty_five_minutes(self):
        limit = re.search(r"^\s*timeout-minutes:\s*(\d+)\s*$", workflow("unit-tests.yml"), re.M)
        self.assertGreaterEqual(int(limit.group(1)), 45)


@unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
class TheUnitTestsRunWithGNUAndWithUutilsCoreutils(unittest.TestCase):
    """GitHub's ubuntu-latest became ubuntu-26.04 in November 2026, whose coreutils are uutils'
    (rust-coreutils 0.10.0), and 2.10.0's pull request #110 failed there (run 43614988938): the
    search joined its three lists with pr -m -t -J, and uutils' pr fused them with no tab and
    padded the table with blank lines. The search joins them with paste now. The job runs on
    ubuntu-24.04 (GNU coreutils) and on ubuntu-26.04 (uutils), each to its end whatever the
    other gives, and each runs the tests that run the search's own join and sort lines."""

    def test_its_matrix_is_both_images(self):
        text = workflow("unit-tests.yml")
        self.assertRegex(text, r"(?m)^    runs-on: \$\{\{ matrix\.os \}\}\s*$")
        images = re.search(r"(?m)^        os: \[([^\]]*)\]\s*$", text)
        self.assertEqual([x.strip() for x in images.group(1).split(",")],
                         ["ubuntu-24.04", "ubuntu-26.04"])
        self.assertRegex(text, r"(?m)^      fail-fast: false\s*$")

    def test_each_runs_the_search_s_join_and_sort_lines(self):
        steps = uncommented(workflow("unit-tests.yml"))
        for module in ("test_merged_lists_join", "test_merge_sites_only_rows",
                       "test_reference_rows_once"):
            with self.subTest(module=module):
                self.assertRegex(steps, r"python -m unittest %s -v" % module)

    def test_its_log_says_whose_coreutils_each_image_has(self):
        # the ubuntu-26.04 lane tests uutils only while that image's coreutils are uutils'
        # (0.10.0 in November 2026): a runner image whose coreutils changed shows in the log
        steps = uncommented(workflow("unit-tests.yml"))
        self.assertIn('run: for tool in pr paste sort; do "$tool" --version | head -n 1; done',
                      steps)
        self.assertLess(steps.index('"$tool" --version'),
                        steps.index("python -m unittest test_merged_lists_join -v"))


@unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
class APullRequestToWhatAJobReadsStartsIt(unittest.TestCase):
    """A pull request starts a workflow only for the paths it lists. web-e2e.yml did not list
    PostProcess/, though it runs test_web_* and test_results_* from there, on code the pages
    import. unit-tests.yml listed two pages/ files, though its tests read main_page.py and
    the whole folder, and missed scripts/, test/benchmark/ and the docs its tests scan. The
    release PR touches everything, so this bit later PRs: green with the job never started.
    A replay of both workflows' steps, logging each file read, found more: the report tests
    read assets/ and test/data/samplesIDs/, test_complete_search_flags reads every script in
    the repository, seq_script/ and the paper's included, for a complete-search caller, and
    the web pages import seq_script/ and download_hprc_assembly.py. Replayed again once
    test_install_from_source read the release skill in .claude/, the skill was the one file
    read that no filter matched: a pull request to it alone started nothing."""

    # read in that replay, by a test the workflow runs, and matched by none of its filters before
    SEEN = {"unit-tests.yml": ("assets/crisprme-logo.svg", "assets/crisprme_bg_report.jpg",
                               "test/data/samplesIDs/samplesIDs.1000G.txt", "environment.yml",
                               "seq_script/merge_panels/build_combined_panel.sh",
                               "download_hprc_assembly.py", "plot_generation_paper/plot_generation.sh",
                               "paper/reproducibility/variant-datasets/hg38_AoU/csv_to_vcf.py",
                               ".claude/skills/release-crisprme/SKILL.md"),
            "web-e2e.yml": ("seq_script/convert_pam.py", "seq_script/extract_seq.py",
                            "download_hprc_assembly.py", "PAMs/20bp-NRG-SpCas9.txt")}

    def test_web_e2e_runs_on_postprocess(self):
        self.assertIn("PostProcess/**", pull_request_paths("web-e2e.yml"))

    def test_unit_tests_runs_on_what_its_tests_read(self):
        paths = pull_request_paths("unit-tests.yml")
        for path in ("pages/**", "scripts/**", "docs/**", "README.md", "METHODS.md",
                     "test/benchmark/**", "PAMs/**", "CHANGELOG.md", "changelog/**",
                     ".github/workflows/**", "assets/**", "test/data/**", "**.py", "**.sh",
                     "**.yml", "**.yaml", "install/**", "Dockerfile", ".claude/**"):
            with self.subTest(path=path):
                self.assertIn(path, paths)

    def test_the_two_pages_entries_it_replaces_are_gone(self):
        paths = pull_request_paths("unit-tests.yml")
        self.assertNotIn("pages/history_page.py", paths)
        self.assertNotIn("pages/settings_page.py", paths)

    def test_the_match_is_githubs(self):
        # with fnmatch's, "*.py" would pass for a script in a folder
        self.assertTrue(listed("seq_script/merge_panels/hprc_build.sh", ["**.sh"]))
        self.assertFalse(listed("seq_script/convert_pam.py", ["*.py"]))
        self.assertTrue(listed("docs/hf/card.md", ["docs/**"]))
        self.assertFalse(listed("docs/hf/card.md", ["docs/*"]))
        self.assertFalse(listed("READMEXmd", ["README.md"]))
        self.assertTrue(listed("README.md", ["**/README.md"]))

    def test_a_path_this_module_reads_is_listed_for_it(self):
        # this module reads them, so it must run on a change to any
        paths = pull_request_paths("unit-tests.yml")
        for read in ("docs/RELEASE_CHECKLIST.md", "README.md", "docs/DOCKER_QUICKSTART.md",
                     "install_from_source.sh", "test/benchmark/benchmarks.json",
                     ".github/workflows/web-e2e.yml", "crisprme.py", "PostProcess/validate.py"):
            with self.subTest(path=read):
                self.assertTrue(listed(read, paths))

    def test_a_file_its_steps_were_seen_to_read_is_listed(self):
        for name, files in self.SEEN.items():
            paths = pull_request_paths(name)
            for read in files:
                with self.subTest(workflow=name, path=read):
                    self.assertTrue(listed(read, paths))

    def test_every_file_the_flag_gate_scans_is_listed(self):
        # a pull request adding a complete-search call with a dead flag anywhere must start it
        import test_complete_search_flags as flag_gate
        paths = pull_request_paths("unit-tests.yml")
        scanned = [os.path.relpath(p, flag_gate.REPO) for p in flag_gate.scanned_files()]
        self.assertIn("PostProcess/complete_test.py", scanned)
        self.assertEqual([p for p in scanned if not listed(p, paths)], [])

    def test_unit_tests_runs_the_scans_whose_reads_web_e2e_does_not_list(self):
        # web-e2e's in-image step runs test_complete_search_flags too, and a replay of it read
        # 69 files no web-e2e filter matches, the README, METHODS, docs/ and scripts, all
        # through these scans. A change to one does not start web-e2e, so unit-tests, which
        # lists them, must run the scans, not skip them, or no job would check the change
        import test_complete_search_flags as flag_gate
        steps = uncommented(workflow("unit-tests.yml"))
        self.assertRegex(steps, r"python -m unittest (?:[\w.]+\s+)*?test_complete_search_flags(?![\w.])")
        # each scan run here: a skip of one of its methods went unseen, as only a skip of
        # the class was looked at (R6B cigate F1)
        for scan in ("TestCallersUseAcceptedFlags", "TestDocumentedCommandsPassTheFlagChecks",
                     "TestNoDocumentedCommandIsABareCrisprme"):
            with self.subTest(scan=scan):
                skipped, tests = skipped_tests(getattr(flag_gate, scan))
                self.assertGreater(tests, 0)
                self.assertEqual(skipped, [])

    def test_a_skip_of_one_method_is_seen(self):
        class Scan(unittest.TestCase):
            def test_runs(self):
                pass

            @unittest.skipUnless(False, "a dependency missing")
            def test_skipped(self):
                pass

            def test_skips_as_it_runs(self):
                self.skipTest("nothing to scan")

        self.assertEqual(skipped_tests(Scan), (["test_skipped", "test_skips_as_it_runs"], 3))
        self.assertEqual(skipped_tests(unittest.skip("all")(Scan))[0],
                         ["test_runs", "test_skipped", "test_skips_as_it_runs"])

    def test_web_e2e_runs_on_every_repository_module_the_pages_import(self):
        # the web unit tests and the browser tests load the pages, and so all they import
        paths = pull_request_paths("web-e2e.yml")
        files = set()
        for src in sorted(REPO.glob("pages/*.py")) + [REPO / "app.py", REPO / "index.py"]:
            for node in ast.walk(ast.parse(read(src))):
                if isinstance(node, ast.Import):
                    names = [a.name for a in node.names]
                elif isinstance(node, ast.ImportFrom) and not node.level and node.module:
                    names = [node.module] + [f"{node.module}.{a.name}" for a in node.names]
                else:
                    continue
                for name in names:
                    stem = name.replace(".", "/")
                    files |= {f for f in (f"{stem}.py", f"{stem}/__init__.py") if (REPO / f).is_file()}
        self.assertIn("seq_script/convert_pam.py", files)
        self.assertEqual(sorted(f for f in files if not listed(f, paths)), [])


@unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
class TheTestsThatSkipInTheLightJobRunInCI(unittest.TestCase):
    """unit-tests.yml's job has no BEDOPS, minimap2, impg, Dash or Biopython, so its step for
    post_process.sh ran one test and skipped it, the impg truth tests, the flag-gate behaviour
    tests and test_app_settings' start of the web app skipped too, and test_assembly_annotate
    was in no workflow. All pass in the image, where no job ran them. test_web_shell_safety's
    checks of the web pages, which need Dash and bedtools, skip there too, and so does
    test_no_code_from_files' run of crisprme.py --debug, which needs Biopython (2.10.0), and
    test_web_no_links, the pages through the real Dash server (2.10.0)."""

    MODULES = ("test_assembly_annotate", "test_assembly_reconcile", "test_complete_search_flags",
               "test_post_process_tempdir", "test_index_resolution", "test_app_settings",
               "test_web_shell_safety", "test_no_code_from_files", "test_web_no_links")

    def in_image_step(self):
        text = workflow("web-e2e.yml")
        start = text.index("""- name: "Tests that need the image's tools""")
        return text[start:text.index("- name:", start + 1)]

    def test_the_image_runs_them(self):
        step = self.in_image_step()
        self.assertIn("crisprme:web", step)
        self.assertIn("-w /opt/conda/opt/crisprme/PostProcess", step)
        modules = re.search(r"python -m unittest ((?:[\w.]+\s*\\?\s*)+?) -v", step)
        self.assertEqual(sorted(modules.group(1).replace("\\", " ").split()), sorted(self.MODULES))

    def guard(self, log):
        """The exit status of the step's check of its log, run as the step runs it."""
        step = self.in_image_step()
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / "in-image-tests.log").write_text(log)
            return subprocess.run(
                ["bash", "-e", "-c", step[step.index("if grep"):]], cwd=d, capture_output=True,
                text=True).returncode

    def test_a_failed_test_fails_the_step(self):
        # bash -e alone would not see it through the tee
        self.assertIn("set -o pipefail", self.in_image_step())

    def test_a_skip_there_fails_the_step(self):
        # a test whose tool has gone from the image skips, and would pass as in the light job.
        # unittest gives a reason holding an apostrophe in double quotes.
        for line in ("test_a (m.C.test_a) ... skipped 'bedops (sort-bed/closest-features) not on PATH'",
                     'test_b (m.C.test_b) ... skipped "needs the checkout\'s .github/workflows"',
                     "setUpClass (m.C) ... skipped 'crisprme.py dependencies not installed'"):
            with self.subTest(line=line):
                self.assertEqual(self.guard(f"test_c (m.C.test_c) ... ok\n{line}\n"), 1)

    def test_the_tests_that_paste_into_zsh_have_it(self):
        # the image has no zsh, and test_index_resolution's paths that hold a quote (pasted into
        # bash and into zsh) skipped their zsh half: the step failed on 2.10.0's b198729 (run
        # 43614988845). zsh is installed in the one container the tests run in, before them,
        # and a failed install fails the step: the skip stays one it does not allow.
        step = self.in_image_step()
        self.assertEqual(step.count("docker run"), 1)
        run = step.index("docker run")
        install = step.index("apt-get install -y -qq zsh")
        self.assertLess(run, install)
        self.assertLess(install, step.index("python -m unittest"))
        self.assertIn("crisprme:web bash -c '", step)
        self.assertRegex(step, r'command -v zsh >/dev/null \|\| \{ echo "FAIL: [^"]+"; exit 1; \}')
        line = "test_x (m.C.test_x) ... skipped 'zsh is not installed'"
        self.assertEqual(self.guard(f"test_c (m.C.test_c) ... ok\n{line}\n"), 1)

    def test_but_the_two_the_image_cannot_help(self):
        log = ("test_c (m.C.test_c) ... ok\n"
               "test_d (m.C.test_d) ... skipped 'en_US.UTF-8 is not installed here, or collates like C'\n"
               "test_e (m.C.test_e) ... skipped 'no ps here to compare with, as in the image'\n")
        self.assertEqual(self.guard(log), 0)

    def test_every_test_module_is_named_in_a_workflow(self):
        # not in a comment, which runs nothing: a module whose run line went, and which the
        # paths comment of unit-tests.yml names, passed (R6B cigate F2)
        text = "\n".join(uncommented(read(p)) for p in WORKFLOWS.glob("*.yml"))
        # EVERY DIRECTORY THAT HOLDS TESTS, not just PostProcess. Globbing one of them
        # made this guard structurally blind to the others: scripts/test_validation_panel
        # -- 46 tests over the file this project calls "the deliverable", including the
        # ones pinning a data-fabrication fix -- was named in no workflow at all, and
        # this test passed the whole time.
        modules = []
        for folder in ("PostProcess", "scripts", "test/web"):
            modules += sorted((REPO / folder).glob("test_*.py"))
        unnamed = [p.stem for p in modules
                   if not re.search(rf"\b{p.stem}\b", text)]
        self.assertEqual(unnamed, [])

    def test_the_guard_looks_beyond_PostProcess(self):
        """The hole above, pinned: a reader (or a mutation) that narrows the search
        back to one folder must fail here rather than silently stop protecting the
        others."""
        import inspect
        src = inspect.getsource(self.test_every_test_module_is_named_in_a_workflow)
        for folder in ("PostProcess", "scripts"):
            self.assertIn('"%s"' % folder, src)
        self.assertTrue((REPO / "scripts").glob("test_*.py"),
                        "scripts/ holds no test module -- has it moved?")

    def test_a_module_a_comment_names_is_not_taken_for_one_a_job_runs(self):
        text = uncommented("    paths:\n"
                           "      # test_listed reads assets/ (a comment of its paths)\n"
                           "      - \"assets/**\"\n"
                           "        run: python -m unittest test_run -v\n")
        self.assertIn("test_run", text)
        self.assertNotIn("test_listed", text)

    def test_a_function_based_module_runs_as_a_script(self):
        # `python -m unittest` finds no test in these, and says OK: 0 tests, a false pass
        text = "\n".join(uncommented(read(p)) for p in WORKFLOWS.glob("*.yml"))
        modules = function_based_modules()
        self.assertTrue(modules)
        for name in modules:
            with self.subTest(module=name):
                self.assertRegex(text, rf"python {name}\.py\b")
                self.assertNotRegex(text, rf"-m unittest(?:\s+\w+)*\s+{name}\b")

    def test_the_real_hugging_face_download_runs_in_the_smoke_step(self):
        # the job already downloads from there; the unit-tests job has no huggingface_hub
        text = workflow("validate-benchmarks.yml")
        start = text.index("- name: Smoke")
        step = text[start:text.index("- name:", start + 1)]
        self.assertIn("-e CRISPRME_RUN_HF_TESTS=1", step)
        self.assertRegex(step, r"python -m unittest test_crisprme_hf test_hf_downloads\n")


class TheDocumentedSelfTestRunsEveryBenchmark(unittest.TestCase):
    """Every documented self-test and the CI job set CRISPRME_SKIP_HEAVY=1, on the claim
    that the bulge-2 index builds need more than 16 GB, so each left out what it could have
    checked. Measured: 3.66 GB peak RSS, and a pass in 16 GiB, 4 CPUs, no swap. The variable
    stays as an opt-out that saves time on a slow machine, so it may be named, not put in a
    command."""

    SURFACES = ("README.md", "docs/DOCKER_QUICKSTART.md", "crisprme.py", "install_from_source.sh",
                "PostProcess/validate.py", "test/benchmark/README.md")
    IN_A_COMMAND = re.compile(r"CRISPRME_ALLOW_ONDEMAND_BUILD=1[\s\\>]+CRISPRME_SKIP_HEAVY"
                              r"|-e CRISPRME_SKIP_HEAVY")
    OLD_CLAIM = re.compile(r"need more than[\s>]+16 GB|OOMs? a (?:standard )?16 ?GB"
                           r"|too large for this runner")

    def text(self, name):
        return read(REPO / name)

    def benchmarks(self):
        return json.loads(self.text("test/benchmark/benchmarks.json"))["benchmarks"]

    def test_no_documented_command_sets_the_opt_out(self):
        for name in self.SURFACES:
            with self.subTest(surface=name):
                self.assertIsNone(self.IN_A_COMMAND.search(self.text(name)))

    @unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
    def test_nor_does_the_ci_job(self):
        self.assertNotIn("CRISPRME_SKIP_HEAVY", workflow("validate-benchmarks.yml"))

    @unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
    def test_a_benchmark_that_did_not_run_fails_the_ci_job(self):
        # validate-test exits 0 with one skipped: complete-test left it no output, say
        text = workflow("validate-benchmarks.yml")
        start = text.index("- name: validate-test (chr22)")
        step = text[start:text.index("- name:", start + 1)]
        self.assertIn("set -o pipefail", step)
        check = step[step.index("if ! grep"):]
        for summary, status in (("6 passed, 0 failed, 0 skipped.", 0), ("5 passed, 0 failed, 1 skipped.", 1),
                                ("2 passed, 0 failed, 4 skipped.", 1)):
            with self.subTest(summary=summary), tempfile.TemporaryDirectory() as d:
                (Path(d) / "validate-test.log").write_text(f"\nValidation summary: {summary}\nEnjoy CRISPRme!\n")
                got = subprocess.run(["bash", "-e", "-c", check], cwd=d, capture_output=True, text=True)
                self.assertEqual(got.returncode, status, got.stdout)

    def test_the_opt_out_is_said_to_save_time_not_memory(self):
        # the run's peak is the variant enrichment, which every benchmark needs, and the
        # bulge-2 builds and searches stay under it: "an opt-out for very small machines"
        # read as one for a machine short of memory, which it does not help (R6B cigate F4)
        for name in ("README.md", "test/benchmark/README.md", "test/benchmark/benchmarks.json",
                     "PostProcess/complete_test.py", "PostProcess/validate.py"):
            with self.subTest(surface=name):
                text = " ".join(self.text(name).replace("#", " ").replace(">", " ").split())
                self.assertNotIn("small machine", text)
                self.assertRegex(text, r"CRISPRME_SKIP_HEAVY=1[^.]*save[^.]*time on a slow machine")
        for name in ("README.md", "test/benchmark/README.md", "test/benchmark/benchmarks.json"):
            with self.subTest(surface=name):
                self.assertRegex(" ".join(self.text(name).replace(">", " ").split()),
                                 r"slow machine, not memory")

    @unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
    def test_a_job_its_time_limit_ends_uploads_its_logs(self):
        # each try of complete-test runs every benchmark, and up to three tries can reach the
        # job's time limit, which cancels it: the upload ran on failure() alone, so such a
        # job kept no log of what failed (R6B cigate F3)
        text = workflow("validate-benchmarks.yml")
        start = text.index("- name: Upload logs on failure")
        end = text.find("- name:", start + 1)
        step = text[start:end if end > 0 else len(text)]
        self.assertRegex(step, r"\n\s+if: failure\(\) \|\| cancelled\(\)\n")

    def test_the_expected_output_is_every_benchmark_passed(self):
        expected = f"{len(self.benchmarks())} passed, 0 failed, 0 skipped"
        for name in ("README.md", "docs/DOCKER_QUICKSTART.md"):
            with self.subTest(surface=name):
                said = re.findall(r"# expect: (\d+ passed, \d+ failed, \d+ skipped)", self.text(name))
                self.assertTrue(said)
                self.assertEqual(set(said), {expected})

    def test_the_more_than_16_gb_claim_is_gone(self):
        names = self.SURFACES + ("PostProcess/complete_test.py", "test/benchmark/benchmarks.json")
        if WORKFLOWS.is_dir():
            names += (".github/workflows/validate-benchmarks.yml",)
        for name in names:
            with self.subTest(surface=name):
                self.assertIsNone(self.OLD_CLAIM.search(self.text(name)))


class TheRealDataIndelCheckRunsOnTheSelfTest(unittest.TestCase):
    """validate-benchmarks.yml runs scripts/check_indel_rows.py on the chr22 self-test output
    complete-test just wrote: soundness of every benchmark with its own budget, then
    completeness of cas9_sg1617, and a gating finding (exit 1) fails the job."""

    NAME = '- name: "Independent real-data indel check on the chr22 self-test output'
    SPEC = re.compile(r"(\w+):([\w.-]+\.txt):(\d+):(\d+):(\d+):(\d+):([\w.-]+\.txt)")

    def step(self):
        text = workflow("validate-benchmarks.yml")
        start = text.index(self.NAME)
        return text, text[start:text.index("- name:", start + 1)]

    @unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
    def test_it_runs_after_validate_test(self):
        text, _step = self.step()
        self.assertLess(text.index("- name: validate-test (chr22)"), text.index(self.NAME))

    @unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
    def test_it_checks_every_benchmark_with_its_own_budget(self):
        _text, step = self.step()
        specs = {m[0]: m[1:] for m in self.SPEC.findall(step)}
        data = json.loads(read(REPO / "test/benchmark/benchmarks.json"))
        self.assertEqual(set(specs), {b["name"] for b in data["benchmarks"]})
        for b in data["benchmarks"]:
            with self.subTest(benchmark=b["name"]):
                t = dict(data["thresholds"], **b.get("thresholds", {}))
                self.assertEqual(specs[b["name"]], (
                    b["pam_name"], str(t["mm"]), str(t["bDNA"]), str(t["bRNA"]),
                    str(t.get("max_total_edits", 6)), b["guide_file"]))

    @unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
    def test_soundness_then_completeness_and_a_gating_finding_fails(self):
        _text, step = self.step()
        self.assertIn("set -euo pipefail", step)
        self.assertNotIn("|| true", step)
        self.assertNotIn("continue-on-error", step)
        self.assertEqual(step.count("python3 scripts/check_indel_rows.py"), 2)
        sound = step[:step.index("completeness (cas9_sg1617")]
        comp = step[step.index("completeness (cas9_sg1617"):]
        self.assertIn("--mode soundness", sound)
        self.assertIn("--mode completeness", comp)
        self.assertIn("crisprme-test-out_cas9_sg1617", comp)
        self.assertIn("--max-total-edits 6", comp)

    @unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
    def test_every_benchmark_is_checked_before_the_step_fails(self):
        """A gating finding of one benchmark is recorded (fail=1) and the step fails once
        all are checked, so the uploaded findings hold every benchmark's (set -e stopped
        at the first, and the artifact lacked the others')."""
        _text, step = self.step()
        self.assertIn("fail=0", step)
        self.assertEqual(step.count("|| fail=1"), 2)
        self.assertEqual(step.count("python3 scripts/check_indel_rows.py"), 2)
        for call in step.split("python3 scripts/check_indel_rows.py")[1:]:
            self.assertIn("|| fail=1", call.split("\n          [a-z]")[0])
        tail = step[step.rindex("|| fail=1"):]
        self.assertIn('if [ "$fail" -ne 0 ]', tail)
        self.assertIn("exit 1", tail)

    @unittest.skipUnless(WORKFLOWS.is_dir(), "needs the checkout's .github/workflows")
    def test_a_change_to_the_checker_starts_the_job(self):
        self.assertTrue(listed("scripts/check_indel_rows.py",
                               pull_request_paths("validate-benchmarks.yml")))


class TheReleaseGateLeavesNothingSkipped(unittest.TestCase):
    """docs/RELEASE_CHECKLIST.md's local gate: the commands that run on the release image
    what CI cannot, with the only skips it allows named. Its checks are greps, so what
    they look for has to stay what the tests and validate-test print."""

    def checklist(self):
        return read(REPO / "docs" / "RELEASE_CHECKLIST.md")

    def test_it_expects_every_benchmark(self):
        count = len(json.loads(read(REPO / "test/benchmark/benchmarks.json"))["benchmarks"])
        self.assertIn(f"Validation summary: {count} passed, 0 failed, 0 skipped", self.checklist())

    def test_it_sets_no_opt_out(self):
        self.assertNotRegex(self.checklist(), r"-e CRISPRME_SKIP_HEAVY|--env CRISPRME_SKIP_HEAVY")

    def test_the_skips_it_allows_are_the_skips_the_tests_print(self):
        text = self.checklist()
        allowed = re.search(r"""grep -hE "skipped \['\\"\]" \S+ \| grep -vE "([^"]+)"$""", text,
                            re.M).group(1).split("|")
        self.assertEqual(len(allowed), 3, allowed)
        sources = {"no TensorFlow here": "test_crispr_bulge_fidelity.py",
                   "en_US.UTF-8 is not installed": "test_index_resolution.py",
                   "no ps here to compare": "test_index_resolution.py"}
        self.assertEqual(sorted(allowed), sorted(sources))
        for reason, module in sources.items():
            with self.subTest(skip=reason):
                self.assertIn(reason, read(REPO / "PostProcess" / module))
                self.assertIn(f"`{reason}`", text)
        # the one more an Apptainer run allows
        self.assertIn("no group to give genome_library",
                      read(REPO / "PostProcess/test_build_index_only_atomic.py"))
        self.assertIn("`no group to give genome_library`", text)

    def test_its_grep_catches_any_other_skip(self):
        line = next(ln for ln in self.checklist().splitlines() if ln.startswith('grep -hE "skipped'))
        with tempfile.TemporaryDirectory() as d:
            log = Path(d) / "test_x.log"
            log.write_text("test_a (m.C.test_a) ... skipped 'no ps here to compare with, as in the image'\n"
                           "test_b (m.C.test_b) ... skipped 'no TensorFlow here: run it in the cbulge env'\n"
                           "test_c (m.C.test_c) ... skipped 'en_US.UTF-8 is not installed here, or...'\n")
            said = subprocess.run(["bash", "-c", line], env={"GATE": d, "PATH": os.environ["PATH"]},
                                  capture_output=True, text=True).stdout
            self.assertEqual(said, "")
            log.write_text('test_d (m.C.test_d) ... skipped "no group to give it but this user\'s own"\n'
                           "test_e (m.C.test_e) ... skipped 'bedops not on PATH'\n")
            said = subprocess.run(["bash", "-c", line], env={"GATE": d, "PATH": os.environ["PATH"]},
                                  capture_output=True, text=True).stdout
            self.assertEqual(len(said.splitlines()), 2, said)

    def test_it_runs_the_function_based_modules_as_scripts(self):
        text = self.checklist()
        for name in function_based_modules():
            with self.subTest(module=name):
                self.assertIn(f"`{name}`", text)
        self.assertIn('if grep -q "^Ran 0 tests"', text)
        self.assertIn('python "$f" >', text)

    def test_it_takes_the_commit_the_image_provisions(self):
        self.assertIn("print(scorer_env.CBULGE_PIN)", self.checklist())

    # The engine checks (T-42): validate-benchmarks runs them with the branch overlaid on the
    # published :latest, so for 2.8.1 on CRISPRitz 2.9.0 while the release ships 2.9.1, and
    # index_flex then took its refusal branch for both K=8 cells and still printed INDEX FLEX
    # PASS. Nothing in the gate ran them on the release's own engine.
    ENGINE_CHECKS = ("test/index_flex/check_index_flex.py", "test/indel_snp_oracle/run_oracle.sh",
                     "scripts/check_alt_pam.py")

    def gate_blocks(self):
        """The local gate's two command blocks: Docker, then Apptainer."""
        text = self.checklist()
        gate = text[text.index("#### The local gate"):text.index("### C. Release mechanics")]
        return re.findall(r"```bash\n(.*?)```", gate, re.S)

    def test_it_runs_the_engine_checks_on_the_release_image_and_the_sif(self):
        docker, apptainer = self.gate_blocks()
        for path in self.ENGINE_CHECKS:
            with self.subTest(check=path):
                self.assertTrue((REPO / path).is_file())
        self.assertIn('docker run --rm "$IMG" python3 /opt/conda/opt/crisprme/'
                      'test/index_flex/check_index_flex.py /tmp/index_flex', docker)
        self.assertIn('"$IMG" bash /opt/conda/opt/crisprme/test/indel_snp_oracle/run_oracle.sh '
                      '/gate/oracle', docker)
        self.assertIn('python3 "$SRC/scripts/check_alt_pam.py" '
                      '"$GATE"/heavy/Results/crisprme-test-out_*/*integrated_results.tsv', docker)
        self.assertIn('sb /usr/local/bin/_entrypoint.sh python3 /opt/conda/opt/crisprme/'
                      'test/index_flex/check_index_flex.py "$PWD/gate/index_flex"', apptainer)
        self.assertIn('sb /usr/local/bin/_entrypoint.sh bash /opt/conda/opt/crisprme/'
                      'test/indel_snp_oracle/run_oracle.sh "$PWD/gate/oracle"', apptainer)
        self.assertIn('/opt/conda/opt/crisprme/scripts/check_alt_pam.py '
                      '"$PWD"/gate/heavy/Results/crisprme-test-out_*/*integrated_results.tsv',
                      apptainer)

    def test_its_engine_greps_are_lines_the_checks_print(self):
        flex = read(REPO / "test/index_flex/check_index_flex.py")
        oracle = read(REPO / "test/indel_snp_oracle/run_oracle.sh")
        self.assertIn("{'PASS' if ok else 'FAIL'}  {cell}", flex)   # say(): "PASS  <cell>"
        for block in self.gate_blocks():
            greps = re.findall(r'grep -q "\^([^"]+)" \S*(?:flex|oracle)\.log', block)
            self.assertEqual(len(greps), 4, greps)
            for pattern in greps:
                with self.subTest(grep=pattern):
                    if pattern.startswith("PASS  "):
                        self.assertRegex(flex, r'say\(\s*"' + re.escape(pattern[len("PASS  "):]))
                    elif pattern == "INDEX FLEX PASS":
                        self.assertIn('"INDEX FLEX PASS"', flex)
                    else:
                        self.assertEqual(pattern, "ORACLE PASS")
                        self.assertIn('echo "ORACLE PASS"', oracle)

    def test_its_index_flex_grep_fails_an_engine_without_prune_pam(self):
        # that engine's run passes every cell, the three K=8 ones by refusing, saying so (a
        # search with no --prune-pam prunes by itself where the engine can, since 2.10.0)
        flex = read(REPO / "test/index_flex/check_index_flex.py")
        refused = re.findall(r'say\(\s*"((?:K=8|complete-test on K=8)[^"]*engine without[^"]*)"',
                             flex)
        self.assertEqual(len(refused), 3, refused)
        line = next(ln for ln in self.gate_blocks()[0].splitlines()
                    if ln.startswith('grep -q "^INDEX FLEX PASS"'))
        log_old = "".join(f"PASS  {cell}\n" for cell in refused) + "INDEX FLEX PASS\n"
        log_new = ("PASS  K=8 with --prune-pam: same results as a dedicated index\n"
                   "PASS  complete-test on K=8: same results as on NRR, and no PAM file left\n"
                   "INDEX FLEX PASS\n")
        for log, said in ((log_old, "GATE_FAILED"), (log_new, ""),
                          (log_new.replace("INDEX FLEX PASS", "1 cell(s) failed"), "GATE_FAILED")):
            with self.subTest(log=log), tempfile.TemporaryDirectory() as d:
                (Path(d) / "flex.log").write_text(log)
                out = subprocess.run(["bash", "-c", line], env={"GATE": d, "PATH": os.environ["PATH"]},
                                     capture_output=True, text=True).stdout
                self.assertEqual(out.strip(), said)

    def test_it_names_every_host_its_commands_reach(self):
        # a maintainer who opens only the hosts it names must be able to pass it: without
        # the Debian mirror step 2's locale tests skip, without PyPI step 5 has no playwright
        text = self.checklist()
        gate = text[text.index("#### The local gate"):text.index("**On an HPC node")]
        needs = re.search(r"It needs Docker, git-lfs, and network to ([^.]+)\.", gate).group(1)
        for command, host in (("IMG=pinellolab/crisprme:", "Docker Hub"),
                              ("-e CRISPRME_RUN_HF_TESTS=1", "Hugging Face"),
                              ("complete-test --chrom chr22 --vcf_dataset 1000G", "EBI"),
                              ("git clone https://github.com/", "GitHub"),
                              ("mcr.microsoft.com/", "MCR"),
                              ("pip install", "PyPI"),
                              ("apt-get install", "Debian package mirror")):
            with self.subTest(host=host):
                self.assertIn(command, gate)
                self.assertIn(host, needs)


if __name__ == "__main__":
    unittest.main(verbosity=2)
