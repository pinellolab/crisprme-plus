"""``--help`` is a question, not an error.

Every help printer in crisprme.py was written for the case where help is shown BECAUSE
something was wrong -- no arguments, a missing mandatory flag -- so every one of them
wrote to stderr and exited 1. That is right for a usage error and wrong for a question:
measured on the published 2.10.3 image, the top level and 14 of 17 subcommands exited 1
on ``--help``, and the text went to stderr, so

    crisprme.py --help | less          showed nothing
    crisprme.py --help && next-thing   never ran the next thing

Two of them (``cosmic-license``, ``scorer-env``) had no ``--help`` at all and answered
``Error: Usage: ...``, while the top-level help tells the reader to type
``<function> --help``.

What must NOT change: a bare ``crisprme.py`` and an unknown command are usage errors and
still print to stderr and exit 1. README documents the bare case in those words, and
test_complete_search_flags pins the sentence.
"""
import os
import subprocess
import shutil
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CRISPRME = os.path.join(REPO, "crisprme.py")

SUBCOMMANDS = [
    "complete-search", "complete-test", "assembly-search", "build-index-only",
    "download", "publish-index", "validate-test", "targets-integration",
    "targets-scoring", "extract-flanks", "gnomAD-converter",
    "generate-personal-card", "generate-report", "cosmic-license", "scorer-env",
    "setup", "web-interface",
]


# crisprme.py imports Bio.Seq at module level, and the light CI job installs no
# scientific stack -- so without this, every case below failed as ModuleNotFoundError
# before a line of help code ran, which says nothing about the help. Stub it the way
# test_validate_test._load_crisprme and test_bulge_cap already do, and ONLY where the
# real Biopython is absent, so an environment that has it tests the real thing.
_STUB = None


def setUpModule():
    global _STUB
    try:
        import Bio.Seq  # noqa: F401
        return
    except Exception:
        pass
    _STUB = tempfile.mkdtemp(prefix="help_contract_bio_")
    pkg = os.path.join(_STUB, "Bio")
    os.makedirs(pkg)
    with open(os.path.join(pkg, "__init__.py"), "w") as fh:
        fh.write("from . import Seq\n")
    with open(os.path.join(pkg, "Seq.py"), "w") as fh:
        fh.write("class Seq(object):\n    pass\n")


def tearDownModule():
    if _STUB:
        shutil.rmtree(_STUB, ignore_errors=True)


def run(args, env_extra=None):
    env = dict(os.environ)
    if env_extra:
        env.update(env_extra)
    if _STUB:
        env["PYTHONPATH"] = _STUB + os.pathsep + env.get("PYTHONPATH", "")
    # NOT -I: it ignores PYTHONPATH, and the stub is how this runs at all where
    # Biopython is absent.
    p = subprocess.run([sys.executable, CRISPRME] + args, capture_output=True,
                       text=True, cwd=tempfile.gettempdir(), env=env)
    return p.returncode, p.stdout, p.stderr


class HelpAskedForIsNotAnError(unittest.TestCase):

    def test_every_subcommand_answers_help_on_stdout_with_exit_zero(self):
        for sub in SUBCOMMANDS:
            with self.subTest(subcommand=sub):
                rc, out, err = run([sub, "--help"])
                self.assertEqual(rc, 0, "%s --help exited %d\n%s" % (sub, rc, err[:400]))
                self.assertTrue(out.strip(),
                                "%s --help printed nothing to stdout" % sub)
                self.assertEqual(err, "",
                                 "%s --help wrote to stderr: %s" % (sub, err[:200]))

    def test_the_top_level_answers_help_three_ways(self):
        for flag in ("--help", "-h", "help"):
            with self.subTest(flag=flag):
                rc, out, err = run([flag])
                self.assertEqual(rc, 0, "crisprme.py %s exited %d" % (flag, rc))
                self.assertTrue(out.strip())
                self.assertEqual(err, "")

    def test_answering_a_question_does_not_warn_about_memory(self):
        """complete-search and complete-test called warn_low_memory() BEFORE the help
        check, so every --help on a machine under the threshold put a WARNING on stderr
        -- which is what CI's 15.6 GB runner does, every time. Reading the help uses no
        RAM. Reproduced here by forcing the threshold above any real machine, rather
        than waiting to see it on a small runner."""
        for sub in ("complete-search", "complete-test"):
            with self.subTest(subcommand=sub):
                rc, out, err = run([sub, "--help"], {"CRISPRME_MIN_GB": "9999"})
                self.assertEqual(rc, 0, err)
                self.assertTrue(out.strip())
                self.assertEqual(err, "",
                                 "%s --help warned about memory it will not use: %s"
                                 % (sub, err[:200]))

    def test_the_memory_warning_still_fires_on_a_real_invocation(self):
        """The other half: moving it must not have disabled it."""
        rc, _out, err = run(["complete-test", "--chrom", "chr22"],
                            {"CRISPRME_MIN_GB": "9999"})
        self.assertIn("CRISPRme detected only", err,
                      "the low-memory warning no longer fires where it should")

    def test_the_help_names_every_subcommand_it_tells_you_to_ask_about(self):
        """It says to type `<function> --help`, so every function it lists must have one."""
        _rc, out, _err = run(["--help"])
        missing = [s for s in SUBCOMMANDS if s not in out]
        self.assertEqual(missing, [], "not named in the top-level help: %s" % missing)


class HelpShownBecauseOfAnErrorStillFails(unittest.TestCase):
    """The half that must not regress."""

    def test_a_bare_crisprme_is_a_usage_error(self):
        rc, out, err = run([])
        self.assertEqual(rc, 1, "README says a bare crisprme.py exits 1")
        self.assertEqual(out, "", "a usage error must not write to stdout")
        self.assertTrue(err.strip())

    def test_an_unknown_command_is_a_usage_error(self):
        rc, out, err = run(["definitely-not-a-command"])
        self.assertEqual(rc, 1)
        self.assertEqual(out, "")
        self.assertIn("not an allowed command", err)

    def test_a_subcommand_missing_a_mandatory_flag_is_a_usage_error(self):
        """`download` with no --what is an error, not a question."""
        rc, out, err = run(["download"])
        self.assertEqual(rc, 1, "download with no --what must be an error")
        self.assertEqual(out, "", "a usage error must not write to stdout")
        self.assertTrue(err.strip())


class NoShippedFileNamesADevelopersHomeDirectory(unittest.TestCase):
    """build_indel_snp_fixture.py carried four absolute constants naming a developer's
    own home directory, including a sys.path.insert. It was unrunnable for anyone but its
    author, and because it ships in the release tarball AND the Docker image it published
    that layout to everyone who pulled either.

    (Written without the literal path, so this file does not trip its own check.)"""

    def test_no_tracked_file_hardcodes_an_absolute_home_path(self):
        listing = subprocess.run(["git", "ls-files"], cwd=REPO,
                                 capture_output=True, text=True)
        offenders = []
        for rel in listing.stdout.split("\n"):
            if not rel or rel.startswith(".claude/"):
                continue          # excluded from the image and the tarball
            if os.path.abspath(os.path.join(REPO, rel)) == os.path.abspath(__file__):
                continue          # the checker names the two prefixes it looks for
            if not rel.endswith((".py", ".sh", ".yml", ".yaml", ".cfg", ".toml")):
                continue
            path = os.path.join(REPO, rel)
            try:
                text = open(path, encoding="utf-8", errors="replace").read()
            except OSError:
                continue
            for n, line in enumerate(text.split("\n"), 1):
                for marker in ("/Users/", "/home/"):
                    i = line.find(marker)
                    if i < 0:
                        continue
                    who = line[i + len(marker):].split("/")[0]
                    # A path with no username component is not a leak: /home/.local/bin
                    # is a synthetic fixture, and CI runners are not people.
                    if not who or who.startswith(".") or who in ("runner", "user"):
                        continue
                    offenders.append("%s:%d  (%s%s/...)" % (rel, n, marker, who))
        self.assertEqual(offenders, [],
                         "a developer's home directory is baked into files that ship: %s"
                         % offenders)


if __name__ == "__main__":
    unittest.main(verbosity=2)
