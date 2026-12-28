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
import sys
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


def run(args):
    p = subprocess.run([sys.executable, "-I", CRISPRME] + args,
                       capture_output=True, text=True, cwd="/tmp")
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
