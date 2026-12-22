"""The two pool scripts must not fork-bomb under spawn.

WHAT HAPPENED. ``pool_index_indels.py`` read ``sys.argv`` and opened a multiprocessing
``Pool`` AT IMPORT TIME. On macOS and Windows multiprocessing starts children with
SPAWN, which re-executes the parent module in every child
(``multiprocessing/spawn.py`` ``_fixup_main_from_path``) -- so the child re-ran the Pool
line and spawned again, without bound.

MEASURED, on Luca's Mac, 2026-11-22: two single ``stderr1.txt`` files of **86 GB each**,
172 GB from two test runs, part of 289 GB of scratch that filled the machine to zero
bytes free and stopped the release work -- Bash could not start, because there was no
room to create its output file.

WHY NOTHING CAUGHT IT. Linux uses FORK, where a child never re-imports the parent
module, so the bug is invisible on CI, on ml00*, in Docker and in all nineteen release
gates. It needs a macOS or Windows source install to appear at all. These tests make it
visible on any platform by checking the SHAPE of the module rather than waiting for the
behaviour, and by driving the real spawn-child import path, which works everywhere.

``pool_search_indels.py`` carried the identical defect and was found by auditing for
this shape -- which is why the structural tests below run over BOTH, and why
``test_no_other_script_grows_the_same_shape`` watches the whole directory.
"""

import ast
import io
import os
import subprocess
import sys
import shutil
import tempfile
import textwrap
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))

POOL_SCRIPTS = ("pool_index_indels.py", "pool_search_indels.py")


def _tree(name):
    with io.open(os.path.join(_HERE, name), encoding="utf-8") as fh:
        return ast.parse(fh.read())


def _top_level_statements(tree):
    """Module-level statements that EXECUTE on import -- defs and imports excluded."""
    out = []
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef,
                             ast.Import, ast.ImportFrom)):
            continue
        if isinstance(node, ast.If):
            # the __main__ guard itself does not run in a spawn child
            if "__main__" in ast.dump(node.test):
                continue
        out.append(node)
    return out


class TestNoPoolRunsAtImport(unittest.TestCase):
    """The defect itself: a Pool opened where a spawn child will re-open it."""

    def test_no_pool_is_constructed_at_module_level(self):
        for name in POOL_SCRIPTS:
            for node in _top_level_statements(_tree(name)):
                dumped = ast.dump(node)
                self.assertNotIn("'Pool'", dumped,
                                 "%s opens a Pool at import: a spawn child re-runs "
                                 "this line and spawns again, without bound" % name)

    def test_the_executable_body_is_behind_a_main_guard(self):
        for name in POOL_SCRIPTS:
            tree = _tree(name)
            guards = [n for n in tree.body
                      if isinstance(n, ast.If) and "__main__" in ast.dump(n.test)]
            self.assertTrue(guards, "%s has no __main__ guard" % name)

    def test_argv_is_not_read_at_module_level(self):
        """A spawn child's argv is the bootstrap's, not the parent's, so reading it at
        import gives the child either an IndexError or -- worse -- wrong values."""
        for name in POOL_SCRIPTS:
            for node in _top_level_statements(_tree(name)):
                self.assertNotIn("'argv'", ast.dump(node),
                                 "%s reads sys.argv at import; a spawn child would "
                                 "read its own bootstrap argv instead" % name)


class TestTheSpawnChildImportPathWorks(unittest.TestCase):
    """Drive what a spawn child actually does -- import the parent module fresh, with
    its own argv -- and assert it neither raises nor starts anything."""

    def _run_child_import(self, name):
        path = os.path.join(_HERE, name)
        harness = textwrap.dedent('''
            import importlib.util, multiprocessing, os, sys
            multiprocessing.set_start_method("spawn", force=True)
            sys.argv = [%r]                      # a spawn child's argv, not the parent's
            before = len(multiprocessing.active_children())
            spec = importlib.util.spec_from_file_location("m", %r)
            m = importlib.util.module_from_spec(spec)
            sys.modules["m"] = m
            spec.loader.exec_module(m)           # exactly what _fixup_main_from_path does
            after = len(multiprocessing.active_children())
            print("OK", before, after)
        ''') % (name, path)
        with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as fh:
            fh.write(harness)
            tmp = fh.name
        try:
            return subprocess.run([sys.executable, tmp], capture_output=True,
                                  text=True, timeout=120)
        finally:
            os.unlink(tmp)

    def test_importing_as_a_spawn_child_does_not_raise(self):
        for name in POOL_SCRIPTS:
            res = self._run_child_import(name)
            self.assertEqual(res.returncode, 0,
                             "%s cannot be imported the way a spawn child imports it: "
                             "%s" % (name, res.stderr[-400:]))
            self.assertIn("OK", res.stdout)

    def test_importing_as_a_spawn_child_starts_no_processes(self):
        """The bomb, directly: a child that starts children is the recursion."""
        for name in POOL_SCRIPTS:
            res = self._run_child_import(name)
            self.assertIn("OK", res.stdout, res.stderr[-400:])
            _ok, before, after = res.stdout.strip().split()
            self.assertEqual(after, before,
                             "%s started %s process(es) merely by being imported"
                             % (name, after))


class TestTheWorkersAreSeeded(unittest.TestCase):
    """The guard alone stops the recursion and leaves the children USELESS: under spawn
    they import the module fresh, so the configuration the worker reads as globals is
    absent. Each Pool must seed them."""

    def test_each_pool_passes_an_initializer(self):
        for name in POOL_SCRIPTS:
            tree = _tree(name)
            pools = [n for n in ast.walk(tree)
                     if isinstance(n, ast.Call)
                     and isinstance(n.func, ast.Name) and n.func.id == "Pool"]
            self.assertTrue(pools, "%s constructs no Pool at all" % name)
            for call in pools:
                kw = set(k.arg for k in call.keywords)
                self.assertIn("initializer", kw,
                              "%s opens a Pool without seeding its workers: under "
                              "spawn they would import the module with no "
                              "configuration" % name)
                self.assertIn("initargs", kw, name)

    def test_the_initializer_exists_and_sets_globals(self):
        for name in POOL_SCRIPTS:
            tree = _tree(name)
            fns = [n for n in tree.body
                   if isinstance(n, ast.FunctionDef) and n.name == "_init_worker"]
            self.assertTrue(fns, "%s has no _init_worker" % name)
            self.assertIn("globals", ast.dump(fns[0]),
                          "%s's _init_worker does not populate globals" % name)


class TestTheAuditThatFoundTheSecondOne(unittest.TestCase):
    """pool_search_indels.py carried the identical defect and was found by auditing for
    the shape, not by anyone hitting it. This keeps that audit running."""

    def test_no_other_script_grows_the_same_shape(self):
        offenders = []
        for fname in sorted(os.listdir(_HERE)):
            if not fname.endswith(".py") or fname.startswith("test_"):
                continue
            try:
                tree = _tree(fname)
            except (SyntaxError, UnicodeDecodeError):
                continue
            for node in _top_level_statements(tree):
                if "'Pool'" in ast.dump(node):
                    offenders.append(fname)
                    break
        self.assertEqual(offenders, [],
                         "these open a multiprocessing Pool at import, which fork-bombs "
                         "under spawn: %s" % offenders)


def _globals_the_worker_reads(name, entry):
    """Every module global ``entry`` and its callees read, from the call graph.

    This is the check that would have caught the NameError: the seeded set was written
    from memory and missed ``build_pam``, so every worker died on the index-build
    benchmark -- the one CI gate that actually runs this path.
    """
    tree = _tree(name)
    funcs = {n.name: n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
    module_assigns = set()
    for node in tree.body:
        if isinstance(node, ast.Assign):
            module_assigns |= {t.id for t in node.targets if isinstance(t, ast.Name)}
    main = funcs.get("main")
    if main:                       # names main() binds into globals() for the parent
        for node in ast.walk(main):
            if isinstance(node, ast.Assign):
                module_assigns |= {t.id for t in node.targets
                                   if isinstance(t, ast.Name)}
    seen, need = set(), set()

    def walk(fname):
        if fname in seen or fname not in funcs:
            return
        seen.add(fname)
        fn = funcs[fname]
        local = {a.arg for a in fn.args.args}
        for node in ast.walk(fn):
            if isinstance(node, ast.Assign):
                local |= {t.id for t in node.targets if isinstance(t, ast.Name)}
            elif isinstance(node, ast.For) and isinstance(node.target, ast.Name):
                local.add(node.target.id)
        for node in ast.walk(fn):
            if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load):
                if node.id in module_assigns and node.id not in local:
                    need.add(node.id)
                if node.id in funcs:
                    walk(node.id)

    walk(entry)
    return need


class TestEveryGlobalTheWorkerReadsIsSeeded(unittest.TestCase):
    """Under spawn a worker imports the module WITHOUT the parent's argv, so any global
    it reads and the initializer does not set is a NameError at run time -- after the
    expensive setup, in every worker at once. The first version of the fix seeded
    build_pam_arg and not build_pam, and CI caught it on the index-build benchmark.

    This recomputes the needed set from the call graph, so the list in the source
    cannot drift from what the code actually reads.
    """

    ENTRIES = {"pool_index_indels.py": "index_indels",
               "pool_search_indels.py": "search_indels"}

    def _declared(self, name):
        tree = _tree(name)
        for node in tree.body:
            if isinstance(node, ast.Assign):
                for t in node.targets:
                    if isinstance(t, ast.Name) and t.id == "WORKER_GLOBALS":
                        return set(ast.literal_eval(node.value))
        return None

    def test_each_script_declares_the_set(self):
        for name in POOL_SCRIPTS:
            self.assertIsNotNone(self._declared(name),
                                 "%s has no WORKER_GLOBALS" % name)

    def test_the_declared_set_covers_what_the_worker_reads(self):
        for name, entry in self.ENTRIES.items():
            need = _globals_the_worker_reads(name, entry)
            declared = self._declared(name) or set()
            missing = sorted(need - declared)
            self.assertEqual(missing, [],
                             "%s: the worker reads %s but the initializer does not "
                             "seed them -- a NameError in every worker under spawn"
                             % (name, missing))

    def test_every_seeded_name_exists_at_module_level(self):
        """A name seeded but never declared is a KeyError when the parent builds the
        config -- a crash before any work starts."""
        for name in POOL_SCRIPTS:
            tree = _tree(name)
            bound = set()
            for node in ast.walk(tree):
                if isinstance(node, ast.Assign):
                    bound |= {t.id for t in node.targets if isinstance(t, ast.Name)}
            for n in (self._declared(name) or set()):
                self.assertIn(n, bound, "%s seeds %r, which is never assigned"
                              % (name, n))


class TestTheSeededValuesAreActuallyPopulated(unittest.TestCase):
    """Naming the globals is not enough; they have to HOLD something.

    Wrapping each script's body in main() made every name it assigns a LOCAL, so
    building the worker config from globals() alone picked up the module-level None
    placeholders -- and the worker passed None where crispritz.py expected a PAM file.
    The static test above passed throughout, because the names WERE seeded. This one
    runs the real code path and looks at the values.
    """

    def _capture_initargs(self, name, argv):
        """Run the module's main() with a stubbed Pool, and return what it seeded."""
        path = os.path.join(_HERE, name)
        with io.open(path, encoding="utf-8") as fh:
            src = fh.read()
        captured = {}

        class _StubPool(object):
            def __init__(self, processes=None, initializer=None, initargs=()):
                captured["initializer"] = initializer
                captured["cfg"] = initargs[0] if initargs else None
                raise _Stop()          # stop before any real work

            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

        class _Stop(Exception):
            pass

        ns = {"__name__": "under_test", "__file__": path}
        real_argv = sys.argv
        sys.argv = list(argv)
        try:
            exec(compile(src, path, "exec"), ns)
            ns["Pool"] = _StubPool
            try:
                ns["main"]()
            except _Stop:
                pass
            except Exception:
                pass                   # the parent may fail elsewhere; we want the cfg
        finally:
            sys.argv = real_argv
        return captured.get("cfg"), ns

    def _fixture_argv(self):
        """Enough of an indels folder that main() actually REACHES the Pool.

        The first version of these tests passed /tmp paths that do not exist, so
        main() returned early and both tests SKIPPED -- proving nothing, which is the
        same inert-check shape this suite exists to catch.
        """
        d = tempfile.mkdtemp(prefix="poolcfg_")
        self.addCleanup(shutil.rmtree, d, True)
        os.makedirs(os.path.join(d, "fake_ds_chr1"), exist_ok=True)
        with io.open(os.path.join(d, "fake_ds_chr1", "chr1.fa"), "w") as fh:
            fh.write(">chr1\nACGT\n")
        pam = os.path.join(d, "pam.txt")
        with io.open(pam, "w") as fh:
            fh.write("N" * 21 + "RG 3\n")
        return ["pool_index_indels.py", d, pam, "NRG", "hg38", "ds", "2", "1"]

    def test_the_index_worker_receives_no_none(self):
        cfg, ns = self._capture_initargs("pool_index_indels.py",
                                         self._fixture_argv())
        self.assertIsNotNone(cfg, "main() never reached the Pool: this test would "
                                  "otherwise prove nothing")
        nones = sorted(k for k, v in cfg.items() if v is None)
        self.assertEqual(nones, [],
                         "seeded but unpopulated: %s -- the worker would use None "
                         "where a path or a PAM file is expected" % nones)

    def test_every_declared_name_is_present_in_what_was_seeded(self):
        cfg, ns = self._capture_initargs("pool_index_indels.py",
                                         self._fixture_argv())
        self.assertIsNotNone(cfg, "main() never reached the Pool")
        for n in ns["WORKER_GLOBALS"]:
            self.assertIn(n, cfg, "%s was declared but not seeded" % n)


class TestAConstantIsNotConfiguration(unittest.TestCase):
    """Sweeping a CONSTANT into the argv-derived config left a None placeholder at
    module level, so the ``.no_targets`` record was written under the name ``None``.

    test_indel_empty_chromosome asserts both pool scripts declare this record name
    identically at module level -- a cross-script guard that caught it. This keeps the
    distinction visible from inside the spawn-safety suite too, since the restructuring
    that caused it lives here.
    """

    CONSTANTS = {"pool_index_indels.py": {"NO_TARGETS": ".no_targets"},
                 "pool_search_indels.py": {"NO_TARGETS": ".no_targets",
                                           "CHROMVIEWPREFIX": ".crisprme-test-view-"}}

    def test_each_constant_keeps_its_value_at_module_level(self):
        for name, wanted in self.CONSTANTS.items():
            tree = _tree(name)
            got = {}
            for node in tree.body:
                if not isinstance(node, ast.Assign):
                    continue
                for t in node.targets:
                    if isinstance(t, ast.Name) and t.id in wanted:
                        try:
                            got[t.id] = ast.literal_eval(node.value)
                        except ValueError:
                            got[t.id] = "<not a literal>"
            for const, value in wanted.items():
                self.assertEqual(got.get(const), value,
                                 "%s: %s is %r, not %r -- a constant swept into the "
                                 "config leaves a placeholder here and the record is "
                                 "written under the wrong name"
                                 % (name, const, got.get(const), value))

    def test_the_two_scripts_agree_on_the_shared_one(self):
        vals = []
        for name in POOL_SCRIPTS:
            for node in _tree(name).body:
                if isinstance(node, ast.Assign) and any(
                        isinstance(t, ast.Name) and t.id == "NO_TARGETS"
                        for t in node.targets):
                    vals.append(ast.literal_eval(node.value))
        self.assertEqual(len(set(vals)), 1,
                         "the two scripts name the no-targets record differently: %s"
                         % vals)


class MainPublishesItsConfigTest(unittest.TestCase):
    """main() must hold NO part of the configuration in a local.

    THE BUG THIS PINS. pool_search_indels.main() called the PARTIAL config reader and
    then kept the derived name as a LOCAL:

        globals().update(_read_config(sys.argv))
        log_indels_dir = worker_config(sys.argv)["log_indels_dir"]

    The workers were fine -- the Pool seeding merged main()'s locals -- so nothing
    failed there. But _window_notes() reads log_indels_dir as a GLOBAL, found the
    module's None placeholder, and silently printed no fake-indel window warning: a
    search whose targets need more bases than the windows hold said nothing. The
    locals-over-globals merge is what hid it, by making the two views disagree while
    only the quieter one was wrong.

    So: a name the workers need must never be a local of main(). Then globals() alone
    is the whole configuration and the parent's own helpers see what the workers see.
    """

    def test_main_assigns_no_name_the_workers_read(self):
        for name in POOL_SCRIPTS:
            tree = _tree(name)
            wanted = set(_worker_globals(name)) if "_worker_globals" in globals() \
                else set(_declared_worker_globals(tree))
            main = next((n for n in tree.body
                         if isinstance(n, ast.FunctionDef) and n.name == "main"), None)
            if main is None:
                continue
            assigned = set()
            for node in ast.walk(main):
                if isinstance(node, ast.Assign):
                    for t in node.targets:
                        if isinstance(t, ast.Name):
                            assigned.add(t.id)
                elif isinstance(node, (ast.AnnAssign, ast.AugAssign)) and isinstance(
                        node.target, ast.Name):
                    assigned.add(node.target.id)
            # a name main() both assigns and publishes via globals().update(a=a) is
            # fine: the published value is what every reader sees
            published = set()
            for node in ast.walk(main):
                if (isinstance(node, ast.Call)
                        and isinstance(node.func, ast.Attribute)
                        and node.func.attr == "update"
                        and isinstance(node.func.value, ast.Call)
                        and getattr(node.func.value.func, "id", "") == "globals"):
                    published |= {kw.arg for kw in node.keywords if kw.arg}
            leaked = sorted((assigned & wanted) - published)
            self.assertEqual(leaked, [],
                             "%s: main() holds %s as a local. The workers get it from "
                             "the Pool seeding, but every parent-side helper reads the "
                             "module global and gets the None placeholder."
                             % (name, ", ".join(leaked)))

    def test_the_pool_config_is_guarded_against_an_unset_name(self):
        """A None in the seeded config is the import-time placeholder: a name that was
        never configured. Refusing names it, instead of handing every worker a None
        that fails later and somewhere else."""
        for name in POOL_SCRIPTS:
            src = io.open(os.path.join(_HERE, name), encoding="utf-8").read()
            self.assertIn("is None", src,
                          "%s seeds its workers without checking for an unset name"
                          % name)
            self.assertIn("not configured:", src,
                          "%s does not say which name is unset" % name)


def _declared_worker_globals(tree):
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
                isinstance(t, ast.Name) and t.id == "WORKER_GLOBALS"
                for t in node.targets):
            return [e.value for e in node.value.elts]
    return []


if __name__ == "__main__":
    unittest.main(verbosity=2)
