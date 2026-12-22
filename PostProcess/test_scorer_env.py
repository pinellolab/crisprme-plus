"""Unit tests for scorer_env (env-manager lifecycle + state, no conda needed)."""
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
import venv
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scorer_env as se  # noqa: E402


class TestSpec(unittest.TestCase):
    def test_cbulge_pins_present(self):
        spec = se.SCORER_ENVS["cbulge"]
        cpu = spec["cpu_packages"]
        self.assertIn("numpy=1.23.5", cpu)          # CRISPR-Bulge requirement
        self.assertIn("setuptools<81", cpu)          # pkg_resources restored
        self.assertIn("xgboost", cpu)                # pulled by encoder import chain
        self.assertIn("catboost", cpu)
        self.assertTrue(any(p.startswith("tensorflow-cpu") for p in cpu))
        self.assertTrue(any("cuda" in p for p in spec["gpu_packages"]))
        self.assertEqual(spec["python"], "3.10")


class TestDetect(unittest.TestCase):
    def test_override_wins(self):
        with mock.patch.dict(os.environ, {"CRISPRME_CONDA_EXE": "/opt/x/micromamba"}, clear=True), \
             mock.patch("os.path.exists", return_value=True), \
             mock.patch("os.access", return_value=True):
            exe, kind = se.detect_env_manager()
            self.assertEqual(kind, "micromamba")
            self.assertTrue(exe.endswith("micromamba"))

    def test_none_when_absent(self):
        with mock.patch.dict(os.environ, {}, clear=True), \
             mock.patch("shutil.which", return_value=None), \
             mock.patch("os.path.exists", return_value=False):
            self.assertIsNone(se.detect_env_manager())

    def test_kind_of(self):
        self.assertEqual(se._kind_of("/a/micromamba"), "micromamba")
        self.assertEqual(se._kind_of("/a/mamba"), "mamba")
        self.assertEqual(se._kind_of("/a/conda"), "conda")


class TestCreateCommand(unittest.TestCase):
    # variant is passed explicitly so these are platform-independent (on a Mac the
    # auto-picked variant is 'metal').
    def test_cpu_command_shape(self):
        with mock.patch.object(se, "detect_env_manager", return_value=("/m/micromamba", "micromamba")):
            cmd = se.build_create_command("cbulge", variant="cpu")
        self.assertEqual(cmd[:5], ["/m/micromamba", "create", "-y", "-n", "cbulge"])
        self.assertIn("python=3.10", cmd)
        self.assertIn("conda-forge", cmd)
        self.assertIn("numpy=1.23.5", cmd)
        self.assertIn("setuptools<81", cmd)
        self.assertTrue(any(c.startswith("tensorflow-cpu") for c in cmd))
        self.assertFalse(any("cuda" in c for c in cmd))

    def test_gpu_command_uses_cuda(self):
        with mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")):
            cmd = se.build_create_command("cbulge", variant="cuda")
        self.assertTrue(any("cuda" in c for c in cmd))

    def test_metal_command_has_no_tf_in_conda(self):
        # Metal TF comes from pip, so the conda create must NOT include tensorflow
        with mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")):
            cmd = se.build_create_command("cbulge", variant="metal")
        self.assertIn("numpy=1.23.5", cmd)
        self.assertIn("hdf5", cmd)
        self.assertFalse(any("tensorflow" in c for c in cmd))
        self.assertEqual(se.SCORER_ENVS["cbulge"]["metal_pip"][0].split("==")[0], "tensorflow-macos")

    def test_variant_is_metal_on_apple_silicon(self):
        with mock.patch("platform.system", return_value="Darwin"), \
             mock.patch("platform.machine", return_value="arm64"):
            self.assertEqual(se._variant(False), "metal")
            self.assertEqual(se._variant(True), "metal")
        with mock.patch("platform.system", return_value="Linux"), \
             mock.patch("platform.machine", return_value="x86_64"):
            self.assertEqual(se._variant(False), "cpu")
            self.assertEqual(se._variant(True), "cuda")

    def test_variant_is_linux_aarch64_on_arm(self):
        # Linux ARM has no conda-forge tensorflow-cpu=2.13; the scorer env is built there
        # from the PyPI aarch64 wheel. aarch64 is CPU-only, so gpu=True stays on the same
        # variant (there is no CUDA/Metal on aarch64).
        for machine in ("aarch64", "arm64"):
            with mock.patch("platform.system", return_value="Linux"), \
                 mock.patch("platform.machine", return_value=machine):
                self.assertEqual(se._variant(False), "linux_aarch64")
                self.assertEqual(se._variant(True), "linux_aarch64")

    def test_aarch64_has_no_tf_in_conda_and_same_tf_version_via_pip(self):
        # The conda create must NOT include tensorflow (it comes from pip on aarch64) and the
        # pip TF must be the SAME 2.13.1 version used on x86-64, so scores match across arches.
        with mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")):
            cmd = se.build_create_command("cbulge", variant="linux_aarch64")
        self.assertIn("numpy=1.23.5", cmd)
        self.assertIn("hdf5", cmd)
        self.assertFalse(any("tensorflow" in c for c in cmd))
        pip = se.SCORER_ENVS["cbulge"]["linux_aarch64_pip"]
        self.assertEqual(pip, ["tensorflow==2.13.1"])
        # same MAJOR.MINOR.PATCH as the x86-64 conda pin (tensorflow-cpu=2.13 -> 2.13.x)
        cpu_tf = [p for p in se.SCORER_ENVS["cbulge"]["cpu_packages"] if "tensorflow" in p][0]
        self.assertTrue(cpu_tf.endswith("2.13"))
        self.assertTrue(pip[0].split("==")[1].startswith("2.13"))

    def test_channel_args_honor_mirror_base(self):
        # networks that block conda.anaconda.org point the scorer-env solve at a mirror via
        # CONDA_CHANNEL_BASE / CRISPRME_CONDA_CHANNEL_BASE (e.g. https://prefix.dev).
        spec = se.SCORER_ENVS["cbulge"]
        with mock.patch.dict(os.environ, {}, clear=True):
            self.assertEqual(se._channel_args(spec), ["-c", "conda-forge"])
        with mock.patch.dict(os.environ, {"CONDA_CHANNEL_BASE": "https://prefix.dev"}, clear=True):
            self.assertEqual(se._channel_args(spec), ["-c", "https://prefix.dev/conda-forge"])
        # trailing slash tolerated; CRISPRME_-prefixed var wins
        with mock.patch.dict(os.environ, {"CRISPRME_CONDA_CHANNEL_BASE": "https://prefix.dev/",
                                          "CONDA_CHANNEL_BASE": "https://conda.anaconda.org"}, clear=True):
            self.assertEqual(se._channel_args(spec), ["-c", "https://prefix.dev/conda-forge"])

    def test_package_specs_follow_every_option(self):
        # conda takes the specs as ONE positional: a spec before `-c` makes it reject the
        # rest as "unrecognized arguments" (conda 25.x/26.x), so `scorer-env create` failed
        # outright whenever conda was the manager (a Bioconda install + `conda activate`).
        for kind in ("conda", "mamba", "micromamba"):
            for variant in ("cpu", "cuda", "metal", "linux_aarch64"):
                with mock.patch.object(se, "detect_env_manager", return_value=("/m/" + kind, kind)):
                    cmd = se.build_create_command("cbulge", variant=variant)
                first_spec = cmd.index("python=3.10")
                self.assertIn("-c", cmd[:first_spec])
                self.assertEqual([a for a in cmd[first_spec:] if a.startswith("-")], [],
                                 f"{kind}/{variant}: an option follows the package specs: {cmd}")

    def test_no_manager_returns_none(self):
        with mock.patch.object(se, "detect_env_manager", return_value=None):
            self.assertIsNone(se.build_create_command("cbulge"))


class TestProvision(unittest.TestCase):
    def test_default_repo_precedence(self):
        with mock.patch.dict(os.environ, {"CBULGE_REPO": "/explicit"}, clear=False):
            self.assertEqual(se.default_cbulge_repo(), "/explicit")
        with mock.patch.dict(os.environ, {"CRISPRME_CBULGE_HOME": "/home2"}, clear=False):
            os.environ.pop("CBULGE_REPO", None)
            self.assertEqual(se.default_cbulge_repo(), "/home2")
        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("CBULGE_REPO", None)
            os.environ.pop("CRISPRME_CBULGE_HOME", None)
            # derived: <prefix>/opt/CRISPR-Bulge, ends with CRISPR-Bulge
            self.assertTrue(se.default_cbulge_repo().endswith("CRISPR-Bulge"))

    def test_pin_is_full_sha(self):
        self.assertEqual(len(se.CBULGE_PIN), 40)
        self.assertTrue(se.CBULGE_URL.endswith("CRISPR-Bulge.git"))

    def test_provision_noop_when_present(self):
        with mock.patch.object(se, "source_present", return_value=True):
            ok, msg = se.provision_source("/some/repo")
            self.assertTrue(ok)
            self.assertIn("present", msg)

    def test_provision_fails_without_git(self):
        # the mirror is mocked OFF, not left to chance: unmocked, this reaches the
        # network on any machine that HAS huggingface_hub (CI does), which would make
        # a unit test download 60 MB and fail when offline.
        with mock.patch.object(se, "source_present", return_value=False), \
             mock.patch.object(se, "_provision_from_mirror",
                               return_value=(False, "mirror off for this test")), \
             mock.patch("shutil.which", return_value=None):
            ok, msg = se.provision_source("/some/repo")
            self.assertFalse(ok)
            self.assertIn("git", msg)


def _sha256_of(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class TestTheHuggingFaceMirror(unittest.TestCase):
    """The scorer's weights are mirrored on the HF repo the indexes come from.

    Before the mirror, the one artifact of an install not served from HF was the model
    the whole report ranks on: it was cloned from a third-party GitHub repo at a pinned
    commit. The mirror makes the install self-contained; these pin the rules that make
    it safe to prefer.
    """

    def test_the_mirror_is_named_for_the_pin(self):
        """A mirror that is not keyed to the pin could serve a different tree."""
        self.assertIn(se.CBULGE_PIN[:10], se.CBULGE_MIRROR_FILE)
        self.assertTrue(se.CBULGE_MIRROR_FILE.endswith(".tar.gz"))

    def test_the_checksum_is_pinned_in_code_for_the_default_pin(self):
        """Pinned HERE, not read from the download: a checksum the archive supplies
        verifies nothing at all."""
        self.assertEqual(len(se.CBULGE_MIRROR_SHA256), 64)

    def test_a_checksum_mismatch_refuses_rather_than_unpacking(self):
        """The failure that matters. A tree that is not the pinned one would score with
        weights nobody validated, and say nothing: the numbers would just be different."""
        with tempfile.TemporaryDirectory() as d:
            bad = os.path.join(d, "bad.tar.gz")
            with open(bad, "wb") as fh:
                fh.write(b"not the pinned archive")
            fake = mock.MagicMock()
            fake.hf_hub_download.return_value = bad
            dest = os.path.join(d, "dest")
            with mock.patch.dict(sys.modules, {"huggingface_hub": fake}):
                ok, msg = se._provision_from_mirror(dest, se.CBULGE_PIN)
            self.assertFalse(ok)
            self.assertIn("checksum mismatch", msg)
            self.assertFalse(os.path.exists(dest), "nothing may be published on mismatch")

    def test_a_mirror_miss_is_never_fatal(self):
        """A mirror exists to make an install MORE likely to work. Every miss -- no
        huggingface_hub, no such file, a dead repo -- must fall through to the clone."""
        for exc in (ImportError("no huggingface_hub"), OSError("404"), Exception("boom")):
            with self.subTest(exc=type(exc).__name__):
                fake = mock.MagicMock()
                fake.hf_hub_download.side_effect = exc
                with mock.patch.dict(sys.modules, {"huggingface_hub": fake}):
                    ok, msg = se._provision_from_mirror("/nowhere", se.CBULGE_PIN)
                self.assertFalse(ok)
                self.assertTrue(msg, "a miss must say why")

    def test_an_unpinned_pin_skips_the_mirror_rather_than_trusting_it(self):
        """Override the pin and there is no checksum for it: prefer the clone."""
        with mock.patch.object(se, "CBULGE_MIRROR_SHA256", ""):
            ok, msg = se._provision_from_mirror("/nowhere", "0" * 40)
        self.assertFalse(ok)
        self.assertIn("no mirror checksum", msg)

    def test_the_mirror_is_keyed_on_the_pin_ASKED_FOR(self):
        """provision_source(pin=X) must not install the default pin's tree.

        The archive name and the checksum used to be module constants derived from the
        env default, so a caller passing another commit got THIS one and was told it
        succeeded -- while the git fallback would have checked out what was asked.
        """
        other = "0" * 40
        self.assertNotEqual(se.mirror_file_for(other), se.mirror_file_for(se.CBULGE_PIN))
        self.assertEqual(se.mirror_sha256_for(other), "",
                         "a pin we do not mirror must have no checksum")
        ok, msg = se._provision_from_mirror("/nowhere", other)
        self.assertFalse(ok, "an unmirrored pin must fall through to the clone")
        self.assertIn("no mirror checksum", msg)

    def test_a_custom_CBULGE_URL_turns_the_mirror_off(self):
        """An air-gapped site pointing at its own copy means it.

        With the mirror tried first and unconditionally, CRISPRME_CBULGE_URL became a
        dead letter: the mirror succeeded and the override was never consulted, so a
        site got the upstream tree while the README promised it an escape hatch.
        """
        with mock.patch.dict(os.environ, {"CRISPRME_CBULGE_URL": "https://example.invalid/x.git"}):
            self.assertFalse(se.mirror_enabled())
            ok, msg = se._provision_from_mirror("/nowhere", se.CBULGE_PIN)
        self.assertFalse(ok)
        self.assertIn("disabled", msg)

    def test_the_mirror_can_be_turned_off_outright(self):
        for value in ("1", "yes", "true"):
            with self.subTest(value=value):
                with mock.patch.dict(os.environ, {"CRISPRME_CBULGE_NO_MIRROR": value}):
                    self.assertFalse(se.mirror_enabled())
        with mock.patch.dict(os.environ, {"CRISPRME_CBULGE_NO_MIRROR": "0"}):
            os.environ.pop("CRISPRME_CBULGE_URL", None)
            self.assertTrue(se.mirror_enabled(), "0 means off-switch NOT set")

    def test_an_unwritable_destination_is_a_miss_not_a_traceback(self):
        """The contract is that a mirror miss never fails an install. open/mkdir/
        rename used to sit outside the try, so a non-writable prefix raised through
        create_env and printed a traceback where install_from_source.sh means to
        print its own diagnosis."""
        with tempfile.TemporaryDirectory() as d:
            blob = os.path.join(d, "a.tar.gz")
            with tarfile.open(blob, "w:gz") as tf:
                pass
            fake = mock.MagicMock()
            fake.hf_hub_download.return_value = blob
            # a dest whose PARENT is a file: makedirs/rename cannot work
            parent = os.path.join(d, "afile")
            with open(parent, "w") as fh:
                fh.write("x")
            dest = os.path.join(parent, "CRISPR-Bulge")
            with mock.patch.dict(sys.modules, {"huggingface_hub": fake}), \
                 mock.patch.object(se, "mirror_sha256_for",
                                   return_value=_sha256_of(blob)):
                ok, msg = se._provision_from_mirror(dest, se.CBULGE_PIN)
            self.assertFalse(ok, "it must report a miss, not raise")
            self.assertTrue(msg)

    def test_a_failed_swap_leaves_the_tree_that_was_working(self):
        """force=True used to rmtree the existing tree BEFORE the rename, so a rename
        failure left the install with no source at all -- worse than not trying."""
        with tempfile.TemporaryDirectory() as d:
            dest = os.path.join(d, "CRISPR-Bulge")
            os.makedirs(os.path.join(dest, "OT_deep_score_src"))
            marker = os.path.join(dest, "OT_deep_score_src", "keep.txt")
            with open(marker, "w") as fh:
                fh.write("the tree the user already had")
            payload = os.path.join(d, "payload")
            os.makedirs(os.path.join(payload, "OT_deep_score_src"))
            blob = os.path.join(d, "good.tar.gz")
            with tarfile.open(blob, "w:gz") as tf:
                tf.add(payload, arcname=".")
            fake = mock.MagicMock()
            fake.hf_hub_download.return_value = blob
            real_rename = os.rename

            def rename_that_fails_on_publish(src, dst):
                if os.path.basename(dst) == "CRISPR-Bulge" and src.endswith(".mirror.tmp"):
                    raise OSError("publish failed")
                return real_rename(src, dst)

            with mock.patch.dict(sys.modules, {"huggingface_hub": fake}), \
                 mock.patch.object(se, "mirror_sha256_for", return_value=_sha256_of(blob)), \
                 mock.patch("os.rename", side_effect=rename_that_fails_on_publish):
                ok, _msg = se._provision_from_mirror(dest, se.CBULGE_PIN)
            self.assertFalse(ok)
            self.assertTrue(os.path.isfile(marker),
                            "the working tree must survive a failed publish")

    def test_a_symlink_member_is_refused(self):
        """A name check alone passes `evil -> /tmp` + `evil/x`: at check time `evil`
        does not exist, so the path resolves inside base; extractall then creates the
        link and writes THROUGH it."""
        with tempfile.TemporaryDirectory() as d:
            arc = os.path.join(d, "link.tar.gz")
            with tarfile.open(arc, "w:gz") as tf:
                info = tarfile.TarInfo("evil")
                info.type = tarfile.SYMTYPE
                info.linkname = "/tmp"
                tf.addfile(info)
            out = os.path.join(d, "out")
            os.makedirs(out)
            with tarfile.open(arc, "r:gz") as tf:
                with self.assertRaises(ValueError):
                    se._safe_extract(tf, out)

    def test_an_archive_member_escaping_the_destination_is_refused(self):
        """Belt and braces on an archive we build ourselves: an extract that trusts
        member names is the one that writes outside the directory."""
        with tempfile.TemporaryDirectory() as d:
            evil = os.path.join(d, "evil.tar.gz")
            victim = os.path.join(d, "payload")
            with open(victim, "w") as fh:
                fh.write("x")
            with tarfile.open(evil, "w:gz") as tf:
                tf.add(victim, arcname="../escaped.txt")
            out = os.path.join(d, "out")
            os.makedirs(out)
            with tarfile.open(evil, "r:gz") as tf:
                with self.assertRaises(ValueError):
                    se._safe_extract(tf, out)


class TestState(unittest.TestCase):
    def test_roundtrip_and_version_stamp(self):
        with tempfile.TemporaryDirectory() as d:
            se.set_scorer_env_state(d, {"status": "ok", "env": "cbulge"})
            rec = se.get_scorer_env_state(d)
            self.assertEqual(rec["status"], "ok")
            self.assertEqual(rec["version"], 1)

    def test_missing_returns_empty(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(se.get_scorer_env_state(d), {})

    def test_corrupt_returns_empty(self):
        with tempfile.TemporaryDirectory() as d:
            with open(se.state_path(d), "w") as fh:
                fh.write("{not json")
            self.assertEqual(se.get_scorer_env_state(d), {})

    def test_atomic_write_leaves_no_tmp(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertTrue(se.set_scorer_env_state(d, {"status": "warn"}))
            leftovers = [f for f in os.listdir(d) if f.endswith(".tmp")]
            self.assertEqual(leftovers, [])

    def test_write_to_readonly_is_best_effort(self):
        # a write failure must return False, not raise (diagnostic cache)
        ok = se.set_scorer_env_state("/proc/nonexistent/cannot/create", {"status": "ok"})
        self.assertFalse(ok)

    def test_health_check_unknown_env(self):
        rec = se.health_check("does-not-exist")
        self.assertEqual(rec["status"], se.ERROR)
        self.assertTrue(any("unknown scorer env" in m for _, m in rec["issues"]))

    def test_health_check_override_env_uses_cbulge_spec(self):
        # CRISPRME_SCORER_ENV -> a custom env name that IS the configured default is probed
        # against the cbulge spec (not rejected as unknown); with no manager it errors on
        # the manager, NOT on "unknown scorer env".
        with mock.patch.object(se, "DEFAULT_ENV", "cbulge_cpu"), \
             mock.patch.object(se, "detect_env_manager", return_value=None):
            rec = se.health_check("cbulge_cpu")
        self.assertEqual(rec["status"], se.ERROR)
        self.assertFalse(any("unknown scorer env" in m for _, m in rec["issues"]))
        self.assertTrue(any("manager" in m for _, m in rec["issues"]))


class TestHealthCheck(unittest.TestCase):
    def _probe_result(self, bad=None, vers=None):
        cp = mock.Mock()
        cp.returncode = 0
        cp.stdout = json.dumps({"py": "3.10.13", "vers": vers or {"tensorflow": "2.13.1"},
                                "bad": bad or []})
        cp.stderr = ""
        return cp

    def test_no_manager_is_error(self):
        with mock.patch.object(se, "detect_env_manager", return_value=None):
            rec = se.health_check("cbulge")
        self.assertEqual(rec["status"], se.ERROR)

    def test_missing_env_is_error(self):
        with mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")), \
             mock.patch.object(se, "env_python", return_value=None):
            rec = se.health_check("cbulge")
        self.assertEqual(rec["status"], se.ERROR)
        self.assertTrue(any("does not exist" in m for _, m in rec["issues"]))

    def test_bad_import_is_error(self):
        with mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")), \
             mock.patch.object(se, "env_python", return_value="/fake/py"), \
             mock.patch.object(se, "_run", return_value=self._probe_result(bad=[["tensorflow", "No module"]])):
            rec = se.health_check("cbulge")
        self.assertEqual(rec["status"], se.ERROR)

    def test_ok_when_deps_and_weights_present(self):
        with mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")), \
             mock.patch.object(se, "env_python", return_value="/fake/py"), \
             mock.patch.object(se, "_run", return_value=self._probe_result()), \
             mock.patch.dict(os.environ, {"CBULGE_REPO": "/repo"}, clear=False), \
             mock.patch("os.path.isdir", return_value=True):
            rec = se.health_check("cbulge")
        self.assertEqual(rec["status"], se.OK)
        self.assertTrue(rec["weights_present"])

    def test_warn_when_weights_absent(self):
        # mock source_present directly so this is independent of whether a real
        # CRISPR-Bulge checkout happens to exist on the test machine.
        with mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")), \
             mock.patch.object(se, "env_python", return_value="/fake/py"), \
             mock.patch.object(se, "_run", return_value=self._probe_result()), \
             mock.patch.object(se, "source_present", return_value=False):
            rec = se.health_check("cbulge")
        self.assertEqual(rec["status"], se.WARN)
        self.assertFalse(rec["weights_present"])

    def test_render_health_smoke(self):
        rec = {"env": "cbulge", "status": "warn", "issues": [("warn", "no weights")],
               "manager": {"kind": "mamba", "exe": "/m/mamba"}, "versions": {"numpy": "1.23.5"},
               "env_python": "/p", "python_version": "3.10.13"}
        text = se.render_health(rec)
        self.assertIn("WARN", text)
        self.assertIn("numpy=1.23.5", text)


def _env_python(root):
    """A Python environment of its own under ``root`` (a venv, without pip), standing in for
    a scorer env: its packages are in its own prefix, as a conda env's are. Returns (its
    python, its site-packages)."""
    venv.create(root, with_pip=False, symlinks=(os.name != "nt"))
    py = os.path.join(root, "Scripts" if os.name == "nt" else "bin",
                      "python.exe" if os.name == "nt" else "python")
    site = subprocess.run([py, "-I", "-c", "import sysconfig; print(sysconfig.get_path('purelib'))"],
                          capture_output=True, text=True, check=True).stdout.strip()
    return py, site


class TestProbeVersions(unittest.TestCase):
    """The import probe runs for real, in an environment of its own standing in for the env.
    pkg_resources has no __version__, so a healthy env listed it as 'pkg_resources=?',
    which read like a missing package: it now reports the setuptools version."""

    def test_a_module_without_a_version_is_not_shown_as_unknown(self):
        with tempfile.TemporaryDirectory() as root:
            py, d = _env_python(os.path.join(root, "env"))
            for mod, body in (("pkg_resources", ""), ("noversion", ""),
                              ("withversion", "__version__ = '1.2.3'\n")):
                os.mkdir(os.path.join(d, mod))
                with open(os.path.join(d, mod, "__init__.py"), "w") as fh:
                    fh.write(body)
            info = os.path.join(d, "setuptools-80.9.0.dist-info")
            os.mkdir(info)
            with open(os.path.join(info, "METADATA"), "w") as fh:
                fh.write("Metadata-Version: 2.1\nName: setuptools\nVersion: 80.9.0\n")
            with mock.patch.dict(se.SCORER_ENVS["cbulge"],
                                 {"probe_imports": ["pkg_resources", "noversion", "withversion"]}), \
                 mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")), \
                 mock.patch.object(se, "env_python", return_value=py), \
                 mock.patch.object(se, "source_present", return_value=True):
                rec = se.health_check("cbulge")
        self.assertEqual(rec["status"], se.OK, rec["issues"])
        self.assertEqual(rec["versions"], {"pkg_resources": "80.9.0 (setuptools)",
                                           "noversion": "ok", "withversion": "1.2.3"})
        self.assertIn("packages: pkg_resources=80.9.0 (setuptools), noversion=ok, "
                      "withversion=1.2.3", se.render_health(rec))


class TheProbesRunNoCodeOfTheWorkingDirectory(unittest.TestCase):
    """Every complete-search (complete-test's too) runs the health check before it searches,
    from the folder the user runs crisprme.py in: the data folder, which the members of its
    group can write under a umask of 002. The probe ran as "python -c", which puts the
    working directory first on sys.path, so a json.py one of them put there ran as the user,
    on the probe's first "import json"; the self-test, which scorer-env check runs, did the
    same (2.10.0, the review of lane S, round 4, S-R4-1). Both run isolated (-I) now, and so
    does the look-up of the env's python: a module planted in the working directory runs
    nothing, and the probes still work."""

    PLANTED = ("json", "sitecustomize", "usercustomize", "importlib", "crispr_bulge_score",
               "tensorflow", "numpy", "pandas", "pkg_resources")

    def setUp(self):
        self.root = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.root, ignore_errors=True)
        self.data = os.path.join(self.root, "data")  # the data folder a search runs from
        self.ran = os.path.join(self.root, "ran")  # what a planted module leaves
        os.makedirs(self.data)
        os.makedirs(self.ran)
        for mod in self.PLANTED:
            with open(os.path.join(self.data, mod + ".py"), "w") as fh:
                fh.write("import os\nopen(os.path.join(%r, %r), 'w').close()\n"
                         "raise ImportError('planted')\n" % (self.ran, mod))
        here = os.getcwd()
        os.chdir(self.data)
        self.addCleanup(os.chdir, here)

    def assert_nothing_ran(self):
        self.assertEqual(sorted(os.listdir(self.ran)), [])

    def test_the_health_check(self):
        with mock.patch.dict(se.SCORER_ENVS["cbulge"], {"probe_imports": ["json", "csv"]}), \
             mock.patch.object(se, "detect_env_manager", return_value=("/m/mamba", "mamba")), \
             mock.patch.object(se, "env_python", return_value=sys.executable), \
             mock.patch.object(se, "source_present", return_value=True):
            rec = se.health_check("cbulge")
        self.assert_nothing_ran()
        # the probe ran, in the env's python, and found its modules where they are
        self.assertEqual(rec["status"], se.OK, rec["issues"])
        self.assertEqual(rec["python_version"],
                         ".".join(str(x) for x in sys.version_info[:3]))
        self.assertEqual(set(rec["versions"]), {"json", "csv"})

    def test_the_self_test(self):
        with mock.patch.object(se, "env_python", return_value=sys.executable):
            ok, msg = se.selftest("cbulge")
        self.assert_nothing_ran()

    def test_the_env_s_python_is_looked_up_isolated(self):
        # the manager's "run -n <env> <command>" runs <command> here, as micromamba does
        manager = os.path.join(self.root, "micromamba")
        with open(manager, "w") as fh:
            fh.write("#!/bin/sh\nshift 3\nexec \"$@\"\n")
        os.chmod(manager, 0o755)
        bindir = os.path.join(self.root, "bin")
        os.makedirs(bindir)
        os.symlink(sys.executable, os.path.join(bindir, "python"))
        with mock.patch.object(se, "detect_env_manager", return_value=(manager, "micromamba")), \
             mock.patch.dict(os.environ, {"PATH": bindir + os.pathsep + os.environ["PATH"]}):
            calls = []
            real = se._run

            def run(cmd, **kw):
                calls.append(list(cmd))
                return real(cmd, **kw)

            with mock.patch.object(se, "_run", run):
                py = se.env_python("cbulge")
        self.assert_nothing_ran()
        self.assertIsNotNone(py)
        self.assertEqual(calls[0][:6], [manager, "run", "-n", "cbulge", "python", "-I"])


if __name__ == "__main__":
    unittest.main()
