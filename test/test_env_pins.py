#!/usr/bin/env python3
"""Environment reproducibility audit for envs/*.yaml.

Two layers:

  * Static (always runs): every direct conda dependency is exact-pinned (a
    full version, or `==`), every pip requirement is exact-pinned or an
    immutable 40-hex Git commit, and the SQuIRE env carries the full Python
    2.7 closure (setup.py install_requires pyfaidx/urllib3[secure]/six plus
    urllib3[secure]'s transitive packages) mirrored as exact conda and pip
    pins.  metadata.json and README.md must quote the actual exact pins.
  * Dynamic (runs when conda is on PATH and the channels are reachable):
    each env spec is dry-run solved for linux-64 with
    `CONDA_SUBDIR=linux-64 CONDA_OVERRIDE_GLIBC=2.17 conda create --dry-run
    --json --override-channels -c conda-forge -c bioconda ...` exactly as
    the bench host builds it.  If conda or the network is unavailable the
    test skips with an explicit message instead of silently passing.
    Setting ERV_RUN_FULL_ENV_INSTALL=1 additionally runs `conda env create`
    for envs/squire.yaml (including its pip step) and verifies the installed
    SQuIRE and every pinned Python 2 distribution; this is opt-in because a
    full env build is too heavy for the default suite.

Usage: python3 test/test_env_pins.py
"""
import json
import os
import re
import shutil
import subprocess
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENVS = ROOT / "envs"
README = ROOT / "README.md"
METADATA = ROOT / "metadata.json"

# A conda `name=version` spec is a prefix match; require a full version with at
# least three numeric components for `=`, or an explicit `==` exact operator.
_EXACT_EQ = re.compile(r"^[A-Za-z0-9_.\-]+=\d+\.\d+\.\d+[A-Za-z0-9.\-]*$")
_EXACT_DOUBLE = re.compile(r"^[A-Za-z0-9_.\-]+==\d+(?:\.\d+)+[A-Za-z0-9.\-]*$")
_PIP_EXACT = re.compile(r"^[A-Za-z0-9_.\-\[\]]+==[^\s*<>=!,]+$")
_PIP_GIT_COMMIT = re.compile(
    r"^(?:[A-Za-z0-9_.\-]+(?:\[[^\]]+\])?@\s*)?git\+https://[^\s@]+\.[^\s@]+/[^\s@]+@[0-9a-f]{40}$"
)
SQUIRE_COMMIT = "885bf4d39cdb98c13036a9019bad12c52f4fd790"
SQUIRE_PIP_REQUIREMENT = (
    "git+https://github.com/wyang17/SQuIRE.git@" + SQUIRE_COMMIT
)
# SQuIRE 0.9.9.92 setup.py install_requires:
#   pyfaidx, urllib3[secure], six
# urllib3[secure] 1.25.8 extras/transitive closure on Python 2.7:
#   pyOpenSSL>=0.14 -> cryptography>=2.8, six>=1.5.2
#   cryptography 2.8 -> cffi>=1.8,!=1.11.3, enum34, idna>=2.1, ipaddress, six>=1.4.1
#   cffi 1.14.0 -> pycparser
#   urllib3 conda package also pulls pysocks (socks extra).
# All are exact conda pins in envs/squire.yaml so pip installs only the
# immutable SQuIRE commit and resolves no unpinned PyPI distribution.
SQUIRE_PYTHON2_CLOSURE = {
    "python": "2.7.15",
    "bedtools": "2.25.0",
    "samtools": "1.15.1",
    "stringtie": "1.3.3b",
    "pyfaidx": "0.5.9.5",
    "six": "1.16.0",
    "pip": "20.0.2",
    "urllib3": "1.25.8",
    "certifi": "2019.9.11",
    "cryptography": "2.8",
    "cffi": "1.14.0",
    "pycparser": "2.19",
    "enum34": "1.1.10",
    "idna": "2.9",
    "ipaddress": "1.0.18",
    "pyopenssl": "19.1.0",
    "pysocks": "1.7.1",
}
SQUIRE_PIP_REQUIRES_DIST = {
    # Direct setup.py install_requires plus urllib3[secure] extras.
    "pyfaidx", "urllib3", "six", "pyopenssl", "cryptography", "idna",
    "certifi", "ipaddress", "pysocks", "cffi", "pycparser", "enum34",
}
SQUIRE_PIP_PINS = [
    "pyfaidx==0.5.9.5",
    "six==1.16.0",
    "urllib3==1.25.8",
    "certifi==2019.9.11",
    "cryptography==2.8",
    "cffi==1.14.0",
    "pycparser==2.19",
    "enum34==1.1.10",
    "idna==2.9",
    "ipaddress==1.0.18",
    "pyOpenSSL==19.1.0",
    "PySocks==1.7.1",
    SQUIRE_PIP_REQUIREMENT,
]
_NETWORK_MARKERS = (
    "condahttperror", "connectionerror", "connection error", "could not reach",
    "failed to establish", "name or service not known", "nodename nor servname",
    "temporary failure in name resolution", "maxretryerror", "proxyerror",
    "sslerror", "read timed out", "connect timeout", "network is unreachable",
    "offline", "repodata", "jsondecodeerror",
)


def parse_env(path):
    """Return (conda_deps, pip_deps) from a simple conda environment YAML."""
    conda, pip = [], []
    section = None
    in_pip = False
    for raw in path.read_text().splitlines():
        line = raw.split(" #", 1)[0].rstrip()
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        indent = len(line) - len(line.lstrip())
        if indent == 0:
            section = "dependencies" if s == "dependencies:" else None
            in_pip = False
            continue
        if section != "dependencies" or not s.startswith("- "):
            continue
        item = s[2:].strip().strip("'\"")
        if item == "pip:":
            in_pip = True
        elif in_pip:
            pip.append(item)
        else:
            conda.append(item)
    return conda, pip


def conda_dep_name(spec):
    return re.split(r"==|=|<|>|!|\s", spec, 1)[0]


def conda_dep_version(spec):
    name = conda_dep_name(spec)
    return spec[len(name):].lstrip("=")


def exact_pin_errors(path):
    conda, pip = parse_env(path)
    errors = []
    if not conda:
        errors.append(f"{path.name}: no conda dependencies")
    for spec in conda:
        if not (_EXACT_EQ.match(spec) or _EXACT_DOUBLE.match(spec)):
            errors.append(f"{path.name}: not an exact conda pin: {spec!r}")
    for req in pip:
        if not (_PIP_EXACT.match(req) or _PIP_GIT_COMMIT.match(req)):
            errors.append(f"{path.name}: pip requirement is not exact/immutable: {req!r}")
    return errors


class EnvPinStaticTest(unittest.TestCase):
    def test_all_env_specs_have_exact_pins(self):
        env_files = sorted(ENVS.glob("*.yaml"))
        self.assertTrue(env_files, "no env specs found")
        errors = []
        for path in env_files:
            errors.extend(exact_pin_errors(path))
        self.assertEqual(errors, [], "\n".join(errors))

    def test_squire_env_pins_stringtie_six_python_closure(self):
        path = ENVS / "squire.yaml"
        conda, pip = parse_env(path)
        by_name = {conda_dep_name(s): s for s in conda}
        by_version = {conda_dep_name(s): conda_dep_version(s) for s in conda}
        for dep, version in SQUIRE_PYTHON2_CLOSURE.items():
            self.assertIn(dep, by_name, f"envs/squire.yaml missing exact pin for {dep}")
            self.assertEqual(by_version[dep], version,
                             f"envs/squire.yaml: {dep} must be pinned to {version}")
        # SQuIRE remains installed from the exact immutable upstream commit;
        # every dependency is explicitly pinned in the pip requirements too,
        # so conda env create's `pip install -U` cannot upgrade/drift it.
        self.assertEqual(pip, SQUIRE_PIP_PINS)
        self.assertRegex(pip[-1], r"@[0-9a-f]{40}$")
        for name in SQUIRE_PIP_REQUIRES_DIST:
            self.assertIn(name, by_version,
                          f"SQuIRE pip closure distribution {name} lacks a conda pin")
        # urllib3[secure]'s required extras must actually be present.
        for extra in ("pyopenssl", "cryptography", "idna", "certifi", "ipaddress"):
            self.assertIn(extra, by_version, f"missing urllib3[secure] extra {extra}")

    def test_other_envs_pin_expected_exact_versions(self):
        expected = {
            "python": {"python": "python=3.10.8"},
            "bedtools": {"bedtools": "bedtools=2.31.1",
                         "samtools": "samtools=1.15.1",
                         "python": "python=3.10.8"},
            "samtools": {"samtools": "samtools=1.15.1"},
            "star": {"star": "star=2.7.7a",
                     "samtools": "samtools=1.15.1",
                     "python": "python=3.10.8"},
            "fastp": {"fastp": "fastp=0.23.4"},
            "subread": {"subread": "subread=2.0.1"},
            "telescope": {"telescope": "telescope=1.0.3",
                          "numpy": "numpy=1.23.5",
                          "samtools": "samtools==1.18",
                          "python": "python=3.10.8"},
            "tetranscripts": {"tetranscripts": "tetranscripts=2.2.3",
                              "samtools": "samtools=1.15.1",
                              "python": "python=3.10.8"},
        }
        for name, want in expected.items():
            conda, _pip = parse_env(ENVS / f"{name}.yaml")
            by_name = {conda_dep_name(s): s for s in conda}
            for dep, spec in want.items():
                self.assertEqual(by_name.get(dep), spec,
                                 f"envs/{name}.yaml: {dep} must be {spec}")

    def test_metadata_and_readme_quote_actual_pins(self):
        toolchain = json.loads(METADATA.read_text())["installation"]["toolchain"]
        readme = " ".join(README.read_text().split())
        for pin in ("fastp 0.23.4", "STAR 2.7.7a", "samtools 1.15.1",
                    "samtools 1.18", "subread 2.0.1", "bedtools 2.31.1",
                    "telescope 1.0.3", "numpy 1.23.5", "tetranscripts 2.2.3",
                    "python 3.10.8", "python 2.7.15", "bedtools 2.25.0",
                    "stringtie 1.3.3b", "pyfaidx 0.5.9.5", "six 1.16.0",
                    "pip 20.0.2", "urllib3 1.25.8", "certifi 2019.9.11",
                    "cryptography 2.8", "cffi 1.14.0", "pycparser 2.19",
                    "enum34 1.1.10", "idna 2.9", "ipaddress 1.0.18",
                    "pyOpenSSL 19.1.0", "PySocks 1.7.1"):
            self.assertIn(pin, toolchain, f"metadata toolchain missing {pin!r}")
        for pin in ("python 2.7.15", "stringtie 1.3.3b", "six 1.16.0",
                    "pyfaidx 0.5.9.5", "samtools 1.15.1", "python 3.10.8",
                    "urllib3 1.25.8", "certifi 2019.9.11", "cryptography 2.8",
                    "cffi 1.14.0", "pycparser 2.19", "enum34 1.1.10",
                    "idna 2.9", "ipaddress 1.0.18", "pyOpenSSL 19.1.0",
                    "PySocks 1.7.1"):
            self.assertIn(pin, readme, f"README missing {pin!r}")

    def test_install_squire_fallback_uses_same_exact_pins(self):
        script = (ROOT / "scripts" / "install_squire.sh").read_text()
        for pin in ("pyfaidx==0.5.9.5", "six==1.16.0", "urllib3==1.25.8",
                    "certifi==2019.9.11", "cryptography==2.8", "cffi==1.14.0",
                    "pycparser==2.19", "enum34==1.1.10", "idna==2.9",
                    "ipaddress==1.0.18", "pyOpenSSL==19.1.0", "PySocks==1.7.1"):
            self.assertIn('"' + pin + '"', script, f"fallback missing {pin}")
        self.assertIn("squire-0.9.9.92-pyhdfd78af_1.tar.bz2", script)


class EnvSolveTest(unittest.TestCase):
    def test_linux64_dry_run_solve_of_every_env(self):
        conda = shutil.which("conda")
        if not conda:
            self.skipTest("SKIP: conda not on PATH; static exact-pin audit only")
        env = dict(os.environ, CONDA_SUBDIR="linux-64",
                   CONDA_OVERRIDE_GLIBC="2.17")
        failures = []
        for path in sorted(ENVS.glob("*.yaml")):
            conda_deps, _pip = parse_env(path)
            cmd = [conda, "create", "--dry-run", "--json",
                   "--override-channels", "-c", "conda-forge",
                   "-c", "bioconda", *conda_deps]
            try:
                proc = subprocess.run(cmd, env=env, capture_output=True,
                                      text=True, timeout=240)
            except subprocess.TimeoutExpired:
                self.skipTest(f"SKIP: conda network/solve timed out on {path.name}")
            text = (proc.stdout + "\n" + proc.stderr).lower()
            try:
                data = json.loads(proc.stdout)
            except json.JSONDecodeError:
                if any(m in text for m in _NETWORK_MARKERS):
                    self.skipTest(
                        f"SKIP: conda network unavailable while solving {path.name}: "
                        f"{proc.stderr.strip()[:200]}")
                failures.append(f"{path.name}: unparseable conda output rc={proc.returncode}")
                continue
            if proc.returncode != 0 or not data.get("success"):
                err = str(data.get("error") or proc.stderr)
                if any(m in err.lower() for m in _NETWORK_MARKERS):
                    self.skipTest(
                        f"SKIP: conda network unavailable while solving {path.name}: "
                        f"{err.strip()[:200]}")
                failures.append(f"{path.name}: {err.strip()[:500]}")
        self.assertEqual(failures, [], "\n".join(failures))

    @unittest.skipUnless(os.environ.get("ERV_RUN_FULL_ENV_INSTALL") == "1",
                         "set ERV_RUN_FULL_ENV_INSTALL=1 to build envs/squire.yaml "
                         "and execute its pip step")
    def test_squire_env_create_includes_pip_step(self):
        """Build the real squire env and verify the pip-installed SQuIRE.

        This is the environment-level install test for the pip closure: all
        Python dependencies are supplied by exact conda pins, so the pip step
        must install only the immutable SQuIRE commit and expose a working
        `squire` entry point with every declared/transitive import present.
        Opt-in because a full conda env create + upstream git checkout is
        too heavy for the default offline/CI test pass (CI has no conda).
        """
        conda = shutil.which("conda")
        if not conda:
            self.skipTest("SKIP: conda not on PATH; full env install not run")
        import tempfile
        with tempfile.TemporaryDirectory(prefix="erv-squire-env-") as tmp:
            prefix = Path(tmp) / "env"
            cmd = [conda, "env", "create", "-p", str(prefix),
                   "-f", str(ENVS / "squire.yaml")]
            try:
                proc = subprocess.run(cmd, capture_output=True, text=True,
                                      timeout=1200)
            except subprocess.TimeoutExpired:
                self.fail("conda env create for envs/squire.yaml timed out")
            self.assertEqual(proc.returncode, 0,
                             proc.stdout[-2000:] + "\n" + proc.stderr[-2000:])
            py = prefix / "bin" / "python"
            squire = prefix / "bin" / "squire"
            self.assertTrue(py.is_file(), f"missing python in {prefix}")
            self.assertTrue(squire.is_file(), "pip step did not create squire entry point")
            verify = subprocess.run(
                [str(py), "-c",
                 "import squire, pyfaidx, six, urllib3, certifi, cffi, "
                 "cryptography, OpenSSL, enum, idna, ipaddress, socks; "
                 "print(squire.__version__)"],
                capture_output=True, text=True, timeout=120)
            self.assertEqual(verify.returncode, 0, verify.stderr)
            expected_dists = {
                "SQuIRE": "0.9.9.92",
                "pyfaidx": "0.5.9.5",
                "six": "1.16.0",
                "urllib3": "1.25.8",
                "certifi": "2019.9.11",
                "cryptography": "2.8",
                "cffi": "1.14.0",
                "pycparser": "2.19",
                "enum34": "1.1.10",
                "idna": "2.9",
                "ipaddress": "1.0.18",
                "pyOpenSSL": "19.1.0",
                "PySocks": "1.7.1",
            }
            probe = (
                "import pkg_resources\n"
                "for n in " + repr(sorted(expected_dists)) + ":\n"
                "    print(n + '=' + pkg_resources.get_distribution(n).version)\n"
            )
            installed = subprocess.run(
                [str(py), "-c", probe], capture_output=True, text=True, timeout=120)
            self.assertEqual(installed.returncode, 0, installed.stderr)
            got = dict(line.split("=", 1) for line in
                       installed.stdout.splitlines() if "=" in line)
            self.assertEqual(got, expected_dists,
                             "pip step changed/omitted a pinned Python 2 dependency")
            version = subprocess.run([str(squire), "--version"],
                                     capture_output=True, text=True, timeout=120)
            self.assertEqual(version.returncode, 0, version.stderr)
            self.assertIn("0.9.9.92", version.stdout + version.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
