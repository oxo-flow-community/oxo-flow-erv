#!/usr/bin/env python3
"""Environment reproducibility audit for envs/*.yaml.

Two layers:

  * Static (always runs): every direct conda dependency is exact-pinned (a
    full version, or `==`), every pip requirement is exact-pinned or an
    immutable 40-hex Git commit, and the SQuIRE env carries the pinned
    stringtie/six/python closure the audit requires.  metadata.json and
    README.md must quote the actual exact pins.
  * Dynamic (runs when conda is on PATH and the channels are reachable):
    each env spec is dry-run solved for linux-64 with
    `CONDA_SUBDIR=linux-64 CONDA_OVERRIDE_GLIBC=2.17 conda create --dry-run
    --json --override-channels -c conda-forge -c bioconda ...` exactly as
    the bench host builds it.  If conda or the network is unavailable the
    test skips with an explicit message instead of silently passing.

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
        self.assertEqual(by_name.get("python"), "python=2.7.15")
        self.assertEqual(by_name.get("stringtie"), "stringtie=1.3.3b")
        self.assertEqual(by_name.get("six"), "six=1.16.0")
        self.assertEqual(by_name.get("pyfaidx"), "pyfaidx=0.5.9.5")
        self.assertEqual(by_name.get("bedtools"), "bedtools=2.25.0")
        self.assertEqual(by_name.get("samtools"), "samtools=1.15.1")
        self.assertEqual(by_name.get("pip"), "pip=20.0.2")
        # SQuIRE remains installed from the immutable upstream commit.
        self.assertEqual(len(pip), 1)
        self.assertIn("@885bf4d39cdb98c13036a9019bad12c52f4fd790", pip[0])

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
        readme = README.read_text()
        for pin in ("fastp 0.23.4", "STAR 2.7.7a", "samtools 1.15.1", "samtools 1.18",
                    "subread 2.0.1", "bedtools 2.31.1", "telescope 1.0.3",
                    "numpy 1.23.5", "tetranscripts 2.2.3", "python 3.10.8",
                    "python 2.7.15", "bedtools 2.25.0", "stringtie 1.3.3b",
                    "pyfaidx 0.5.9.5", "six 1.16.0", "pip 20.0.2"):
            self.assertIn(pin, toolchain, f"metadata toolchain missing {pin!r}")
        for pin in ("python 2.7.15", "stringtie 1.3.3b", "six 1.16.0",
                    "pyfaidx 0.5.9.5", "samtools 1.15.1", "python 3.10.8"):
            self.assertIn(pin, readme, f"README missing {pin!r}")

    def test_install_squire_fallback_uses_same_exact_pins(self):
        script = (ROOT / "scripts" / "install_squire.sh").read_text()
        self.assertIn('"pyfaidx==0.5.9.5"', script)
        self.assertIn('"six==1.16.0"', script)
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


if __name__ == "__main__":
    unittest.main(verbosity=2)
