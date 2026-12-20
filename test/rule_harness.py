#!/usr/bin/env python3
"""Boundary-stub harness for executing rule shell bodies without the engine.

The engine's `run` command is not used in tests (it can hang in some harnesses
and needs every conda environment).  Instead this module parses the TOML-like
rule blocks from modules/*.oxoflow, expands the documented placeholders for a
chosen config/group/sample, and runs the exact shell text with deterministic
stub binaries on PATH.  The stubs record their argv and create minimal outputs;
failure-injection is controlled by STUB_* environment variables.

This executes the rule shells' real logic: strict mode, stale-output cleanup,
EXIT traps, staging moves, fail-closed guards, argument branches and input
provenance (which files each tool is actually handed).
"""
import json
import os
import platform
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "main.oxoflow"
MODULES = ROOT / "modules"

TOOL_NAMES = ["STAR", "samtools", "telescope", "TEcount", "squire",
              "fastp", "featureCounts", "bedtools"]


def parse_sample_groups():
    """Read [[sample_groups]] blocks from main.oxoflow as {group: [sample]}."""
    groups = {}
    in_group = False
    name = None
    samples = None
    for line in MAIN.read_text().splitlines():
        s = line.strip()
        if s == "[[sample_groups]]":
            if name is not None and samples is not None:
                groups[name] = samples
            in_group, name, samples = True, None, None
            continue
        if s.startswith("[") and s.endswith("]"):
            if in_group and name is not None and samples is not None:
                groups[name] = samples
            in_group = False
            continue
        if not in_group:
            continue
        m = re.match(r'^name\s*=\s*"([^"]+)"', s)
        if m:
            name = m.group(1)
            continue
        m = re.match(r'^samples\s*=\s*\[(.*)\]', s)
        if m:
            samples = re.findall(r'"([^"]+)"', m.group(1))
    if in_group and name is not None and samples is not None:
        groups[name] = samples
    return groups


def parse_config():
    """Read the flat [config] defaults from main.oxoflow as {key: str}.

    Also injects the engine-derived `samples_list` (comma-joined, sorted,
    deduplicated sample ids) that oxo-flow exposes as config.samples_list.
    """
    config = {}
    in_config = False
    for line in MAIN.read_text().splitlines():
        s = line.strip()
        if s.startswith("["):
            in_config = s == "[config]"
            continue
        if not in_config or not s or s.startswith("#"):
            continue
        m = re.match(r'^([A-Za-z0-9_]+)\s*=\s*"([^"]*)"', s)
        if m:
            config[m.group(1)] = m.group(2)
            continue
        m = re.match(r"^([A-Za-z0-9_]+)\s*=\s*(-?\d+(?:\.\d+)?)\s*(?:#.*)?$", s)
        if m:
            config[m.group(1)] = m.group(2)
    groups = parse_sample_groups()
    all_samples = sorted({sample for samples in groups.values() for sample in samples})
    config["samples_list"] = ",".join(all_samples)
    for group, samples in groups.items():
        config["samples_" + group] = ",".join(samples)
    return config


def module_rules():
    """Return {rule_name: block_text} for every [[rules]] block."""
    found = {}
    for path in sorted(MODULES.glob("*.oxoflow")):
        parts = re.split(r"^\[\[rules\]\]", path.read_text(), flags=re.MULTILINE)
        for part in parts[1:]:
            block = "[[rules]]" + part
            m = re.search(r'^name\s*=\s*"([^"]+)"', block, re.MULTILINE)
            if m:
                found[m.group(1)] = block
    return found


def rule_shell(block):
    m = re.search(r'^shell\s*=\s*"""(.*?)"""', block, re.MULTILINE | re.DOTALL)
    if not m:
        raise AssertionError("rule has no triple-quoted shell")
    return m.group(1)


def rule_list(block, key):
    m = re.search(rf"^{key}\s*=\s*\[(.*?)\]", block, re.MULTILINE | re.DOTALL)
    if not m:
        return []
    return re.findall(r'"([^"]+)"', m.group(1))


def expand_path(template, config, group, sample):
    def repl(m):
        key = m.group(1)
        if key not in config:
            raise KeyError(f"unknown config key {key!r}")
        return str(config[key])
    text = re.sub(r"\{config\.([A-Za-z0-9_]+)\}", repl, template)
    return text.replace("{group}", group).replace("{sample}", sample)


def render_rule(name, config, group="cohort_a", sample="sample_01", threads=2):
    """Return (shell_text, inputs, outputs, log_path) with placeholders filled."""
    blocks = module_rules()
    if name not in blocks:
        raise KeyError(f"rule {name!r} not found")
    block = blocks[name]
    inputs = [expand_path(x, config, group, sample)
              for x in rule_list(block, "input")]
    outputs = [expand_path(x, config, group, sample)
               for x in rule_list(block, "output")]
    log_m = re.search(r'^log\s*=\s*"([^"]+)"', block, re.MULTILINE)
    log_path = expand_path(log_m.group(1), config, group, sample) if log_m else ""
    shell = rule_shell(block)

    def repl(m):
        if m.group("ckey"):
            key = m.group("ckey")
            if key not in config:
                raise KeyError(f"unknown config key {key!r}")
            return str(config[key])
        if m.group("simple"):
            return {"group": group, "sample": sample,
                    "log": log_path, "threads": str(threads)}[m.group("simple")]
        arr = inputs if m.group("listname") == "input" else outputs
        return arr[int(m.group("listidx"))]

    pattern = (r"\{(?:config\.(?P<ckey>[A-Za-z0-9_]+)|"
               r"(?P<simple>group|sample|log|threads)|"
               r"(?P<listname>input|output)\[(?P<listidx>\d+)\])}")
    shell = re.sub(pattern, repl, shell)
    return shell, inputs, outputs, log_path


STUB_TOOL_SOURCE = '''#!__PYEXE__
import json, os, sys, glob

LOGDIR = os.environ["STUB_LOG_DIR"]
TOOL = os.path.basename(sys.argv[0])
ARGV = sys.argv[1:]


def log(extra=None):
    rec = {"tool": TOOL, "argv": ARGV, "cwd": os.getcwd()}
    if extra:
        rec.update(extra)
    with open(os.path.join(LOGDIR, TOOL + ".jsonl"), "a") as fh:
        fh.write(json.dumps(rec) + "\\n")


def opt(name, default=None):
    if name in ARGV:
        i = ARGV.index(name)
        if i + 1 < len(ARGV):
            return ARGV[i + 1]
    return default


def positionals(value_opts=()):
    out, i = [], 0
    while i < len(ARGV):
        a = ARGV[i]
        if a in value_opts:
            i += 2
            continue
        if a.startswith("-"):
            i += 1
            continue
        out.append(a)
        i += 1
    return out


def touch(path, data="stub"):
    if not path:
        return
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    mode = "wb" if isinstance(data, bytes) else "w"
    with open(path, mode) as fh:
        fh.write(data)


if TOOL == "STAR":
    log({"PYTHONPATH": os.environ.get("PYTHONPATH", "")})
    prefix = opt("--outFileNamePrefix", "")
    if "SortedByCoordinate" in ARGV:
        touch(prefix + "_STARtmp/stub.part", b"stub-started")
    if os.environ.get("STUB_STAR_FAIL"):
        sys.exit(1)
    if "SortedByCoordinate" in ARGV:
        touch(prefix + "Aligned.sortedByCoord.out.bam", b"stub-sorted-bam")
    else:
        touch(prefix + "Aligned.out.bam", b"stub-unsorted-bam")
    touch(prefix + "Log.final.out", "stub star log\\n")

elif TOOL == "samtools":
    log()
    sub = ARGV[0] if ARGV else ""
    if sub == "sort":
        out, tmp = opt("-o"), opt("-T")
        if tmp:
            touch(tmp + ".0000.bam", b"tmp-shard")
        if os.environ.get("STUB_SAMTOOLS_FAIL"):
            sys.exit(1)
        touch(out, b"stub-sorted-bam")
    elif sub == "index":
        pos = positionals(("-@",))
        out = pos[-1] if len(pos) >= 2 else (pos[0] + ".bai" if pos else None)
        if os.environ.get("STUB_SAMTOOLS_FAIL"):
            sys.exit(1)
        touch(out, b"stub-bai")
    elif sub == "collate":
        out = opt("-o")
        if os.environ.get("STUB_SAMTOOLS_FAIL"):
            touch(out, b"partial-collated")
            sys.exit(1)
        touch(out, b"stub-collated-bam")
    elif sub == "faidx":
        out = opt("-o")
        pos = positionals(("-o",))
        lines = []
        if pos:
            try:
                for line in open(pos[-1]):
                    if line.startswith(">"):
                        name = line[1:].split()[0]
                        lines.append(f"{name}\\t1000\\t0\\t1000\\t1001\\n")
            except OSError:
                pass
        if not lines:
            lines = ["chr1\\t12000\\t0\\t12000\\t12001\\n", "chr2\\t8000\\t0\\t8000\\t8001\\n"]
        touch(out, "".join(lines))

elif TOOL == "telescope":
    log()
    outdir, tag = opt("--outdir"), opt("--exp_tag")
    os.makedirs(outdir, exist_ok=True)
    raw = os.path.join(outdir, f"{tag}-telescope_report.tsv")
    if os.environ.get("STUB_TELESCOPE_FAIL"):
        touch(raw, "partial telescope\\n")
        sys.exit(1)
    touch(raw, "## RunInfo\\n# notice\\n"
               "transcript\\tlocus\\tcount\\n"
               "MER41A__chr1_1500_1800_+\\tMER41A__chr1_1500_1800_+\\t10\\n"
               "LTR12C__chr1_6000_6300_-\\tLTR12C__chr1_6000_6300_-\\t4\\n")

elif TOOL == "TEcount":
    log({"TMPDIR": os.environ.get("TMPDIR", "")})
    outdir, project = opt("--outdir"), opt("--project")
    os.makedirs(outdir, exist_ok=True)
    touch(os.path.join(os.getcwd(), "TEcount.cwd.tmp"), "tmp")
    out = os.path.join(outdir, f"{project}.cntTable")
    if os.environ.get("STUB_TECOUNT_FAIL"):
        touch(out, "Geneid\\tSample\\n")
        sys.exit(1)
    touch(out, "Geneid\\tSample\\n"
               '"g1"\\t3\\n'
               '"MER41A__chr1_1500_1800_+:ERV1:LTR"\\t7\\n'
               '"LTR12C__chr1_6000_6300_-:ERVK:LTR"\\t2\\n')

elif TOOL == "squire":
    log({"PYTHONPATH": os.environ.get("PYTHONPATH", ""),
         "TMPDIR": os.environ.get("TMPDIR", "")})
    count, name = opt("--count_folder"), opt("--name")
    tmp = opt("--tempfolder") or count
    mapdir = opt("--map_folder")
    if glob.glob(os.path.join(mapdir, "*.log")):
        sys.exit("map folder contains a .log file")
    touch(os.path.join(tmp, "squire.tmp"), "tmp")
    os.makedirs(count, exist_ok=True)
    if os.environ.get("STUB_SQUIRE_FAIL"):
        touch(os.path.join(count, f"{name}_TEcounts.txt"), "partial\\n")
        sys.exit(1)
    header = "\\t".join(str(i) for i in range(18)) + "\\n"
    def te_row(te_id, cnt):
        f = [""] * 18
        f[3] = te_id
        f[15] = str(cnt)
        return "\\t".join(f) + "\\n"
    touch(os.path.join(count, f"{name}_TEcounts.txt"),
          header
          + te_row("chr1|1500|1800|MER41A:ERV1:LTR|35|+", 12)
          + te_row("chr1|1800|4200|MER41-int:ERV1:LTR|52|+", 8))
    touch(os.path.join(count, f"{name}_subFcounts.txt"),
          "chrom\\tstart\\tTE\\tstrand\\tlength\\tcpms\\ttot_counts\\n"
          "chr1\\t1500\\tMER41A:ERV1:LTR\\t+\\t300\\t1.0\\t12\\n"
          "chr1\\t1800\\tMER41-int:ERV1:LTR\\t+\\t2400\\t1.0\\t8\\n")
    touch(os.path.join(count, f"{name}_refGenecounts.txt"), "gene\\tcount\\n")

elif TOOL == "fastp":
    log()
    r1 = opt("-o")
    r2 = opt("-O")
    html, js = opt("--html"), opt("--json")
    if os.environ.get("STUB_FASTP_FAIL"):
        touch(r1, "partial")
        sys.exit(1)
    touch(r1, "trimmed-r1\\n")
    if r2:
        touch(r2, "trimmed-r2\\n")
    touch(html, "<html>fastp</html>\\n")
    touch(js, '{"summary": {}}\\n')

elif TOOL == "featureCounts":
    log()
    out = opt("-o")
    if os.environ.get("STUB_FEATURECOUNTS_FAIL"):
        touch(out, "partial")
        sys.exit(1)
    pos = positionals(("-T", "-a", "-o", "-t", "-g", "-s"))
    bam = pos[-1] if pos else "unknown.bam"
    touch(out, "# Program:featureCounts\\n"
               "Geneid\\tChr\\tStart\\tEnd\\tStrand\\tLength\\t" + bam + "\\n"
               "g1\\tchr1\\t501\\t1400\\t+\\t901\\t12\\n")

elif TOOL == "bedtools":
    log()
    sub = ARGV[0] if ARGV else ""
    if sub == "sort":
        if os.environ.get("STUB_BEDTOOLS_FAIL"):
            sys.exit(1)
        i, fai = opt("-i"), opt("-faidx")
        order = [l.split("\\t")[0] for l in open(fai) if l.strip()]
        rank = {c: n for n, c in enumerate(order)}
        rows = [l for l in open(i) if l.strip()]
        rows.sort(key=lambda l: (rank.get(l.split("\\t")[0], len(order)),
                                 int(l.split("\\t")[1])))
        sys.stdout.write("".join(rows))
    elif sub == "coverage":
        a = opt("-a")
        rows = [l for l in open(a) if l.strip()]
        mode = os.environ.get("STUB_BEDTOOLS_MODE", "ok")
        if mode == "empty":
            sys.exit(0)
        if mode == "truncated":
            rows = rows[:-1]
        for n, line in enumerate(rows, 1):
            f = line.rstrip("\\n").split("\\t")
            sys.stdout.write("\\t".join(f[:6] + [str(n * 2)]) + "\\n")
else:
    sys.exit("unknown stub tool " + TOOL)
'''

PYTHON_WRAPPER = '''#!__PYEXE__
import os, sys
argv = sys.argv[1:]
if len(argv) >= 2 and argv[0] == "-c" and "import squire" in argv[1]:
    print(os.path.join(os.environ["FAKE_SQUIRE_SITE"], "squire"))
    sys.exit(0)
os.execv(sys.executable, [sys.executable] + argv)
'''

READLINK_WRAPPER = '''#!__PYEXE__
import os, sys
args = sys.argv[1:]
if "-f" in args:
    print(os.path.realpath(args[-1]))
    sys.exit(0)
os.execv("/usr/bin/readlink", ["/usr/bin/readlink"] + args)
'''

MV_WRAPPER = '''#!__PYEXE__
import os, sys
args = sys.argv[1:]
if args and args[0] == "-T":
    args = args[1:]
os.execv("/bin/mv", ["/bin/mv"] + args)
'''

SED_WRAPPER = '''#!__PYEXE__
import os, sys
args = sys.argv[1:]
if args and args[0] == "-i":
    os.execv("/usr/bin/sed", ["/usr/bin/sed", "-i", ""] + args[1:])
os.execv("/usr/bin/sed", ["/usr/bin/sed"] + args)
'''


def _write_exe(path, text):
    path.write_text(text.replace("__PYEXE__", sys.executable))
    path.chmod(0o755)


class StubWorld:
    """Temporary directory with stub binaries on PATH and a fake SQuIRE site."""

    def __init__(self):
        import tempfile
        self._tmp = tempfile.TemporaryDirectory(prefix="erv-rules-")
        self.root = Path(self._tmp.name)
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.logs = self.root / "logs"
        self.logs.mkdir()
        self.fake_site = self.root / "fake_site"
        pkg = self.fake_site / "squire"
        pkg.mkdir(parents=True)
        (pkg / "__init__.py").write_text("")
        (pkg / "Count.py").write_text(
            "# fake SQuIRE Count\n"
            "awk 'FNR==NR{a[$4]++;next}!a[$4]{print $0}' dupe first > unique\n"
        )
        stub = self.bin / "stub_tool.py"
        _write_exe(stub, STUB_TOOL_SOURCE)
        for tool in TOOL_NAMES:
            (self.bin / tool).symlink_to(stub)
        _write_exe(self.bin / "python", PYTHON_WRAPPER)
        _write_exe(self.bin / "readlink", READLINK_WRAPPER)
        if platform.system() == "Darwin":
            _write_exe(self.bin / "mv", MV_WRAPPER)
            _write_exe(self.bin / "sed", SED_WRAPPER)
        self.env = os.environ.copy()
        self.env["PATH"] = str(self.bin) + ":" + self.env.get("PATH", "")
        self.env["STUB_LOG_DIR"] = str(self.logs)
        self.env["FAKE_SQUIRE_SITE"] = str(self.fake_site)
        self.env.pop("PYTHONPATH", None)

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        self._tmp.cleanup()

    def config(self, **overrides):
        cfg = parse_config()
        cfg["out_dir"] = str(self.root / "results")
        cfg["reads_dir"] = str(ROOT / "test" / "fixtures" / "raw")
        cfg["genome_fa"] = str(ROOT / "test" / "fixtures" / "reference" / "genome.fa")
        cfg["gene_gtf"] = str(ROOT / "test" / "fixtures" / "reference" / "genes.gtf")
        cfg["rmsk_table"] = str(ROOT / "test" / "fixtures" / "reference" / "rmsk.txt")
        cfg["ervmap_bed"] = str(ROOT / "test" / "fixtures" / "reference" / "ERVmap.bed")
        idx = self.root / "star_index"
        idx.mkdir(parents=True, exist_ok=True)
        (idx / "genomeParameters.txt").write_text("stub index\n")
        cfg["star_index_dir"] = str(idx)
        cfg.update({k: str(v) for k, v in overrides.items()})
        return cfg

    def write(self, path, text="stub\n"):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def run_rule(self, name, config, group="cohort_a", sample="sample_01",
                 threads=2, extra_env=None, timeout=90):
        shell, inputs, outputs, log = render_rule(name, config, group, sample, threads)
        env = dict(self.env)
        if extra_env:
            env.update({k: str(v) for k, v in extra_env.items()})
        proc = subprocess.run(["/bin/bash", "-c", shell], cwd=str(ROOT),
                              env=env, capture_output=True, text=True,
                              timeout=timeout)
        return proc, inputs, outputs, log

    def log_records(self, tool):
        path = self.logs / f"{tool}.jsonl"
        if not path.exists():
            return []
        return [json.loads(line) for line in path.read_text().splitlines() if line]
