#!/usr/bin/env python3
"""Per-commit performance and quality-of-results (QoR) tracking for the chip
flow on mini8, for CI (.github/workflows/perf.yml). Standard library only.
How and why: analysis/chip_perf.md.

  plan      what a workflow run measures (a GitHub Actions matrix)
  build     build the measurement harness at git revisions
  measure   callgrind instruction counts and timed runs of the built harnesses
  gate      a pull request against its base and the QoR baseline (exit 1 = fail)
  publish   append records to the data branch's file; render the trend page
  baseline  write the QoR baseline from a record
  noise     summarise A/A runs, which set the instruction threshold
"""
import argparse
import hashlib
import html
import itertools
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HARNESS = "fluid/crates/chip/examples/perf.rs"
DESIGN = "fluid/projects/mini-cpu/mini8.v"
BASELINE = "perf/mini8-qor.json"
DATA_FILE = "mini8.jsonl"
CLOCK_MHZ = 400
# A stage fails the gate when its instruction count grows by more than this.
# Set from A/A runs (`noise`); see analysis/chip_perf.md before changing it.
THRESHOLD_PCT = 1.0
ACCEPT_LABEL = "perf-regression-accepted"
# Not a gate: a note when the PR's whole run is this much slower than its
# base's on the same runner (A/A: under 0.5 %).
WALL_NOTICE_PCT = 3.0
# Most first-parent commits one run measures besides its own: a backfill, or
# a push catching up on commits whose run was cancelled.
MAX_BACKFILL = 30
# The harness's frozen cell recipes for commits before chip::library had
# per-cell functions, newest first: the wider-table library with flip-flop
# certificates and Timing::outside (#8), and the one before it.
LEGACY = ["--cfg perf_legacy_v1", "--cfg perf_legacy_v0"]
CORNERS = {"v108_t425": "1.08 V, 425 K", "v120_t300": "1.20 V, 300 K", "v132_t250": "1.32 V, 250 K"}
NOMINAL = "v120_t300"
# Instruction counts (callgrind, nominal corner): the flow's stages, in one
# process, and characterisation, one process per cell. The cells come from the
# harness (the library's `CellKind::ALL` and the flip-flop).
FLOW = ["parse", "synth", "equiv", "simulate", "activity", "sta", "power"]
LONG_POLES = ("FA", "DFF")  # counted first when present; affects order only
# A pull request is measured only if it changes one of these, or a file of a
# crate the chip crate depends on (found from the Cargo manifests).
WATCHED = ["fluid/Cargo.toml", "fluid/Cargo.lock", "rust-toolchain", "rust-toolchain.toml", "fluid/rust-toolchain",
           "fluid/rust-toolchain.toml", "fluid/projects/mini-cpu/", "perf/", ".github/workflows/perf.yml"]
# Cargo reads .cargo/config(.toml) from the build directory and every parent.
CARGO_CONFIG = re.compile(r"(^|/)\.cargo/config(\.toml)?$")
# Environment that can change QoR bits (CPU type has not: analysis/chip_perf.md).
QOR_ENV = ("rustc", "glibc", "image")


def cells_of(rec):
    """The cells a record counted, in the harness's order."""
    return rec.get("cells") or sorted(k.split(".", 1)[1] for k in rec.get("instructions", {}) if k.startswith("characterise."))


def gated(rec):
    """Instruction rows gated per pull request; `characterise` (their sum) is shown."""
    return ["total", *[f"characterise.{k}" for k in cells_of(rec)], *FLOW]


def rows(*recs):
    """Instruction rows for a table or chart, in order, over several records."""
    out = {}
    for r in recs:
        g = gated(r)
        for k in [g[0], "characterise", *g[1:]]:
            out.setdefault(k, None)
    return list(out)


def git(*args, cwd=ROOT):
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout.strip()


def load(path):
    return json.loads(Path(path).read_text())


def summary(text):
    """Append Markdown to the job summary (and print it)."""
    print(text)
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as f:
            f.write(text + "\n")


# ---------------------------------------------------------------- plan

def recorded(branch):
    """The commits the data branch has records of; None if it does not exist."""
    r = subprocess.run(["git", "ls-remote", "--exit-code", "--heads", "origin", branch], cwd=ROOT, capture_output=True)
    if r.returncode == 2:
        return None
    if r.returncode:
        sys.exit(f"cannot read {branch} (exit {r.returncode}); not planning a backfill on a guess")
    git("fetch", "--quiet", "origin", f"refs/heads/{branch}")
    return {json.loads(l)["sha"] for l in git("show", f"FETCH_HEAD:{DATA_FILE}").splitlines() if l.strip()}


def cmd_plan(a):
    """Matrix groups; the revisions in one group are measured on one runner.
    A push to main measures every first-parent commit since the newest one
    the data branch has (at most MAX_BACKFILL back), so the commits of a run
    that was cancelled or replaced are measured by the next; pushes run one
    at a time (the workflow's concurrency group). With no data branch yet it
    bootstraps, BOOTSTRAP_BACKFILL commits back."""
    event, head = os.environ["EVENT"], os.environ["GITHUB_SHA"]
    aa = int(os.environ.get("AA_RUNS") or 0)
    back = int(os.environ.get("BACKFILL") or 0)
    if not (0 <= aa <= 10 and 0 <= back <= MAX_BACKFILL):
        sys.exit(f"aa_runs must be 0-10 and backfill 0-{MAX_BACKFILL}")
    revs = None
    if event == "push":
        have = recorded(os.environ.get("DATA_BRANCH", "perf-data"))
        if have is None:
            revs = git("rev-list", "--first-parent", f"--max-count={int(os.environ.get('BOOTSTRAP_BACKFILL') or 0) + 1}", head).split()
        else:
            line = git("rev-list", "--first-parent", f"--max-count={MAX_BACKFILL + 1}", head).split()
            revs = line[:1] + list(itertools.takewhile(lambda r: r not in have, line[1:]))
    if event == "pull_request":
        # The merge commit's first parent is the base the PR is merged onto.
        base = git("rev-parse", f"{head}^1")
        print(f"base={base}")
        changed = git("diff", "--no-renames", "--name-only", base, head).splitlines()
        watched = WATCHED + sorted(chip_crates())
        hits = [f for f in changed if CARGO_CONFIG.search(f) or any(f == w or (w.endswith("/") and f.startswith(w)) for w in watched)]
        if not hits:
            print("skip=true")
            print("groups=[]")
            return
        groups = [{"id": "pr", "revs": [base, head], "repeats": 3}]
    elif aa:
        groups = [{"id": f"aa{i}", "revs": [head, head], "repeats": 5} for i in range(aa)]
    else:
        revs = revs or git("rev-list", "--first-parent", f"--max-count={back + 1}", head).split()
        groups = [{"id": f"c{i:02d}", "revs": [r], "repeats": 5 if i == 0 else 3} for i, r in enumerate(revs)]
    print("groups=" + json.dumps(groups))


def chip_crates():
    """Directories (with a trailing /) of the chip crate, every local crate it
    depends on (also per target), and every local [patch] crate, from the
    Cargo manifests."""
    fluid = ROOT / "fluid"
    top = tomllib.loads((fluid / "Cargo.toml").read_text())
    ws = top.get("workspace", {}).get("dependencies", {})
    todo = [fluid / "crates/chip"]
    todo += [fluid / spec["path"] for patches in top.get("patch", {}).values() for spec in patches.values()
             if isinstance(spec, dict) and "path" in spec]
    seen = set()
    while todo:
        d = todo.pop().resolve()
        if d in seen or not (d / "Cargo.toml").exists():
            continue
        seen.add(d)
        m = tomllib.loads((d / "Cargo.toml").read_text())
        tables = [m, *m.get("target", {}).values()]
        for table in tables:
            for section in ("dependencies", "dev-dependencies", "build-dependencies"):
                for name, spec in table.get(section, {}).items():
                    if isinstance(spec, dict) and spec.get("workspace"):
                        spec, base = ws.get(name, {}), fluid
                    else:
                        base = d
                    if isinstance(spec, dict) and "path" in spec:
                        todo.append(base / spec["path"])
    return {str(d.relative_to(ROOT)) + "/" for d in seen}


# ---------------------------------------------------------------- build

def cmd_build(a):
    """Build the harness at each revision, in its own worktree. The harness
    is the measuring instrument, so every revision gets the current one
    (old commits predate it). If that does not compile there, the current one
    with a frozen cell recipe of an earlier library (LEGACY, newest first) is
    tried, then the revision's own copy."""
    work = Path(a.work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    current = (ROOT / HARNESS).read_bytes()
    for sha in dict.fromkeys(git("rev-parse", r) for r in a.revs):
        manifest = work / f"{sha}.json"
        if manifest.exists():
            continue
        src = work / f"src-{sha[:12]}"
        git("worktree", "add", "--detach", str(src), sha)
        path = src / HARNESS
        own = path.read_bytes() if path.exists() else None
        info = {"sha": sha, "design": str(src / DESIGN)}
        attempts = [(current, "")] + [(current, f) for f in LEGACY] + ([(own, "")] if own not in (None, current) else [])
        for text, flags in attempts:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(text)
            env = {**os.environ, "CARGO_TARGET_DIR": str(work / "target")}
            if flags:
                env["RUSTFLAGS"] = f"{os.environ.get('RUSTFLAGS', '')} {flags}".strip()
            r = subprocess.run(["cargo", "build", "--release", "--locked", "-p", "chip", "--example", "perf"],
                               cwd=src / "fluid", env=env)
            if r.returncode == 0:
                info["harness"] = ("current" if text == current else "own") + (f" ({flags.split()[-1]})" if flags else "")
                # The instrument: the harness built, how, and the script measuring.
                info["harness_sha256"] = hashlib.sha256(
                    text + b"\0" + flags.encode() + b"\0" + Path(__file__).read_bytes()).hexdigest()[:16]
                info["bin"] = str(work / f"perf-{sha[:12]}")
                shutil.copy2(work / "target/release/examples/perf", info["bin"])
                break
        else:
            info["error"] = "the harness does not build at this commit"
        manifest.write_text(json.dumps(info))


# ---------------------------------------------------------------- measure

def run_env(cache):
    """A small, fixed environment and one rayon thread, so counts and times
    do not depend on the caller or on scheduling. Counts also depend on the
    lengths of the paths the harness gets (0.09 % in equiv between a relative
    and an absolute design path, likely through heap layout), so each path
    has the same length for every commit: work/src-<sha12>, work/perf-<sha12>
    and tempfile.mkdtemp directories."""
    env = {"PATH": os.environ["PATH"], "FLUID_CACHE": str(cache), "RAYON_NUM_THREADS": "1"}
    if "VALGRIND_LIB" in os.environ:
        env["VALGRIND_LIB"] = os.environ["VALGRIND_LIB"]
    return env


def callgrind(slot, mode, stages, out_dir, cache):
    """Start one callgrind run. Zeroing the counters on entry to each stage
    function and dumping them on exit gives that stage's instructions on
    every thread (characterisation runs on rayon's worker thread)."""
    out_dir.mkdir(parents=True)
    cmd = ["valgrind", "--tool=callgrind", f"--callgrind-out-file={out_dir / 'cg.out'}"]
    for s in stages:
        cmd += [f"--zero-before=perf_stage_{s}", f"--dump-after=perf_stage_{s}"]
    cmd += [slot["bin"], slot["design"], str(CLOCK_MHZ), mode]
    return subprocess.Popen(cmd, env=run_env(cache), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def read_dumps(out_dir):
    """Instructions per stage from the dumps of one callgrind run."""
    counts = {}
    for f in out_dir.glob("cg.out.*"):
        text = f.read_text(errors="replace")
        stage = re.search(r"^desc: Trigger: --dump-after=perf_stage_(\w+)", text, re.M).group(1)
        counts[stage] = counts.get(stage, 0) + int(re.search(r"^totals:\s*(\d+)", text, re.M).group(1))
    return counts


def environment():
    cpu = next((l.split(":", 1)[1].strip() for l in Path("/proc/cpuinfo").read_text().splitlines()
                if l.startswith("model name")), "unknown")
    return {
        "rustc": subprocess.run(["rustc", "-V"], capture_output=True, text=True).stdout.strip(),
        "valgrind": subprocess.run(["valgrind", "--version"], capture_output=True, text=True).stdout.strip() if shutil.which("valgrind") else None,
        "glibc": os.confstr("CS_GNU_LIBC_VERSION"),
        "image": f"{os.environ.get('ImageOS', 'local')} {os.environ.get('ImageVersion', '')}".strip(),
        "cpu": cpu,
        "cpus": os.cpu_count(),
    }


def commit_info(sha):
    full, short, date, subject = git("log", "-1", "--format=%H%x1f%h%x1f%cI%x1f%s", sha).split("\x1f")
    return {"sha": full, "short": short, "date": date, "subject": subject}


def timed_run(slot, cache=None):
    """One native run of every stage at every corner, with fresh libraries."""
    keep = cache is not None
    cache = cache or Path(tempfile.mkdtemp(prefix="perf-cache-"))
    try:
        r = subprocess.run([slot["bin"], slot["design"], str(CLOCK_MHZ), "all"], env=run_env(cache),
                           capture_output=True, text=True, check=True)
        return json.loads(r.stdout)
    finally:
        if not keep:
            shutil.rmtree(cache)


def count_units(slots, work):
    """Instruction counts under callgrind: per slot, the flow's stages in one
    run and each of its harness's cells in its own, every run in parallel
    (counts do not depend on load), longest first. Each cell's checksum must
    match the library the slot's timed run built. A mismatch fails the last
    slot (the commit under test); on an earlier one (a PR's base) it is
    recorded, and the gate treats the base as measured by another instrument."""
    order = {}
    for i, s in slots.items():
        heavy = [k for k in LONG_POLES if k in s["cells"]]
        order[i] = [*[f"cell:{k}" for k in heavy], "flow", *[f"cell:{k}" for k in s["cells"] if k not in heavy]]
    units = [(i, o[n]) for n in range(max(map(len, order.values()))) for i, o in order.items() if n < len(o)]
    running, results = [], {i: {"qor": {}, "counts": {}, "recipe_mismatch": []} for i in slots}
    while units or running:
        while units and len(running) < int(os.environ.get("PERF_JOBS") or os.cpu_count() or 2):
            i, mode = units.pop(0)
            out = work / "counts" / f"{i}-{mode.replace(':', '-')}"
            cache = slots[i]["cache"] if mode == "flow" else Path(tempfile.mkdtemp(prefix="perf-cache-"))
            stages = FLOW if mode == "flow" else ["characterise_cell"]
            running.append((i, mode, out, callgrind(slots[i], mode, stages, out, cache), cache))
        done = next((u for u in running if u[3].poll() is not None), None)
        if done is None:
            time.sleep(1)
            continue
        running.remove(done)
        i, mode, out, p, cache = done
        stdout, stderr = p.communicate()
        if mode != "flow":
            shutil.rmtree(cache, ignore_errors=True)
        if p.returncode:
            sys.exit(f"callgrind {mode} failed:\n{stderr[-3000:]}")
        counts = read_dumps(out)
        if mode == "flow":
            results[i]["qor"] = json.loads(stdout)["qor"]
            results[i]["counts"].update(counts)
        else:
            kind = mode[5:]
            want, got = slots[i]["checksums"].get(kind), json.loads(stdout)["checksum"]
            if want is not None and not same_cell(got, want):
                if i == max(slots):
                    sys.exit(f"cell:{kind} built a cell that differs from the library's: "
                             f"perf_stage_characterise_cell in {HARNESS} no longer builds what chip::library::at builds")
                results[i]["recipe_mismatch"].append(kind)
            results[i]["counts"][f"characterise.{kind}"] = counts["characterise_cell"]
        print(f"  slot {i} {mode}: {sum(counts.values()):,} instructions", flush=True)
    for i, r in results.items():
        c = r["counts"]
        missing = [k for k in [*[f"characterise.{k}" for k in slots[i]["cells"]], *FLOW] if k not in c]
        if missing:
            sys.exit(f"no counts for {missing}")
        c["characterise"] = sum(c[f"characterise.{k}"] for k in slots[i]["cells"])
        c["total"] = sum(c[k] for k in FLOW) + c["characterise"]
    return results


def same_cell(a, b):
    """Checksums (sums per field) of two characterised cells agree: the same
    fields, each to a relative 1e-9 (valgrind's libm may differ in last bits).
    Harnesses from before the per-field checksum print one number."""
    if isinstance(a, (int, float)) or isinstance(b, (int, float)):
        return isinstance(a, (int, float)) and isinstance(b, (int, float)) and math.isclose(a, b, rel_tol=1e-9)
    return a.keys() == b.keys() and all(math.isclose(a[k], b[k], rel_tol=1e-9) for k in a)


def baseline_at(sha, qor):
    """The baseline file's reason at a commit, and whether the commit's QoR
    matches it; None before tracking began."""
    try:
        b = json.loads(git("show", f"{sha}:{BASELINE}"))
    except subprocess.CalledProcessError:
        return None
    return {"reason": b.get("reason", ""), "matches": b.get("qor") == qor}


def steps(records):
    """For each record after the first whose QoR differs from the one before:
    (index, kind, text). kind "baseline": the commit changed the baseline's
    reason and matches the new baseline, one reviewed edit; "earlier": before
    the baseline file existed; "unreviewed": anything else."""
    out = []
    for i in range(1, len(records)):
        prev, r = records[i - 1], records[i]
        if r.get("qor") == prev.get("qor"):
            continue
        b, pb = r.get("baseline"), prev.get("baseline") or {}
        if b is None:
            out.append((i, "earlier", "QoR changed before QoR tracking began"))
        elif b.get("matches") and b.get("reason") != pb.get("reason"):
            out.append((i, "baseline", f"baseline updated: {b['reason']}"))
        else:
            out.append((i, "unreviewed", "QoR changed without a baseline update"))
    return out


def cmd_measure(a):
    """Per slot: one timed run, which also leaves the libraries for the
    `flow` count; the callgrind counts; then the other timed runs, alternating
    between slots so drift on the runner hits them alike."""
    work, out = Path(a.work).resolve(), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    slots = {i: load(work / f"{git('rev-parse', r)}.json") for i, r in enumerate(a.revs)}
    live = {i: s for i, s in slots.items() if "bin" in s}
    runs = {}
    for i, s in live.items():
        s["cache"] = Path(tempfile.mkdtemp(prefix="perf-lib-"))
        runs[i] = [timed_run(s, s["cache"])]
        if not runs[i][0].get("cells"):
            sys.exit(f"the harness at {s['sha'][:12]} does not report its cells")
        s["cells"], s["checksums"] = runs[i][0]["cells"], runs[i][0].get("cell_checksums", {})
    counted = count_units(live, work)
    for s in live.values():
        shutil.rmtree(s["cache"], ignore_errors=True)
    for k in range(1, a.repeats):
        for i in (list(live) if k % 2 else list(live)[::-1]):
            runs[i].append(timed_run(live[i]))
    env = environment()
    url = None
    if os.environ.get("GITHUB_RUN_ID"):
        url = f"{os.environ['GITHUB_SERVER_URL']}/{os.environ['GITHUB_REPOSITORY']}/actions/runs/{os.environ['GITHUB_RUN_ID']}"
    for i, s in slots.items():
        rec = {"schema": 1, **commit_info(s["sha"]), "design": DESIGN, "clock_mhz": CLOCK_MHZ, "run": url}
        if i not in live:
            rec["error"] = s["error"]
        else:
            qors = [r["qor"] for r in runs[i]]
            rec.update({
                "harness": s["harness"],
                "harness_sha256": s["harness_sha256"],
                "recipe_mismatch": counted[i]["recipe_mismatch"],
                "cells": s["cells"],
                "qor": qors[0],
                # Every timed run gave the same QoR, and the run under valgrind the
                # same design-level QoR.
                "deterministic": all(q == qors[0] for q in qors) and all(
                    qors[0][k] == v for k, v in counted[i]["qor"].items() if k.split(".")[0] not in CORNERS),
                # The run under valgrind reads the nominal library back from the
                # disk cache: its timing and power match a fresh library's to the
                # bit. False before serde_json's float_roundtrip (one ulp off).
                "cache_exact": all(qors[0][k] == v for k, v in counted[i]["qor"].items() if k.split(".")[0] in CORNERS),
                "instructions": counted[i]["counts"],
                "seconds": {k: [r["seconds"][k] for r in runs[i]] for k in runs[i][0]["seconds"]},
                "env": env,
                "baseline": baseline_at(s["sha"], qors[0]),
            })
        (out / f"r{i}.json").write_text(json.dumps(rec, indent=1, sort_keys=True))
        print(f"r{i}: {rec['short']} {'error: ' + rec['error'] if 'error' in rec else 'ok'}")


# ---------------------------------------------------------------- formatting

def fmt_count(n):
    for div, unit in ((1e9, "G"), (1e6, "M"), (1e3, "k")):
        if abs(n) >= div:
            return f"{n / div:.4g} {unit}"
    return str(n)


def fmt(v):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return str(v).lower() if isinstance(v, bool) else str(v)
    return f"{v:,}" if isinstance(v, int) else f"{v:.6g}"


def pct(new, old):
    if not isinstance(new, (int, float)) or not isinstance(old, (int, float)) or isinstance(new, bool) or old == 0:
        return ""
    return f"{100 * (new / old - 1):+.3f} %"


def wall(rec, key):
    """Median and spread of a stage's wall time; `characterise` etc. sum the corners."""
    secs = rec.get("seconds", {})
    keys = [k for k in secs if k == key or k.startswith(key + ".")] if key != "total" else list(secs)
    if not keys:
        return None
    per_run = [sum(secs[k][j] for k in keys) for j in range(len(secs[keys[0]]))]
    return statistics.median(per_run), min(per_run), max(per_run)


def qor_diff(old, new):
    keys = sorted(set(old) | set(new))
    return [(k, old.get(k), new.get(k)) for k in keys if old.get(k) != new.get(k)]


def diff_table(rows, left, right):
    out = [f"| metric | {left} | {right} | change |", "|---|---|---|---|"]
    out += [f"| `{k}` | {'—' if a is None else repr(a)} | {'—' if b is None else repr(b)} | {pct(b, a)} |" for k, a, b in rows]
    return "\n".join(out)


# ---------------------------------------------------------------- gate

def env_changes(old, new):
    """Differences in the environment that can move QoR bits."""
    return {k: (old.get(k), new.get(k)) for k in QOR_ENV if old.get(k) and old.get(k) != new.get(k)}


def cmd_gate(a):
    base, head = load(a.base_record), load(a.head_record)
    baseline = load(ROOT / BASELINE)
    try:
        base_baseline = json.loads(git("show", f"{a.base}:{BASELINE}"))
    except subprocess.CalledProcessError:
        base_baseline = None
    failures, notes = [], []
    md = [f"## Chip performance and QoR: `{head['short']}` against base `{base['short']}`", ""]
    if "error" in head:
        summary("\n".join(md + [f"**FAIL**: {head['error']}."]))
        sys.exit(1)

    # QoR: exact, against the checked-in baseline.
    if not head["deterministic"]:
        failures.append("QoR differed between runs of the same build: the flow is not deterministic")
    if head.get("cache_exact") is False:
        failures.append("timing or power differs when the library is read back from the disk cache, "
                        "not characterised: the cache no longer stores floats exactly")
    diff = qor_diff(baseline["qor"], head["qor"])
    # The base measured on this runner against the baseline at the base: if it
    # differs too, the runner's environment moved the numbers, not this PR.
    drift = []
    if "error" not in base and base_baseline is not None:
        drift = qor_diff(base_baseline["qor"], base["qor"])
    if diff:
        if drift and base["qor"] == head["qor"]:
            failures.append(f"QoR differs from `{BASELINE}` in {len(diff)} metric(s), and main differs from its baseline "
                            "the same way: not this PR (see below)")
        else:
            failures.append(f"QoR differs from `{BASELINE}` in {len(diff)} metric(s)")
        proposed = {**baseline, "reason": "EDIT: why these numbers changed", "measured_in": head.get("run"),
                    "env": head["env"], "qor": head["qor"]}
        proposed.pop("measured_at", None)
        Path(a.proposed).parent.mkdir(parents=True, exist_ok=True)
        Path(a.proposed).write_text(json.dumps(proposed, indent=1, sort_keys=True) + "\n")
        md += ["### QoR differs from the baseline", "",
               f"Any change fails until `{BASELINE}` is updated in this PR with a new `reason`. "
               f"The artifact `gate-pr` holds `{Path(a.proposed).name}` with the new numbers; copy it over the baseline and write the reason.", "",
               diff_table(diff, "baseline", "this PR"), ""]
        changed_env = env_changes(baseline.get("env", {}), head["env"])
        if changed_env:
            md += ["The environment differs from the baseline's: " + "; ".join(f"{k} `{o}` → `{n}`" for k, (o, n) in changed_env.items()) + ".", ""]
    if drift:
        same = "the same as this PR's" if base["qor"] == head["qor"] else "not the same as this PR's"
        benv = base_baseline.get("env") or {}
        moved = env_changes(benv, base["env"])
        unreviewed = ("a change reached `main` without a baseline update (a direct push, or a merge over a failing "
                      "gate; look for an *unreviewed* step on the trend)")
        if benv and not moved:
            cause = f"The environment matches the baseline's, so {unreviewed}."
        else:
            listed = "; ".join(f"{k} `{o}` → `{n}`" for k, (o, n) in moved.items())
            cause = f"Either the runner's environment changed{f' ({listed})' if listed else ''}, or {unreviewed}."
        md += [f"### Main differs from its baseline too", "",
               f"Measured on this runner, the base `{base['short']}` differs from `{BASELINE}` at the base in {len(drift)} metric(s) "
               f"({same}). {cause} Record the numbers with a reason that names the cause.", "",
               diff_table(drift, "baseline at base", "base on this runner"), ""]
    if base_baseline is not None and base_baseline.get("qor") != baseline["qor"]:
        reason = baseline.get("reason", "").strip()
        if not reason or reason == base_baseline.get("reason", "").strip() or reason.startswith("EDIT"):
            failures.append(f"`{BASELINE}` changed without a new `reason`")
        else:
            notes.append(f"intentional QoR change, baseline updated: {reason}")
        md += ["### Baseline updated in this PR", "", f"Reason: {reason or '(none)'}", "",
               diff_table(qor_diff(base_baseline["qor"], baseline["qor"]), "main", "this PR"), ""]
    if not diff:
        md += [f"QoR: identical to the baseline ({len(head['qor'])} metrics, three corners).", ""]

    # Tool performance: instruction counts, base and head on this runner.
    if "error" in base:
        notes.append(f"base not measured ({base['error']}): instruction counts not compared")
    else:
        other = []
        if base.get("harness_sha256") != head.get("harness_sha256"):
            other.append(f"the base was measured with another harness (base: {base.get('harness')}; this PR: {head.get('harness')})")
        if base.get("recipe_mismatch"):
            other.append(f"the base's per-cell runs ({', '.join(base['recipe_mismatch'])}) did not reproduce its library's cells")
        if other:
            notes.append("different instruments: " + "; ".join(other) + f". Counts are compared anyway; growth over "
                         f"{THRESHOLD_PCT:g} % needs the `{ACCEPT_LABEL}` label")
        md += [f"### Instructions (callgrind, one thread, nominal corner; gate +{THRESHOLD_PCT:g} % per row)"
               + (" — base measured with a different harness" if other else ""), "",
               "| stage | base | this PR | change |", "|---|---|---|---|"]
        worse, gated_rows = [], set(gated(base)) & set(gated(head))
        for s in rows(base, head):
            b, h = base["instructions"].get(s), head["instructions"].get(s)
            if b is None or h is None:
                md.append(f"| {s} | {'—' if b is None else fmt_count(b)} | {'—' if h is None else fmt_count(h)} | only in one |")
                continue
            change = 100 * (h / b - 1)
            flag = ""
            if s in gated_rows and change > THRESHOLD_PCT:
                worse.append(f"{s} {change:+.2f} %")
                flag = " **regression**"
            md.append(f"| {s} | {fmt_count(b)} | {fmt_count(h)} | {change:+.3f} %{flag} |")
        md.append("")
        if worse:
            if a.accept:
                notes.append(f"instruction regressions accepted by the `{ACCEPT_LABEL}` label: {', '.join(worse)}")
            else:
                failures.append(f"instructions grew past {THRESHOLD_PCT:g} %: {', '.join(worse)} "
                                f"(if intended, add the `{ACCEPT_LABEL}` label and say why in the PR)")
        wb, wh = wall(base, "total")[0], wall(head, "total")[0]
        if wh / wb - 1 > WALL_NOTICE_PCT / 100:
            notes.append(f"wall time {100 * (wh / wb - 1):+.1f} % on this runner (not gated; same-runner A/A noise is under 0.5 %); "
                         "instruction counts miss cache and memory effects, so look")
        md += ["### Wall time (not gated: shared runners are noisy)", "",
               f"Median of {len(head['seconds']['parse'])} runs, one thread, all three corners; range in brackets.", "",
               "| stage | base | this PR |", "|---|---|---|"]
        for s in ["total", "characterise", "equiv", "activity", "synth", "simulate"]:
            cells = []
            for r in (base, head):
                m, lo, hi = wall(r, s)
                cells.append(f"{m:.3g} s [{lo:.3g}–{hi:.3g}]")
            md.append(f"| {s} | {cells[0]} | {cells[1]} |")
        md.append("")
    md.append(f"Runner: {head['env']['cpu']}, {head['env']['image']}, {head['env']['rustc']}, {head['env']['glibc']}.")
    verdict = "**PASS**" if not failures else "**FAIL**"
    md[1:1] = ["", f"{verdict}" + "".join(f"\n- {f}" for f in failures) + "".join(f"\n- note: {n}" for n in notes), ""]
    summary("\n".join(md))
    sys.exit(1 if failures else 0)


# ---------------------------------------------------------------- baseline

def cmd_baseline(a):
    rec = load(a.record)
    out = {"design": DESIGN, "clock_mhz": CLOCK_MHZ, "reason": a.reason, "measured_in": rec.get("run"), "env": rec["env"], "qor": rec["qor"]}
    (ROOT / BASELINE).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


# ---------------------------------------------------------------- noise

def cmd_noise(a):
    """A/A: each group measured the same commit twice on one runner."""
    groups = {}
    for p in sorted(Path(a.records).rglob("r*.json")):
        groups.setdefault(p.parent, []).append(load(p))
    pairs = [g for g in groups.values() if len(g) == 2 and all("error" not in r for r in g)]
    if not pairs:
        sys.exit("no A/A pairs found")
    md = [f"## A/A noise: {len(pairs)} runners, the same commit measured twice on each", ""]
    qors = [r["qor"] for g in pairs for r in g]
    same = all(q == qors[0] for q in qors) and all(r["deterministic"] for g in pairs for r in g)
    md += [f"QoR identical in every run on every runner: **{'yes' if same else 'NO'}**.", "",
           "CPUs: " + "; ".join(sorted({r["env"]["cpu"] for g in pairs for r in g})), "",
           "| stage | instructions | instructions: worst A/A on one runner | instructions: spread across runners | wall time: worst A/A of medians | wall time: worst max/min within a run |",
           "|---|---|---|---|---|---|"]
    for s in rows(pairs[0][0]):
        within = max(abs(g[1]["instructions"][s] / g[0]["instructions"][s] - 1) for g in pairs)
        firsts = [g[0]["instructions"][s] for g in pairs]
        across = max(firsts) / min(firsts) - 1
        wkey = s
        if wall(pairs[0][0], wkey):
            w_aa = max(abs(wall(g[1], wkey)[0] / wall(g[0], wkey)[0] - 1) for g in pairs)
            w_in = max(wall(r, wkey)[2] / wall(r, wkey)[1] - 1 for g in pairs for r in g)
            wcells = f"{100 * w_aa:.2f} % | {100 * w_in:.2f} %"
        else:
            wcells = "— | —"
        md.append(f"| {s} | {fmt_count(statistics.median(firsts))} | {100 * within:.4f} % | {100 * across:.4f} % | {wcells} |")
    summary("\n".join(md))


# ---------------------------------------------------------------- publish

def cmd_publish(a):
    data_dir = Path(a.data)
    data_dir.mkdir(parents=True, exist_ok=True)
    data = data_dir / DATA_FILE
    old = [json.loads(l) for l in data.read_text().splitlines() if l.strip()] if data.exists() else []
    have = {r["sha"] for r in old}
    new, failed = [], []
    for p in sorted(Path(a.records).rglob("r*.json")):
        r = load(p)
        if "error" in r:
            failed.append(r["short"])  # the only error: the harness does not build there
        elif r["sha"] not in have:
            new.append(r)
            have.add(r["sha"])
    records = in_commit_order(old + new)
    data.write_text("".join(json.dumps(r, sort_keys=True) + "\n" for r in records))
    (data_dir / "index.html").write_text(render_html(records))
    (data_dir / ".nojekyll").touch()  # if Pages serves this branch: as-is
    md = [f"## Chip performance and QoR on main: {len(new)} new record(s), {len(records)} in all", ""]
    fresh = {r["sha"] for r in new}
    # What this run planned and did not record, and records that failed a
    # check: said here, not dropped silently.
    planned = [rev for g in json.loads(os.environ.get("PLANNED") or "[]") for rev in g["revs"]]
    seen = have | {r["sha"] for r in map(load, Path(a.records).rglob("r*.json"))}
    warnings = [
        ("Not measured (the harness does not build there)", failed),
        ("No record (its measure job failed or was cancelled; re-measure with a `workflow_dispatch` backfill)",
         [git("rev-parse", "--short", s) for s in dict.fromkeys(planned) if s not in seen]),
        ("QoR differed between runs of the same build",
         [r["short"] for r in records if r["sha"] in fresh and r.get("deterministic") is False]),
        ("QoR differs with the library read back from the disk cache (expected before serde_json's "
         "`float_roundtrip` was turned on)", [r["short"] for r in records if r["sha"] in fresh and r.get("cache_exact") is False]),
    ]
    for text, shorts in warnings:
        if shorts:
            print(f"::warning::{text}: {', '.join(shorts)}")
            md += [f"**Warning**: {text}: {', '.join(f'`{c}`' for c in shorts)}.", ""]
    for i, kind, text in steps(records):
        if records[i]["sha"] in fresh:
            changed = len(qor_diff(records[i - 1]["qor"], records[i]["qor"]))
            md += [f"{'**Warning**: unreviewed QoR change' if kind == 'unreviewed' else 'QoR step'} at "
                   f"`{records[i]['short']}` ({changed} metrics): {text}.", ""]
    md += [markdown_table(records[-12:]), "",
           "Instructions: callgrind, one thread, nominal corner. Wall time: median of the timed runs, "
           "one thread, all three corners (noisy; not gated)."]
    summary("\n".join(md))


def in_commit_order(records):
    """Records in the first-parent order of the commit publishing them, oldest
    first. Not by committer time: a rebase gives many commits the same one. A
    record whose commit is off that line (main rewritten since) stays after
    the record it followed."""
    if git("rev-parse", "--is-shallow-repository") == "true":
        sys.exit("publish needs the full history to order the records (fetch-depth: 0)")
    line = {sha: i for i, sha in enumerate(git("rev-list", "--first-parent", "--reverse", "HEAD").split())}
    keys, last = {}, -1
    for r in records:
        last = line.get(r["sha"], last)
        keys[r["sha"]] = (last, r["sha"] not in line)
    return sorted(records, key=lambda r: keys[r["sha"]])


def cell(r, key, spec, unit=""):
    """A QoR value formatted for a table, or a dash for records without it."""
    v = get(r, "qor", key)
    return "—" if v is None else f"{v:{spec}}{unit}"


def markdown_table(records):
    head = ["commit", *[f"sta path {c} V" for c in ("1.08", "1.20", "1.32")], "nets over table (nom.)", "power (nom.)",
            "transistors", "depth", "instructions", "Δ vs prev.", "wall (median)"]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    prev = None
    for r in records:
        ins = r["instructions"]["total"]
        delta = f"{100 * (ins / prev - 1):+.2f} %" if prev else ""
        out.append("| " + " | ".join([
            f"`{r['short']}`", *[cell(r, f"{c}.sta_path_ps", ".2f", " ps") for c in CORNERS], cell(r, f"{NOMINAL}.over_table", ""),
            cell(r, f"{NOMINAL}.total_mw", ".4f", " mW"), cell(r, "transistors", ""), cell(r, "logic_depth", ""),
            fmt_count(ins), delta, f"{wall(r, 'total')[0]:.3g} s"]) + " |")
        prev = ins
    return "\n".join(out)


# ---------------------------------------------------------------- trend page

PAGE_CSS = """
.viz-root{color-scheme:light;--surface:#fff;--page:#f9f9f9;--ink:#191919;--ink2:#666;--grid:#e7e7e7;--axis:#c2c2c2;
 --s1:#257de0;--s2:#f47230;--s3:#00b894;--ring:rgba(11,11,11,.10);--critical:#dc3c3d}
@media (prefers-color-scheme:dark){.viz-root{color-scheme:dark;--surface:#191919;--page:#0b0b0b;--ink:#efefef;--ink2:#9c9c9c;
 --grid:#303030;--axis:#474747;--s1:#338ced;--s2:#e76624;--s3:#00a888;--ring:rgba(255,255,255,.10)}}
body{margin:0;background:var(--page);color:var(--ink);font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:1180px;margin:0 auto;padding:24px}
h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:28px 0 4px}p{margin:4px 0 10px;max-width:880px;color:var(--ink2)}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(360px,1fr));gap:12px}
figure{margin:0;background:var(--surface);border:1px solid var(--ring);border-radius:8px;padding:10px 12px;position:relative}
figcaption{font-weight:600;font-size:13px}figcaption span{font-weight:400;color:var(--ink2)}
svg{display:block;width:100%;height:auto;overflow:visible}
svg text{fill:var(--ink2);font-size:11px;font-variant-numeric:tabular-nums}
.legend{display:flex;gap:14px;font-size:12px;color:var(--ink2);margin:2px 0}
.legend i{display:inline-block;width:14px;height:2px;vertical-align:middle;margin-right:5px}
.tip{position:absolute;pointer-events:none;background:var(--surface);border:1px solid var(--ring);border-radius:6px;
 padding:6px 8px;font-size:12px;box-shadow:0 2px 8px rgba(0,0,0,.12);display:none;white-space:nowrap;z-index:2}
.tip b{font-weight:600;color:var(--ink)}.tip div{color:var(--ink2)}.tip i{display:inline-block;width:10px;height:2px;vertical-align:middle;margin-right:4px}
table{border-collapse:collapse;background:var(--surface);font-size:12px;font-variant-numeric:tabular-nums;width:100%}
th,td{padding:4px 8px;border-bottom:1px solid var(--grid);text-align:right;white-space:nowrap}th{color:var(--ink2);font-weight:600}
td:first-child,th:first-child,td.l,th.l{text-align:left}.scroll{overflow-x:auto;border:1px solid var(--ring);border-radius:8px}
code{font-size:12px}
"""

PAGE_JS = """
for (const fig of document.querySelectorAll('figure[data-tip]')) {
  const d = JSON.parse(fig.dataset.tip), svg = fig.querySelector('svg'), tip = fig.querySelector('.tip');
  const line = svg.querySelector('.cross');
  const show = (ev) => {
    const r = svg.getBoundingClientRect(), sx = d.w / r.width, x = (ev.clientX - r.left) * sx;
    let k = 0; for (let i = 1; i < d.x.length; i++) if (Math.abs(d.x[i] - x) < Math.abs(d.x[k] - x)) k = i;
    line.setAttribute('x1', d.x[k]); line.setAttribute('x2', d.x[k]); line.style.display = '';
    tip.replaceChildren();
    const h = document.createElement('b'); h.textContent = d.c[k]; tip.append(h);
    const s = document.createElement('div'); s.textContent = d.s[k]; tip.append(s);
    if (d.m[k]) { const m = document.createElement('div'); m.textContent = d.m[k]; tip.append(m); }
    d.series.forEach((ser, j) => {
      const row = document.createElement('div'), key = document.createElement('i'), v = document.createElement('b');
      key.style.background = 'var(--s' + (j + 1) + ')'; v.textContent = ser.v[k] ?? '—';
      row.append(key, v, document.createTextNode(ser.n ? ' ' + ser.n : '')); tip.append(row);
    });
    tip.style.display = 'block';
    const left = d.x[k] / sx + svg.offsetLeft;
    tip.style.left = Math.min(left + 12, fig.clientWidth - tip.offsetWidth - 4) + 'px'; tip.style.top = '36px';
  };
  svg.addEventListener('pointermove', show);
  svg.addEventListener('pointerleave', () => { tip.style.display = 'none'; line.style.display = 'none'; });
}
"""


def nice_ticks(lo, hi, integer=False, n=4):
    """Round tick values covering [lo, hi]; counts get whole-number steps."""
    if integer and hi - lo < 4:
        mid = (lo + hi) / 2
        lo, hi = math.floor(mid - 2), math.ceil(mid + 2)
    elif hi == lo:
        pad = abs(lo) * 0.01 or 1.0
        lo, hi = lo - pad, hi + pad
    raw = (hi - lo) / n
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
    if integer:
        step = max(1, math.ceil(step))
    ticks = [math.floor(lo / step) * step]
    while ticks[-1] < hi - 1e-12 * abs(hi):
        ticks.append(ticks[-1] + step)
    return [round(t, 12) for t in ticks]


def chart(title, unit, records, series, fmt_v, band=None, integer=False, marks=(), min_span=0.0):
    """A line chart over commits. series: [(name, [value or None])];
    band: [(lo, hi) or None] drawn as a wash behind series 1; marks: QoR
    steps from `steps`, drawn as vertical rules; min_span: the y-axis covers at
    least this fraction of the largest value, centred on the data, so noise
    far below it draws flat."""
    W, H, L, R, T, B = 400, 170, 58, 64, 10, 22
    n = len(records)
    xs = [L + (W - L - R) * (i / (n - 1) if n > 1 else 0.5) for i in range(n)]
    vals = [v for _, vs in series for v in vs if v is not None] + [x for b in (band or []) if b for x in b]
    lo, hi = (min(vals), max(vals)) if vals else (0, 1)
    if hi - lo < min_span * abs(hi):
        mid, half = (lo + hi) / 2, min_span * abs(hi) / 2
        lo, hi = mid - half, mid + half
    ticks = nice_ticks(lo, hi, integer)
    y0, y1 = ticks[0], ticks[-1]
    y = lambda v: T + (H - T - B) * (1 - (v - y0) / (y1 - y0))
    out = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{html.escape(title)}">']
    for t in ticks:
        out.append(f'<line x1="{L}" x2="{W - R}" y1="{y(t):.1f}" y2="{y(t):.1f}" stroke="var(--grid)" stroke-width="1"/>'
                   f'<text x="{L - 6}" y="{y(t) + 4:.1f}" text-anchor="end">{html.escape(fmt_v(t))}</text>')
    out.append(f'<line x1="{L}" x2="{W - R}" y1="{H - B}" y2="{H - B}" stroke="var(--axis)" stroke-width="1"/>')
    for i in sorted({0, n - 1, (n - 1) // 2}):
        anchor = "start" if i == 0 and n > 1 else "end" if i == n - 1 and n > 1 else "middle"
        out.append(f'<text x="{xs[i]:.1f}" y="{H - 6}" text-anchor="{anchor}">{html.escape(records[i]["short"])}</text>')
    if band:
        pts = [(xs[i], b) for i, b in enumerate(band) if b]
        if pts:
            poly = " ".join(f"{x:.1f},{y(b[1]):.1f}" for x, b in pts) + " " + " ".join(f"{x:.1f},{y(b[0]):.1f}" for x, b in reversed(pts))
            out.append(f'<polygon points="{poly}" fill="var(--s1)" fill-opacity=".12"/>')
    ends = []
    for j, (name, vs) in enumerate(series):
        pts = [(xs[i], y(v)) for i, v in enumerate(vs) if v is not None]
        if not pts:
            continue
        color = f"var(--s{j + 1})"
        if len(pts) > 1:
            out.append(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in pts)}" fill="none" stroke="{color}" '
                       f'stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>')
        last = next(v for v in reversed(vs) if v is not None)
        out.append(f'<circle cx="{pts[-1][0]:.1f}" cy="{pts[-1][1]:.1f}" r="4" fill="{color}" stroke="var(--surface)" stroke-width="2"/>')
        ends.append((pts[-1][1], fmt_v(last)))
    # Direct end labels only where they do not collide; the legend, tooltip and table carry the rest.
    ends = sorted(set((round(ey, 1), label) for ey, label in ends))  # equal ends: one label
    for k, (ey, label) in enumerate(ends):
        if all(abs(ey - o) >= 12 for m, (o, _) in enumerate(ends) if m != k):
            out.append(f'<text x="{W - R + 8}" y="{ey + 4:.1f}" style="fill:var(--ink)">{html.escape(label)}</text>')
    last_label = -1e9
    for i, kind, _ in marks:
        ink = "var(--critical)" if kind == "unreviewed" else "var(--ink2)"
        out.append(f'<line x1="{xs[i]:.1f}" x2="{xs[i]:.1f}" y1="{T}" y2="{H - B}" stroke="{ink}" stroke-width="1"/>')
        if xs[i] - last_label >= 60:  # labels that would overlap are left to the tooltip
            out.append(f'<text x="{xs[i] + 3:.1f}" y="{T + 8}" style="fill:{ink}">{kind}</text>')
            last_label = xs[i]
    out.append(f'<line class="cross" x1="0" x2="0" y1="{T}" y2="{H - B}" stroke="var(--axis)" stroke-width="1" style="display:none"/>')
    out.append("</svg>")
    tip = {"w": W, "x": [round(x, 1) for x in xs], "c": [f'{r["short"]} · {r["date"][:10]}' for r in records],
           "s": [r["subject"][:70] for r in records], "m": {i: text[:90] for i, _, text in marks},
           "series": [{"n": name if len(series) > 1 else "", "v": [None if v is None else fmt_v(v) for v in vs]} for name, vs in series]}
    if band:
        tip["series"].append({"n": "range of runs", "v": [None if b is None else f"{fmt_v(b[0])} – {fmt_v(b[1])}" for b in band]})
    legend = ""
    if len(series) > 1:
        legend = '<div class="legend">' + "".join(f'<span><i style="background:var(--s{j + 1})"></i>{html.escape(nm)}</span>'
                                                 for j, (nm, _) in enumerate(series)) + "</div>"
    return (f'<figure data-tip="{html.escape(json.dumps(tip))}"><figcaption>{html.escape(title)} <span>{html.escape(unit)}</span>'
            f'</figcaption>{legend}{"".join(out)}<div class="tip"></div></figure>')


def get(r, *path):
    for p in path:
        if not isinstance(r, dict) or p not in r:
            return None
        r = r[p]
    return r


def render_html(records):
    g = lambda v: f"{v:.4g}"
    marks = steps(records)
    corners = [(label, [get(r, "qor", f"{c}.sta_path_ps") for r in records]) for c, label in CORNERS.items()]
    over = [(label, [get(r, "qor", f"{c}.over_table") for r in records]) for c, label in CORNERS.items()]
    power = [(label, [get(r, "qor", f"{c}.total_mw") for r in records]) for c, label in CORNERS.items()]
    qor = [
        chart("chip::sta critical path", "ps, as the engine reports it", records, corners, lambda v: f"{v:.0f}", marks=marks),
        chart("Nets loaded beyond their cell's table", "count; timing there is clamped", records, over, lambda v: f"{v:.0f}", integer=True, marks=marks),
        chart("Total power at 400 MHz", "mW, 25 % input activity", records, power, lambda v: f"{v:.3f}", marks=marks),
        chart("Leakage at 1.20 V, 300 K", "µW", records, [("", [get(r, "qor", f"{NOMINAL}.leakage_uw") for r in records])], g, marks=marks),
        chart("Transistors", "count", records, [("", [get(r, "qor", "transistors") for r in records])], lambda v: f"{v:,.0f}", integer=True, marks=marks),
        chart("Cells", "count, DFF included", records, [("", [get(r, "qor", "cells.total") for r in records])], lambda v: f"{v:,.0f}", integer=True, marks=marks),
        chart("Logic depth", "cells on the longest path", records, [("", [get(r, "qor", "logic_depth") for r in records])], lambda v: f"{v:.0f}", integer=True, marks=marks),
    ]
    ins = [chart(s.replace("characterise.", "characterise "), "instructions" + (", 1.20 V 300 K" if s[:4] in ("char", "sta", "powe") else ""),
                 records, [("", [get(r, "instructions", s) for r in records])], fmt_count, marks=marks,
              min_span=2 * THRESHOLD_PCT / 100)
           for s in rows(*records)]
    walls = []
    for s in ["total", "characterise", "equiv", "activity", "synth", "simulate"]:
        w = [wall(r, s) for r in records]
        walls.append(chart(f"{s}", "seconds, median and range of runs" + (", 3 corners" if s in ("total", "characterise") else ""),
                           records, [("median", [x[0] if x else None for x in w])], lambda v: f"{v:.3g}",
                           band=[(x[1], x[2]) if x else None for x in w], marks=marks))
    table_rows = []
    step_text = {i: ("UNREVIEWED: " if kind == "unreviewed" else "") + text for i, kind, text in marks}
    for n, r in reversed(list(enumerate(records))):
        q = r["qor"]
        equiv = f"{q['equiv.points']:,} {'proof' if q['equiv.exhaustive'] else 'sampled'}{'' if q['equiv.ok'] else ' MISMATCH'}"
        cells = [f'<td class="l"><code>{html.escape(r["short"])}</code></td><td class="l">{html.escape(r["date"][:10])}</td>'
                 f'<td class="l">{html.escape(r["subject"][:60])}</td>']
        cells += [f"<td>{html.escape(cell(r, f'{c}.sta_path_ps', '.2f'))}</td>" for c in CORNERS]
        cells += [f"<td>{html.escape(str(v))}</td>" for v in (cell(r, f"{NOMINAL}.over_table", ""), cell(r, f"{NOMINAL}.total_mw", ".4f"),
                                            cell(r, "transistors", ","), cell(r, "cells.total", ","), cell(r, "logic_depth", ""),
                                            equiv, fmt_count(r["instructions"]["total"]), f"{wall(r, 'total')[0]:.3g}")]
        cells.append(f'<td class="l">{html.escape(r["env"]["cpu"])}</td><td class="l">{html.escape(step_text.get(n, ""))}</td>')
        table_rows.append("<tr>" + "".join(cells) + "</tr>")
    latest = records[-1]
    env = latest["env"]
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>mini8: chip flow performance and QoR per commit</title><style>{PAGE_CSS}</style></head>
<body class="viz-root"><main>
<h1>mini8 through the chip flow, per commit</h1>
<p>Every commit to <code>main</code> synthesises <code>{DESIGN}</code> (an 8-bit CPU) to gates, checks the netlist against the RTL,
characterises the cell library from transistor-level simulation, and runs static timing and power at three supply × temperature
corners for a {CLOCK_MHZ} MHz clock. {len(records)} commits, latest <code>{html.escape(latest["short"])}</code> ({html.escape(latest["date"][:10])}).
Method and noise: <code>analysis/chip_perf.md</code>.</p>
<h2>Quality of results</h2>
<p>Deterministic: the same source and toolchain give the same bits. A pull request that changes any of these numbers fails
until it updates <code>{BASELINE}</code> with a reason. The critical path is what <code>chip::sta</code> reports, not a
signed-off clock: where a net's load lies beyond its driving cell's characterised table, the lookup is clamped and the path
can be underestimated (the count is charted). Treat it as the engine's output, tracked for change, not as the chip's speed.
A vertical rule marks a commit whose QoR changed: grey <b>baseline</b> is an intended change made with a reviewed edit of the
baseline file (its reason is in the tooltip and the table); red <b>unreviewed</b> is a change without one; grey <b>earlier</b>
is a change from before the baseline file existed.</p>
<div class="grid">{"".join(qor)}</div>
<h2>Tool performance: instructions</h2>
<p>Instructions executed by each stage, counted by callgrind on one thread (the library is characterised at the nominal corner only).
Counts do not depend on runner load; pull requests fail when a stage grows by more than {THRESHOLD_PCT:g} % against their base, measured on the same runner.</p>
<div class="grid">{"".join(ins)}</div>
<h2>Tool performance: wall time</h2>
<p>Seconds on GitHub's shared runners, one thread, median and range of the timed runs. Shown for scale, not gated:
runner hardware differs from run to run.</p>
<div class="grid">{"".join(walls)}</div>
<h2>Every commit</h2>
<div class="scroll"><table><thead><tr><th class="l">commit</th><th class="l">date</th><th class="l">subject</th>
{"".join(f"<th>sta path {html.escape(l)} (ps)</th>" for l in CORNERS.values())}<th>nets over table (nom.)</th><th>power nom. (mW)</th><th>transistors</th><th>cells</th>
<th>depth</th><th>equivalence</th><th>instructions</th><th>wall (s)</th><th class="l">runner CPU</th><th class="l">QoR step</th></tr></thead>
<tbody>{"".join(table_rows)}</tbody></table></div>
<p>Latest environment: {html.escape(env["rustc"])}, {html.escape(str(env["valgrind"]))}, {html.escape(env["glibc"])},
{html.escape(env["image"])}. Data: <code>{DATA_FILE}</code> on this branch, one JSON line per commit.</p>
</main><script>{PAGE_JS}</script></body></html>
"""


# ---------------------------------------------------------------- main

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("plan", help="print the matrix (env: EVENT, GITHUB_SHA, BACKFILL, AA_RUNS, DATA_BRANCH)")
    s = sub.add_parser("build")
    s.add_argument("--work", required=True)
    s.add_argument("revs", nargs="+")
    s = sub.add_parser("measure")
    s.add_argument("--work", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--repeats", type=int, default=3)
    s.add_argument("revs", nargs="+")
    s = sub.add_parser("gate")
    s.add_argument("--base", required=True, help="base commit (its baseline file is read from git)")
    s.add_argument("--base-record", required=True)
    s.add_argument("--head-record", required=True)
    s.add_argument("--proposed", default="proposed-baseline.json")
    s.add_argument("--accept", action="store_true", help=f"the PR carries the {ACCEPT_LABEL} label")
    s = sub.add_parser("baseline")
    s.add_argument("record")
    s.add_argument("--reason", required=True)
    s = sub.add_parser("noise")
    s.add_argument("records")
    s = sub.add_parser("publish")
    s.add_argument("--records", required=True)
    s.add_argument("--data", required=True, help="checkout of the data branch")
    a = p.parse_args()
    globals()[f"cmd_{a.cmd}"](a)


if __name__ == "__main__":
    main()
