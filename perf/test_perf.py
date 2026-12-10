#!/usr/bin/env python3
"""Tests of perf.py's gate, plan and publish logic; CI runs them in the plan
job. Each test runs perf.py from a copy in a temporary git repository, with
records made from the real baseline, so nothing here builds or measures."""
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
CELLS = ["INV", "NAND2", "NOR2", "XOR2", "FA", "DFF"]
FLOW = ["parse", "synth", "equiv", "simulate", "activity", "sta", "power"]
ENV = {"rustc": "rustc 1.100.1", "glibc": "glibc 2.39", "image": "ubuntu24 1", "cpu": "test cpu", "cpus": 4, "valgrind": "valgrind-3.22.0"}


def git(repo, *args):
    return subprocess.run(["git", "-c", "user.name=test", "-c", "user.email=test@example.invalid", *args],
                          cwd=repo, check=True, capture_output=True, text=True).stdout.strip()


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


class Perf(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="perf-test-"))
        self.repo = self.tmp / "repo"
        write(self.repo / "perf/perf.py", (HERE / "perf.py").read_text())
        write(self.repo / "perf/mini8-qor.json", (HERE / "mini8-qor.json").read_text())
        write(self.repo / "fluid/Cargo.toml", '[workspace]\nmembers = ["crates/*"]\n[patch.crates-io]\nrayon = { path = "vendor/rayon" }\n')
        write(self.repo / "fluid/vendor/rayon/Cargo.toml", '[package]\nname = "rayon"\n')
        write(self.repo / "fluid/crates/chip/Cargo.toml", '[package]\nname = "chip"\n[dependencies]\nsemiconductor = { path = "../semiconductor" }\n'
              '[target.\'cfg(unix)\'.dependencies]\nplat = { path = "../plat" }\n')
        write(self.repo / "fluid/crates/plat/Cargo.toml", '[package]\nname = "plat"\n')
        write(self.repo / "fluid/crates/semiconductor/Cargo.toml", '[package]\nname = "semiconductor"\n[dependencies]\nrayon = "1"\n')
        write(self.repo / "fluid/crates/cad/Cargo.toml", '[package]\nname = "cad"\n')
        git(self.repo, "init", "-q", "-b", "main")
        git(self.repo, "add", "-A")
        git(self.repo, "commit", "-q", "-m", "base")
        self.base = git(self.repo, "rev-parse", "HEAD")
        self.baseline = json.loads((self.repo / "perf/mini8-qor.json").read_text())

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def record(self, sha, qor=None, scale=1.0, harness="h1", cells=CELLS):
        ins = {f"characterise.{k}": 1_000_000_000 for k in cells}
        ins.update({k: 100_000_000 for k in FLOW})
        ins = {k: round(v * scale) for k, v in ins.items()}
        ins["characterise"] = sum(ins[f"characterise.{k}"] for k in cells)
        ins["total"] = ins["characterise"] + sum(ins[k] for k in FLOW)
        return {"schema": 1, "sha": sha, "short": sha[:7], "date": "2026-12-05T12:00:00+00:00", "subject": "test",
                "qor": dict(qor or self.baseline["qor"]), "deterministic": True, "cache_exact": True, "instructions": ins,
                "seconds": {k: [0.1, 0.1, 0.1] for k in [*FLOW[:5], "characterise.v120_t300", "sta.v120_t300", "power.v120_t300"]},
                "env": ENV, "harness": "current", "harness_sha256": harness, "cells": cells, "run": "https://example.invalid/run/1"}

    def gate(self, base, head, accept=False):
        d = self.tmp / "in"
        write(d / "base.json", json.dumps(base))
        write(d / "head.json", json.dumps(head))
        out, summ = self.tmp / "out/nested/proposed-baseline.json", self.tmp / "summary.md"
        summ.write_text("")
        cmd = [sys.executable, str(self.repo / "perf/perf.py"), "gate", "--base", self.base,
               "--base-record", str(d / "base.json"), "--head-record", str(d / "head.json"), "--proposed", str(out)]
        r = subprocess.run(cmd + (["--accept"] if accept else []), capture_output=True, text=True,
                           env={**os.environ, "GITHUB_STEP_SUMMARY": str(summ)})
        self.assertNotIn("Traceback", r.stderr, r.stderr)
        return r.returncode, summ.read_text(), out

    def changed(self, **kv):
        return {**self.baseline["qor"], **kv}

    def stepped(self):
        return self.changed(**{"v120_t300.over_table": self.baseline["qor"]["v120_t300.over_table"] + 7})

    # ------------------------------------------------------------ gate: QoR

    def test_qor_change_fails_with_diff_and_proposal(self):
        over = self.baseline["qor"]["v120_t300.over_table"]
        qor = self.changed(**{"v120_t300.over_table": over + 7, "v120_t300.sta_path_ps": 2396.2})
        code, md, proposed = self.gate(self.record(self.base), self.record("b" * 40, qor))
        self.assertEqual(code, 1)
        self.assertIn("**FAIL**", md)
        self.assertIn(f"| `v120_t300.over_table` | {over} | {over + 7} |", md)
        p = json.loads(proposed.read_text())
        self.assertEqual(p["qor"], qor)
        self.assertTrue(p["reason"].startswith("EDIT"))
        self.assertNotIn("The base differs", md)

    def drifted(self):
        path = self.baseline["qor"]["v120_t300.sta_path_ps"]
        return self.changed(**{"v120_t300.sta_path_ps": math.nextafter(path, math.inf)})  # one ulp

    def test_main_drift_names_both_causes(self):
        qor = self.drifted()
        code, md, _ = self.gate(self.record(self.base, qor), self.record("b" * 40, qor))
        self.assertEqual(code, 1)
        self.assertIn("main differs from its baseline the same way: not this PR", md)
        self.assertIn("### Main differs from its baseline too", md)
        self.assertIn("Either the runner's environment changed (rustc", md)
        self.assertIn("a change reached `main` without a baseline update", md)

    def test_main_drift_with_same_environment_is_not_blamed_on_it(self):
        qor = self.drifted()
        base, head = self.record(self.base, qor), self.record("b" * 40, qor)
        base["env"] = head["env"] = self.baseline["env"]
        code, md, _ = self.gate(base, head)
        self.assertEqual(code, 1)
        self.assertIn("The environment matches the baseline's, so a change reached `main` without a baseline update", md)
        self.assertNotIn("Either the runner's environment changed", md)

    def test_baseline_update_with_reason_passes(self):
        qor = self.stepped()
        write(self.repo / "perf/mini8-qor.json", json.dumps({**self.baseline, "reason": "Wider load tables", "qor": qor}))
        code, md, _ = self.gate(self.record(self.base), self.record("b" * 40, qor))
        self.assertEqual(code, 0, md)
        self.assertIn("note: intentional QoR change, baseline updated: Wider load tables", md)
        self.assertIn("### Baseline updated in this PR", md)

    def test_baseline_update_with_placeholder_reason_fails(self):
        qor = self.stepped()
        write(self.repo / "perf/mini8-qor.json", json.dumps({**self.baseline, "reason": "EDIT: why", "qor": qor}))
        code, md, _ = self.gate(self.record(self.base), self.record("b" * 40, qor))
        self.assertEqual(code, 1)
        self.assertIn("changed without a new `reason`", md)

    # ------------------------------------------------------------ gate: instructions

    def test_instruction_threshold(self):
        self.assertEqual(self.gate(self.record(self.base), self.record("b" * 40, scale=1.0099))[0], 0)
        code, md, _ = self.gate(self.record(self.base), self.record("b" * 40, scale=1.0101))
        self.assertEqual(code, 1)
        self.assertIn("**regression**", md)
        code, md, _ = self.gate(self.record(self.base), self.record("b" * 40, scale=1.0101), accept=True)
        self.assertEqual(code, 0)
        self.assertIn("accepted by the `perf-regression-accepted` label", md)

    def test_different_harnesses_are_still_gated(self):
        base, head = self.record(self.base, harness="h1"), self.record("b" * 40, scale=1.05, harness="h2")
        code, md, _ = self.gate(base, head)
        self.assertEqual(code, 1)
        self.assertIn("different instruments: the base was measured with another harness", md)
        self.assertIn("**regression**", md)
        self.assertEqual(self.gate(base, head, accept=True)[0], 0)
        self.assertEqual(self.gate(base, self.record("b" * 40, scale=1.002, harness="h2"))[0], 0)

    def test_base_recipe_mismatch_is_a_different_instrument(self):
        base = self.record(self.base)
        base["recipe_mismatch"] = ["DFF"]
        code, md, _ = self.gate(base, self.record("b" * 40, scale=1.02))
        self.assertEqual(code, 1)
        self.assertIn("the base's per-cell runs (DFF) did not reproduce its library's cells", md)

    def test_cell_checksums_compare_field_by_field(self):
        sys.path.insert(0, str(self.repo / "perf"))
        try:
            import perf
        finally:
            sys.path.pop(0)
        a = {"outs.rise.delay": 1e-9, "outs.rise.cert_error": 2e-12}
        self.assertTrue(perf.same_cell(a, {k: v * (1 + 1e-12) for k, v in a.items()}))
        self.assertFalse(perf.same_cell(a, {**a, "outs.rise.cert_error": 2.1e-12}))
        self.assertFalse(perf.same_cell(a, {"outs.rise.delay": 1e-9}))
        self.assertFalse(perf.same_cell(a, 1e-9))

    def test_a_lossy_library_cache_fails(self):
        head = {**self.record("b" * 40), "cache_exact": False}
        code, md, _ = self.gate(self.record(self.base), head)
        self.assertEqual(code, 1)
        self.assertIn("read back from the disk cache", md)

    def test_new_cell_is_shown_and_total_gated(self):
        code, md, _ = self.gate(self.record(self.base), self.record("b" * 40, cells=CELLS + ["BUF"]))
        self.assertIn("| characterise.BUF | — |", md)
        self.assertEqual(code, 1)  # the new cell's work raises the total
        self.assertIn("total +", md)

    # ------------------------------------------------------------ plan

    def plan_for(self, path):
        write(self.repo / path, "changed\n")
        git(self.repo, "add", "-A")
        git(self.repo, "commit", "-q", "-m", "change")
        head = git(self.repo, "rev-parse", "HEAD")
        r = subprocess.run([sys.executable, str(self.repo / "perf/perf.py"), "plan"], capture_output=True, text=True, check=True,
                           env={**os.environ, "EVENT": "pull_request", "GITHUB_SHA": head})
        return dict(line.split("=", 1) for line in r.stdout.splitlines())

    def test_plan_skips_unrelated_changes(self):
        out = self.plan_for("web/index.html")
        self.assertEqual((out.get("skip"), out["groups"], out["base"]), ("true", "[]", self.base))

    def test_plan_skips_unrelated_crates(self):
        self.assertEqual(self.plan_for("fluid/crates/cad/src/lib.rs").get("skip"), "true")

    def test_plan_measures_dependency_changes(self):
        out = self.plan_for("fluid/crates/semiconductor/src/lib.rs")
        self.assertNotIn("skip", out)
        self.assertEqual(json.loads(out["groups"])[0]["revs"][0], self.base)

    def test_plan_measures_toolchain_and_cargo_config(self):
        for path in ["rust-toolchain.toml", "fluid/rust-toolchain.toml", "rust-toolchain", ".cargo/config.toml",
                     "fluid/.cargo/config", "fluid/crates/chip/.cargo/config.toml"]:
            with self.subTest(path=path):
                self.assertNotIn("skip", self.plan_for(path))

    def test_plan_measures_target_and_patch_crates(self):
        for path in ["fluid/crates/plat/src/lib.rs", "fluid/vendor/rayon/src/lib.rs"]:
            with self.subTest(path=path):
                self.assertNotIn("skip", self.plan_for(path))

    def test_plan_sees_a_file_moved_out_of_the_chip_crate(self):
        write(self.repo / "fluid/crates/chip/src/old.rs", "// x\n")
        git(self.repo, "add", "-A")
        git(self.repo, "commit", "-q", "-m", "add")
        self.base = git(self.repo, "rev-parse", "HEAD")
        (self.repo / "web").mkdir(exist_ok=True)
        git(self.repo, "mv", "fluid/crates/chip/src/old.rs", "web/old.rs")
        git(self.repo, "commit", "-q", "-m", "move")
        head = git(self.repo, "rev-parse", "HEAD")
        r = subprocess.run([sys.executable, str(self.repo / "perf/perf.py"), "plan"], capture_output=True, text=True, check=True,
                           env={**os.environ, "EVENT": "pull_request", "GITHUB_SHA": head})
        self.assertNotIn("skip=true", r.stdout)

    # ------------------------------------------------------------ publish

    # ------------------------------------------------------------ plan on main

    def commits(self, n, when="2026-12-05T15:33:28+00:00"):
        """n commits on main, all with one committer time, as a rebase leaves them."""
        shas = []
        for i in range(n):
            write(self.repo / f"notes/{len(shas)}-{i}.txt", f"{i}\n")
            git(self.repo, "add", "-A")
            subprocess.run(["git", "-c", "user.name=test", "-c", "user.email=test@example.invalid", "commit", "-q", "-m", f"c{i}"],
                           cwd=self.repo, check=True, env={**os.environ, "GIT_COMMITTER_DATE": when, "GIT_AUTHOR_DATE": when})
            shas.append(git(self.repo, "rev-parse", "HEAD"))
        return shas

    def origin(self, recorded=None):
        """A remote for the test repo, with a perf-data branch recording `recorded`."""
        remote = self.tmp / "origin.git"
        subprocess.run(["git", "init", "-q", "--bare", str(remote)], check=True)
        git(self.repo, "remote", "add", "origin", str(remote))
        if recorded is not None:
            data = self.tmp / "data-src"
            write(data / "mini8.jsonl", "".join(json.dumps({"sha": sha}) + "\n" for sha in recorded))
            git(data, "init", "-q", "-b", "perf-data")
            git(data, "add", "-A")
            git(data, "commit", "-q", "-m", "data")
            git(data, "push", "-q", str(remote), "perf-data")

    def plan_push(self, head):
        r = subprocess.run([sys.executable, str(self.repo / "perf/perf.py"), "plan"], capture_output=True, text=True, check=True,
                           env={**os.environ, "EVENT": "push", "GITHUB_SHA": head, "BOOTSTRAP_BACKFILL": "60"})
        groups = json.loads(dict(line.split("=", 1) for line in r.stdout.splitlines())["groups"])
        return [g["revs"][0] for g in groups]

    def test_push_measures_every_commit_since_the_newest_record(self):
        shas = self.commits(4)
        self.origin(recorded=[self.base, shas[0]])
        # The run for shas[1] was replaced while it waited: the next catches up.
        self.assertEqual(self.plan_push(shas[3]), shas[3:0:-1])

    def test_first_push_bootstraps_the_history(self):
        shas = self.commits(3)
        self.origin()
        self.assertEqual(self.plan_push(shas[2]), shas[::-1] + [self.base])

    # ------------------------------------------------------------ publish

    def publish(self, recs, planned=()):
        data = self.tmp / "data"
        r = subprocess.run([sys.executable, str(self.repo / "perf/perf.py"), "publish", "--records", str(recs), "--data", str(data)],
                           capture_output=True, text=True,
                           env={**os.environ, "GITHUB_STEP_SUMMARY": os.devnull, "PLANNED": json.dumps([{"revs": list(planned)}])})
        self.assertEqual(r.returncode, 0, r.stderr)
        return r.stdout, [json.loads(l)["sha"] for l in (data / "mini8.jsonl").read_text().splitlines()]

    def test_publish_follows_first_parent_order_not_commit_time(self):
        # A rebase leaves commits with one committer time (here also earlier
        # than the base's); a backfill's groups are numbered newest first.
        shas = self.commits(6)
        line = [self.base] + shas
        recs = self.tmp / "records"
        for i, sha in enumerate(reversed(line[:5])):
            step = line.index(sha) >= 3
            rec = self.record(sha, self.stepped() if step else None)
            rec.update(date="2026-12-05T15:33:28+00:00",
                       baseline={"reason": "Wider load tables" if step else "Initial", "matches": True})
            write(recs / f"records-c{i:02d}/r0.json", json.dumps(rec))
        out, order = self.publish(recs, planned=line[:5])
        self.assertEqual(order, line[:5])
        self.assertIn(f"QoR step at `{line[3][:7]}` (1 metrics): baseline updated: Wider load tables.", out)
        self.assertNotIn("::warning::", out)
        # Later pushes append in the same order.
        shutil.rmtree(recs)
        for i, sha in enumerate(reversed(line[5:])):
            write(recs / f"records-c{i:02d}/r0.json", json.dumps({**self.record(sha, self.stepped()), "date": "2026-12-05T15:33:28+00:00"}))
        _, order = self.publish(recs)
        self.assertEqual(order, git(self.repo, "log", "--first-parent", "--reverse", "--format=%H").split())
        page = (self.tmp / "data/index.html").read_text()
        self.assertEqual(page.count("<script>"), 1)

    def test_publish_lists_what_it_did_not_record_and_failed_checks(self):
        shas = self.commits(4)
        recs = self.tmp / "records"
        write(recs / "records-c00/r0.json", json.dumps({**self.record(shas[3]), "cache_exact": False}))
        write(recs / "records-c01/r0.json", json.dumps({**self.record(shas[2]), "deterministic": False}))
        write(recs / "records-c02/r0.json", json.dumps({"sha": shas[1], "short": shas[1][:7], "error": "the harness does not build at this commit"}))
        out, order = self.publish(recs, planned=shas[::-1])
        self.assertEqual(order, shas[2:])
        self.assertIn(f"::warning::Not measured (the harness does not build there): {shas[1][:7]}", out)
        self.assertIn(f"::warning::No record (its measure job failed or was cancelled; re-measure with a `workflow_dispatch` backfill): {shas[0][:7]}", out)
        self.assertIn(f"::warning::QoR differed between runs of the same build: {shas[2][:7]}", out)
        self.assertIn(f"::warning::QoR differs with the library read back from the disk cache", out)
        self.assertIn(shas[3][:7], out.split("disk cache")[1])

    def test_trend_preview_fetch_keeps_checkout_full(self):
        """The gate job fetches perf-data to preview the trend, then publish
        needs the full history: that fetch must not use --depth."""
        wf = (HERE.parent / ".github/workflows/perf.yml").read_text()
        fetches = [l for l in wf.splitlines() if "git fetch" in l and "perf-data" in l]
        self.assertTrue(fetches)
        for line in fetches:
            self.assertNotIn("--depth", line)
            self.assertNotIn("--shallow", line)


if __name__ == "__main__":
    unittest.main(verbosity=2)
