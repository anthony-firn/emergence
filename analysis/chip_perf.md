# Chip flow performance and quality of results, per commit

Workflow: `.github/workflows/perf.yml`. Tool: `perf/perf.py` (standard-library
Python). Harness: `fluid/crates/chip/examples/perf.rs`. Baseline:
`perf/mini8-qor.json`. Results: the `perf-data` branch (`mini8.jsonl`, one
JSON line per commit to `main`, and `index.html`, the trend page).

Every commit to `main` runs mini8 (`fluid/projects/mini-cpu/mini8.v`) through
the whole flow: parse, synthesis, equivalence against the RTL, lockstep
RTL/gate simulation, switching activity, library characterisation from
transistor-level transients, static timing and power at three supply ×
temperature corners for a 400 MHz clock. Two kinds of number come out, and
they are treated differently because their noise is different.

## What is measured

**Quality of results (QoR), deterministic.** 59 numbers:

| group | metrics |
|---|---|
| netlist | cells by type (INV, NAND2, NOR2, XOR2, FA, DFF) and total, flip-flops, transistors, nets, logic depth (cells on the longest path) |
| checks | equivalence points, exhaustive or sampled, result; cycles the RTL and gates agree in a 120-cycle lockstep run, and a hash of the outputs |
| per corner (1.08 V 425 K, 1.20 V 300 K, 1.32 V 250 K) | `chip::sta` critical path and its interpolation certificate, setup slack at 400 MHz, hold slack, stages on the critical path, endpoint; nets whose load lies beyond their driving cell's characterised table, and the largest net load; energy per cycle, switching, leakage and total power |

The critical path is what `chip::sta` reports, not a signed-off clock. Draft
PR #4 (independent OpenSTA check) found that `chip::sta` clamps table lookups
beyond the 12 fF edge of the load axis: 55 of mini8's nets are loaded past it
(up to 186 fF), and the nominal path is near 2,396 ps rather than the
2,044.7 ps recorded here. The over-table count is tracked for that reason,
and the engine fix will move the baseline on purpose (below).

**Tool performance.** Instructions executed by each stage, and wall time.

## QoR is gated exactly

The flow is deterministic: synthesis, simulation and characterisation have
fixed seeds and orders, and the parallel characterisation collects results in
order, so the thread count does not change a bit (checked: 1 and 4 threads
give identical QoR). The CI therefore compares QoR with the checked-in
baseline for equality, every float to the last bit.

* Any difference fails the pull request, with a table of what changed.
* To change QoR on purpose, the PR updates `perf/mini8-qor.json` and writes a
  new `reason` in it. The failing run's artifact `gate-pr` holds
  `proposed-baseline.json` with the PR's numbers: copy it over the baseline,
  replace the placeholder reason, push. The baseline diff is the reviewed
  record of the change, and the job summary shows it again.
* A changed baseline with an unchanged or empty reason fails.
* Each run also checks determinism directly: the timed runs (3 on a PR, 5 on
  `main`) must agree with each other, and the design-level numbers must agree
  with the run under valgrind.

The environment is pinned so that a QoR change means a code change: Rust
1.100.1 and the `ubuntu-24.04` image (glibc 2.39). Every record stores the
compiler, glibc, image and CPU, and the gate names any that differ from the
baseline's when QoR differs. Checked: all 52 numbers were bit-identical on a
developer machine (rustc 1.91.1) and on two runner types (Intel Xeon
6975P-C and AMD EPYC 7763, rustc 1.100.1), three runs each.

Libraries are always characterised fresh (`FLUID_CACHE` must be empty). This
matters beyond speed: a library read back from the disk cache differs from a
fresh one by up to 1 ulp, because `serde_json` is built without
`float_roundtrip`, and that moves the critical path in its last bit. A flow
that loaded cached libraries would not be reproducible to the bit.

## Tool performance is gated on instruction counts

Wall time on GitHub's shared runners is too noisy to gate at 1 %: {WALL_NOISE}
Instruction counts under valgrind do not depend on load or clock speed, so
they are what the gate uses; wall time is recorded and plotted for scale only.

* **Counting.** Valgrind's callgrind, one rayon thread, nominal corner. The
  flow's stages (`parse`, `synth`, `equiv`, `simulate`, `activity`, `sta`,
  `power`) run in one process with the library loaded from a cache; each is a
  `#[no_mangle] #[inline(never)]` function, and its inclusive count comes from
  `callgrind_annotate`. Characterisation is about 85 % of all instructions
  and runs on rayon's worker thread, outside the main thread's call tree, so
  it is counted one cell per process (INV, NAND2, NOR2, XOR2, FA, DFF), as the
  process total. All units run in parallel. 
* **Why not hardware counters.** `perf stat -e instructions:u` works on some hosted runners
(Intel Xeon 6975P-C) and reports "not supported" on others (AMD EPYC 7763),
and a hosted job cannot choose its CPU. A gate that works on half the runs is
not a gate.
* **Why not iai-callgrind or criterion.** Criterion measures time, which is the
  noise problem. iai-callgrind needs its runner binary at a matching version
  and a benchmark crate; the flow needs inclusive counts of a few functions,
  which `callgrind_annotate` already gives.
* **Cost.** Valgrind runs this floating-point, libm-heavy code about 50–80 times
  slower than native; the full-adder characterisation alone is ~8 s native.
  {CI_TIME}
* **What counts miss.** Instructions are not time: cache misses, branch
  mispredictions, memory-bound changes and parallel scaling do not show. The
  wall-time charts are there to catch those by eye.

## Threshold: from A/A runs

{NOISE_TABLE}

{THRESHOLD}

A PR fails when any row (total, each cell's characterisation, each flow stage)
grows by more than the threshold against its base, measured on the same
runner in the same job. If the growth is intended, add the
`perf-regression-accepted` label, say why in the PR, and re-run the `gate`
job (seconds; it re-reads the labels, the measurements are kept).
Re-calibrate with `workflow_dispatch` and `aa_runs` > 0, which measures the
same commit twice on each of several runners and publishes nothing.

## Storage and the trend page

The `publish` job is the only one with write access (`contents: write`, that
job only). It runs no build and no measured code: it downloads the records,
appends them to `mini8.jsonl` on `perf-data`, renders `index.html` (static
HTML, inline SVG, no external assets) and pushes, serialised by a concurrency
group and retried from the new tip if the push races. Pull requests only
read. `pull_request_target` is not used, actions are pinned by commit, and no
checkout keeps its token.

The page is attached to every publish run as the `trend-page` artifact, and
every PR run attaches its own preview with the PR as the last point. Job
summaries carry a Markdown table of recent commits.

## Backfill

`workflow_dispatch` with `backfill: N` measures the last N first-parent
commits of `main` too, one runner each, with the current harness copied into
each old checkout (the harness is the instrument; the commit's own copy is
used if the current one does not compile there). {BACKFILL}
