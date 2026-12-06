# Chip flow performance and quality of results, per commit

Workflow: `.github/workflows/perf.yml`. Tool: `perf/perf.py` (standard-library
Python; its tests, `perf/test_perf.py`, run first in every workflow run).
Harness: `fluid/crates/chip/examples/perf.rs`. Baseline:
`perf/mini8-qor.json`. Results: the `perf-data` branch (`mini8.jsonl`, one
JSON line per commit to `main`, and `index.html`, the trend page).

Every commit to `main` runs mini8 (`fluid/projects/mini-cpu/mini8.v`) through
the whole flow: parse, synthesis, equivalence against the RTL, lockstep
RTL/gate simulation, switching activity, library characterisation from
transistor-level transients, static timing and power at three supply ×
temperature corners for a 400 MHz clock. Two kinds of number come out, and
they are treated differently because their noise is different.

## What is measured

**Quality of results (QoR), deterministic.** 58 numbers:

| group | metrics |
|---|---|
| netlist | cells by type (INV, NAND2, NOR2, XOR2, FA, DFF) and total, flip-flops, transistors, nets, logic depth (cells on the longest path) |
| checks | equivalence points, exhaustive or sampled, result; cycles the RTL and gates agree in a 120-cycle lockstep run, and a hash of the outputs |
| per corner (1.08 V 425 K, 1.20 V 300 K, 1.32 V 250 K) | `chip::sta` critical path and its interpolation estimate, setup slack at 400 MHz, hold slack, stages on the critical path, endpoint; lookups outside the characterised tables as `chip::sta` counts them (`Timing::outside`): nets loaded past a table's load axis (`over_table`), lookups off either axis, the largest net load and the largest input slew; energy per cycle, switching, leakage and total power |

The critical path is what `chip::sta` reports, not a signed-off clock. The
independent OpenSTA check (PR #4) found that `chip::sta` clamped table
lookups beyond the 12 fF edge of the load axis: 55 of mini8's nets were
loaded past it (up to 186 fF), and the nominal path of 2,044.7 ps was
optimistic. PR #8 characterises the cells to 250 fF and 2 ns: the count is 0
at every corner and the nominal path 2,321.9 ps over 32 stages. That is the
first baseline. `sta::analyse` and `power::analyse` still clamp a lookup
outside the tables to its edge by design, and `chip::corners` refuses a
design that has any; the harness calls the two directly, so it records the
count rather than failing, and a design change that leaves the tables again
shows on the trend and fails the gate as a QoR change.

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
  replace the placeholder reason (`EDIT: ...`), push. The baseline diff is the
  reviewed record of the change; the job summary puts the reason in the
  verdict and shows the changed metrics, main against the PR.
* A changed baseline with an unchanged, empty or placeholder reason fails.
* On `main`, each record keeps the baseline's reason at its commit. A QoR
  change that arrives with a new reason is drawn on every trend chart as a
  grey "baseline" rule, with the reason in the tooltip, the commit table and
  the publish summary. A change without one is drawn red as "unreviewed":
  the gate was bypassed (`main` has no branch protection, so a direct push or
  a merge over a failing gate gets in) or the runner's environment changed
  the numbers between commits. One from before this tracking existed is grey
  "earlier".
* Each run also checks determinism directly: the timed runs (3 on a PR, 5 on
  `main`) must agree with each other, and the design-level numbers must agree
  with the run under valgrind. That run reads the nominal library back from
  the disk cache, so its timing and power must also match the fresh library's
  to the bit (below).

The compiler is pinned (Rust 1.100.1). The runner image is not: `ubuntu-24.04`
is a label GitHub moves to a new image version about every week (glibc stays
2.39 within 24.04), and a hosted job cannot ask for an image version. So
every record stores the compiler, glibc, image version and CPU, and the
baseline stores the environment it was measured in. When QoR differs, the
gate names any of those that changed. It also checks the base, measured on
the same runner: if `main` differs from its own baseline too, the gate says
so, and that the PR is not the cause. The cause is either the environment or
a change that reached `main` without a baseline update (a direct push, or a
merge over a failing gate); when the environment matches the baseline's, the
gate names only the second. Checked: each commit's QoR was bit-identical
on a developer machine (rustc 1.91.1) and in all 42 records retained from
this change's CI runs up to run 47591870570, on five hosted-runner CPU types
(Intel Xeon 6975P-C ×23, AMD EPYC 9V45 ×11, AMD EPYC 7763 ×4, Intel Xeon
Platinum 8370C ×2 and 8573C ×2; rustc 1.100.1). Four of them, from runs
47584770933 (Xeon 6975P-C) and 47591870570 (EPYC 7763), have the 58 numbers
on PR #8's tables: `main`, measured through the frozen recipe, and this
change, all identical. The rest predate PR #8.

The timed runs characterise the libraries fresh (`FLUID_CACHE` must be
empty), since characterisation is most of the time they measure. Before
PR #8 this also kept QoR exact: `serde_json` read a cached library back up to
1 ulp off, which moved the critical path in its last bit. PR #8 turned on its
`float_roundtrip`, and a library read from the cache now gives the same QoR
to the bit (checked locally and in every CI run, which fails if it does not).

## Tool performance is gated on instruction counts

Wall time on GitHub's hosted runners cannot be gated at 1 % against a
stored history: a job cannot choose its CPU, and the same commit took 9.9 s
on an AMD EPYC 9V45, 12.8 s on an Intel Xeon 6975P-C and 18.1 s on a Xeon
Platinum 8370C. Within one job, base and PR alternate runs on the same
machine, and there the A/A difference of medians was at most 0.42 % for the
whole flow, but single runs of one stage spread by 2–36 %. Instruction counts
under valgrind do not depend on the CPU, load or clock, so they are what the
gate uses. Wall time is recorded, plotted and compared in the PR summary, and
a whole-flow slowdown over 3 % on the PR's runner adds a note, not a failure.

* **Counting.** Valgrind's callgrind, one rayon thread, nominal corner. Each
  stage is a `#[no_mangle] #[inline(never)]` function, and callgrind is told
  `--zero-before=<stage> --dump-after=<stage>` for each, so every dump holds
  exactly that stage's instructions on all threads (rayon's worker included).
  The flow's stages (`parse`, `synth`, `equiv`, `simulate`, `activity`, `sta`,
  `power`) run in one process with the library loaded from a cache.
  Characterisation, 98 % of all instructions (599 G of 611 G), runs one cell
  per process. The cells come from the harness, which takes them from the
  library (`CellKind::ALL` and the flip-flop; today INV, NAND2, NOR2, XOR2,
  FA, DFF), so a new cell kind is counted without a change here. The units
  run in parallel, the longest (FA, 511.6 G instructions) first.
* **The per-cell recipe is checked.** `chip::library::at` builds the library
  from `characterise_cell` (on the grid, with certificates) and
  `characterise_dff` (likewise, with the flip-flop's certificates), and the
  harness's `cell:` runs call the same two functions. The timed run prints a
  checksum of every number in each cell of the library it built (the sum per
  field, 27 fields for a gate, 32 for the flip-flop), and each cell's count
  run must reproduce every field to a relative 1e-9 or the run fails.
  Commits from before these functions are built with a frozen copy of their
  era's recipe (`--cfg perf_legacy_v1` from PR #8, `perf_legacy_v0` before
  it), which the same checksums check against the commit's own library.
* **Same instrument.** Every record stores a hash of the harness, its build
  flags and `perf.py`. A PR's base is built with the PR's harness (with a
  frozen recipe if it predates the per-cell functions), else with its own;
  a base whose per-cell runs do not reproduce its library is recorded as such
  rather than failing the job. In either case the gate says the base was
  measured by another instrument, and still compares: growth over 1 % needs
  the `perf-regression-accepted` label.
* **Fixed inputs to the process.** Counts moved by 0.09 % in `equiv` between
  a relative and an absolute path to the same design, likely through heap
  layout. Every counted process gets a small fixed environment and paths of
  the same length for every commit; a 3 KB extra environment variable then
  changed nothing beyond the A/A noise below.
* **Why not hardware counters.** In an early probe (since deleted),
  `perf stat -e instructions:u` worked on an Intel Xeon 6975P-C runner and
  reported "not supported" on an AMD EPYC 7763 one, and a hosted job cannot
  choose its CPU. A gate that works on some runs only is not a gate.
* **Why not iai-callgrind or criterion.** Criterion measures time, which is the
  noise problem. iai-callgrind needs its runner binary at a matching version
  and a benchmark crate; the flow needs counts of a few functions, which
  callgrind's own triggers give.
* **Cost.** Valgrind runs this floating-point, libm-heavy code about 50–80
  times slower than native. On PR #8's wider tables characterisation is 599 G
  of the 611 G instructions counted, and the full adder alone 511.6 G (11.8
  times what it was): 63 minutes counted, on one vCPU, and the critical path
  of the job. A pull request's `measure` job (two builds, base and PR counted
  side by side, three timed runs each of 1.5–3 minutes) took, on 4-vCPU
  hosted runners:

  | run | runner CPU | `measure` |
  |---|---|---|
  | 47600146080 | AMD EPYC 9V45 | 58 min |
  | 47584770933 | Intel Xeon 6975P-C | 76 min |
  | 47591870570 | AMD EPYC 7763 | 94 min |

  `gate` takes about 10 s. A push to `main` (one commit, five timed runs)
  does the same full-adder count, so expect the same. Before
  PR #8 the flow took 1.4 times as long on a Xeon Platinum 8370C as on a
  6975P-C, so the job limit is 180 minutes. A pull
  request is not measured, and its gate passes with a note, when it changes
  none of: the chip crate and the local crates it depends on (normal,
  per-target, dev and build dependencies, and `[patch]` crates, read from the
  Cargo manifests), the Cargo workspace files, `rust-toolchain(.toml)` at the
  top or in `fluid/`, any `.cargo/config(.toml)`, the design, and this
  tooling. Renames count as a deletion and an addition. Web and CAD changes
  cost seconds. Public repositories run hosted Linux jobs at no charge.
* **What counts miss.** Instructions are not time: cache misses, branch
  mispredictions, memory-bound changes and parallel scaling do not show. The
  wall-time charts are there to catch those by eye.

## Threshold: from A/A runs

A/A calibration (`workflow_dispatch`, `aa_runs: 5`; run 47576607434 at
3a5a8c8, the code of this change): the same commit measured twice in each of
five jobs, which landed on Intel Xeon 6975P-C (4) and Xeon Platinum 8573C (1).

| stage | instructions | instructions: worst A/A on one runner | instructions: spread across runners | wall time: worst A/A of medians | wall time: worst max/min within a run |
|---|---|---|---|---|---|
| total | 73.56 G | 0.0000 % | 0.0000 % | 0.42 % | 1.93 % |
| characterise | 61.5 G | 0.0000 % | 0.0000 % | 0.47 % | 2.05 % |
| characterise.INV | 196.8 M | 0.0022 % | 0.0025 % | — | — |
| characterise.NAND2 | 820.1 M | 0.0006 % | 0.0011 % | — | — |
| characterise.NOR2 | 814.9 M | 0.0012 % | 0.0015 % | — | — |
| characterise.XOR2 | 3.846 G | 0.0002 % | 0.0003 % | — | — |
| characterise.FA | 43.51 G | 0.0000 % | 0.0000 % | — | — |
| characterise.DFF | 12.31 G | 0.0000 % | 0.0000 % | — | — |
| parse | 673.6 k | 0.0000 % | 0.0000 % | 8.35 % | 31.62 % |
| synth | 264.5 M | 0.0039 % | 0.0037 % | 0.55 % | 2.61 % |
| equiv | 10.7 G | 0.0000 % | 0.0000 % | 0.77 % | 1.80 % |
| simulate | 81.31 M | 0.0001 % | 0.0001 % | 1.15 % | 10.03 % |
| activity | 1.02 G | 0.0000 % | 0.0000 % | 0.61 % | 1.27 % |
| sta | 2.709 M | 0.0113 % | 0.0000 % | 2.67 % | 19.46 % |
| power | 633 k | 0.0009 % | 0.0000 % | 0.95 % | 23.65 % |

QoR was identical in all 50 timed runs and all 10 counted runs, and every
per-cell count reproduced its library checksum. An earlier calibration on the
pre-rebase code (run 47570096648, five runners, Intel Xeon 6975P-C and AMD
EPYC 9V45) gave the same picture: at most 0.012 % in any row. The remaining
instruction noise (at most 0.011 %, in the 2.7 M-instruction `sta` stage) is
too small to matter, and its source (likely Rust's randomly seeded hash maps)
was not pinned down. Workflow logs expire; the numbers are kept here.

These counts are from before PR #8, which made characterisation about ten
times the work. A/A has not been re-run on the wider tables. Runs 47584770933
and 47591870570 measured `main` through the frozen recipe and this change
through `chip::library`'s functions, the same work in different binaries:
every row agreed within 0.002 % in both but `synth` (up to 0.034 %), `power`
(0.012 %) and `sta` (0.25 %, in 9.7 M instructions, where PR #8 added the
lookup counting).

**Threshold: +1 % per row.** That is almost 90 times the worst A/A difference
seen in any row, so a failure is a real change in the work done, not noise.
The noise would allow a much tighter gate (around 0.1 %); 1 % is kept because
smaller changes are rarely worth blocking a merge for, and the summary shows
every row's change to three decimals anyway. `THRESHOLD_PCT` in
`perf/perf.py` sets it.

A PR fails when any row (total, each cell's characterisation, each flow stage)
grows by more than the threshold against its base, measured on the same
runner in the same job. If the growth is intended, add the
`perf-regression-accepted` label, say why in the PR, and re-run the `gate`
job (seconds; it re-reads the labels, the measurements are kept). The planned
wider-table change is such a case.
Re-calibrate with `workflow_dispatch` and `aa_runs` > 0, which measures the
same commit twice on each of several runners and publishes nothing.

## Storage and the trend page

The `publish` job is the only one with write access (`contents: write`, that
job only). It runs no build and no measured code: it downloads the records,
appends them to `mini8.jsonl` on `perf-data`, renders `index.html` (static
HTML, inline SVG, no external assets) and pushes. Records are kept in
`main`'s first-parent order, oldest first, not by committer time, which a
rebase makes equal for many commits; publish reads the full history for
that and refuses a shallow checkout.

Pushes to `main` run one at a time (a workflow concurrency group): a push
that arrives during a run waits, and replaces any push already waiting, which
GitHub then shows as cancelled. Each push measures every first-parent commit
since the newest one on `perf-data` (at most 30), so the commits of a replaced
run are measured by the next, and the first push's backfill runs once. A
dispatched backfill can still race a push: the one that loses starts again
from the new tip, and appending is idempotent. The publish summary warns
about every planned commit it has no record of (a failed or cancelled measure
job, or a harness that does not build there) and about records whose
determinism or cache check failed. Expect the cache warning on every commit
from before PR #8 turned on `float_roundtrip`.

Pull requests only read. `pull_request_target` is not used, actions are
pinned by commit, and no checkout keeps its token.

The page is attached to every publish run as the `trend-page` artifact, and
every PR run attaches its own preview with the PR as the last point. Job
summaries carry a Markdown table of recent commits.

## Backfill

`workflow_dispatch` with `backfill: N` measures the last N first-parent
commits of `main` too, one runner each, with the current harness copied into
each old checkout (the harness is the instrument; the commit's own copy is
used if the current one does not compile there). The first push to `main`,
while `perf-data` does not exist, does this by itself for `main`'s whole
first-parent history, up to 60 commits, so the trend starts at the first
commit and shows PR #4's merge (e214724) and PR #8's QoR step (84d116a),
whether this change lands as one commit or as its own. The current harness
builds at all of them, with the frozen recipe of their era where needed
(checked at `main`'s tip and at commits before PR #8 and before PR #4). It is
a one-off of 49 jobs if this change lands as its own 16 commits, ten at a
time: 24 on PR #8's tables, at 1–1.5 hours each, and 25 earlier ones at about
10 minutes each, so about 3.5 hours in all. The publish path was tested from this branch into a throwaway
`perf-data-test-*` branch (three commits, then an append), since deleted.
