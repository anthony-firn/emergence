# Differential fuzzing of the chip flow

Crate: `fluid/crates/chip-fuzz`. CI: `.github/workflows/fuzz.yml`.
Companion to `analysis/chip.md` §3, which proves small designs equal to
their netlists by enumeration and samples the larger ones, and to
`analysis/external-checks.md`, which checks mini8 against Yosys and
Icarus Verilog.

That proof has one stated weakness: one parser and one set of width rules
feed both the "gold" interpreter and synthesis, so a misreading of the
Verilog is shared by both and invisible to the comparison. The fuzzers
attack synthesis from the inside (random stimulus, random modules) and the
shared front end from the outside (Icarus Verilog and Yosys, in CI). Of
the six bugs the fuzzers found, four were misreadings shared by both
sides, invisible to the in-process comparison; review found a seventh of
the same kind.

## What is compared

**In process, on every run:**

```text
 RTL interpreter (chip::equiv::Interp)  ⇄  gate netlist (chip::synth → GateNet::eval)
```

Cycle by cycle, from the same start state and with the same inputs, each
model keeping its own registers: the outputs before the clock edge and the
next value of every register after it. Registers map one-to-one onto
flip-flops, so a wrong next state is caught even when no output shows it.
mini8's `zero` flag, for example, drives nothing (the ROM has no `JZ`;
`analysis/external-checks.md`), but a fault in its logic still counts as
caught.

**In CI (Icarus Verilog 12.0 and Yosys 0.52, Ubuntu 26.04 packages):**

```text
 RTL interpreter  ⇄  Icarus on the same Verilog                      (--oracle icarus)
 RTL interpreter  ⇄  Icarus on Yosys's netlist (synth -flatten)      (--oracle yosys)
 RTL interpreter  ⇄  Icarus on Emergence's netlist                   (--oracle netlist)
```

Outputs only, from cycle 1 for sequential designs (see X below). Icarus
and Yosys share no code with `chip`, so the first two test the front end
too. The third writes Emergence's netlist as structural Verilog with
`chip/examples/export_eda.rs` (the writer of PR #4) and simulates it on
the behavioural cell models: an independent check of `GateNet::eval`.
`--oracle all` runs all three.

## The three strategies

**1. Stimulus fuzzing** (`stim.rs`), on every bundled design: the five
six proven in `chip/tests/synthesis.rs` (acc8, mul4, shift, cmp,
bits, light), the 4-bit adder of its mutation test,
`projects/mini-cpu/mini8.v` and the Tiny Tapeout motor controller
(`web/cad/data/tt_motor_controller.v`). A case is a start state (one value
per register, uniform or an edge value: 0, all ones, one bit set) and 1 to
64 cycles of input vectors (the same mix). A 1-bit input named like a
reset is asserted one cycle in eight (`--reset-one-in`); with
`--from-reset` also in cycle 0, so the run starts from reset. Proptest
shrinks a failure to the shortest sequence and the smallest values.

**2. Design fuzzing** (`gen.rs`), Csmith/VeriSmith style but much smaller.
A module is a tree of choices; every reference is an index taken modulo
what is in scope when the module is printed, so any subtree can be deleted
and the module stays well formed (no combinational loops, every register
reset synchronously). It generates, inside the subset `chip::rtl` lists:

* ANSI ports of mixed widths (1–16 bits; `--wide`: up to 64 bits, with
  expressions up to 128, the interpreter's word);
* `localparam` with and without a range;
* wires: initialised, assigned, assigned in two part-selects, or a pair
  assigned as one concatenated target `{a, b} = …`;
* `output` and `output reg`, plain `reg`;
* one `always @(posedge clk)` with a synchronous reset of every register,
  `if`/`else`, `case` (constant or expression labels, `default`) and
  part-select targets, nested;
* expressions: sized literals (also with more digits than their size,
  which Verilog truncates), bit and part selects, unary
  `~ ! - & | ^ ~& ~| ~^ ^~`, every binary operator
  `& | ^ ~^ ^~ + - * == != < <= > >= && || << >>`, shifts by constants and
  by expressions, `?:`, concatenation and replication, mixed widths
  throughout, at most 32 bits wide (4 levels deep).

Each module is printed twice, with the fewest parentheses Verilog's
precedence allows and with every operator parenthesised. Then:

1. both texts parse, to the same tree (a precedence check);
2. it synthesises;
3. co-simulation, 1 to 16 cycles from a random state;
4. if inputs and registers total ≤ 12 bits, the exhaustive single-step
   check of `chip::equiv::check` (a proof for that module);
5. with `--oracle`, the external simulations, reset asserted in cycle 0.

A failure is shrunk by proptest and then by a greedy reducer (`reduce.rs`)
that does what proptest cannot: replace an `if` or `case` by the
statements inside it, an operator by one of its operands, delete any
declaration, statement or cycle, narrow a width. Both keep to the class of
the first failure (`parse`, `parens`, `synth`, `rtl`, `cosim`, `equiv`,
`oracle`, `panic`), so the minimal case shows the same bug. The result is
locally minimal: no single edit of those kinds makes it smaller. Shrinking
against the external tools is capped at 90 s.

**3. Mutation analysis** (`mutate.rs`), to measure strategy 1. Single
faults in a netlist: each NAND2/NOR2/XOR2 swapped to the next kind (the
fault of the existing `a_wrong_netlist_is_caught`), and each cell input
stuck at 0 or 1. Each mutant gets the same seeded stimulus campaign. Two
references say which faults could be caught at all: the single-step check
of `chip::equiv` (exhaustive for light, 20 000 sampled points for mini8),
and, from reset, every state reachable from reset, enumerated breadth
first, times every input vector (`sim::reachable`; light has 27 such
states, mini8 3464).

## Results

Seeds reproduce a run with the generator of the same commit; rows marked
\* ran an earlier generator (before the negated operators were added) and
generate different modules today.

**Stimulus fuzzing** (in process, every bundled design):

| Where | Seed | Cases per design | Result |
|---|---|---|---|
| CI test, every PR | 1 | 128 from a random state + 128 from reset, ≤ 64 cycles | no mismatch |
| local | 2 | 5000, ≤ 64 cycles (about 163 000 cycles per design) | no mismatch |

**Design fuzzing:**

| Where | Seed | Options | Modules | Result |
|---|---|---|---|---|
| CI test, every PR | 1 | in process | 500 | no mismatch |
| CI, every PR | 1 | `--oracle all` | 150 | no mismatch (18–27 s; whole job 1 min 40 s); no module needs fan-out repair at the default 200 fF |
| CI, every PR | 1 | `--oracle all --max-load-ff 36` | 150 | no mismatch; 36 modules get inverter trees (33 s locally) |
| local | 1 | `--oracle all --max-load-ff 36`, a polarity mutant (the root inverter of odd-level trees dropped) | 4 | caught at case 4 (`cosim`); the default 200 fF campaign misses it |
| local | 1\* | `--wide`, in process | 2561 | bug 1 at case 2562; then 10 000 without a mismatch |
| local | 2 | in process | 20 000 | no mismatch (153 s, one core) |
| local | 1 | `--wide`, in process | 10 000 | no mismatch |
| CI | 1\* | `--oracle both` | 150 | bugs 2 and 3 at cases 3 and 22; then 150 without a mismatch |
| CI | 2\* | `--oracle both` | 1655 | bug 4 at case 24; then the Yosys disagreement at case 1656 |
| CI | 3\* | `--wide --oracle both` | 1000 | bug 4 at case 190; then 1000 without a mismatch |
| CI | 4\* | `--oracle both` | 3000 | no mismatch |
| CI | 5\* | `--oracle both`, negated operators switched on (then an option, `--unclaimed`) | 201 | bug 5 at case 202 |
| CI | 5 | `--oracle all` | 1500 | no mismatch |
| CI | 6 | `--oracle all` | 3000 | no mismatch |
| CI | 7 | `--wide --oracle all` | 1000 | no mismatch |

**Mutation analysis** (seed 1; cases to detection, first diverging cycle
(counted from 0, before shrinking) and shrunk trace length as median /
90th percentile / max):

| Design, faults | Stimulus | Caught | Could be caught | Cases | First cycle | Shrunk trace |
|---|---|---|---|---|---|---|
| add4, all 30 | 64 × ≤ 64, random start | 30 | 30 (exhaustive) | 1 / 1 / 1 | 1 / 4 / 4 | 1 / 1 / 1 |
| light, all 525 | 64 × ≤ 64 cycles, random start | 494 | 499 (exhaustive) | 1 / 4 / 49 | 3 / 18 / 49 | 5 / 9 / 17 |
| light, all 525 | 64 × ≤ 64, from reset | 441 | 441 from reset | 1 / 1 / 8 | 15 / 28 / 49 | 7 / 10 / 18 |
| mini8, 300 of 2817 | 64 × ≤ 64, random start | 268 | 270 (sampled) | 1 / 8 / 25 | 2 / 8 / 37 | 5 / 11 / 38 |
| mini8, 300 of 2817 | 64 × ≤ 64, from reset | 170 | 260 from reset | 1 / 6 / 43 | 6 / 36 / 42 | 7 / 25 / 41 |
| mini8, 300 of 2817 | 16 × ≤ 4000, from reset | 209 | 260 from reset | 1 / 5 / 5 | 11 / 1696 / 1717 | not shrunk |
| mini8, 300 of 2817 | 16 × ≤ 4000, reset only at start | 260 | 260 from reset | 1 / 1 / 6 | 18 / 94 / 420 | not shrunk |
| mini8, 300 of 2817 | 16 × ≤ 512, reset only at start | 260 | 260 from reset | 1 / 2 / 6 | 18 / 94 / 420 | 19 / 95 / 421 |

The fuzzer flagged no mutant that the exhaustive or sampled check calls
equivalent, and in from-reset runs none that is invisible from reset
(from random states it rightly catches faults that reset never exposes).
With the right stimulus it caught every fault visible from reset: 441 of 441 in light, 260 of
260 sampled in mini8. 250 of mini8's change an output; the other 10 are
in the update logic of the `zero` flag, which nothing reads, and show only
in register state (`mutants` reports these as logic that reaches no
output). The other function-changing faults (58 in light, at least 10 in
mini8) change the function only in states that reset never reaches; from
random states the fuzzer found 494 of light's 499 and 268 of the 270 the
sampled check found in mini8.

What decides mini8 is how often reset is asserted, not how long the runs
are. Its only input is the reset, so with a reset one cycle in eight the
program rarely runs more than a few dozen cycles before starting over:
170 of 260 in 64-cycle runs, and still only 209 in 4000-cycle runs.
Asserting reset only at the start lets the program run through: 260 of
260 with runs of up to 512 cycles (and up to 4000), the deepest fault
showing at cycle 420. The shrunk traces are then one cycle past the first
divergence, the shortest possible. Inputs that only restart a design are
worth asserting rarely.

## Bugs found

| # | Found by | Minimal case | What was wrong | Fix |
|---|---|---|---|---|
| 1 | `designs --wide`, seed 1, case 2562 | `assign y = {1{{i0, 2'h0, i0}}};` with a 63-bit `i0` | the interpreter shifted a u128 by 128 building a 128-bit concatenation: panic | fixed; `a_128_bit_replication_is_interpreted` |
| 2 | `--oracle both`, seed 1, case 3 | `wire [2:0] w0 = i0; assign o0 = {w0 \| 1'h2};` | sized literals kept digits beyond their size (`1'h2` was 2, Verilog says 0) | fixed; `oversized_literals_are_truncated` |
| 3 | `--oracle both`, seed 1, case 22 | `localparam P0 = 2'h0; assign o0 = {1{~P0}};` | a localparam lost its width (`~P0` was 1 bit, not 2) | fixed; `localparams_keep_their_width` |
| 4 | `--oracle both`, seed 2 case 24; `--wide`, seed 3 case 190 | `case (-i2) i2: r0 <= 1'h1; 4'hf: r0 <= r0; endcase` | `case` compared selector and label pairwise, not at the widest of all labels (IEEE 1364-2005 9.5); in the interpreter and synthesis alike | fixed; `case_compares_at_the_widest_label` |
| 5 | `--oracle both` with negated operators, seed 5, case 202 | `r0 <= ~\|1'h0;` with a 2-bit `r0` (Emergence 2'b11, Icarus and Yosys 2'b01) | `~& ~\| ~^ ^~` were read as two operators, `~(\|x)`, as wide as the context, not as one-bit reductions | fixed; `negated_reductions_are_one_bit` |
| 6 | widening the generator (`--wide`) | `wire [135:0] c = {a, 128'd0}; assign y = c[135:128];` | values over 128 bits parse and synthesise, but the interpreter works on u128: panic or wrong value | open: [#6](https://github.com/anthony-firn/emergence/issues/6) |
| 7 | review of fix 3 (the generator emits only literal localparams) | `localparam P = (4'd8 + 4'd8) >> 1;` (Emergence 8, Icarus and Yosys 0) | a parameter value was computed without bounds and masked at the end, so the carry survived the shift | fixed; `parameter_expressions_wrap_at_their_width` |

Each fixed case is a test in `chip-fuzz/tests/regressions.rs`, checked to
fail without its fix. Bugs 2–5 and 7 were invisible in process: the
interpreter and synthesis read the Verilog the same wrong way.

One disagreement was not Emergence's: the fuzzer hit a known open Yosys
bug ([YosysHQ/yosys#6596](https://github.com/YosysHQ/yosys/issues/6596))
at seed 2, case 1656, reduced to

```verilog
case (1'h1 || rst)
  -(12'h21d >= 4'h9): r0 <= i0;
  3'h0, 1'h0: begin end
  default: begin end
endcase
```

The case is 3 bits wide, so the first label is −(3'b001) = 3'b111 and
never matches the selector 3'b001. Icarus and Emergence agree; Yosys
takes the arm. A probe in CI shows the same in Yosys 0.52 and 0.71 for
`case (1'b1) -(a >= 2'd1): …; 3'd0: …` (but not for the constant label
`-(1'b1)`): Yosys evaluates the label at its own width, as that issue
describes. Before bug 4 was fixed Emergence made the same mistake, so the case is a
regression test for Emergence
(`case_labels_are_evaluated_at_the_case_width`).

## X, reset and what is not covered

**X.** The interpreter and the netlist evaluation are two-state. Both
models start from the same explicit register values, random or set by a
reset: an uninitialised register is modelled as an unknown but definite
value that both agree on. That tests synthesis from every start state but
says nothing about X propagation: a design that reads a register before
reset is not flagged. The Icarus oracles are four-state. The testbench
asserts reset in cycle 0, cycle 0 is not compared for sequential designs,
and any x or z on an output after that is a mismatch. Every generated
register is reset, so none is expected. Emergence's netlist powers up
with random binary flip-flops (`EMG_INIT=$random`), not x: PR #4 found
that from an all-x power-up mini8's netlist needs two reset cycles to
clear x where the RTL and Yosys's netlist need one (resynthesis splits
`pc[0]` on `pc[3]`/`pc[2]` before `rst`). That is a known difference of
the netlist under x-pessimistic simulation, not a functional one, and it
is not re-tested here.

**Not covered:**

* Constructs the parser refuses (latches, `always @*`, asynchronous
  resets, several clocks, `initial`, x/z literals, signed arithmetic,
  functions, generate): not generated; their refusals are tested in
  `chip/tests/synthesis.rs`.
* Unsized literals other than shift amounts. The subset sizes them by
  their value, not as 32-bit integers (documented in `chip::rtl`), so
  Icarus and Yosys would differ by design.
* Selects of anything but a named signal (`(a + b)[3:0]` is accepted by the
  parser but is not Verilog-2001), and the clock used as data.
* Values wider than 128 bits (bug 6, open).
* Parameter expressions: localparams are generated with literal values
  only (bug 7 was found in review, not by the fuzzer).
* Icarus's own expression widths: the oracle runs `iverilog -g2005`, whose
  default widths are lossless where the standard's are not (`localparam
  P = 4'hf + 4'h1` is 16 in Icarus, 0 by the standard and in Emergence);
  `-gstrict-expr-width` would follow the standard. The generated modules
  have not hit this.
* Faults other than single combinational-cell faults: the mutants change
  one NAND2/NOR2/XOR2's kind or tie one cell input; no flip-flop, wiring
  or multiple faults.
* Timing, glitches, power: the gate model is zero-delay and cycle-based;
  STA and power are not fuzzed.
* Fan-out repair at its real 200 fF limit: generated modules are too small
  to reach it, so CI fuzzes the inverter trees at 36 fF
  (`--max-load-ff`, which `export_eda` also takes, so the netlist oracle
  sees the same trees). 36 fF is about the floor: the repair needs a limit
  of at least four input pins. `chip/tests/buffer.rs` adds a directed case,
  a full adder's sum driving 64 pins.
* Size: generated modules have at most 4 inputs, 3 registers, 4 wires, 3
  outputs and 16 cycles. A bug that needs a long sequence through a large
  state space is unlikely to be found (see mini8 above).
* The external oracles compare outputs only, and run 150 modules per PR.

## Running it

```sh
cd fluid
cargo test -p chip-fuzz                       # fixed seeds, every PR (4 s in CI)
cargo run --release -p chip-fuzz -- stimulus --seed 7 --cases 10000
cargo run --release -p chip-fuzz -- designs --seed 7 --cases 100000
cargo run --release -p chip-fuzz -- designs --seed 7 --cases 20000 --wide
cargo run --release -p chip-fuzz -- mutants --design light --seed 1 [--from-reset]
cargo run --release -p chip-fuzz -- mutants --design mini8 --seed 1 --mutants 300 --threads 4 \
    --cases 16 --cycles 512 --from-reset --reset-one-in 0
# with Icarus Verilog and Yosys on the PATH (CI installs them from apt):
cargo build --release -p chip --example export_eda
cargo run --release -p chip-fuzz -- designs --seed 7 --cases 5000 --oracle all
cargo run --release -p chip-fuzz -- designs --seed 7 --cases 5000 --oracle all --max-load-ff 36
```

A campaign prints its seed, the cases run and, on a failure, the minimal
module and stimulus; the same seed reproduces it. For a long campaign, run
several seeds in parallel processes. In-process design fuzzing runs about
130 modules a second on one core; with all three oracles about 9 a
second (on a CI runner).
