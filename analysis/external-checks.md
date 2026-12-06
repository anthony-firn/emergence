# The chip flow checked against open-source EDA

Every rung of `analysis/chip.md` is checked against Emergence's own rung
below it. That shows the flow is self-consistent, not that it agrees with the
tools chip teams use. Here the mini8 CPU (`fluid/projects/mini-cpu/mini8.v`)
and the flow's own cell library are run through tools that share no code
with Emergence:

* **Yosys** reads the RTL with its own frontend, proves Emergence's gate
  netlist equivalent to it, and synthesizes the same RTL with ABC;
* **Icarus Verilog** simulates the RTL and every netlist with one testbench;
* **OpenSTA** times Emergence's netlist with Emergence's own NLDM tables,
  written out as Liberty;
* the **IHP SG13G2** open PDK (130 nm, 1.2 V core) gives a real standard-cell
  library for context.

Run it with `python3 fluid/projects/mini-cpu/external/run.py` (about 50 s;
it fails if the equivalence is not proven). The numbers below are in
`fluid/projects/mini-cpu/external/results/`.

## Summary

| check | result |
|---|---|
| mini8 gate netlist = RTL (Yosys `equiv_make` + `equiv_induct`) | **proven**: 52 register bits and 12 output bits, by one-step induction. The flow's own check only sampled 20 000 points. |
| Does the proof catch errors? 20 single-gate mutants | 19 caught. The 20th is in dead logic and really is equivalent. |
| 120 cycles of Fibonacci (Icarus Verilog) | RTL, Emergence netlist and two Yosys netlists give identical traces |
| Reset from an unknown power-up state (4-state simulation) | Emergence's netlist needs **2** reset cycles; the RTL and Yosys netlists need 1 |
| STA engine: same netlist, same tables | OpenSTA agrees within 0.3 % on a design whose loads all stay in the table (add8). With `chip::sta`'s `worst_slew` option the two agree within 0.2 ps, on add8 and on mini8. |
| mini8 clock in `chip.md` (was 489 MHz) | **Was optimistic; fixed.** On the flow's earlier 1–12 fF tables, 55 nets carried loads beyond the table and `chip::sta` clamped those lookups. It now counts them (the same 55 nets OpenSTA flags), the flow refuses them, and the cells are characterised to 250 fF and 2 ns. The clock is **417–431 MHz (about 420 MHz)**. |
| mini8_load (the loadable variant of mini8 from the author's tt-mini8 project) after fan-out repair (`run.py load`, `chip.md` §3) | **proven** equal to its RTL by the strict proof (267 of 267 `$equiv` cells). Each of three tree inverters made pass-through, a polarity error, leaves cells unproven; the run fails otherwise. OpenSTA finds no net beyond the tables and gives 4486.0 ps against `chip::sta`'s 4486.4 ps (worst slew), to the same endpoint. They are 0.4 ps apart, on a path twice mini8's length; OpenSTA prints to 0.1 ps, and the cause of the gap was not traced. |
| Synthesis on the same cells: Yosys + ABC vs `chip::synth` | Yosys + ABC: 31 % fewer transistors (2550 vs 3696) and a 20 % shorter period (25 % higher fmax) |

## Setup

| tool | version (conda package) | install (user space, no root) |
|---|---|---|
| Yosys (+ ABC) | 0.71 (`yosys=0.71=py312h51a3fdd_2`) | `conda create -p ENV -c conda-forge yosys=0.71 iverilog=13_0` |
| Icarus Verilog | 13.0 (`iverilog=13_0=h44a529a_1`) | same environment |
| OpenSTA | 2.5.0, inside `openroad=2.0_12381_g01bba3695=20240223_100318_py310` (litex-hub) | `conda create -p ENV2 -c litex-hub -c defaults openroad=2.0_12381_g01bba3695=20240223_100318_py310`; provides `sta` |
| IHP SG13G2 | commit `e73adb4` | `external/fetch_ihp.sh`. It downloads four cell-library files (1.9 MB, Apache-2.0) into a cache and checks their hashes before using them. Nothing from the PDK is committed. |

The two environments take 1.4 GB. `fluid/crates/chip/examples/export_eda.rs`
writes the inputs:

* the gate netlist from `chip::synth`, as structural Verilog on `EMG_INV`,
  `EMG_NAND2`, `EMG_NOR2`, `EMG_XOR2`, `EMG_FA` and `EMG_DFF`. Register bits
  keep their RTL names;
* behavioural models of those six cells;
* the characterised library (`chip::library`, 1.2 V, 300 K) as Liberty;
  with `narrow`, the library on the flow's earlier grid instead.
  Delays are 50 %–50 % and slews 10 %–90 %, as characterised. Setup and hold
  are the flip-flop's scalar values. Area is the transistor count, because
  there is no layout. Every output pin carries the table's edges as
  `max_capacitance` and `max_transition`, so OpenSTA flags any net outside
  the characterised range;
* `chip::sta`'s own result under the constraints `external/sta.tcl` gives
  OpenSTA, with the lookups that left the tables. The constraints are a 2.5 ns ideal clock, 80 ps clock and input slews,
  100 ps input delay, 5 fF on each output and 1 fF of wire per fan-out pin.

## 1. Formal equivalence

Yosys reads `mini8.v` itself ("gold"). Emergence's netlist on the cell models
is the "gate" design. `equiv_make` pairs signals by name: 52 register bits
(`pc`, `acc`, `r0`–`r3`, `port`) and the 12 output bits of `out` and `at`.
`equiv_induct -seq 1` proves all 64 pairs by one-step induction: if every
pair agrees in one cycle, it agrees in the next. The induction runs over the
whole state space, not only states reachable from reset.
`equiv_status -assert` fails the run unless every pair is proven. This is the
register-mapped check that commercial equivalence checkers run.

Every register resets synchronously. So after one reset cycle, from any
binary power-up state, the netlist behaves like the RTL. The RTL is read here
by an independent Verilog frontend. The flow's own check (`chip::equiv`)
shares Emergence's parser and could only sample mini8's 2^54 combinations of
53 state bits and the reset input. Section 2 covers 4-state x behaviour.

**Does the proof catch errors?** Twenty randomly chosen 2-input gates were
each changed to another kind (NAND2↔NOR2, XOR2→NAND2), and each changed
netlist was checked again. 19 fail the proof. The survivor is a gate that
updates the `zero` flag. The ROM never holds a `JZ`, so synthesis correctly
removed the only reader of `zero`. The flag and its update logic (one
flip-flop and its input logic) are dead, and the changed netlist really is
equivalent. Yosys removes the unread flag before pairing, so `zero` is not
among the 64. The flow's reported critical path ends at this dead register.
The worst path to a live register (`acc[7]`) is 20 ps shorter, so this barely
changes the minimum period.

## 2. Simulation

`external/tb_mini8.v` resets the CPU, then runs it for 120 cycles. It records
`at` (the pc) and `out` after every clock edge and fails if an output is
unknown (x) after reset. After reset `out` is 0. It becomes 1 at edge 7 and
then takes a new Fibonacci term every 9 cycles: 1, 2, 3, 5, 8, …, 144, 233,
then 121 (= 377 mod 256) at edge 115.

| netlist | reset cycles | power-up state | result |
|---|---|---|---|
| RTL | 1 | x | reference |
| Emergence (`chip::synth`) | 1 | x | **x on `at` and `out` after reset** |
| Yosys + ABC on Emergence cells | 1 | x | identical to RTL |
| Yosys + ABC on IHP SG13G2 cells (IHP's own Verilog models) | 1 | x | identical to RTL |
| all four | 2 | x | identical to RTL |
| Emergence, and Yosys on Emergence cells | 1 | binary (`$random`) | identical to RTL |

The x is pessimism in 4-state simulation, not a logic error; the proof above
covers every binary state. Cone resynthesis rebuilt `pc[0]`'s next state by
splitting first on `pc[3]` and `pc[2]`, with `rst` near the inputs. When
those select inputs are x, a 4-state simulator returns x even though both
branches are 0. In silicon the power-up state is binary, and one reset cycle
suffices, as the binary-start runs show. Gate-level simulation flows usually
expect netlists that come out of reset without x. Splitting on the reset
first, or keeping the reset gate next to the flip-flop as Yosys does, would
fix this.

## 3. Static timing: one netlist, one set of tables, two engines

| design | tables | `chip::sta` (default) | `chip::sta` (`worst_slew`) | OpenSTA | nets outside the tables (`chip::sta` / OpenSTA) |
|---|---|---|---|---|---|
| add8: registered 8-bit adder | flow's own (1–250 fF, 15 ps–2 ns) | 981.8 ps | 984.38 ps | 984.4 ps | 0 / 0 |
| mini8 | flow's own | 2321.9 ps (431 MHz) | 2396.48 ps | 2396.3 ps (417 MHz) | 0 / 0 |
| mini8 | earlier grid (1–12 fF, 15–350 ps; `export_eda ... narrow`) | 2044.7 ps (489 MHz) | 2066.4 ps | 2487.7 ps (402 MHz) | 55 / 55 by load, 0 / 1 by slew |

Minimum clock period. Hold slack agrees in every case to the 0.1 ps OpenSTA
prints: 97.2 ps on add8 and 177.7 ps on mini8. OpenSTA checks hold only at
flip-flops here, as `chip::sta` does. add8 keeps every load inside the
earlier grid too, and its tables there are unchanged, so its numbers did
not move when the grid was widened.

**Two differences, both making `chip::sta` optimistic.**

1. **Lookups beyond the table.** The flow's library used to be
   characterised for loads of 1–12 fF and input slews of 15–350 ps. In
   mini8, 55 of 745 driven nets carry more than 12 fF: the inverted reset
   drives 52 pins (186 fF), the `pc` bits up to 18 and decoded instruction
   signals 13 to 14. `chip::sta` clamped such lookups at the table edge;
   OpenSTA extrapolates linearly. Neither is valid outside the characterised
   range. On the earlier grid the clamped 2044.7 ps was **12 % too short**,
   so the clock frequency was 14 % too high, and OpenSTA's extrapolation
   overshoots by 4 % (2488 ps against 2396 ps).

   Three changes fix it. `chip::sta` now counts every lookup outside its
   table, per kind of arc and per axis, with the nets involved
   (`Timing::outside`); on the earlier grid it finds 256 lookups on the same
   55 nets that OpenSTA flags from the Liberty's `max_capacitance` (35 driven
   by cells, 20 by flip-flops). OpenSTA also flags the reset net's slew
   (0.60 ns, beyond 350 ps); `chip::sta` does not see that one, because its
   clamped load also clamps the slew it hands on. The flow (`chip::corners`,
   behind the project analysis and the browser) refuses a design with any
   such lookup at any of its nine corners. And `chip::library` now
   characterises to 250 fF and 2 ns, with held-out points across the
   extension (`chip.md` §4). That takes about 24 s per corner instead of
   about 4 s, once per machine: libraries are cached. On it no lookup leaves
   the table, in either engine, and `chip::sta` gives 2321.9 ps. Its ±98 ps
   interpolation certificate is an estimate from held-out points (worst
   7.0 %), not a guarantee: a denser sample finds 7.1 %.
   The slew axis reaches 2 ns because mini8's reset edge takes about 1 ns
   at 1.08 V and 425 K.
2. **Slew merging.** Where several inputs reach a gate, `chip::sta` by
   default carries the slew of the latest-arriving input. OpenSTA, like
   other graph-based STA tools, carries the worst slew over all inputs. The
   second is conservative. The first is not a bound: an earlier arrival with
   a slower edge can arrive later at the next stage. `chip::sta` has
   this as an option, `Constraints::worst_slew` (off by default; setup
   paths only). With it, `chip::sta` matches OpenSTA within 0.2 ps on mini8
   (2396.48 vs 2396.3 ps) and add8 (984.38 vs 984.4 ps).
   `chip/tests/timing.rs` checks the add8 value against OpenSTA's.

With both made equal, the two engines agree within 0.2 ps. That checks
`chip::sta`'s algorithm and the Liberty translation: rise and fall arcs,
unateness of the inverting, XOR and full-adder arcs, setup and hold, and
loads. With its default convention `chip::sta` stays 74.4 ps (3.1 %) below
OpenSTA on mini8; all of that is the slew convention.

**For mini8 this lowers the clock in `chip.md`.** At 1.2 V and 300 K mini8
reaches **417–431 MHz, about 420 MHz**, not 489 MHz. The range is the slew
convention. 431 MHz carries the latest arrival's slew, which is not a bound.
417 MHz carries the worst slew, as OpenSTA does. The worst path to a live
register (`acc[7]`, about 2376 ps in OpenSTA with the worst slew) gives
421 MHz.

The mini-cpu project was recomputed on the new tables (`chip.md` §7). Its
clock margin (fmax/clock at 400 MHz) is 0.98 [0.79, 1.23], down from 1.12
[0.93, 1.35]: at the nominal estimate the 400 MHz clock is missed, and the
requirement of a 10 % margin is undecided.

The browser demo (`emergence-web`) times designs with `chip::sta` on
precomputed corner libraries (`web/cad/data/chip-corners.json`). They are
now characterised on the same grid, and a test checks that they match
`chip::library`'s grid. A design with a lookup outside the tables is
refused there too, and the page shows the reason.

**A design that needs fan-out repair.** The loadable variant of mini8
from the author's [tt-mini8](https://github.com/anthony-firn/tt-mini8)
project (`external/mini8_load.v`) loads 29 nets
past 250 fF unrepaired, up to 884 fF. `chip::buffer` splits them into
inverter trees (`chip.md` §3).

`run.py load` exports the repaired netlist and checks it three ways:

* Yosys's strict proof shows it equal to the RTL. Three tree inverters made
  pass-through each leave cells unproven, and the run fails unless all
  three do.
* OpenSTA, with the same constraints, flags no net beyond
  `max_capacitance` or `max_transition`.
* OpenSTA gives a minimum period of 4486.0 ps, against `chip::sta`'s
  4486.4 ps with the worst slew. Both end at the `zero` flag's flip-flop,
  and the hold slack matches (189.1 against 189.3 ps).

The gap is 0.4 ps (0.01 %), against 0.2 ps on mini8, whose critical path is
half as long. OpenSTA prints in nanoseconds to four decimals, so its side
carries ±0.05 ps of rounding. The Liberty tables are written to 1 fs, so
their rounding does not explain it either. The cause was not traced.

## 4. Synthesis: `chip::synth` against Yosys + ABC on the same cells

Yosys (`synth`, then `abc -liberty`) maps mini8 onto Emergence's own cells
through the exported Liberty. ABC cannot use the two-output full adder. It
also crashes (SIGSEGV) on a library with no buffer, so its copy of the
library has a buffer priced as two inverters. ABC did not use the buffer.

| netlist | cells | flip-flops | transistors | min period (OpenSTA, flow's tables) |
|---|---|---|---|---|
| `chip::synth` | 738 (205 INV, 403 NAND2, 59 NOR2, 11 XOR2, 7 FA) | 53 | 3696 | 2396 ps (417 MHz) |
| Yosys + ABC, Emergence cells | 461 (48 INV, 182 NAND2, 173 NOR2, 5 XOR2) | 53 | 2550 | 1910 ps (524 MHz) |

On the same cells, with the same timing tables and the same timing engine,
Yosys + ABC is 31 % smaller. It has a 20 % shorter period (25 % higher
fmax). `chip.md` already lists the synthesis as basic: no
technology-independent optimisation beyond 6-input cones and no sizing. This
measures the gap. Neither flow sizes cells or buffers nets. On the earlier
1–12 fF tables, 29 of the Yosys netlist's nets also exceed 12 fF. Yosys also
keeps 53 flip-flops, including the dead `zero` flag.

## 5. Context: the same RTL on IHP SG13G2

Yosys + ABC maps mini8 onto IHP SG13G2 cells: 315 cells, 3102 transistors
(counted from IHP's CDL netlists) and 4872 µm² of cell area. Flip-flops take
53 % of that area; IHP's flip-flop has an asynchronous reset and 32
transistors. With the same constraints, OpenSTA and IHP's typical library
(1.2 V, 25 °C) give a 2747 ps minimum period (364 MHz), with no net beyond
IHP's own limits.

This is a different technology, real cell drive strengths and a Liberty from
a production characterisation. Only the method is comparable. Emergence's
150 nm EKV cells are not expected to match IHP's numbers. That both land
near 400 MHz with unsized X1 cells is a sanity check of scale, not a
validation.

## Limits of these checks

* Equivalence is proved against Yosys's reading of the RTL; two independent
  frontends would have to misread the Verilog the same way. It assumes the
  same register encoding, as `chip::equiv` does.
* The timing agreement checks the STA engine and the export, not the cells.
  The tables are still Emergence's EKV model of a 150 nm process with lumped
  capacitances. The next rung checks the characterisation method in ngspice
  with an open PDK's transistor models.
* There is still no layout, clock tree or extracted parasitic capacitance;
  wire is 1 fF per pin. Physical design of mini8 (place and route, DRC and
  LVS, post-route timing) is a separate piece of work.
* One corner (1.2 V, 300 K) against OpenSTA. The flow's own check that
  every lookup stays inside the tables runs at all nine corners
  (`chip::corners`).

## What would fix the remaining findings (not done here)

* Make `worst_slew` the default in `chip::sta`, or report both conventions
  in the project analysis (the `report` example prints both).
* Buffer high-fan-out nets. The tables now reach the loads mini8 has, but
  an unbuffered 52-pin reset is still slow: its edge takes about 1 ns at
  the slow corner.
* Remove dead registers. Split on the reset first in cone resynthesis, so the
  netlist leaves reset without x in 4-state simulation. Changing the
  expansion order rebuilds many cones, so every cell count, the proof and
  the simulations above would have to be redone with it.
