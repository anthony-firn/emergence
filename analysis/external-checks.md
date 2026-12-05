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

Run it with `python3 fluid/projects/mini-cpu/external/run.py` (about 50 s).
The numbers below are in `fluid/projects/mini-cpu/external/results/`.

## Summary

| check | result |
|---|---|
| mini8 gate netlist = RTL (Yosys `equiv_make`/`equiv_simple`/`equiv_induct`) | **proven**: 64 of 64 register and output bits. It was "sampled, 20 000 points". |
| Does the proof catch errors? 20 single-gate mutants | 19 caught. The 20th is in dead logic and really is equivalent. |
| 120 cycles of Fibonacci (Icarus Verilog) | RTL, Emergence netlist and two Yosys netlists give identical traces |
| Reset from an unknown power-up state (4-state simulation) | Emergence's netlist needs **2** reset cycles; the RTL and Yosys netlists need 1 |
| STA engine: same netlist, same tables | OpenSTA agrees within 0.3 % in the table box, and within 0.2 ps once the slew convention matches |
| mini8 clock in `chip.md` (489 MHz) | **12 % optimistic**: 55 nets load a cell beyond the 12 fF table and STA clamps. 431 MHz with cells characterised to 250 fF. |
| Synthesis on the same cells: Yosys + ABC vs `chip::synth` | Yosys + ABC: 31 % fewer transistors (2550 vs 3696) and a 20 % shorter minimum period |

## Setup

| tool | version | install (user space, no root) |
|---|---|---|
| Yosys (+ ABC) | 0.71 | `conda create -p ENV -c conda-forge yosys=0.71 iverilog=13_0` |
| Icarus Verilog | 13.0 | same environment |
| OpenSTA | 2.5.0 | `conda create -p ENV2 -c litex-hub -c defaults openroad` (2024 build; provides `sta`) |
| IHP SG13G2 | commit `e73adb4` | `external/fetch_ihp.sh`. It downloads four cell-library files (1.9 MB, Apache-2.0) into a cache and checks their hashes. Nothing from the PDK is committed. |

The two environments take 1.4 GB. `fluid/crates/chip/examples/export_eda.rs`
writes the inputs:

* the gate netlist from `chip::synth`, as structural Verilog on `EMG_INV`,
  `EMG_NAND2`, `EMG_NOR2`, `EMG_XOR2`, `EMG_FA` and `EMG_DFF`. Register bits
  keep their RTL names;
* behavioural models of those six cells;
* the characterised library (`chip::library`, 1.2 V, 300 K) as Liberty.
  Delays are 50 %–50 % and slews 10 %–90 %, as characterised. Setup and hold
  are the flip-flop's scalar values. Area is the transistor count, because
  there is no layout;
* `chip::sta`'s own result under the constraints `external/sta.tcl` gives
  OpenSTA. Those are a 2.5 ns ideal clock, 80 ps clock and input slews,
  100 ps input delay, 5 fF on each output and 1 fF of wire per fan-out pin.

## 1. Formal equivalence

Yosys reads `mini8.v` itself ("gold"). Emergence's netlist on the cell models
is the "gate" design. `equiv_make` pairs signals by name: the registers `pc`,
`acc`, `r0`–`r3` and `port`, and the outputs `out` and `at`, 64 bits in all.
`equiv_simple` proves 8 of them. `equiv_induct` proves the other 56 by
induction: if every pair is equal in one cycle, it is equal in the next. The
induction runs over the whole state space, not only states reachable from
reset. So the netlist implements the RTL as an independent Verilog frontend
reads it. The flow's own check (`chip::equiv`) shares Emergence's parser and
could only sample mini8's 2^54 states.

**Does the proof catch errors?** Twenty randomly chosen 2-input gates were
each changed to another kind (NAND2↔NOR2, XOR2→NAND2), and each changed
netlist was checked again. 19 fail the proof. The survivor is a gate that
updates the `zero` flag. The ROM never holds a `JZ`, so synthesis correctly
removed the only reader of `zero`. The flag and its update logic (one
flip-flop and its input logic) are dead, and the changed netlist really is
equivalent. Yosys does not pair `zero` for the same reason. The flow's
reported critical path ends at this dead register. The worst path to a live
register (`acc[7]`) is about 20 ps shorter, so this barely changes the
minimum period.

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

| design | tables | `chip::sta` | OpenSTA | difference |
|---|---|---|---|---|
| add8: registered 8-bit adder, every load inside the table | flow's own (1–12 fF) | 981.8 ps | 984.4 ps | +0.26 % |
| mini8 | flow's own (1–12 fF) | 2044.7 ps (489 MHz) | 2488.0 ps (402 MHz) | +21.7 % |
| mini8 | wide (1–250 fF, 15 ps–1 ns) | 2321.9 ps (431 MHz) | 2396.3 ps (417 MHz) | +3.2 % |

Minimum clock period. Hold slack agrees in every case to the 0.1 ps OpenSTA
prints: 97.2 ps on add8 and 177.7 ps on mini8. OpenSTA checks hold only at
flip-flops here, as `chip::sta` does.

**Two differences, both making `chip::sta` optimistic.**

1. **Loads beyond the table.** The library is characterised for 1–12 fF. In
   mini8, 55 of 745 driven nets are heavier. The inverted reset drives 52
   pins (186 fF), the `pc` bits up to 18 and decoded instruction signals 13
   to 14.
   `chip::sta` clamps such lookups at 12 fF, while OpenSTA extrapolates
   linearly. Neither is valid outside the characterised range. So the cells
   were characterised again on a wider grid (loads to 250 fF, slews to 1 ns),
   using the flow's own transistor-level engine and held-out points in the new
   region; this takes 20 s (`export_eda ... wide`). On that grid no lookup
   leaves the table, and `chip::sta` gives 2321.9 ps (±93 ps interpolation
   certificate; worst held-out error 7.0 %). The clamped 2044.7 ps was
   **12 % too short**, so the clock frequency was 13 % too high. In OpenSTA,
   linear extrapolation overshoots by 4 % (2488 ps against 2396 ps). The flow
   has an unfold indicator for this case (`TimingTable::contains`,
   `gates.md` §6), but `chip::sta` does not call it.
2. **Slew merging.** Where several inputs reach a gate, `chip::sta` carries
   the slew of the latest-arriving input. OpenSTA, like other graph-based
   STA tools, carries the worst slew over all inputs. The second is
   conservative. The first is not a bound: an earlier arrival with a slower
   edge can arrive later at the next stage. Changing that one line of
   `chip::sta` to the worst slew (a diagnostic, not committed:
   `a.slew_late[edge] = a.slew_late[edge].max(s)` above the arrival test)
   gives 2396.48 ps on mini8 (OpenSTA 2396.3) and 984.38 ps on add8 (OpenSTA
   984.4).

With both made equal, the two engines agree to 0.2 ps. That checks
`chip::sta`'s algorithm and the Liberty translation: rise and fall arcs,
unateness of the inverting, XOR and full-adder arcs, setup and hold, and
loads.

**For mini8 this lowers the clock in `chip.md`.** At 1.2 V and 300 K, mini8
reaches 431 MHz, not 489 MHz. With worst-slew merging it is 417 MHz. The
mini-cpu project's clock margin (fmax/clock = 1.12 at 400 MHz, `chip.md` §7)
was computed with the clamped tables. If the same 12 % applies at that
corner, the margin falls to about 0.99 and misses its 1.1 target. That
corner was not recomputed here.

## 4. Synthesis: `chip::synth` against Yosys + ABC on the same cells

Yosys (`synth`, then `abc -liberty`) maps mini8 onto Emergence's own cells
through the exported Liberty. ABC cannot use the two-output full adder. It
also crashes (SIGSEGV) on a library with no buffer, so its copy of the
library has a buffer priced as two inverters. ABC did not use the buffer.

| netlist | cells | flip-flops | transistors | min period (OpenSTA, wide tables) |
|---|---|---|---|---|
| `chip::synth` | 738 (205 INV, 403 NAND2, 59 NOR2, 11 XOR2, 7 FA) | 53 | 3696 | 2396 ps |
| Yosys + ABC, Emergence cells | 461 (48 INV, 182 NAND2, 173 NOR2, 5 XOR2) | 53 | 2550 | 1910 ps |

On the same cells, with the same timing tables and the same timing engine,
Yosys + ABC is 31 % smaller and 20 % faster. `chip.md` already lists the
synthesis as basic: no technology-independent optimisation beyond 6-input
cones and no sizing. This measures the gap. Yosys also keeps 53 flip-flops,
including the dead `zero` flag.

## 5. Context: the same RTL on IHP SG13G2

Yosys + ABC maps mini8 onto IHP SG13G2 cells: 315 cells, 3102 transistors
(counted from IHP's CDL netlists) and 4872 µm² of cell area. Flip-flops take
53 % of that area; IHP's flip-flop has an asynchronous reset and 32
transistors. With the same constraints, OpenSTA and IHP's typical library
(1.2 V, 25 °C) give a 2747 ps minimum period (364 MHz).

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
* One corner (1.2 V, 300 K). The wide-grid library is a diagnostic in the
  example, not the flow's library: `chip::library` still uses the 1–12 fF
  grid.

## What would fix the findings (not done here)

* Characterise to the loads designs reach, or buffer high-fan-out nets, and
  have `chip::sta` flag any lookup outside the table.
* Carry the worst slew in `chip::sta`, or report both conventions.
* Remove dead registers. Split on the reset first in cone resynthesis, so the
  netlist leaves reset without x in 4-state simulation.
