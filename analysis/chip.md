# Chip design: Verilog to signed-off numbers on transistor-simulated cells

Crates: `fluid/crates/chip` (flow), `fluid/crates/semiconductor` (devices,
cells, flip-flop). Project analysis: `chip_design`. Example:
`fluid/projects/mini-cpu/`.

## The ladder

```
TCAD (drift–diffusion, semiconductor.md)
  └─ fold: EKV compact law, temperature ratios fitted to TCAD     (temperature)
       └─ cells: INV NAND2 NOR2 XOR2 FA + D flip-flop, transistor-level transients
            └─ fold: NLDM tables with held-out certificates, per supply × temperature
                 └─ Verilog → synthesis → fan-out repair → gate netlist (proven equal to the RTL)
                      └─ static timing, power → project graph (package, heat sink, budgets)
```

Every fold is checked against the rung below it. The checks are the rest
of this document.

## 1. Temperature of the device law

The cells use the all-region EKV law calibrated to the 150 nm technology
at 300 K (`analysis/gates.md`). Its temperature dependence is folded from
this repository's drift–diffusion transistors (full mobility model, |V_ds|
= 1.2 V, `semiconductor/examples/ekv_temperature.rs`).

A plain 3-parameter EKV law cannot follow the TCAD curve shape: it has no
velocity saturation or mobility degradation. A direct fit at each
temperature leaves 10–16 % rms error and misses I_on by 20–28 %. What the
cells depend on is how currents *change*. So the fold matches the ratios
I_on(T)/I_on(300 K) and I_off(T)/I_off(300 K), through two physical
parameters per polarity:

* the threshold's temperature slope;
* the exponent `a` in I_s ∝ (T/300)^a (mobility and V_T² together).

They are fitted on 250, 300, 350 and 400 K, with 275, 325, 375 and 425 K
held out.

| | dV_th/dT | a | held-out I_on | held-out I_off (≤ 375 K) | I_off at 425 K |
|---|---|---|---|---|---|
| nMOS | −0.586 mV/K | 0.98 | within 3.1 % | within 2.2 % | −8.9 % |
| pMOS | −0.620 mV/K | 0.94 | within 1.8 % | within 2.9 % | −10.9 % |

Over the range, TCAD leakage grows 2370× (nMOS, 250 → 425 K) and on-current
falls 28 %. `semiconductor/tests/temperature.rs` records the TCAD currents
and checks the coefficients against them; the TCAD run itself takes about
15 minutes. Outside 250–425 K the law refuses.

## 2. The D flip-flop

An 18-transistor static master–slave flip-flop (four transmission gates,
five inverters; Weste & Harris Fig. 10.19), simulated with the same law and
backward-Euler engine as the combinational cells. It is characterised the
industry way:

* clock-to-Q NLDM tables with energy;
* setup and hold by bisection on 10 % clock-to-Q push-out;
* pin capacitances, energy per clock cycle and leakage.

| at 1.2 V, 300 K | value |
|---|---|
| clock-to-Q rise / fall (80 ps clock, 4 fF) | 92.0 / 103.3 ps |
| setup rise / fall | 57.3 / 30.8 ps |
| hold rise / fall | 2.8 / −36.2 ps |
| D / CLK pin capacitance | 4.33 / 7.73 fF |
| energy per clock cycle | 13.0 fJ |
| leakage | 0.71 nA |

A transistor-level run over six clock cycles captures D on every rising
edge and holds it otherwise. A full characterisation takes 2.3 s.

## 3. Verilog and synthesis, proven equivalent

`chip::rtl` reads a synthesizable Verilog-2001 subset. It covers ANSI
ports, wire/reg, assign (including concatenated targets), localparam,
`always @(posedge clk)` with if/else and case, sized literals, selects,
concatenation and replication, and the usual operators. It refuses
latches, asynchronous resets, multiple clocks, `initial`, x/z and
combinational loops, each with a reason.

`chip::synth` bit-blasts into a hash-consed graph with constant folding
and sharing, mapped one-to-one onto the characterised cells:

* full-adder ripple chains for `+`, `−`, `*` and comparisons;
* barrel shifters for shifts;
* NAND multiplexers for selection;
* priority chains for `case`.

**Cone resynthesis** then takes every node whose function depends on at
most 6 inputs, computes its truth table bit-parallel, and rebuilds it by
Shannon expansion. Complementary cofactors become XOR, constant ones
AND/OR, and identical subfunctions are shared. The rebuilt cone is kept
where it is shallower by the characterised cell delays.

`chip::equiv` checks the result. An independent word-level interpreter
runs the RTL, executing only the true branch and using the CPU's adder, and
is compared with the gate netlist on outputs and next state. Registers map
one-to-one, so agreement on every (input, state) point is a proof. Up to
2^22 points are enumerated; beyond that the check is sampled and says so.

| design | cells (after resynthesis) | transistors | equivalence |
|---|---|---|---|
| 8-bit accumulator ALU (add/and/xor/sub, sync reset) | 14 FA, 116 NAND2, … 8 DFF | 1540 | **proven**, 524 288 points |
| 4×4 multiplier | 7 FA, 43 NAND2, … | 624 | proven, 256 |
| 8-bit barrel shifter | 126 NAND2, 18 INV | 540 | proven, 4096 |
| 6-bit comparators and max | 9 FA, … | 668 | proven, 4096 |
| traffic-light FSM (case, timer) | 6 DFF, … | 588 | proven, 256 |
| mini8 CPU | 53 DFF, 7 FA, 403 NAND2, … | 3696 | sampled, 20 000 (53 state bits plus reset); **proven** with Yosys ([below](#checked-against-open-source-eda)) |

Changing one gate's kind in a proven netlist is caught.

**mini8** (`projects/mini-cpu/mini8.v`) is an 8-bit accumulator CPU with
four registers, an ALU, jumps, an output port and a 16-word ROM. The ROM
holds a Fibonacci program, which the RTL and the gate netlist run
identically for 120 cycles (0, 1, 2, 3, 5, 8, 13, …).

Resynthesis turns the ROM's 13-deep `?:` decode chain into a 4-level tree:

| mini8 | before | after |
|---|---|---|
| transistors | 5642 | 3696 (−34 %) |
| fmax (1.2 V, 300 K, 1 fF wires) | 255 MHz | 431 MHz (+69 %) |
| fmax, worst slew (as OpenSTA) | 247 MHz | 417 MHz (+69 %) |
| energy per cycle (25 % activity) | 1.66 pJ | 1.30 pJ |

These are timed on tables characterised to 250 fF and 2 ns (§4). The
tables used to stop at 12 fF, and `chip::sta` clamped every lookup beyond
them: 55 of mini8's nets are loaded past 12 fF, up to 186 fF on
the inverted reset. That made the clock 14 % too fast (489 MHz instead of
431 MHz) and the energy 11 % too low
([below](#checked-against-open-source-eda)).

The choice is depth-driven, so arithmetic designs can grow (the
accumulator ALU gains 15 %).

**Fan-out repair** (`chip::buffer`). Synthesis shares logic freely, so one
decoded select or inverted reset can drive hundreds of pins, beyond the
tables' 250 fF load axis (§4), where the flow refuses to time it. After
synthesis and cone resynthesis, the cell and flip-flop inputs on every net
driven by a cell or a flip-flop whose load exceeds **200 fF** are split off
into a tree of inverters, as OpenROAD's `repair_design` does for maximum
capacitance. The library has no buffer cell, and a buffer would be two
inverters anyway, so the tree uses the characterised inverter and needs no
new characterisation. It is polarity-aware:

* the sinks are grouped, in netlist order, into subnets of at most 200 fF,
  each driven by an inverter. Each group aims at the load still ungrouped
  divided by the subnets it still needs, so the last group is not a small
  remainder;
* those inverters' inputs need the complement and are grouped again while
  they exceed 200 fF;
* the top level connects to the driver directly, or through one more
  inverter if it needs the complement.

A net split into G subnets costs G + 1 inverters, not the 2G of G
two-inverter buffers, and every sink sits an even number of inverters (two,
rarely four) behind its driver.

The threshold, 200 fF, is 80 % of the load axis. Loads are estimated as
`chip::sta` computes them, with 1 fF of wire per connection and 5 fF per
output port. Pin capacitances come from the device model and do not change
with supply or temperature. The margin is for the wire estimate: the
smallest pin is 2.58 fF, so a net within 200 fF has at most 55 connections.
Its load stays inside the load axis up to 1.89 fF of wire per connection,
above the mini-cpu project's 1 fF ± 50 %. That figure covers the load axis
only; slews are not repaired, and a slow edge can leave the 2 ns slew axis
first (below).

What the repair leaves alone:

* **Module inputs.** The STA drives them ideally, with a fixed 80 ps slew
  whatever their load.
* **Output ports.** They stay on their driver's net (an output register's
  port is its Q), so a net loaded mainly by output ports can stay over
  200 fF. The repair lists such nets, `report` and `export_eda` print a
  warning, and the STA refuses the net if it leaves the tables.
* **The clock** (below).

mini8's most loaded net, the inverted reset at 186 fF, is under the
threshold. Its netlist and every number above are unchanged, bit for bit.
The loadable variant of mini8 from the author's
[tt-mini8](https://github.com/anthony-firn/tt-mini8) project
(`projects/mini-cpu/external/mini8_load.v`, copied at commit `c1e7749`)
needs repair: its ROM is
replaced by a 16-word program memory written through the pins. At 1.2 V,
300 K and 1 fF wires:

| mini8_load | unrepaired | repaired |
|---|---|---|
| lookups outside the tables | 152 cell arcs and 4 clock-to-Q, on 29 nets | **0** |
| largest load, largest slew (driven nets) | 883.6 fF, 1.66 ns | 196.8 fF, 1.18 ns |
| nets split, inverters added | | 32 nets (29 beyond 250 fF, 3 between 200 and 250 fF), 125 inverters, 2 deep, no subnet with a single sink |
| transistors | 39 686 | 39 936 (+0.6 %) |
| fmax, latest-arrival slew | 214 MHz, not valid (refused) | 230 MHz |
| fmax, worst slew (as OpenSTA) | 198 MHz, not valid (refused) | 223 MHz; OpenSTA 4486.0 ps against 4486.4 ps |
| equivalence | sampled, 20 000 points | sampled, 20 000 points; **proven** by Yosys (267 of 267) |

Balancing the groups removed the 14 single-sink subnets and 15 inverters
that a fixed target left. With fuller subnets, the worst-slew period is
33 ps (0.7 %) longer.

Yosys's proof leaves cells unproven for each of three tree inverters made
pass-through, which are polarity errors (`external/run.py load`). The
repaired design is faster than the invalid clamped estimate: its first
stages now drive a few femtofarads instead of 884 fF.

**Wire limit at all nine corners.** With the committed corner libraries,
mini8_load is accepted at all nine corners up to **1.535 fF** of wire per
connection, under either slew convention. That includes the 1.5 fF top of
the project's band, checked by `emergence-web`'s
`browser_chip_flow_times_a_design_that_needs_fanout_repair`. At 1.5 fF its
largest slew at 1.08 V and 425 K is 1983.6 ps, 16 ps inside the 2 ns axis.
Above 1.535 fF that corner refuses it for slew. The cause is an original
NOR2 driving 49 pins, 175 fF at 1 fF of wire: under the threshold, so not
repaired. A per-cell, slew-aware limit would cover it.

The unrepaired module inputs carry more than any driven net: `load` 884 fF,
`rst` and `wen` 691 fF each. `chip::sta` and OpenSTA both time them with an
ideal 80 ps slew.

## 4. Clocked static timing, against transistors

`chip::sta`:

* launches paths at flip-flop clock-to-Q and at input delays;
* captures at setup and hold and at output delays;
* carries rise and fall separately through each cell's unateness
  (inverting gates, a positive-unate carry, non-unate XOR and sum);
* computes late and early arrivals, and the critical path with its
  accumulated held-out interpolation certificate, from the flip-flop's
  clock-to-Q onwards;
* counts every table lookup outside the characterised box, per kind of arc
  (cells, clock-to-Q) and per axis (load, input slew), with the nets
  involved and the largest load and slew looked up.

**The tables' range.** Cells are characterised at input slews of 15, 40,
120, 350, 1000 and 2000 ps and loads of 1, 4, 12, 40, 120 and 250 fF. A table
clamps outside that box, which is not a bound: beyond it setup is optimistic,
below it hold is. So the flow (`chip::corners`, used by the project analysis
and the browser) refuses a design with any lookup outside the box at any of
its nine corners, and says which. The `report` example prints the counts.
mini8's largest load is 186 fF, and its largest slew 0.69 ns at 1.2 V, 300 K
and about 1.0 ns at 1.08 V, 425 K. The certificate's held-out points sit in
the first 1–12 fF, 15–350 ps box and across the extension (`chip::library`).
At 1.2 V and 300 K the worst is 7.0 % (INV), against 5.5 % on the first box
alone. A denser check, two points inside each of the 25 grid cells, found at
most 7.1 % (INV), so the held-out points miss the worst cell by under 0.1
point: the certificate is a sampled estimate of the interpolation error,
not a bound (`chip/examples/audit_tables.rs` reruns the denser check). The
flip-flop's clock-to-Q tables now carry a held-out certificate
too (1.7 %); before, the launch stage had none.

**Check against the transistor level.** A register → 2-bit adder →
register pipeline is flattened to one transistor network with a driven
clock, about 230 transistors including the flip-flops. The clock period is
bisected for the worst carry ripple (00+00, then 11+01):

| | shortest period |
|---|---|
| STA | 340.4 ± 4.9 ps |
| every transistor simulated | 337.5 ps |

STA is safe and within 0.9 %. Its certificate grew from ±2.2 ps when the
grid was widened: each table's certificate is its worst held-out point, now
including the coarser extension, and the clock-to-Q stage is now certified.
With zero input delay STA reports a 2.8 ps hold violation, which is real: an
input changing exactly at the clock edge would break the flip-flop's hold
requirement.

## 5. Power, against transistors

Activity comes from cycle simulation of the netlist. Each output
transition is charged the supply energy characterised at transistor level
for that cell at the net's slew and load, which includes short-circuit
current. Each flip-flop pays its clock energy every cycle, and leakage is
each cell's worst input state.

Check: the same pipeline over 10 random cycles at 1 GHz, with the supply
current of every transistor integrated. The gate-level estimate is
**14.8 % low**: it leaves out glitches and internal nodes that switch
without the output switching. The project analysis therefore claims ±25 %
on power. A second design, out of sample, would make that claim firmer.

## 6. Corners: supply × temperature

Characterising a library on the grid of §4 takes about 24 s on six threads,
mostly the combinational cells at 2 ns and 250 fF, where each transient runs
longest. The earlier 1–12 fF, 15–350 ps grid took about 4 s, so the wider
grid costs about six times as much. A project asks for many temperatures,
because the junction temperature is solved together with the leakage it
causes.

So the design is analysed exactly on a 3 × 3 grid, supply 1.08/1.2/1.32 V
by temperature 250/337.5/425 K, and interpolated quadratically, leakage in
its logarithm. The indicator is |quadratic − linear|. Libraries are
cached on disk, keyed by a hash of every constant they depend on.

Check on mini8 at four corners characterised directly:

| corner | period error | energy error | leakage error |
|---|---|---|---|
| 1.14 V, 293.75 K | +2.3 ps (indicator 3.4) | −0.08 % | −10.9 % |
| 1.26 V, 381.25 K | −2.2 ps (5.9) | +0.08 % | +9.1 % |
| 1.20 V, 300 K | −0.9 ps (12.2) | −0.04 % | −10.0 % |
| 1.10 V, 400 K | +6.3 ps (**4.2**) | +0.06 % | +7.9 % |

The period indicator was optimistic once, by 1.50×, so the project
analysis claims twice the indicator. The energy and leakage indicators
covered every case. No lookup left the tables at any of the 13 corners.

## 7. In the project graph

`chip_design` (config `rtl`) takes supply, junction temperature, clock,
activity, wire load, input delay and instance count. It gives fmax, setup
and hold slack, switching and leakage power, and energy per cycle, each
with its claim, and names the critical path.

`projects/mini-cpu`: 20 000 mini8 cores at 400 MHz. Silicon owns supply
(±5 %), activity and wire load (±50 %, pre-layout). Packaging owns
junction-to-case and case-to-ambient. Systems owns ambient, clock and
budget. The junction temperature closes the leakage loop through the
package:

| requirement | result |
|---|---|
| junction ≤ 105 °C | 80.8 °C [64.6, 105.0], met, by 0.02 K at the top of the band; loop settled in 10 iterations, existence proven |
| power ≤ 15 W | 10.5 W [6.7, 15.4], **undecided**; leakage 60 mW |
| no hold violations | 192 ps [166, 224], met |
| fmax ≥ 1.1 × clock | 0.98 [0.79, 1.23], **undecided**: regulator tolerance 43 %, wire estimate 27 %, packaging (via temperature) 3 % |

At the nominal estimate mini8 reaches 392 MHz at its junction temperature,
so it misses the 400 MHz clock; the band still reaches above 1.1, so the
requirement is undecided rather than failed. Power is undecided the same
way: the nominal 10.5 W is under the 15 W budget, but the top of its band,
at high supply and wire load, reaches 15.4 W. The project analysis carries
the latest arrival's slew; with the worst slew, as OpenSTA does, the margin
would be about 3 % lower, 0.95. These numbers use the tables
of §4. With the earlier 1–12 fF tables, which clamped mini8's heavily loaded
nets, the margin read 1.12 [0.93, 1.35] and the power 9.45 W [6.16, 13.58],
met: the clamped tables under-read both the delay and the switching energy
of those nets.

The critical path at 1.2 V, 337.5 K has 32 stages: instruction decode,
the register-file multiplexer, a 7-stage ripple carry, the ALU select and
the zero flag.

## Checked against open-source EDA

[`external-checks.md`](external-checks.md) runs mini8 and this library
through Yosys, Icarus Verilog and OpenSTA, with the IHP SG13G2 open PDK for
context (`projects/mini-cpu/external/run.py`):

* Yosys **proves** mini8's netlist equal to the RTL, by one-step induction
  over 52 register bits and 12 outputs. The sampled check in §3 could only
  spot-check it.
* On add8, a registered adder whose loads all stay inside the table,
  OpenSTA agrees with `chip::sta` within 0.3 % on the same netlist and
  tables. With the new `worst_slew` option, they agree within 0.2 ps.
* On the earlier 1–12 fF tables, 55 of mini8's nets were loaded beyond the
  table, where `chip::sta` clamped. It now counts such lookups and finds the
  same 55 nets OpenSTA flags; the flow refuses them. On the current tables
  none is outside, and mini8 reaches **417–431 MHz (about 420 MHz) at
  1.2 V and 300 K, not 489 MHz**. The range is the slew convention: 431 MHz
  carries the latest arrival's slew, which is not a bound, and 417 MHz the
  worst slew, as OpenSTA does (2396.5 against OpenSTA's 2396.3 ps).
* Yosys + ABC on the same cells is 31 % smaller than `chip::synth`, with a
  20 % shorter period (25 % higher fmax).

## Honest limits

* **One technology.** The 150 nm scaled process of `semiconductor.md`,
  with lumped capacitances. There is no layout: no placement, routing,
  parasitic extraction or DRC/LVS. Wires are a capacitance per
  connection.
* **Ideal clock.** No skew and no clock tree, and one clock domain. Fan-out
  repair leaves the clock out. mini8_load's 247 flip-flops put 1.9 pF of
  clock pins on it (2.16 pF with 1 fF of wire per pin). A real clock tree
  would split that, with a skew this flow does not model.
* **Synthesis is basic.** No carry-lookahead or carry-select adders, no
  retiming, no technology-independent optimisation beyond 6-input cones,
  and no sizing (one drive strength per cell).
* **Fan-out repair is for load, not speed.** It splits the cell and
  flip-flop inputs off nets over 200 fF, and nothing else.
  * It does not move critical sinks closer to the driver.
  * It does not repair slow slews or buffer long wires.
  * With no placement, the subnets are grouped in netlist order, and the
    wire load is the per-connection estimate.
  * Module inputs are not buffered: the STA drives them ideally (mini8_load's
    `load` input carries 884 fF).
  * Output ports stay on their net, which can then stay over 200 fF; the
    repair warns.
* **The tables end at 250 fF and 2 ns.** Fan-out repair keeps loads inside
  the load axis for wire loads up to 1.89 fF per connection. Slews are not
  repaired: mini8_load leaves the slew axis at 1.08 V and 425 K above
  1.535 fF.
  The flow refuses a design with a lookup beyond the tables at any corner,
  with the count and the largest load and slew; it does not time it by
  clamping.
* **Setup and hold are fixed values.** Each is one number per flip-flop,
  characterised at a 50 ps data slew (80 ps clock slew, 4 fF), and not
  checked against the slew that actually reaches D.
* **Sequential equivalence assumes the same register encoding.**
  Equivalence is combinational over (input, state), which proves the
  synthesis but would not prove a re-encoded state machine.
* **Power omits glitches and internal nodes** (−15 % against
  transistors on one design), and leakage is worst-state, so it is
  conservative.
* **Temperature fold.** Fitted on TCAD ratios; leakage is 11 % off at
  425 K. The 300 K absolute leakage is the cell calibration's (EKV
  I_off 1.4e-10 A/µm against TCAD 3.1e-10), a known 2.2× gap inherited
  from `gates.md`.
