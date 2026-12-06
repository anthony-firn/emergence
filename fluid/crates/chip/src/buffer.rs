//! Fan-out repair: a net that loads its driver beyond the characterised
//! tables is split into a tree of inverters.
//!
//! The NLDM tables stop at 250 fF (`library::LOADS`). Beyond that a lookup
//! clamps, `chip::sta` counts it as outside, and `chip::corners` refuses the
//! design. Synthesis shares logic freely, so one decoded select or inverted
//! reset can drive hundreds of pins: tt-mini8's loadable CPU
//! (`projects/mini-cpu/external/mini8_load.v`) has 29 nets past the axis,
//! the largest at 884 fF. So after synthesis, and after cone resynthesis,
//! every net driven by a cell or a flip-flop whose load exceeds `MAX_LOAD`
//! is split, as OpenROAD's `repair_design` does for maximum capacitance.
//! The library has no buffer cell; a buffer would be two inverters anyway,
//! so the tree is built from the characterised inverter and needs no new
//! characterisation.
//!
//! The tree is polarity-aware. The sinks are grouped, in netlist order, into
//! subnets of at most `MAX_LOAD`, each driven by an inverter. Those
//! inverters' inputs need the complement and are the next level's sinks,
//! grouped again while they exceed `MAX_LOAD`. When a level fits on one net,
//! it connects to the driver if it needs the driver's polarity, or else
//! through one more inverter. A net split into G subnets costs G + 1
//! inverters, not the 2G of G two-inverter buffers, and every sink is two
//! inverters (rarely four) behind its driver.
//!
//! Loads are estimated as `chip::sta::loads` computes them, with
//! `PLAN_WIRE_CAP` per connection and `PLAN_OUTPUT_LOAD` per output port.
//! Pin capacitances are gate and diffusion capacitances of the device model,
//! the same at every supply and temperature, so one plan holds at every
//! corner. The STA still counts every lookup outside the tables; the plan
//! makes that count zero for the wire loads `wire_cap_limit` covers.
//!
//! Left as they are:
//! * module inputs: the STA drives them ideally (a fixed slew, whatever the
//!   load), so their load belongs to the driver outside the module;
//! * tie nets, which never switch;
//! * output ports, which stay on the net that drives them (an output
//!   register's port is its Q), with their load counted at the tree's root;
//! * the clock, which is ideal: it is not a net of the netlist, and has no
//!   tree and no skew.

use semiconductor::gates::{CellKind, DeviceModel, Ekv};
use semiconductor::timing::Inst;

use crate::library::{CellLib, LOADS};
use crate::synth::Netlist;

/// Largest load (F) a net may drive after repair: 80 % of the tables' 250 fF
/// load axis. The margin is for the wire estimate. The smallest input pin is
/// 2.58 fF (INV, NAND2, NOR2), so a net within `MAX_LOAD` at `PLAN_WIRE_CAP`
/// has at most 55 connections. It stays inside the tables up to 1.89 fF of
/// wire per connection (`wire_cap_limit`), above the project's 1 fF ± 50 %.
pub const MAX_LOAD: f64 = 200e-15;
/// Wire capacitance per connection (F) the plan assumes: what
/// `examples/report.rs`, `examples/export_eda.rs` and the mini-cpu project
/// use (pre-layout estimates; there is no placement).
pub const PLAN_WIRE_CAP: f64 = 1e-15;
/// Load on each output port (F): `sta::Constraints::default().output_load`.
pub const PLAN_OUTPUT_LOAD: f64 = 5e-15;

/// The load model and threshold of a repair.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plan {
    pub max_load: f64,
    pub wire_cap: f64,
    pub output_load: f64,
}

impl Default for Plan {
    fn default() -> Self {
        Plan { max_load: MAX_LOAD, wire_cap: PLAN_WIRE_CAP, output_load: PLAN_OUTPUT_LOAD }
    }
}

/// Input pin capacitances (F).
#[derive(Clone, Debug, PartialEq)]
pub struct PinCaps {
    /// Per combinational cell, in `CellKind::ALL` order, per input pin.
    pub comb: Vec<Vec<f64>>,
    /// The flip-flop's D pin.
    pub dff_d: f64,
}

fn index(k: CellKind) -> usize {
    CellKind::ALL.iter().position(|&x| x == k).unwrap()
}

impl PinCaps {
    /// From the device model, as `semiconductor::gates::characterise` and
    /// `semiconductor::seq::characterise` compute them, without simulating
    /// anything. They do not depend on the corner (`tests/buffer.rs` checks
    /// them against the characterised libraries).
    pub fn model() -> PinCaps {
        use semiconductor::seq::{dff_template, node};
        let (n, p) = (Ekv::n(), Ekv::p());
        let m = DeviceModel::new(&n, &p);
        let comb = CellKind::ALL
            .iter()
            .map(|k| {
                let t = k.template();
                t.inputs.iter().map(|&i| t.devs.iter().filter(|d| d.g == i).map(|d| m.gate_cap(d)).sum()).collect()
            })
            .collect();
        let t = dff_template();
        let dff_d = t.devs.iter().filter(|d| d.s == node::D || d.d == node::D).map(|d| m.source_cap(d)).sum::<f64>()
            + t.devs.iter().filter(|d| d.g == node::M).map(|d| m.gate_cap(d)).sum::<f64>();
        PinCaps { comb, dff_d }
    }

    /// As characterised in a library.
    pub fn of(lib: &CellLib) -> PinCaps {
        PinCaps { comb: CellKind::ALL.iter().map(|&k| lib.comb.cell(k).c_in.clone()).collect(), dff_d: lib.dff.c_d }
    }

    pub fn pin(&self, k: CellKind, p: usize) -> f64 {
        self.comb[index(k)][p]
    }
}

/// The largest wire capacitance per connection (F) at which every net within
/// `plan.max_load` (at `plan.wire_cap`) stays inside the tables' load axis.
/// A net's load grows with the wire in proportion to its connections, which
/// are most numerous on the smallest pins.
pub fn wire_cap_limit(caps: &PinCaps, plan: &Plan) -> f64 {
    let smallest = caps.comb.iter().flatten().copied().chain([caps.dff_d]).fold(f64::INFINITY, f64::min);
    LOADS[LOADS.len() - 1] / plan.max_load * (smallest + plan.wire_cap) - smallest
}

/// What a repair did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Report {
    /// Nets split, and inverters added.
    pub nets: usize,
    pub inverters: usize,
    /// Most inverters between a driver and one of its sinks.
    pub depth: usize,
    /// Largest load on a net driven by a cell or a flip-flop, before and
    /// after (F, by the plan's load model).
    pub max_load_before: f64,
    pub max_load_after: f64,
}

/// Load of every net by the plan's model: input pins plus wire per
/// connection, flip-flop D pins plus wire, and output ports.
pub fn loads(n: &Netlist, caps: &PinCaps, plan: &Plan) -> Vec<f64> {
    let mut load = vec![0.0; n.comb.n_nets];
    for inst in &n.comb.insts {
        for (p, &net) in inst.ins.iter().enumerate() {
            load[net] += caps.pin(inst.kind, p) + plan.wire_cap;
        }
    }
    for f in &n.flops {
        load[f.d] += caps.dff_d + plan.wire_cap;
    }
    for &b in n.outputs.iter().flat_map(|(_, b)| b) {
        load[b] += plan.output_load;
    }
    load
}

/// Nets driven by a cell or a flip-flop (not module inputs or ties).
fn driven(n: &Netlist) -> Vec<bool> {
    let mut d = vec![false; n.comb.n_nets];
    for &o in n.comb.insts.iter().flat_map(|i| &i.outs) {
        d[o] = true;
    }
    for f in &n.flops {
        d[f.q] = true;
    }
    d
}

fn max_driven(load: &[f64], driven: &[bool]) -> f64 {
    load.iter().zip(driven).filter(|(_, &d)| d).map(|(&l, _)| l).fold(0.0, f64::max)
}

#[derive(Clone, Copy, Debug)]
enum Sink {
    /// Input `pin` of instance `inst`.
    Pin(usize, usize),
    /// A flip-flop's D.
    Flop(usize),
}

#[derive(Clone, Copy, Debug)]
enum Item {
    Sink(Sink),
    /// The input of the tree's inverter with this index.
    Inv(usize),
}

/// Split `level` (items with their loads) into consecutive groups of at
/// most `max`, balanced around total / ⌈total / max⌉. When the level exceeds
/// `max` and `max` is at least four times the largest item, every group has
/// at least two items, so each level of the tree has at most half the items
/// of the one below.
fn partition(level: Vec<(Item, f64)>, max: f64) -> Vec<Vec<(Item, f64)>> {
    let total: f64 = level.iter().map(|x| x.1).sum();
    let target = total / (total / max).ceil().max(1.0);
    let mut groups = Vec::new();
    let (mut cur, mut cur_load) = (Vec::new(), 0.0);
    for (item, l) in level {
        if !cur.is_empty() && (cur_load + l > max || cur_load + 0.5 * l > target) {
            groups.push(std::mem::take(&mut cur));
            cur_load = 0.0;
        }
        cur.push((item, l));
        cur_load += l;
    }
    if !cur.is_empty() {
        groups.push(cur);
    }
    groups
}

/// The inverter tree for net `src`: its inverters as (input net, output net)
/// in topological order (root first), the new net of every moved sink, and
/// the depth.
fn tree(src: usize, sinks: Vec<(Sink, f64)>, fixed: f64, inv_in: f64, max: f64, next_net: &mut usize) -> (Vec<(usize, usize)>, Vec<(Sink, usize)>, usize) {
    // Inverters by creation, leaves first: (input net once known, output net).
    let mut invs: Vec<(usize, usize)> = Vec::new();
    let mut moved = Vec::new();
    let mut new_net = || {
        *next_net += 1;
        *next_net - 1
    };
    let mut level: Vec<(Item, f64)> = sinks.into_iter().map(|(s, l)| (Item::Sink(s), l)).collect();
    // Whether this level's items need the complement of `src`.
    let mut inverted = false;
    let mut depth = 0;
    loop {
        let total: f64 = level.iter().map(|x| x.1).sum();
        // `src` keeps the output ports: they count on it unless a root
        // inverter stands between it and the level.
        let fits = total + if inverted { 0.0 } else { fixed } <= max;
        let groups = if fits {
            let net = if inverted {
                let out = new_net();
                invs.push((src, out));
                depth += 1;
                out
            } else {
                src
            };
            vec![(net, level)]
        } else {
            let groups = partition(level, max);
            depth += 1;
            groups
                .into_iter()
                .map(|g| {
                    let out = new_net();
                    invs.push((usize::MAX, out));
                    (out, g)
                })
                .collect()
        };
        let mut next = Vec::new();
        for (k, (net, group)) in groups.iter().enumerate() {
            for &(item, _) in group {
                match item {
                    Item::Sink(s) => moved.push((s, *net)),
                    Item::Inv(i) => invs[i].0 = *net,
                }
            }
            if !fits {
                // The k-th of this level's inverters drives the group.
                let i = invs.len() - groups.len() + k;
                next.push((Item::Inv(i), inv_in));
            }
        }
        if fits {
            break;
        }
        level = next;
        inverted = !inverted;
    }
    invs.reverse();
    debug_assert!(invs.iter().all(|x| x.0 != usize::MAX));
    (invs, moved, depth)
}

/// Split every net driven by a cell or a flip-flop whose load exceeds
/// `plan.max_load` into an inverter tree. A netlist with no such net is
/// returned unchanged. The logic function is unchanged: every sink sees its
/// driver through an even number of inverters.
pub fn repair(mut n: Netlist, caps: &PinCaps, plan: &Plan) -> (Netlist, Report) {
    let load = loads(&n, caps, plan);
    let drv = driven(&n);
    let before = max_driven(&load, &drv);
    let over: Vec<usize> = (0..n.comb.n_nets).filter(|&x| drv[x] && load[x] > plan.max_load).collect();
    if over.is_empty() {
        return (n, Report { max_load_before: before, max_load_after: before, ..Default::default() });
    }
    let inv_in = caps.pin(CellKind::Inv, 0) + plan.wire_cap;
    let biggest = caps.comb.iter().flatten().copied().chain([caps.dff_d]).fold(0.0, f64::max) + plan.wire_cap;
    assert!(plan.max_load >= 4.0 * biggest.max(inv_in), "fan-out repair needs a load limit of at least four input pins");
    // The sinks of the nets to split, in netlist order.
    let mut slot = vec![usize::MAX; n.comb.n_nets];
    for (k, &x) in over.iter().enumerate() {
        slot[x] = k;
    }
    let mut sinks: Vec<Vec<(Sink, f64)>> = vec![Vec::new(); over.len()];
    let mut fixed = vec![0.0; over.len()];
    for (i, inst) in n.comb.insts.iter().enumerate() {
        for (p, &net) in inst.ins.iter().enumerate() {
            if slot[net] != usize::MAX {
                sinks[slot[net]].push((Sink::Pin(i, p), caps.pin(inst.kind, p) + plan.wire_cap));
            }
        }
    }
    for (f, fl) in n.flops.iter().enumerate() {
        if slot[fl.d] != usize::MAX {
            sinks[slot[fl.d]].push((Sink::Flop(f), caps.dff_d + plan.wire_cap));
        }
    }
    for &b in n.outputs.iter().flat_map(|(_, b)| b) {
        if slot[b] != usize::MAX {
            fixed[slot[b]] += plan.output_load;
        }
    }
    // Each tree goes right after its driver (flip-flop outputs: first).
    let mut driver = vec![usize::MAX; n.comb.n_nets];
    for (i, inst) in n.comb.insts.iter().enumerate() {
        for &o in &inst.outs {
            driver[o] = i;
        }
    }
    let mut after: Vec<Vec<Inst>> = vec![Vec::new(); n.comb.insts.len()];
    let mut front = Vec::new();
    let mut next_net = n.comb.n_nets;
    let mut report = Report { nets: over.len(), max_load_before: before, ..Default::default() };
    for (k, &src) in over.iter().enumerate() {
        let (invs, moved, depth) = tree(src, std::mem::take(&mut sinks[k]), fixed[k], inv_in, plan.max_load, &mut next_net);
        report.inverters += invs.len();
        report.depth = report.depth.max(depth);
        for (s, net) in moved {
            match s {
                Sink::Pin(i, p) => n.comb.insts[i].ins[p] = net,
                Sink::Flop(f) => n.flops[f].d = net,
            }
        }
        let cells = invs.into_iter().map(|(a, y)| Inst { kind: CellKind::Inv, ins: vec![a], outs: vec![y] });
        if driver[src] == usize::MAX { front.extend(cells) } else { after[driver[src]].extend(cells) }
    }
    let old = std::mem::take(&mut n.comb.insts);
    let mut insts = front;
    for (inst, tail) in old.into_iter().zip(after) {
        insts.push(inst);
        insts.extend(tail);
    }
    n.comb.insts = insts;
    n.comb.n_nets = next_net;
    report.max_load_after = max_driven(&loads(&n, caps, plan), &driven(&n));
    (n, report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use semiconductor::timing::GateNet;

    /// A netlist where input net 0 drives one inverter whose output (net 3)
    /// fans out to `k` pins: `k / 2` NAND2s with input 1, then the rest as
    /// flip-flop D pins; one NAND2 output is a module output.
    fn fan(k: usize) -> Netlist {
        let mut insts = vec![Inst { kind: CellKind::Inv, ins: vec![0], outs: vec![3] }];
        let mut n_nets = 4;
        let mut outs = Vec::new();
        for _ in 0..k / 2 {
            insts.push(Inst { kind: CellKind::Nand2, ins: vec![1, 3], outs: vec![n_nets] });
            outs.push(n_nets);
            n_nets += 1;
        }
        let mut flops = Vec::new();
        for j in 0..k - k / 2 {
            // Flip-flop outputs are primary inputs of the logic.
            flops.push(crate::synth::Flop { name: format!("q[{j}]"), d: 3, q: n_nets });
            n_nets += 1;
        }
        let mut inputs = vec![0, 1];
        inputs.extend(flops.iter().map(|f| f.q));
        inputs.extend([n_nets, n_nets + 1]);
        let (zero, one) = (n_nets, n_nets + 1);
        Netlist {
            name: "fan".into(),
            comb: GateNet { n_nets: n_nets + 2, inputs, insts },
            inputs: vec![("a".into(), vec![0]), ("b".into(), vec![1])],
            outputs: vec![("y".into(), vec![outs[0]]), ("z".into(), vec![3])],
            flops,
            zero,
            one,
            clock: Some("clk".into()),
        }
    }

    /// Every net of the original keeps its value (the buffered netlist only
    /// adds nets), and so does every flip-flop's D.
    fn same_function(n: &Netlist, b: &Netlist) {
        for v in 0..4u32 {
            let mut iv = vec![false; n.comb.inputs.len()];
            iv[0] = v & 1 == 1;
            iv[1] = v & 2 == 2;
            let (x, y) = (n.comb.eval(&iv), b.comb.eval(&iv));
            assert_eq!(x[..], y[..n.comb.n_nets], "a net changed value");
            let d = |m: &Netlist, all: &[bool]| m.flops.iter().map(|f| all[f.d]).collect::<Vec<_>>();
            assert_eq!(d(n, &x), d(b, &y), "a flip-flop's D changed polarity");
        }
    }

    fn check(k: usize, plan: Plan) -> (Netlist, Netlist, Report) {
        let caps = PinCaps::model();
        let n = fan(k);
        let (b, r) = repair(n.clone(), &caps, &plan);
        // Topological order: every input is produced before it is read.
        let mut ready = vec![false; b.comb.n_nets];
        for &i in &b.comb.inputs {
            ready[i] = true;
        }
        for inst in &b.comb.insts {
            assert!(inst.ins.iter().all(|&x| ready[x]), "an inverter is placed before its input");
            for &o in &inst.outs {
                ready[o] = true;
            }
        }
        // Every driven net within the limit, and the function unchanged.
        let load = loads(&b, &caps, &plan);
        let drv = driven(&b);
        for x in 0..b.comb.n_nets {
            assert!(!drv[x] || load[x] <= plan.max_load, "net {x}: {:.1} fF", load[x] * 1e15);
        }
        assert!(r.max_load_after <= plan.max_load);
        // Every sink is an even number of inverters from its driver.
        assert_eq!(r.depth % 2, 0);
        same_function(&n, &b);
        (n, b, r)
    }

    #[test]
    fn a_net_within_the_limit_is_untouched() {
        let caps = PinCaps::model();
        let n = fan(20);
        let (b, r) = repair(n.clone(), &caps, &Plan::default());
        assert_eq!((r.nets, r.inverters), (0, 0));
        assert_eq!(format!("{:?}", (&n.comb, &n.flops, &n.outputs)), format!("{:?}", (&b.comb, &b.flops, &b.outputs)));
    }

    #[test]
    fn a_wide_net_splits_into_subnets_of_the_right_polarity() {
        // 120 pins, about 520 fF: three subnets of inverters, each fed by a
        // root inverter, so every sink is two inverters from its driver.
        let (n, b, r) = check(120, Plan::default());
        let before = loads(&n, &PinCaps::model(), &Plan::default())[3];
        assert!(before > 2.0 * MAX_LOAD, "{:.1} fF", before * 1e15);
        assert_eq!((r.nets, r.depth), (1, 2));
        let groups = (before / MAX_LOAD).ceil() as usize;
        assert!(r.inverters == groups + 1 || r.inverters == groups + 2, "{} inverters for {groups} groups", r.inverters);
        // The output port stays on the original net, which now drives the
        // root inverter and the port.
        assert_eq!(b.outputs[1].1, vec![3]);
        let load = loads(&b, &PinCaps::model(), &Plan::default());
        assert!((load[3] - (PinCaps::model().pin(CellKind::Inv, 0) + PLAN_WIRE_CAP + PLAN_OUTPUT_LOAD)).abs() < 1e-20);
    }

    #[test]
    fn a_tighter_limit_builds_deeper_trees_and_keeps_the_function() {
        // A 40 fF limit forces several levels.
        let plan = Plan { max_load: 40e-15, ..Plan::default() };
        let depths: Vec<usize> = [12, 40, 90, 300, 1000, 2000].iter().map(|&k| check(k, plan).2.depth).collect();
        println!("depths {depths:?}");
        assert!(depths.windows(2).all(|w| w[0] <= w[1]));
        assert!(*depths.last().unwrap() >= 4, "{depths:?}");
    }

    #[test]
    fn the_margin_covers_the_projects_wire_band() {
        let caps = PinCaps::model();
        let w = wire_cap_limit(&caps, &Plan::default());
        println!("nets within {:.0} fF stay inside the tables up to {:.3} fF of wire per connection", MAX_LOAD * 1e15, w * 1e15);
        assert!(w > 1.5e-15, "the mini-cpu project's wire band reaches 1.5 fF");
    }
}
