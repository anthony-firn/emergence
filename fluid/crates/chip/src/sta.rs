//! Clocked static timing analysis.
//!
//! Paths start at the flip-flops (clock-to-Q) and the primary inputs (an
//! input delay after the clock edge) and end at the flip-flops (setup and
//! hold) and the primary outputs (an output delay before the next edge).
//! Rise and fall are carried separately at every net, through each cell's
//! unateness: INV, NAND2 and NOR2 invert, the full adder's carry is
//! positive-unate, XOR2 and the sum are non-unate (both input edges reach
//! both output edges). Delays and slews come from the NLDM tables at each
//! stage's own input slew and load, late for setup and early for hold.
//!
//! Where several arcs reach a net, the late slew is by default the slew of
//! the latest arrival. `Constraints::worst_slew` carries the slowest slew of
//! any arc instead, as OpenSTA and other graph-based tools do: conservative,
//! whereas the default can miss an earlier arrival whose slower edge arrives
//! later at the next stage (`analysis/external-checks.md` §3).
//!
//! The certificate on the critical path adds, stage by stage from the
//! flip-flop's clock-to-Q, the table's held-out interpolation error times
//! its delay (`semiconductor::timing`). It is a sampled estimate of the
//! interpolation error, not a bound: it is the worst error at a few
//! held-out points, and a denser sample finds errors slightly above it
//! (`examples/audit_tables.rs`). It covers interpolation of the
//! characterisation, not the lumped capacitance model or wires, which are
//! assumptions.
//!
//! Outside the characterised box (input slew × load) a table clamps to its
//! edge. The delay there is no longer an interpolation of characterised
//! points, and the certificate says nothing about it. Every such lookup is
//! counted in `Timing::outside`, per kind of arc and per axis, and so is a
//! non-finite slew or load; `chip::corners` refuses a design that has any.

use semiconductor::gates::CellKind;
use semiconductor::timing::TimingTable;

use crate::library::CellLib;
use crate::synth::Netlist;

/// Edges: 0 = rise, 1 = fall.
const RISE: usize = 0;
const FALL: usize = 1;

#[derive(Clone, Copy, Debug)]
pub struct Constraints {
    /// Clock period (s).
    pub period: f64,
    /// Clock slew at the flip-flops (s).
    pub clock_slew: f64,
    /// Slew of the primary inputs (s).
    pub input_slew: f64,
    /// Primary inputs arrive this long after the clock edge (s).
    pub input_delay: f64,
    /// Primary outputs are needed this long before the next edge (s).
    pub output_delay: f64,
    /// Capacitance on each primary output (F).
    pub output_load: f64,
    /// Wire capacitance per fan-out connection (F).
    pub wire_cap: f64,
    /// Setup paths carry the slowest slew of any arc into a net, not the
    /// latest arrival's.
    pub worst_slew: bool,
}

impl Default for Constraints {
    fn default() -> Self {
        Constraints {
            period: 2e-9,
            clock_slew: 80e-12,
            input_slew: 80e-12,
            input_delay: 0.0,
            output_delay: 0.0,
            output_load: 5e-15,
            wire_cap: 0.5e-15,
            worst_slew: false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Stage {
    pub cell: &'static str,
    pub net: usize,
    pub edge: &'static str,
    pub arrival: f64,
}

/// Table lookups of one kind of arc that fell outside the table's
/// characterised box, where it clamps to the edge. Beyond the largest load
/// or slew that makes setup optimistic, below the smallest it makes hold
/// optimistic. A non-finite slew or load (from a failed table entry
/// upstream) counts as outside, since the arc would otherwise drop out of
/// the analysis unseen. Lookups for a net nothing reads are left out: they
/// reach no check.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Outside {
    /// Lookups whose load is off the load axis, and the nets they drive.
    pub load: usize,
    pub load_nets: Vec<usize>,
    /// Lookups whose input slew is off the slew axis, and the nets that
    /// carry the slew (none for the clock).
    pub slew: usize,
    pub slew_nets: Vec<usize>,
    /// Largest load (F) and input slew (s) looked up, inside or out.
    pub max_load: f64,
    pub max_slew: f64,
    /// The tables' load and slew axes (first and last point).
    pub load_axis: [f64; 2],
    pub slew_axis: [f64; 2],
}

impl Outside {
    fn note(&mut self, tab: &TimingTable, slew: f64, load: f64, from: Option<usize>, to: usize) {
        let (s, l) = (&tab.slew, &tab.load);
        self.load_axis = [l[0], l[l.len() - 1]];
        self.slew_axis = [s[0], s[s.len() - 1]];
        self.max_load = self.max_load.max(load);
        self.max_slew = self.max_slew.max(slew);
        // NaN fails both comparisons, so it is outside.
        let off = |x: f64, a: [f64; 2]| !(x >= a[0] * (1.0 - 1e-9) && x <= a[1] * (1.0 + 1e-9));
        if off(load, self.load_axis) {
            self.load += 1;
            self.load_nets.push(to);
        }
        if off(slew, self.slew_axis) {
            self.slew += 1;
            self.slew_nets.extend(from);
        }
    }

    fn finish(&mut self) {
        for v in [&mut self.load_nets, &mut self.slew_nets] {
            v.sort_unstable();
            v.dedup();
        }
    }

    /// Lookups outside the table on either axis (one off on both counts twice).
    pub fn count(&self) -> usize {
        self.load + self.slew
    }

    /// One line, e.g. `load 216 lookups from 35 nets (largest 186 fF,
    /// table 1–12 fF); slew 0 (largest 125.5 ps, table 15–350 ps)`.
    pub fn describe(&self) -> String {
        let num = |x: f64| format!("{x:.1}").trim_end_matches(".0").to_string();
        let axis = |n: usize, nets: usize, max: f64, a: [f64; 2], unit: &str, scale: f64| {
            let range = format!("largest {} {unit}, table {}–{} {unit}", num(max * scale), num(a[0] * scale), num(a[1] * scale));
            match (n, nets) {
                (0, _) => format!("0 ({range})"),
                (_, 0) => format!("{n} lookups ({range})"),
                _ => format!("{n} lookups from {nets} nets ({range})"),
            }
        };
        format!(
            "load {}; slew {}",
            axis(self.load, self.load_nets.len(), self.max_load, self.load_axis, "fF", 1e15),
            axis(self.slew, self.slew_nets.len(), self.max_slew, self.slew_axis, "ps", 1e12)
        )
    }
}

#[derive(Clone, Debug)]
pub struct Timing {
    /// Shortest clock period every setup and output check allows (s).
    pub min_period: f64,
    /// Held-out estimate of the interpolation error of `min_period` (s): a
    /// sampled estimate, not a bound.
    pub min_period_error: f64,
    /// Worst setup / output slack at the given period (s); negative fails.
    pub setup_slack: f64,
    /// Worst hold slack (s); negative fails at any clock frequency.
    pub hold_slack: f64,
    /// The critical path, launch to capture.
    pub critical: Vec<Stage>,
    pub endpoint: String,
    /// Load on every net (F).
    pub loads: Vec<f64>,
    /// Lookups outside the characterised tables: [cell arcs, flip-flop
    /// clock-to-Q].
    pub outside: [Outside; 2],
}

impl Timing {
    /// Lookups outside the tables, over every arc and both axes.
    pub fn lookups_outside(&self) -> usize {
        self.outside.iter().map(Outside::count).sum()
    }

    /// `None` if every lookup was inside the tables; otherwise what left them.
    pub fn outside_report(&self) -> Option<String> {
        (self.lookups_outside() > 0).then(|| format!("cell arcs: {}. Clock-to-Q: {}", self.outside[0].describe(), self.outside[1].describe()))
    }
}

#[derive(Clone, Copy)]
struct Arr {
    late: [f64; 2],
    early: [f64; 2],
    slew_late: [f64; 2],
    slew_early: [f64; 2],
    /// accumulated certificate along the late path, per edge
    cert: [f64; 2],
    /// (driving instance, input pin, input edge) of the late arrival
    from: [Option<(usize, usize, usize)>; 2],
}

const NONE: Arr = Arr {
    late: [f64::NEG_INFINITY; 2],
    early: [f64::INFINITY; 2],
    slew_late: [0.0; 2],
    slew_early: [0.0; 2],
    cert: [0.0; 2],
    from: [None; 2],
};

/// Input edges that can cause output edge `out` through pin `pin`.
fn sources(kind: CellKind, o: usize, out: usize) -> &'static [usize] {
    match (kind, o) {
        (CellKind::Inv | CellKind::Nand2 | CellKind::Nor2, _) => {
            if out == RISE { &[FALL] } else { &[RISE] }
        }
        (CellKind::FullAdder, 1) => {
            if out == RISE { &[RISE] } else { &[FALL] }
        }
        _ => &[RISE, FALL],
    }
}

/// Net loads: the input pins each net drives, plus wire and output loads.
pub fn loads(n: &Netlist, lib: &CellLib, c: &Constraints) -> Vec<f64> {
    let mut load = vec![0.0; n.comb.n_nets];
    for inst in &n.comb.insts {
        let ct = lib.comb.cell(inst.kind);
        for (p, &net) in inst.ins.iter().enumerate() {
            load[net] += ct.c_in[p] + c.wire_cap;
        }
    }
    for f in &n.flops {
        load[f.d] += lib.dff.c_d + c.wire_cap;
    }
    for (_, bits) in &n.outputs {
        for &b in bits {
            load[b] += c.output_load;
        }
    }
    load
}

pub fn analyse(n: &Netlist, lib: &CellLib, c: &Constraints) -> Timing {
    let load = loads(n, lib, c);
    // Nets something reads: a cell, a flip-flop or an output.
    let mut read = vec![false; n.comb.n_nets];
    for inst in &n.comb.insts {
        for &i in &inst.ins {
            read[i] = true;
        }
    }
    for f in &n.flops {
        read[f.d] = true;
    }
    for &b in n.outputs.iter().flat_map(|(_, b)| b) {
        read[b] = true;
    }
    let (mut cells, mut clk_q) = (Outside::default(), Outside::default());
    let mut arr = vec![NONE; n.comb.n_nets];
    let launch = |a: &mut Arr, t: [f64; 2], s: [f64; 2]| {
        a.late = t;
        a.early = t;
        a.slew_late = s;
        a.slew_early = s;
    };
    for (_, bits) in &n.inputs {
        for &b in bits {
            launch(&mut arr[b], [c.input_delay; 2], [c.input_slew; 2]);
        }
    }
    let ff = &lib.dff;
    for f in &n.flops {
        if read[f.q] {
            for tab in [&ff.clk_q_rise, &ff.clk_q_fall] {
                clk_q.note(tab, c.clock_slew, load[f.q], None, f.q);
            }
        }
        let (dr, sr) = ff.clk_q_rise.interp(c.clock_slew, load[f.q]);
        let (df, sf) = ff.clk_q_fall.interp(c.clock_slew, load[f.q]);
        launch(&mut arr[f.q], [dr, df], [sr, sf]);
        arr[f.q].cert = [ff.clk_q_rise.cert_error * dr, ff.clk_q_fall.cert_error * df];
    }
    // Tie nets never switch: they stay at NONE.
    for (ii, inst) in n.comb.insts.iter().enumerate() {
        let ct = lib.comb.cell(inst.kind);
        for (o, &out) in inst.outs.iter().enumerate() {
            let mut a = NONE;
            for edge in [RISE, FALL] {
                for (p, &inp) in inst.ins.iter().enumerate() {
                    let pin = &ct.outs[o][p];
                    let tab: &TimingTable = if edge == RISE { &pin.rise } else { &pin.fall };
                    for &ie in sources(inst.kind, o, edge) {
                        let src = &arr[inp];
                        if src.late[ie].is_finite() {
                            if read[out] {
                                cells.note(tab, src.slew_late[ie], load[out], Some(inp), out);
                            }
                            let (d, s) = tab.interp(src.slew_late[ie], load[out]);
                            let t = src.late[ie] + d;
                            if c.worst_slew {
                                a.slew_late[edge] = a.slew_late[edge].max(s);
                            }
                            if t > a.late[edge] {
                                a.late[edge] = t;
                                if !c.worst_slew {
                                    a.slew_late[edge] = s;
                                }
                                a.cert[edge] = src.cert[ie] + tab.cert_error * d;
                                a.from[edge] = Some((ii, p, ie));
                            }
                        }
                        if src.early[ie].is_finite() {
                            if read[out] {
                                cells.note(tab, src.slew_early[ie], load[out], Some(inp), out);
                            }
                            let (d, s) = tab.interp(src.slew_early[ie], load[out]);
                            let t = src.early[ie] + d;
                            if t < a.early[edge] {
                                a.early[edge] = t;
                                a.slew_early[edge] = s;
                            }
                        }
                    }
                }
            }
            arr[out] = a;
        }
    }
    // Endpoints.
    let mut need = f64::NEG_INFINITY; // shortest period the worst endpoint allows
    let mut need_cert = 0.0;
    let mut worst: Option<(usize, usize, String)> = None;
    let mut hold_slack = f64::INFINITY;
    for f in &n.flops {
        let a = &arr[f.d];
        for (edge, setup, hold) in [(RISE, ff.setup_rise, ff.hold_rise), (FALL, ff.setup_fall, ff.hold_fall)] {
            if a.late[edge].is_finite() && a.late[edge] + setup > need {
                need = a.late[edge] + setup;
                need_cert = a.cert[edge];
                worst = Some((f.d, edge, format!("{} (setup)", f.name)));
            }
            if a.early[edge].is_finite() {
                hold_slack = hold_slack.min(a.early[edge] - hold);
            }
        }
    }
    for (name, bits) in &n.outputs {
        for (k, &b) in bits.iter().enumerate() {
            for edge in [RISE, FALL] {
                let a = &arr[b];
                if a.late[edge].is_finite() && a.late[edge] + c.output_delay > need {
                    need = a.late[edge] + c.output_delay;
                    need_cert = a.cert[edge];
                    worst = Some((b, edge, format!("{name}[{k}] (output)")));
                }
            }
        }
    }
    // Walk the critical path back to its launch.
    let mut critical = Vec::new();
    let mut endpoint = String::new();
    if let Some((mut net, mut edge, ep)) = worst.clone() {
        endpoint = ep;
        loop {
            let a = &arr[net];
            match a.from[edge] {
                Some((ii, p, ie)) => {
                    let inst = &n.comb.insts[ii];
                    critical.push(Stage { cell: inst.kind.name(), net, edge: if edge == RISE { "rise" } else { "fall" }, arrival: a.late[edge] });
                    net = inst.ins[p];
                    edge = ie;
                }
                None => {
                    let what = if n.flops.iter().any(|f| f.q == net) { "DFF clk→Q" } else { "input" };
                    critical.push(Stage { cell: what, net, edge: if edge == RISE { "rise" } else { "fall" }, arrival: a.late[edge] });
                    break;
                }
            }
        }
        critical.reverse();
    }
    let min_period = if need.is_finite() { need } else { 0.0 };
    cells.finish();
    clk_q.finish();
    Timing {
        min_period,
        min_period_error: need_cert,
        setup_slack: c.period - min_period,
        hold_slack,
        critical,
        endpoint,
        loads: load,
        outside: [cells, clk_q],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_nan_slew_or_load_counts_as_outside() {
        let tab = TimingTable {
            slew: vec![15e-12, 2e-9],
            load: vec![1e-15, 250e-15],
            delay: vec![vec![1e-11; 2]; 2],
            out_slew: vec![vec![1e-11; 2]; 2],
            cert_error: 0.0,
            cert_slew: 0.0,
        };
        let mut o = Outside::default();
        o.note(&tab, 100e-12, 10e-15, Some(0), 1);
        assert_eq!(o.count(), 0);
        o.note(&tab, f64::NAN, 10e-15, Some(2), 3);
        o.note(&tab, 100e-12, f64::NAN, Some(4), 5);
        o.finish();
        assert_eq!((o.slew, o.slew_nets.clone(), o.load, o.load_nets.clone()), (1, vec![2], 1, vec![5]));
    }
}
