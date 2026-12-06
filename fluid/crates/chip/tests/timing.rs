//! Clocked static timing against the same pipeline simulated transistor by
//! transistor.

use chip::flat::flatten;
use chip::library::{self, Corner};
use chip::rtl::parse;
use chip::sta::{analyse, Constraints};
use chip::synth::synthesize;
use semiconductor::gates::{settle, transient, DeviceModel, Ekv};
use semiconductor::seq::node;

const PIPE: &str = "module pipe(input clk, input [1:0] a, input [1:0] b, output reg [2:0] s);
  reg [1:0] ra, rb;
  always @(posedge clk) begin ra <= a; rb <= b; s <= ra + rb; end
endmodule";

/// Transistor-level: capture ra + rb at an edge `period` after the launch
/// edge. Returns the value in `s` afterwards.
fn captured(period: f64, a: u8, b: u8) -> u8 {
    let m = parse(PIPE).unwrap();
    let n = synthesize(&m).unwrap();
    let (en, ep) = (Ekv::n(), Ekv::p());
    let model = DeviceModel::new(&en, &ep);
    let vdd = model.vdd;
    let f = flatten(&model, &n);
    let slew = 80e-12;
    let full = slew / 0.8;
    let ramp = |t: f64, t50: f64, up: bool| -> f64 {
        let x = ((t - (t50 - 0.5 * full)) / full).clamp(0.0, 1.0);
        vdd * if up { x } else { 1.0 - x }
    };
    // Edges: 0.3 ns (load 0), 1.3 ns (launch a, b), 1.3 ns + period (capture).
    let (e1, e2) = (0.3e-9, 1.3e-9);
    let e3 = e2 + period;
    let clk = move |t: f64| -> f64 {
        if t < e1 + 0.25e-9 {
            ramp(t, e1, true)
        } else if t < e2 - 0.25e-9 {
            ramp(t, e1 + 0.5e-9, false)
        } else if t < e2 + 0.5 * period {
            ramp(t, e2, true)
        } else if t < 0.5 * (e2 + 0.5 * period + e3) {
            ramp(t, e2 + 0.5 * period, false)
        } else {
            ramp(t, e3, true)
        }
    };
    let input_of = |net: usize| -> Option<(u8, usize)> {
        for (name, bits) in &n.inputs {
            if let Some(k) = bits.iter().position(|&b| b == net) {
                return Some((if name == "a" { a } else { b }, k));
            }
        }
        None
    };
    let drive = |node_: usize, t: f64| -> f64 {
        if node_ == 1 {
            return vdd;
        }
        if node_ == f.clock {
            return clk(t);
        }
        if node_ == f.map[n.one] {
            return vdd;
        }
        for net in 0..n.comb.n_nets {
            if f.map[net] == node_ {
                if let Some((v, k)) = input_of(net) {
                    return if (v >> k) & 1 == 1 { ramp(t, 0.8e-9, true) } else { 0.0 };
                }
            }
        }
        0.0
    };
    // Initial state: everything zero, clock low.
    let mut zeros = vec![false; n.comb.inputs.len()];
    zeros[n.comb.inputs.iter().position(|&x| x == n.one).unwrap()] = true;
    let logic = n.comb.eval(&zeros);
    let mut guess = vec![0.0; f.net.n_nodes];
    guess[1] = vdd;
    for net in 0..n.comb.n_nets {
        guess[f.map[net]] = if logic[net] { vdd } else { 0.0 };
    }
    for (fi, nodes) in f.flops.iter().enumerate() {
        let d = logic[n.flops[fi].d];
        let v = |b: bool| if b { vdd } else { 0.0 };
        guess[nodes[node::CLKB]] = vdd;
        guess[nodes[node::M]] = v(d);
        guess[nodes[node::MB]] = v(!d);
        guess[nodes[node::MF]] = v(d);
        guess[nodes[node::S]] = vdd;
        guess[nodes[node::SF]] = vdd;
        guess[nodes[node::Q]] = 0.0;
    }
    let v0 = settle(&f.net, &model, &|i| drive(i, 0.0), &guess);
    let t_end = e3 + 0.6e-9;
    let times: Vec<f64> = (0..=(t_end / 1e-12) as usize).map(|k| k as f64 * 1e-12).collect();
    let w = transient(&f.net, &model, &drive, &times, &v0, &[]);
    let last = w.v.last().unwrap();
    let s = &n.outputs.iter().find(|(name, _)| name == "s").unwrap().1;
    s.iter().enumerate().fold(0u8, |acc, (k, &net)| acc | (((last[f.map[net]] > 0.5 * vdd) as u8) << k))
}

#[test]
fn static_timing_is_safe_and_tight_against_transistors() {
    let lib = library::at(Corner::NOMINAL).unwrap();
    let m = parse(PIPE).unwrap();
    let n = synthesize(&m).unwrap();
    // No wires and no output load: the transistor-level run has neither.
    // Inputs come from upstream flip-flops, a clock-to-Q after the edge
    // (with zero input delay STA rightly reports a 2.8 ps hold violation).
    let c = Constraints { wire_cap: 0.0, output_load: 0.0, input_delay: 100e-12, ..Default::default() };
    let t = analyse(&n, &lib, &c);
    let path: Vec<String> = t.critical.iter().map(|s| format!("{} {} {:.0}", s.cell, s.edge, s.arrival * 1e12)).collect();
    println!("STA min period {:.1} ± {:.1} ps, hold slack {:.1} ps, endpoint {}; path {:?}", t.min_period * 1e12, t.min_period_error * 1e12, t.hold_slack * 1e12, t.endpoint, path);
    assert!(t.hold_slack > 0.0);
    // The worst carry ripple: 00 + 00, then 11 + 01 = 100.
    assert_eq!(captured(1e-9, 3, 1), 4, "captures at a relaxed clock");
    let (mut lo, mut hi) = (0.2 * t.min_period, 1e-9);
    while hi - lo > 2e-12 {
        let mid = 0.5 * (lo + hi);
        if captured(mid, 3, 1) == 4 { hi = mid } else { lo = mid }
    }
    println!("transistor-level shortest period for the carry ripple: {:.1} ps", hi * 1e12);
    // Safe: no pattern fails at the STA period plus its certificate.
    assert!(hi <= t.min_period + t.min_period_error + 2e-12, "STA {:.1} ps is optimistic against {:.1} ps", t.min_period * 1e12, hi * 1e12);
    // And not wildly pessimistic.
    assert!(hi >= 0.7 * t.min_period, "STA {:.1} ps vs transistor {:.1} ps", t.min_period * 1e12, hi * 1e12);
}

/// The add8 control design of `projects/mini-cpu/external/` keeps every
/// lookup inside the tables. With OpenSTA's slew convention, chip::sta gives
/// the minimum period OpenSTA 2.5.0 reports for the same netlist, Liberty and
/// constraints (984.4 ps, printed to 0.1 ps; `external/results/timing.csv`).
/// If the cells change, rerun `external/run.py` and update the number.
#[test]
fn worst_slew_matches_opensta_inside_the_tables() {
    let lib = library::at(Corner::NOMINAL).unwrap();
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../projects/mini-cpu/external/add8.v");
    let n = synthesize(&parse(&std::fs::read_to_string(path).unwrap()).unwrap()).unwrap();
    let c = Constraints { period: 2.5e-9, input_delay: 100e-12, wire_cap: 1e-15, ..Default::default() };
    let latest = analyse(&n, &lib, &c).min_period;
    let worst = analyse(&n, &lib, &Constraints { worst_slew: true, ..c }).min_period;
    println!("add8: latest-arrival slew {:.2} ps, worst slew {:.2} ps, OpenSTA 984.4 ps", latest * 1e12, worst * 1e12);
    assert!((worst - 984.4e-12).abs() < 0.1e-12, "worst-slew period {:.2} ps vs OpenSTA 984.4 ps", worst * 1e12);
    assert!(worst >= latest);
}

/// A lookup beyond the tables is counted, and the flow refuses the design;
/// fan-out repair splits the net, and the same design is then accepted.
/// mini8 stays inside the tables without repair.
#[test]
fn lookups_outside_the_tables_are_counted_and_refused() {
    let lib = library::at(Corner::NOMINAL).unwrap();
    let c = Constraints { period: 2.5e-9, input_delay: 100e-12, wire_cap: 1e-15, ..Default::default() };
    // One inverter drives 80 flip-flops: about 430 fF, beyond the 250 fF axis.
    let m = parse("module fan(input clk, input a, output reg [79:0] y);\n  always @(posedge clk) y <= {80{~a}};\nendmodule").unwrap();
    let fan = chip::synth::synthesize_unbuffered(&m).unwrap();
    let t = analyse(&fan, &lib, &c);
    println!("fan-out of 80: {}", t.outside_report().unwrap_or_default());
    assert_eq!(t.outside[0].load_nets.len(), 1);
    assert!(t.outside[0].load > 0 && t.outside[0].max_load > 250e-15);
    let err = chip::corners::exact(&fan, &c, &vec![0.0; fan.comb.n_nets], Corner::NOMINAL).unwrap_err();
    assert!(err.contains("outside the characterised cell tables"), "{err}");
    // Repaired: three subnets under a root inverter, the same function, and
    // every lookup inside the tables.
    let fixed = synthesize(&m).unwrap();
    assert_eq!(fixed.cells()["INV"], fan.cells()["INV"] + 4, "{:?}", fixed.cells());
    // 81 input and state bits: sampled.
    let eq = chip::equiv::check(&m, &fixed, 2000).unwrap();
    assert!(eq.mismatch.is_none(), "{}", eq.mismatch.unwrap());
    let t = analyse(&fixed, &lib, &c);
    assert_eq!(t.lookups_outside(), 0, "{}", t.outside_report().unwrap_or_default());
    assert!(t.outside[0].max_load <= chip::buffer::MAX_LOAD);
    chip::corners::exact(&fixed, &c, &vec![0.0; fixed.comb.n_nets], Corner::NOMINAL).unwrap();
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../projects/mini-cpu/mini8.v");
    let mini8 = synthesize(&parse(&std::fs::read_to_string(path).unwrap()).unwrap()).unwrap();
    let t = analyse(&mini8, &lib, &c);
    assert_eq!(t.lookups_outside(), 0, "{}", t.outside_report().unwrap_or_default());
}
