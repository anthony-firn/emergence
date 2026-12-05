//! Measurement harness for CI (analysis/chip_perf.md): run a design through
//! the flow and print one JSON object.
//!
//! `cargo run -p chip --release --example perf -- design.v MHz MODE`, MODE:
//!
//! * `all`: quality of results (QoR) at three corners and the wall time of
//!   each stage. `FLUID_CACHE` must name an empty directory, so the cell
//!   libraries are characterised here, not read from a cache.
//! * `flow`: every stage but characterisation, at the nominal corner, with
//!   the library read from `FLUID_CACHE` (an `all` run fills it).
//! * `cell:KIND`: characterise one cell at the nominal corner with
//!   `chip::library`'s own per-cell functions, the ones `library::at` builds
//!   the library from, and print a checksum of every number in it.
//! * `cells`: the library's cells (`CellKind::ALL` and `DFF`).
//!
//! `all` also prints the cells and the checksums of the nominal library it
//! built, so CI can check that `cell:` builds what the library builds.
//!
//! Commits from before `chip::library` had per-cell functions are built,
//! when the default build fails, with that era's recipe frozen here:
//! `--cfg perf_legacy_v1` for the wider-table library (flip-flop
//! certificates, `Timing::outside`), else `--cfg perf_legacy_v0` for the one
//! before it. The checksums check the recipe against each commit's library.
//!
//! QoR is deterministic: the same source gives the same bits, so CI compares
//! it exactly with a checked-in baseline. CI gates tool performance on the
//! instructions callgrind counts in each `perf_stage_*` function (zeroed on
//! entry, dumped on exit), which is why they are never inlined and keep
//! unmangled names. Characterisation is most of the work, so CI counts it one
//! cell per process, in parallel, through the `cell:` mode.
#![allow(unexpected_cfgs)] // perf_legacy_v0, perf_legacy_v1
use std::collections::BTreeMap;
use std::sync::Arc;
use std::time::Instant;

use chip::equiv::{self, netlist_step, Equivalence, Interp};
use chip::library::{self, CellLib, Corner};
use chip::power::{self, Power};
use chip::rtl::{self, Dir, Module};
use chip::sta::{self, Constraints, Timing};
use chip::synth::{self, Netlist};
use semiconductor::gates::{CellKind, CellTiming};
use semiconductor::seq::FlopTiming;
use serde_json::{json, Map, Value};

/// Supply × temperature corners: the low and high ends of the grid
/// `chip::corners` characterises, and nominal.
const CORNERS: [(&str, Corner); 3] = [
    ("v108_t425", Corner { vdd: 1.08, temp: 425.0 }),
    ("v120_t300", Corner::NOMINAL),
    ("v132_t250", Corner { vdd: 1.32, temp: 250.0 }),
];
const EQUIV_SAMPLES: u64 = 20_000;
const SIM_CYCLES: usize = 120;
const ACTIVITY: f64 = 0.25;
const ACTIVITY_CYCLES: usize = 4000;

#[no_mangle]
#[inline(never)]
fn perf_stage_parse(src: &str) -> Module {
    rtl::parse(src).unwrap_or_else(|e| panic!("{e}"))
}

#[no_mangle]
#[inline(never)]
fn perf_stage_synth(m: &Module) -> Netlist {
    synth::synthesize(m).unwrap_or_else(|e| panic!("{e}"))
}

#[no_mangle]
#[inline(never)]
fn perf_stage_equiv(m: &Module, n: &Netlist) -> Equivalence {
    equiv::check(m, n, EQUIV_SAMPLES).unwrap_or_else(|e| panic!("{e}"))
}

/// RTL and gate netlist in lockstep from the all-zero state, `rst` high in
/// the first cycle and other inputs random. Returns the cycles that agreed
/// and an FNV-1a hash of the outputs, cycle by cycle.
#[no_mangle]
#[inline(never)]
fn perf_stage_simulate(m: &Module, n: &Netlist) -> (usize, u64) {
    let inputs: Vec<(String, usize)> =
        m.ports.iter().filter(|p| p.dir == Dir::Input && Some(&p.name) != m.clock.as_ref()).map(|p| (p.name.clone(), p.width)).collect();
    let mut state: BTreeMap<String, u128> = m.regs.iter().map(|r| (r.clone(), 0)).collect();
    let mut gstate = state.clone();
    let mut rng = 0x9E37_79B9_7F4A_7C15u64;
    let mut hash = 0xcbf2_9ce4_8422_2325u64;
    for cycle in 0..SIM_CYCLES {
        let mut drive = BTreeMap::new();
        for (name, w) in &inputs {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            let v = if name == "rst" { (cycle == 0) as u128 } else { rng as u128 & ((1u128 << w) - 1) };
            drive.insert(name.clone(), v);
        }
        let (outs, next) = Interp::new(m, state.iter().chain(&drive).map(|(k, v)| (k.clone(), *v)).collect()).step().unwrap();
        let (gouts, gnext) = netlist_step(n, m, &gstate.iter().chain(&drive).map(|(k, v)| (k.clone(), *v)).collect());
        if outs != gouts || next != gnext {
            return (cycle, hash);
        }
        for (name, v) in &outs {
            for b in name.bytes().chain(v.to_le_bytes()) {
                hash = (hash ^ b as u64).wrapping_mul(0x100_0000_01b3);
            }
        }
        (state, gstate) = (next, gnext);
    }
    (SIM_CYCLES, hash)
}

#[no_mangle]
#[inline(never)]
fn perf_stage_activity(n: &Netlist) -> Vec<f64> {
    power::activity(n, ACTIVITY, ACTIVITY_CYCLES, 1)
}

#[no_mangle]
#[inline(never)]
fn perf_stage_characterise(corner: Corner) -> Arc<CellLib> {
    library::at(corner).unwrap_or_else(|e| panic!("{e}"))
}

/// The cells `chip::library::at` characterises: the combinational kinds and
/// the flip-flop.
fn library_cells() -> Vec<&'static str> {
    CellKind::ALL.iter().map(|k| k.name()).chain(["DFF"]).collect()
}

fn kind_of(name: &str) -> CellKind {
    *CellKind::ALL.iter().find(|k| k.name() == name).unwrap_or_else(|| panic!("no cell {name}"))
}

/// A characterised cell, as the library holds it.
enum Built {
    Comb(CellTiming),
    Dff(FlopTiming),
}

/// The sum of every number in a characterised cell, per field path (array
/// indices dropped): tables, axes, certificates, energies, whatever the
/// library stores, so any change in what is built shows.
fn checksum(cell: &Built) -> Value {
    fn walk(v: &Value, path: &str, out: &mut BTreeMap<String, f64>) {
        match v {
            Value::Number(n) => *out.entry(path.into()).or_default() += n.as_f64().unwrap_or(0.0),
            Value::Bool(b) => *out.entry(path.into()).or_default() += f64::from(u8::from(*b)),
            Value::Array(a) => a.iter().for_each(|x| walk(x, path, out)),
            Value::Object(o) => o.iter().for_each(|(k, x)| walk(x, &if path.is_empty() { k.clone() } else { format!("{path}.{k}") }, out)),
            _ => {}
        }
    }
    let v = match cell {
        Built::Comb(ct) => serde_json::to_value(ct),
        Built::Dff(ff) => serde_json::to_value(ff),
    }
    .unwrap();
    let mut sums = BTreeMap::new();
    walk(&v, "", &mut sums);
    json!(sums)
}

/// One cell of the library at `corner`, built by the library's own per-cell
/// functions.
#[cfg(not(any(perf_legacy_v0, perf_legacy_v1)))]
#[no_mangle]
#[inline(never)]
fn perf_stage_characterise_cell(kind: &str, corner: Corner) -> Built {
    library::with_model(corner, |model| {
        if kind == "DFF" { Built::Dff(library::characterise_dff(model)) } else { Built::Comb(library::characterise_cell(model, kind_of(kind))) }
    })
    .unwrap_or_else(|e| panic!("{e}"))
}

/// The same for commits from before `chip::library` had per-cell functions:
/// the recipe `library::at` used then, frozen (v1 also certifies the
/// flip-flop).
#[cfg(any(perf_legacy_v0, perf_legacy_v1))]
#[no_mangle]
#[inline(never)]
fn perf_stage_characterise_cell(kind: &str, corner: Corner) -> Built {
    use chip::library::{CLOCK_SLEWS, HELD, LOADS, SLEWS};
    use semiconductor::gates::{self as cells, DeviceModel, Ekv};
    let n = Ekv::n().at(corner.temp, corner.vdd).unwrap();
    let p = Ekv::p().at(corner.temp, corner.vdd).unwrap();
    let mut model = DeviceModel::new(&n, &p);
    model.vdd = corner.vdd;
    if kind == "DFF" {
        #[allow(unused_mut)]
        let mut dff = semiconductor::seq::characterise(&model, &CLOCK_SLEWS, &LOADS);
        #[cfg(perf_legacy_v1)]
        semiconductor::seq::set_certificates(&model, &mut dff, &chip::library::CLOCK_HELD);
        return Built::Dff(dff);
    }
    let mut ct = cells::characterise(&model, kind_of(kind), &SLEWS, &LOADS);
    cells::set_certificates(&model, &mut ct, &HELD);
    Built::Comb(ct)
}

#[no_mangle]
#[inline(never)]
fn perf_stage_sta(n: &Netlist, lib: &CellLib, c: &Constraints) -> Timing {
    sta::analyse(n, lib, c)
}

#[no_mangle]
#[inline(never)]
fn perf_stage_power(n: &Netlist, lib: &CellLib, c: &Constraints, a: &[f64]) -> Power {
    power::analyse(n, lib, c, a)
}

/// Cells on the longest register-to-register or port-to-port path.
fn logic_depth(n: &Netlist) -> usize {
    let mut depth = vec![0usize; n.comb.n_nets];
    for inst in &n.comb.insts {
        let d = 1 + inst.ins.iter().map(|&i| depth[i]).max().unwrap_or(0);
        for &o in &inst.outs {
            depth[o] = d;
        }
    }
    let ends = n.flops.iter().map(|f| f.d).chain(n.outputs.iter().flat_map(|(_, b)| b.iter().copied()));
    ends.map(|e| depth[e]).max().unwrap_or(0)
}

/// Where timing left the characterised tables, as `chip::sta` counts it
/// (`Timing::outside`): nets whose load is off a table's load axis, lookups
/// off either axis, and the largest load (fF) and input slew (ps) looked up.
/// `sta::analyse` and `power::analyse` clamp such lookups to the table's
/// edge by design and carry on (`chip::corners` refuses them), so this is the
/// number to watch beside the critical path.
#[cfg(not(perf_legacy_v0))]
fn table_range(_n: &Netlist, _lib: &CellLib, t: &Timing) -> Vec<(&'static str, Value)> {
    let nets: std::collections::BTreeSet<usize> = t.outside.iter().flat_map(|o| o.load_nets.iter().copied()).collect();
    vec![
        ("over_table", json!(nets.len())),
        ("outside_lookups", json!(t.lookups_outside())),
        ("max_load_ff", json!(t.loads.iter().copied().fold(0.0, f64::max) * 1e15)),
        ("max_slew_ps", json!(t.outside.iter().map(|o| o.max_slew).fold(0.0, f64::max) * 1e12)),
    ]
}

/// The same before `chip::sta` counted lookups: nets loaded past the load
/// axis of the table of the cell (or flip-flop) driving them.
#[cfg(perf_legacy_v0)]
fn table_range(n: &Netlist, lib: &CellLib, t: &Timing) -> Vec<(&'static str, Value)> {
    let edge = |axis: &[f64]| axis.last().copied().unwrap_or(f64::INFINITY);
    let mut over = 0;
    for inst in &n.comb.insts {
        let ct = lib.comb.cell(inst.kind);
        for (o, &net) in inst.outs.iter().enumerate() {
            over += (t.loads[net] > edge(&ct.outs[o][0].rise.load)) as usize;
        }
    }
    over += n.flops.iter().filter(|f| t.loads[f.q] > edge(&lib.dff.clk_q_rise.load)).count();
    vec![("over_table", json!(over)), ("max_load_ff", json!(t.loads.iter().copied().fold(0.0, f64::max) * 1e15))]
}

fn timed<T>(seconds: &mut Map<String, Value>, stage: &str, f: impl FnOnce() -> T) -> T {
    let t0 = Instant::now();
    let r = f();
    seconds.insert(stage.into(), json!(t0.elapsed().as_secs_f64()));
    r
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (Some(path), Some(mhz), Some(mode)) = (args.first(), args.get(1), args.get(2)) else {
        panic!("usage: perf design.v MHz all|flow|cell:KIND|cells")
    };
    if mode == "cells" {
        println!("{}", json!({ "cells": library_cells() }));
        return;
    }
    let mhz: f64 = mhz.parse().expect("MHz");
    let cache = std::env::var_os("FLUID_CACHE").expect("set FLUID_CACHE");
    let cached = std::fs::read_dir(&cache).map(|mut d| d.next().is_some()).unwrap_or(false);
    if let Some(kind) = mode.strip_prefix("cell:") {
        let t0 = Instant::now();
        let built = perf_stage_characterise_cell(kind, Corner::NOMINAL);
        let seconds = t0.elapsed().as_secs_f64();
        println!("{}", json!({ "cell": kind, "checksum": checksum(&built), "seconds": seconds }));
        return;
    }
    let corners = match mode.as_str() {
        "all" if !cached => &CORNERS[..],
        "flow" if cached => &CORNERS[1..2],
        "all" => panic!("FLUID_CACHE {cache:?} is not empty: libraries would be read, not characterised"),
        "flow" => panic!("FLUID_CACHE {cache:?} is empty: run `all` with it first"),
        _ => panic!("mode must be all, flow, cell:KIND or cells, not `{mode}`"),
    };
    let src = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut s = Map::new();
    let mut q = Map::new();

    let m = timed(&mut s, "parse", || perf_stage_parse(&src));
    let n = timed(&mut s, "synth", || perf_stage_synth(&m));
    let cells = n.cells();
    for kind in library_cells() {
        q.insert(format!("cells.{kind}"), json!(cells.get(kind).copied().unwrap_or(0)));
    }
    q.insert("cells.total".into(), json!(cells.values().sum::<usize>()));
    q.insert("flip_flops".into(), json!(n.flops.len()));
    q.insert("transistors".into(), json!(n.transistors()));
    q.insert("nets".into(), json!(n.comb.n_nets));
    q.insert("logic_depth".into(), json!(logic_depth(&n)));

    let eq = timed(&mut s, "equiv", || perf_stage_equiv(&m, &n));
    q.insert("equiv.points".into(), json!(eq.points));
    q.insert("equiv.exhaustive".into(), json!(eq.exhaustive));
    q.insert("equiv.ok".into(), json!(eq.mismatch.is_none()));

    let (agreed, trace) = timed(&mut s, "simulate", || perf_stage_simulate(&m, &n));
    q.insert("sim.cycles_agreed".into(), json!(agreed));
    q.insert("sim.trace_fnv".into(), json!(format!("{trace:016x}")));

    let a = timed(&mut s, "activity", || perf_stage_activity(&n));
    let c = Constraints { period: 1e-6 / mhz, input_delay: 100e-12, wire_cap: 1e-15, ..Default::default() };
    let mut checksums = Map::new();
    for (name, corner) in corners {
        let lib = if cached { library::at(*corner).unwrap() } else { timed(&mut s, &format!("characterise.{name}"), || perf_stage_characterise(*corner)) };
        if *name == CORNERS[1].0 {
            for k in CellKind::ALL {
                checksums.insert(k.name().into(), checksum(&Built::Comb(lib.comb.cell(k).clone())));
            }
            checksums.insert("DFF".into(), checksum(&Built::Dff(lib.dff.clone())));
        }
        let t = timed(&mut s, &format!("sta.{name}"), || perf_stage_sta(&n, &lib, &c));
        let p = timed(&mut s, &format!("power.{name}"), || perf_stage_power(&n, &lib, &c, &a));
        // What chip::sta reports, not a signed-off fmax: lookups outside a
        // table clamp to its edge (counted below), so read it beside
        // `over_table` and `outside_lookups`.
        q.insert(format!("{name}.sta_path_ps"), json!(t.min_period * 1e12));
        q.insert(format!("{name}.sta_path_cert_ps"), json!(t.min_period_error * 1e12));
        for (key, v) in table_range(&n, &lib, &t) {
            q.insert(format!("{name}.{key}"), v);
        }
        q.insert(format!("{name}.setup_slack_ps"), json!(t.setup_slack * 1e12));
        q.insert(format!("{name}.hold_slack_ps"), json!(t.hold_slack * 1e12));
        q.insert(format!("{name}.critical_stages"), json!(t.critical.len()));
        q.insert(format!("{name}.endpoint"), json!(t.endpoint));
        q.insert(format!("{name}.energy_per_cycle_pj"), json!(p.energy_per_cycle * 1e12));
        q.insert(format!("{name}.dynamic_mw"), json!((p.dynamic + p.clock) * 1e3));
        q.insert(format!("{name}.leakage_uw"), json!(p.leakage * 1e6));
        q.insert(format!("{name}.total_mw"), json!(p.total * 1e3));
    }
    let out = json!({ "design": n.name, "clock_mhz": mhz, "qor": q, "seconds": s, "cells": library_cells(), "cell_checksums": checksums });
    println!("{out}");
}
