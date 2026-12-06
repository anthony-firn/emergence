//! Fan-out repair on real designs: mini8 needs none and is unchanged; the
//! loadable variant of mini8 from the author's tt-mini8 project has 29 nets
//! beyond the cell tables and is brought inside them, with the same
//! function; a full adder's output is repaired like any other driver.

use chip::buffer::{self, PinCaps, Plan, MAX_LOAD};
use chip::equiv::check;
use chip::library::{self, Corner};
use chip::rtl::parse;
use chip::sta::{analyse, Constraints};
use chip::synth::{synthesize, synthesize_unbuffered, synthesize_with};
use semiconductor::gates::CellKind;

fn design(rel: &str) -> chip::rtl::Module {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../projects/mini-cpu").join(rel);
    parse(&std::fs::read_to_string(path).unwrap()).unwrap_or_else(|e| panic!("{e}"))
}

/// As `examples/report.rs` and `examples/export_eda.rs` time designs.
const C: Constraints = Constraints {
    period: 2.5e-9,
    clock_slew: 80e-12,
    input_slew: 80e-12,
    input_delay: 100e-12,
    output_delay: 0.0,
    output_load: 5e-15,
    wire_cap: 1e-15,
    worst_slew: false,
};

/// The plan's pin capacitances are the characterised ones, at the nominal
/// corner and at the nine corners the browser and projects use.
#[test]
fn pin_capacitances_are_the_libraries_at_every_corner() {
    let model = PinCaps::model();
    assert_eq!(model, PinCaps::of(&library::at(Corner::NOMINAL).unwrap()));
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../web/cad/data/chip-corners.json");
    let corners: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let corners = corners["corners"].as_array().unwrap();
    assert_eq!(corners.len(), 9);
    for l in corners {
        let c_in: Vec<Vec<f64>> = l["comb"]["cells"].as_array().unwrap().iter().map(|c| serde_json::from_value(c["c_in"].clone()).unwrap()).collect();
        assert_eq!(c_in, model.comb, "{} V, {} K", l["vdd"], l["temp"]);
        assert_eq!(l["dff"]["c_d"].as_f64().unwrap(), model.dff_d);
    }
}

/// mini8's most loaded net (the inverted reset, 186 fF) is under the limit,
/// so the repair leaves its netlist exactly as synthesis made it.
#[test]
fn mini8_needs_no_repair_and_is_unchanged() {
    let m = design("mini8.v");
    let raw = synthesize_unbuffered(&m).unwrap();
    let (n, r) = buffer::repair(raw.clone(), &PinCaps::model(), &Plan::default());
    println!("mini8: largest load {:.1} fF", r.max_load_before * 1e15);
    assert_eq!((r.nets, r.inverters), (0, 0));
    assert!(r.max_load_before < MAX_LOAD);
    let same = |a: &chip::synth::Netlist, b: &chip::synth::Netlist| format!("{a:?}") == format!("{b:?}");
    assert!(same(&n, &raw) && same(&synthesize(&m).unwrap(), &raw));
}

/// mini8_load, mini8 with its ROM replaced by a 16-word memory written
/// through the pins: 247 flip-flops, and nets loaded to 884 fF. Repaired,
/// every lookup is inside the tables at the nominal corner, with either slew
/// convention, and the netlist still matches the RTL.
#[test]
fn mini8_load_is_repaired_into_the_tables() {
    let lib = library::at(Corner::NOMINAL).unwrap();
    let m = design("external/mini8_load.v");
    let raw = synthesize_unbuffered(&m).unwrap();
    let before = analyse(&raw, &lib, &C);
    println!("unrepaired: {}", before.outside_report().unwrap_or_default());
    assert_eq!(raw.flops.len(), 247);
    assert!(before.outside[0].load_nets.len() + before.outside[1].load_nets.len() >= 25);
    assert!(before.outside[0].max_load > 800e-15);

    let (n, r) = buffer::repair(raw.clone(), &PinCaps::model(), &Plan::default());
    println!("{r:?}; cells {:?}, {} transistors (unrepaired {})", n.cells(), n.transistors(), raw.transistors());
    assert_eq!(format!("{n:?}"), format!("{:?}", synthesize(&m).unwrap()));
    assert!(r.max_load_after <= MAX_LOAD && r.depth == 2 && r.over.is_empty());
    assert_eq!(n.cells()["INV"], raw.cells()["INV"] + r.inverters);
    for c in [C, Constraints { worst_slew: true, ..C }] {
        let t = analyse(&n, &lib, &c);
        println!("worst slew {}: fmax {:.1} MHz, largest load {:.1} fF, slew {:.0} ps", c.worst_slew, 1e-6 / t.min_period, t.outside[0].max_load * 1e15, t.outside[0].max_slew * 1e12);
        assert_eq!(t.lookups_outside(), 0, "{}", t.outside_report().unwrap_or_default());
    }
    chip::corners::exact(&n, &C, &vec![0.0; n.comb.n_nets], Corner::NOMINAL).unwrap();
    // 247 state bits and 13 input bits: sampled, not exhaustive.
    let eq = check(&m, &n, 2000).unwrap();
    assert!(eq.mismatch.is_none(), "{}", eq.mismatch.unwrap());
}

/// A full adder's sum drives 64 NAND2 pins (229 fF): repaired at the default
/// limit and at the 36 fF the fuzzer uses, its output then drives only tree
/// inverters, and the netlist still matches the RTL.
#[test]
fn a_full_adder_output_is_repaired() {
    let m = parse(
        "module fa_fan(input [4:0] a, input [4:0] b, input [63:0] d, output [63:0] y);
           wire [4:0] s = a + b;
           assign y = {64{s[4]}} & d;
         endmodule",
    )
    .unwrap();
    let caps = PinCaps::model();
    for plan in [Plan::default(), Plan::with_max_load_ff(36.0)] {
        let raw = synthesize_unbuffered(&m).unwrap();
        let load = buffer::loads(&raw, &caps, &plan);
        let fa_out = raw.comb.insts.iter().filter(|i| i.kind == CellKind::FullAdder).flat_map(|i| i.outs.iter().copied());
        let s4 = fa_out.max_by(|&x, &y| load[x].total_cmp(&load[y])).unwrap();
        assert!(load[s4] > 200e-15, "{:.1} fF", load[s4] * 1e15);
        let (n, r) = buffer::repair(raw, &caps, &plan);
        println!("limit {:.0} fF: {r:?}", plan.max_load * 1e15);
        assert!(r.over.is_empty() && r.depth % 2 == 0);
        assert!(buffer::loads(&n, &caps, &plan)[s4] <= plan.max_load);
        assert!(n.comb.insts.iter().filter(|i| i.ins.contains(&s4)).all(|i| i.kind == CellKind::Inv));
        assert_eq!(format!("{n:?}"), format!("{:?}", synthesize_with(&m, &plan).unwrap()));
        let eq = check(&m, &n, 2000).unwrap();
        assert!(eq.mismatch.is_none(), "{}", eq.mismatch.unwrap());
    }
}
