//! Hand a design and its cells to open-source EDA tools (Yosys, Icarus
//! Verilog, OpenSTA), so the flow can be checked by tools it does not share
//! code with: `cargo run -p chip --release --example export_eda -- design.v outdir [narrow] [--max-load-ff F]`.
//!
//! The library is the flow's own (`chip::library`). `narrow` characterises
//! the cells instead on the flow's earlier grid, which stopped at 12 fF and
//! 350 ps, to show what clamping there did (`_narrow` file names).
//! `--max-load-ff` repairs fan-out at another load limit (`chip::buffer`),
//! as `chip-fuzz --max-load-ff` does to fuzz the trees. Writes, at
//! the nominal corner (1.2 V, 300 K):
//! * `<top>_emergence.v`: the synthesized gate netlist, structural, on `EMG_*` cells;
//! * `emergence_cells.v`: behavioural models of those cells;
//! * `emergence_1v20_300k.lib`: the characterised NLDM tables as Liberty
//!   (area is the transistor count, not µm²);
//! * `<top>_emergence_sta.txt`: Emergence's own cell counts and timing, with
//!   the constraints `external/sta.tcl` gives OpenSTA, and the lookups that
//!   left the tables.
use std::fmt::Write as _;

use chip::library::{self, Corner, CLOCK_SLEWS, HELD};
use chip::rtl::Dir;
use chip::{buffer, rtl, sta, synth};
use semiconductor::gates::CellKind;
use semiconductor::timing::TimingTable;

const PERIOD: f64 = 2.5e-9;
const WIRE: f64 = 1e-15;
const INPUT_DELAY: f64 = 100e-12;
/// The flow's grid before it was widened, and its held-out points.
const NARROW_SLEWS: [f64; 4] = [15e-12, 40e-12, 120e-12, 350e-12];
const NARROW_LOADS: [f64; 3] = [1e-15, 4e-15, 12e-15];

fn pins(k: CellKind) -> (&'static [&'static str], &'static [&'static str]) {
    match k {
        CellKind::Inv => (&["A"], &["Y"]),
        CellKind::Nand2 | CellKind::Nor2 | CellKind::Xor2 => (&["A", "B"], &["Y"]),
        CellKind::FullAdder => (&["A", "B", "CI"], &["S", "CO"]),
    }
}

fn transistors(k: CellKind) -> usize {
    match k {
        CellKind::Inv => 2,
        CellKind::Nand2 | CellKind::Nor2 => 4,
        CellKind::Xor2 => 16,
        CellKind::FullAdder => 44,
    }
}

fn cells_verilog() -> String {
    "// Behavioural models of the Emergence cells (written by examples/export_eda.rs).\n\
     module EMG_INV(input A, output Y); assign Y = ~A; endmodule\n\
     module EMG_NAND2(input A, input B, output Y); assign Y = ~(A & B); endmodule\n\
     module EMG_NOR2(input A, input B, output Y); assign Y = ~(A | B); endmodule\n\
     module EMG_XOR2(input A, input B, output Y); assign Y = A ^ B; endmodule\n\
     module EMG_FA(input A, input B, input CI, output S, output CO);\n  assign S = A ^ B ^ CI;\n  assign CO = (A & B) | (A & CI) | (B & CI);\nendmodule\n\
     // EMG_INIT gives the flip-flops a binary power-up value (e.g. $random); without it they start unknown.\n\
     module EMG_DFF(input CK, input D, output reg Q);\n`ifdef EMG_INIT\n  initial Q = `EMG_INIT;\n`endif\n  always @(posedge CK) Q <= D;\nendmodule\n"
        .into()
}

/// Liberty `values` of a table: rows are input slew (ns), columns load (pF).
fn values(rows: &[Vec<f64>]) -> String {
    rows.iter().map(|r| format!("\"{}\"", r.iter().map(|v| format!("{:.6}", v * 1e9)).collect::<Vec<_>>().join(", "))).collect::<Vec<_>>().join(", \\\n            ")
}

fn arc(out: &mut String, template: &str, related: &str, extra: &str, rise: &TimingTable, fall: &TimingTable) {
    let _ = writeln!(out, "      timing () {{\n        related_pin : \"{related}\";\n{extra}");
    for (name, rows) in [("cell_rise", &rise.delay), ("rise_transition", &rise.out_slew), ("cell_fall", &fall.delay), ("fall_transition", &fall.out_slew)] {
        let _ = writeln!(out, "        {name} ({template}) {{\n          values ({});\n        }}", values(rows));
    }
    out.push_str("      }\n");
}

fn axis(v: &[f64], scale: f64) -> String {
    v.iter().map(|x| format!("{:.6}", x * scale)).collect::<Vec<_>>().join(", ")
}

fn liberty(lib: &library::CellLib) -> String {
    let c = lib.corner;
    let inv = &lib.comb.cell(CellKind::Inv).outs[0][0].rise;
    let mut s = String::new();
    let _ = write!(
        s,
        "/* Emergence 150 nm EKV cells at {:.2} V, {:.1} K, characterised transistor by transistor\n   \
         (fluid/crates/semiconductor; analysis/gates.md). Written by fluid/crates/chip/examples/export_eda.rs.\n   \
         area = transistor count (there is no layout). Delays 50 %-50 %, slews 10 %-90 %. */\n\
         library (emergence_{:.0}mv_{:.0}k) {{\n  delay_model : table_lookup;\n  time_unit : \"1ns\";\n  voltage_unit : \"1V\";\n  current_unit : \"1mA\";\n  \
         pulling_resistance_unit : \"1kohm\";\n  leakage_power_unit : \"1nW\";\n  capacitive_load_unit (1, pf);\n  \
         nom_process : 1;\n  nom_voltage : {:.3};\n  nom_temperature : {:.2};\n  \
         operating_conditions (nominal) {{\n    process : 1;\n    voltage : {:.3};\n    temperature : {:.2};\n  }}\n  default_operating_conditions : nominal;\n",
        c.vdd, c.temp, c.vdd * 1e3, c.temp, c.vdd, c.temp - 273.15, c.vdd, c.temp - 273.15
    );
    for (k, v) in [("input_threshold_pct", 50), ("output_threshold_pct", 50), ("slew_lower_threshold_pct", 10), ("slew_upper_threshold_pct", 90)] {
        let _ = writeln!(s, "  {k}_rise : {v};\n  {k}_fall : {v};");
    }
    s.push_str("  slew_derate_from_library : 1.0;\n");
    // Output pins carry the table's edges as limits, so a timer can flag
    // every net that leaves the characterised box.
    let limits = |t: &TimingTable| {
        format!("      max_capacitance : {:.6};\n      max_transition : {:.6};\n", t.load[t.load.len() - 1] * 1e12, inv.slew[inv.slew.len() - 1] * 1e9)
    };
    let _ = writeln!(
        s,
        "  lu_table_template (comb) {{\n    variable_1 : input_net_transition;\n    variable_2 : total_output_net_capacitance;\n    index_1 (\"{}\");\n    index_2 (\"{}\");\n  }}",
        axis(&inv.slew, 1e9),
        axis(&inv.load, 1e12)
    );
    let _ = writeln!(
        s,
        "  lu_table_template (clock) {{\n    variable_1 : input_net_transition;\n    variable_2 : total_output_net_capacitance;\n    index_1 (\"{}\");\n    index_2 (\"{}\");\n  }}",
        axis(&lib.dff.clk_q_rise.slew, 1e9),
        axis(&lib.dff.clk_q_rise.load, 1e12)
    );
    for k in CellKind::ALL {
        let ct = lib.comb.cell(k);
        let (ins, outs) = pins(k);
        let _ = writeln!(s, "  cell (EMG_{}) {{\n    area : {};\n    cell_leakage_power : {:.6};", k.name(), transistors(k), ct.i_leak * lib.comb.vdd * 1e9);
        for (p, name) in ins.iter().enumerate() {
            let _ = writeln!(s, "    pin ({name}) {{\n      direction : input;\n      capacitance : {:.6};\n    }}", ct.c_in[p] * 1e12);
        }
        for (o, name) in outs.iter().enumerate() {
            let (func, sense) = match (k, o) {
                (CellKind::Inv, _) => ("!A", "negative_unate"),
                (CellKind::Nand2, _) => ("!(A&B)", "negative_unate"),
                (CellKind::Nor2, _) => ("!(A|B)", "negative_unate"),
                (CellKind::Xor2, _) => ("A^B", "non_unate"),
                (CellKind::FullAdder, 0) => ("A^B^CI", "non_unate"),
                _ => ("(A&B)|(A&CI)|(B&CI)", "positive_unate"),
            };
            let _ = write!(s, "    pin ({name}) {{\n      direction : output;\n      function : \"{func}\";\n{}", limits(&ct.outs[o][0].rise));
            for (p, pn) in ins.iter().enumerate() {
                let pt = &ct.outs[o][p];
                arc(&mut s, "comb", pn, &format!("        timing_sense : {sense};"), &pt.rise, &pt.fall);
            }
            s.push_str("    }\n");
        }
        s.push_str("  }\n");
    }
    let ff = &lib.dff;
    let _ = writeln!(
        s,
        "  cell (EMG_DFF) {{\n    area : 18;\n    cell_leakage_power : {:.6};\n    ff (IQ, IQN) {{\n      next_state : \"D\";\n      clocked_on : \"CK\";\n    }}\n    \
         pin (CK) {{\n      direction : input;\n      clock : true;\n      capacitance : {:.6};\n    }}\n    pin (D) {{\n      direction : input;\n      capacitance : {:.6};",
        ff.i_leak * lib.comb.vdd * 1e9,
        ff.c_clk * 1e12,
        ff.c_d * 1e12
    );
    for (kind, r, f) in [("setup_rising", ff.setup_rise, ff.setup_fall), ("hold_rising", ff.hold_rise, ff.hold_fall)] {
        let _ = writeln!(
            s,
            "      timing () {{\n        related_pin : \"CK\";\n        timing_type : {kind};\n        rise_constraint (scalar) {{\n          values (\"{:.6}\");\n        }}\n        fall_constraint (scalar) {{\n          values (\"{:.6}\");\n        }}\n      }}",
            r * 1e9,
            f * 1e9
        );
    }
    s.push_str("    }\n    pin (Q) {\n      direction : output;\n      function : \"IQ\";\n");
    s.push_str(&limits(&ff.clk_q_rise));
    arc(&mut s, "clock", "CK", "        timing_type : rising_edge;", &ff.clk_q_rise, &ff.clk_q_fall);
    s.push_str("    }\n  }\n}\n");
    s
}

/// The library characterised on the earlier, narrow grid.
fn narrow_library() -> library::CellLib {
    use semiconductor::gates::{DeviceModel, Ekv};
    let corner = Corner::NOMINAL;
    let (n, p) = (Ekv::n().at(corner.temp, corner.vdd).unwrap(), Ekv::p().at(corner.temp, corner.vdd).unwrap());
    let mut model = DeviceModel::new(&n, &p);
    model.vdd = corner.vdd;
    let comb = semiconductor::timing::build_library(&model, &NARROW_SLEWS, &NARROW_LOADS, &HELD[..4]);
    let dff = semiconductor::seq::characterise(&model, &CLOCK_SLEWS, &NARROW_LOADS);
    library::CellLib { corner, comb, dff }
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let plan = match args.iter().position(|a| a == "--max-load-ff") {
        Some(i) => {
            let ff: f64 = args.get(i + 1).and_then(|v| v.parse().ok()).expect("--max-load-ff needs a number of fF");
            args.drain(i..i + 2);
            buffer::Plan::with_max_load_ff(ff)
        }
        None => buffer::Plan::default(),
    };
    let narrow = args.get(2).map(String::as_str) == Some("narrow");
    let tag = if narrow { "_narrow" } else { "" };
    let path = args.first().expect("Verilog file").clone();
    let dir = std::path::PathBuf::from(args.get(1).expect("output directory"));
    std::fs::create_dir_all(&dir).unwrap();
    let m = rtl::parse(&std::fs::read_to_string(&path).unwrap()).unwrap_or_else(|e| panic!("{e}"));
    // As synth::synthesize does, keeping the repair's report. Tree inverters
    // drive the nets numbered from the unrepaired netlist's count on.
    let raw = synth::synthesize_unbuffered(&m).unwrap_or_else(|e| panic!("{e}"));
    let tree_nets = raw.comb.n_nets;
    let (n, fix) = buffer::repair(raw, &buffer::PinCaps::model(), &plan);
    if let Some(w) = fix.warning(&plan) {
        eprintln!("{w}");
    }
    let top = n.name.clone();

    // Net names: module input bits, register bits (as in the RTL), ties, then emg_n<id>.
    let bit = |name: &str, w: usize, k: usize| if w == 1 { name.to_string() } else { format!("{name}[{k}]") };
    let mut name: Vec<Option<String>> = vec![None; n.comb.n_nets];
    for (p, bits) in &n.inputs {
        for (k, &b) in bits.iter().enumerate() {
            name[b] = Some(bit(p, bits.len(), k));
        }
    }
    for f in &n.flops {
        name[f.q] = Some(f.name.clone());
    }
    name[n.zero] = Some("1'b0".into());
    name[n.one] = Some("1'b1".into());
    let net = |i: usize| name[i].clone().unwrap_or_else(|| format!("emg_n{i}"));

    let mut v = format!("// {top}: Emergence's gate netlist (chip::synth), written by examples/export_eda.rs.\nmodule {top}(");
    let ports: Vec<String> = m
        .ports
        .iter()
        .map(|p| format!("{} {}{}", if p.dir == Dir::Input { "input" } else { "output" }, if p.width > 1 { format!("[{}:0] ", p.width - 1) } else { String::new() }, p.name))
        .collect();
    let _ = writeln!(v, "{});", ports.join(", "));
    for r in &m.regs {
        if !m.ports.iter().any(|p| &p.name == r) {
            let w = m.widths[r];
            let _ = writeln!(v, "  wire {}{r};", if w > 1 { format!("[{}:0] ", w - 1) } else { String::new() });
        }
    }
    for inst in &n.comb.insts {
        for &o in &inst.outs {
            let _ = writeln!(v, "  wire emg_n{o};");
        }
    }
    for (i, inst) in n.comb.insts.iter().enumerate() {
        let (ins, outs) = pins(inst.kind);
        let conns: Vec<String> = ins.iter().zip(&inst.ins).chain(outs.iter().zip(&inst.outs)).map(|(p, &x)| format!(".{p}({})", net(x))).collect();
        let _ = writeln!(v, "  EMG_{} emg_g{i} ({});", inst.kind.name(), conns.join(", "));
    }
    let clk = n.clock.clone().unwrap_or_default();
    for (k, f) in n.flops.iter().enumerate() {
        let _ = writeln!(v, "  EMG_DFF emg_ff{k} (.CK({clk}), .D({}), .Q({}));", net(f.d), f.name);
    }
    for (p, bits) in &n.outputs {
        for (k, &b) in bits.iter().enumerate() {
            let lhs = bit(p, bits.len(), k);
            if lhs != net(b) {
                let _ = writeln!(v, "  assign {lhs} = {};", net(b));
            }
        }
    }
    v.push_str("endmodule\n");
    std::fs::write(dir.join(format!("{top}_emergence.v")), v).unwrap();
    std::fs::write(dir.join("emergence_cells.v"), cells_verilog()).unwrap();

    let lib = if narrow { std::sync::Arc::new(narrow_library()) } else { library::at(Corner::NOMINAL).unwrap() };
    std::fs::write(dir.join(format!("emergence_1v20_300k{tag}.lib")), liberty(&lib)).unwrap();

    // Emergence's own timing, with the constraints of external/sta.tcl.
    let c = sta::Constraints { period: PERIOD, input_delay: INPUT_DELAY, wire_cap: WIRE, ..Default::default() };
    let t = sta::analyse(&n, &lib, &c);
    let tw = sta::analyse(&n, &lib, &sta::Constraints { worst_slew: true, ..c });
    let cert = lib.comb.cells.iter().flat_map(|c| c.outs.iter().flatten()).map(|p| p.rise.cert_error.max(p.fall.cert_error)).fold(0.0, f64::max);
    let mut r = format!("design {top}\ncells {:?}\ntransistors {}\n", n.cells(), n.transistors());
    if fix.nets > 0 {
        let _ = writeln!(r, "fanout_repair nets {} inverters {} depth {} one_sink_subnets {} tree_nets_from emg_n{tree_nets}", fix.nets, fix.inverters, fix.depth, fix.one_sink_subnets);
    }
    let _ = writeln!(r, "constraints period_ps {:.1} clock_slew_ps {:.1} input_slew_ps {:.1} input_delay_ps {:.1} output_delay_ps {:.1} output_load_ff {:.1} wire_ff_per_fanout {:.1}", c.period * 1e12, c.clock_slew * 1e12, c.input_slew * 1e12, c.input_delay * 1e12, c.output_delay * 1e12, c.output_load * 1e15, c.wire_cap * 1e15);
    let _ = writeln!(r, "min_period_worst_slew_ps {:.2} (endpoint {})", tw.min_period * 1e12, tw.endpoint);
    let _ = writeln!(r, "min_period_ps {:.2}\nmin_period_certificate_ps {:.2}\nsetup_slack_ps {:.2}\nhold_slack_ps {:.2}\nendpoint {}", t.min_period * 1e12, t.min_period_error * 1e12, t.setup_slack * 1e12, t.hold_slack * 1e12, t.endpoint);
    // Nets are counted once: each has one driver, a cell or a flip-flop.
    let [cells, clk_q] = &t.outside;
    let _ = writeln!(r, "lookups_outside_tables {} nets_outside_load {} nets_outside_slew {}", t.lookups_outside(), cells.load_nets.len() + clk_q.load_nets.len(), cells.slew_nets.len() + (clk_q.slew > 0) as usize);
    let _ = writeln!(r, "outside_cell_arcs {}\noutside_clock_to_q {}", cells.describe(), clk_q.describe());
    let _ = writeln!(r, "worst_held_out_delay_error_pct {:.2}", cert * 100.0);
    r.push_str("critical_path (cell edge arrival_ps net)\n");
    for st in &t.critical {
        let _ = writeln!(r, "  {} {} {:.2} {}", st.cell, st.edge, st.arrival * 1e12, net(st.net));
    }
    std::fs::write(dir.join(format!("{top}_emergence_sta{tag}.txt")), &r).unwrap();
    print!("{r}");
}
