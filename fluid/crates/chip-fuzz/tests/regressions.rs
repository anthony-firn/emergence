//! Minimal cases the fuzzers found, kept once fixed. Expected values are
//! what Icarus Verilog gave for the same source in CI, or (marked) follow
//! from the Verilog standard.

use std::collections::BTreeMap;

use chip::equiv::check;
use chip::rtl::parse;
use chip::synth::synthesize;
use chip_fuzz::sim::{cosim, rtl_trace, Stimulus};

/// Outputs of `src` for one cycle of `inputs`, after checking that the
/// netlist agrees.
fn outputs(src: &str, inputs: &[u128]) -> BTreeMap<String, u128> {
    let m = parse(src).unwrap();
    let n = synthesize(&m).unwrap();
    let stim = Stimulus { init: vec![0; m.regs.len()], cycles: vec![inputs.to_vec()] };
    assert!(cosim(&m, &n, &stim).unwrap().is_none());
    rtl_trace(&m, &stim).unwrap()[0].outs.clone()
}

/// `chip-fuzz designs --wide --seed 1`, case 2562: a 128-bit concatenation
/// or replication shifted a u128 by 128 and panicked the interpreter.
#[test]
fn a_128_bit_replication_is_interpreted() {
    let src = "module fz(input [62:0] i0, output [127:0] y);
                 assign y = {1{{i0, 2'h0, i0}}};
               endmodule";
    let x = (1u128 << 63) - 1; // expected: the concatenation by definition
    assert_eq!(outputs(src, &[x])["y"], x << 65 | x);
    let m = parse(src).unwrap();
    assert!(check(&m, &synthesize(&m).unwrap(), 2000).unwrap().mismatch.is_none());
}

/// `chip-fuzz designs --oracle both --seed 1`, case 3: a sized literal with
/// more digits than its size kept them (1'h2 was 2), where Verilog
/// truncates from the left (1'h2 is 0).
#[test]
fn oversized_literals_are_truncated() {
    let src = "module fz(input i0, output [2:0] o0);
                 wire [2:0] w0 = i0;
                 assign o0 = {w0 | 1'h2};
               endmodule";
    assert_eq!(outputs(src, &[0])["o0"], 0b000);
}

/// `chip-fuzz designs --oracle both --seed 1`, case 22: a localparam was an
/// unsized number, so `~P0` was 1 bit wide instead of P0's 2.
#[test]
fn localparams_keep_their_width() {
    let src = "module fz(input i0, output [3:0] o0);
                 localparam P0 = 2'h0;
                 assign o0 = {1{~P0}};
               endmodule";
    assert_eq!(outputs(src, &[0])["o0"], 0b0011);
    // By the standard: a range sets the width (4'b0001).
    let ranged = "module fz(input i0, output [7:0] o0);
                    localparam [3:0] P0 = 2'h1;
                    assign o0 = {P0, ~P0};
                  endmodule";
    assert_eq!(outputs(ranged, &[0])["o0"], 0x1e);
}
