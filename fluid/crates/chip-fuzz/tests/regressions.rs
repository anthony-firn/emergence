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
