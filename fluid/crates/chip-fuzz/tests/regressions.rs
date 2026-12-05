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

/// Found in review next to the fix above (the generator emits only literal
/// localparams): a parameter value was computed without bounds and masked at
/// the end, so `(4'd8 + 4'd8) >> 1` kept the carry and gave 8. The
/// expression is 4 bits wide, so the sum wraps to 0 before the shift; Icarus
/// and Yosys give 0. With a range the expression is evaluated at least that
/// wide (both tools: 16).
#[test]
fn parameter_expressions_wrap_at_their_width() {
    let src = "module fz(input i0, output [3:0] o0, output [7:0] o1);
                 localparam P = (4'd8 + 4'd8) >> 1;
                 localparam [7:0] Q = 4'hf + 4'h1;
                 assign o0 = P;
                 assign o1 = Q;
               endmodule";
    let o = outputs(src, &[0]);
    assert_eq!((o["o0"], o["o1"]), (0, 16));
}

/// `chip-fuzz designs --oracle both`, seed 2 case 24 and (with `--wide`)
/// seed 3 case 190: `case` compared the selector with each label at the
/// wider of the two, where Verilog sizes the selector and all labels to the
/// widest of them. Here `-i2` is 4 bits wide, so for i2 = 1 it is 4'hf and
/// the second arm is taken; pairwise, `-i2` was 1 bit and matched `i2`.
#[test]
fn case_compares_at_the_widest_label() {
    let src = "module fz(input clk, input rst, input i2, output reg r0);
                 always @(posedge clk)
                   if (rst) r0 <= 1'h0;
                   else case (-i2)
                     i2: r0 <= 1'h1;
                     4'hf: r0 <= r0;
                   endcase
               endmodule";
    let m = parse(src).unwrap();
    let n = synthesize(&m).unwrap();
    let stim = Stimulus { init: vec![0], cycles: vec![vec![0, 1]] };
    assert!(cosim(&m, &n, &stim).unwrap().is_none());
    assert_eq!(rtl_trace(&m, &stim).unwrap()[0].next["r0"], 0);
    assert!(check(&m, &n, 0).unwrap().mismatch.is_none());
}

/// `chip-fuzz designs --oracle both --seed 2`, case 1656, kept although
/// Emergence was right: Yosys 0.52 took the first arm, Icarus and the
/// interpreter did not. The case is 3 bits wide (the `3'h0` label), so the
/// label is -(3'b001) = 3'b111, not the selector's 3'b001.
#[test]
fn case_labels_are_evaluated_at_the_case_width() {
    let src = "module fz(input clk, input rst, input i0, output o0, output reg r0);
                 assign o0 = i0;
                 always @(posedge clk)
                   if (rst) r0 <= 1'h0;
                   else case (1'h1 || rst)
                     -(12'h21d >= 4'h9): r0 <= i0;
                     3'h0, 1'h0: begin end
                     default: begin end
                   endcase
               endmodule";
    let m = parse(src).unwrap();
    let n = synthesize(&m).unwrap();
    let stim = Stimulus { init: vec![0], cycles: vec![vec![1, 0], vec![0, 1], vec![0, 0]] };
    assert!(cosim(&m, &n, &stim).unwrap().is_none());
    assert!(rtl_trace(&m, &stim).unwrap().iter().all(|s| s.next["r0"] == 0));
}

/// `chip-fuzz designs --oracle both --seed 5`, case 202, with negated
/// operators switched on (then an option, `--unclaimed`; now the default):
/// `~|x` was read as `~(|x)`, as wide as its context, where Verilog's `~|`
/// is the one-bit NOR reduction (likewise `~&`, `~^`, `^~`). The values are
/// Icarus's and Yosys's on the same source in CI.
#[test]
fn negated_reductions_are_one_bit() {
    let src = "module fz(input clk, input rst, input i0, output o0, output reg [1:0] r0);
                 assign o0 = 1'h0;
                 always @(posedge clk)
                   if (rst) r0 <= 2'h0;
                   else r0 <= ~|1'h0;
               endmodule";
    let m = parse(src).unwrap();
    let stim = Stimulus { init: vec![0], cycles: vec![vec![0, 1]] };
    assert_eq!(rtl_trace(&m, &stim).unwrap()[0].next["r0"], 0b01);
    let all = "module t(input [7:0] a, output [7:0] y, output [7:0] z, output [7:0] u, output [7:0] v);
                 assign y = ~&a;
                 assign z = ^~a;
                 assign u = ~^a;
                 assign v = ~|a;
               endmodule";
    for (a, y, z) in [(0xff, 0, 1), (0x0f, 1, 1), (0x07, 1, 0)] {
        let o = outputs(all, &[a]);
        assert_eq!((o["y"], o["z"], o["u"], o["v"]), (y, z, z, 0), "a = {a:#x}");
    }
    assert_eq!(outputs(all, &[0])["v"], 1);
    // With a space, Emergence reads two operators: ~(&a), as wide as the
    // context, as Yosys does. That is an extension: the operand of a unary
    // operator is a primary (IEEE 1364-2005 A.8.3), and Icarus rejects it.
    assert_eq!(outputs("module t(input [7:0] a, output [7:0] y); assign y = ~ &a; endmodule", &[0x0f])["y"], 0xff);
    // Binary XNOR, by the standard: bitwise, at the context width.
    let x = "module t(input [3:0] a, input [1:0] b, output [3:0] y, output [3:0] z);
               assign y = a ~^ b;
               assign z = a ^~ b;
             endmodule";
    let o = outputs(x, &[0b1010, 0b10]);
    assert_eq!((o["y"], o["z"]), (0b0111, 0b0111));
}
