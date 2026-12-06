// Copied from github.com/anthony-firn/tt-mini8, commit c1e7749, Apache-2.0:
// src/mini8_load.v, unchanged below this header. It is the author's Tiny
// Tapeout version of mini8 (Copyright 2026 Anthony Firn), under the same
// license as this repository (LICENSE at its root).
// Here it is a test input for chip::buffer: synthesis loads 29 of its nets
// beyond the cell tables (analysis/chip.md, fan-out repair).
//
// mini8_load: mini8 with its ROM replaced by a 16-word program memory
// that is written through the pins. The instructions, their encodings and
// their timing are mini8's; only where the instruction word comes from changes.
//
// Instruction word {op[3:0], arg[7:0]}:
//   1 LDI k   acc <= k            2 LD r   acc <= r
//   3 ST r    r <= acc            4 ADD r  acc <= acc + r
//   5 SUB r   acc <= acc - r      6 AND r  7 OR r  8 XOR r
//   9 OUT     port <= acc         A JMP a  pc <= a
//   B JZ a    if (zero) pc <= a   0 NOP
//
// Loading: while `load` is high the CPU does not execute and pc is the load
// address. Each clock takes one byte from `din`: first the op byte (din[3:0];
// din[7:4] is ignored), then the arg byte, after which pc moves to the next
// word. `half` tells which byte comes next. With `wen` low the clock only
// steps through the memory, which `rdata` shows a byte at a time, so the
// program can be read back. Reset clears pc and `half`, not the program;
// run mode clears `half`, so a load entered without a reset starts with an
// op byte at the current pc.
module mini8_load(input clk, input rst, input load, input wen, input [7:0] din,
                  output [7:0] out, output [3:0] at, output reg wrote,
                  output reg half, output [7:0] rdata);
  reg [3:0] pc;
  reg [7:0] acc, r0, r1, r2, r3, port;
  reg zero;
  reg [11:0] m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15;
  // Read the word at pc: a 16-to-1 multiplexer, one level per pc bit.
  wire [11:0] a0 = pc[0] ? m1 : m0,   a1 = pc[0] ? m3 : m2,
              a2 = pc[0] ? m5 : m4,   a3 = pc[0] ? m7 : m6,
              a4 = pc[0] ? m9 : m8,   a5 = pc[0] ? m11 : m10,
              a6 = pc[0] ? m13 : m12, a7 = pc[0] ? m15 : m14;
  wire [11:0] b0 = pc[1] ? a1 : a0, b1 = pc[1] ? a3 : a2,
              b2 = pc[1] ? a5 : a4, b3 = pc[1] ? a7 : a6;
  wire [11:0] c0 = pc[2] ? b1 : b0, c1 = pc[2] ? b3 : b2;
  wire [11:0] ins = pc[3] ? c1 : c0;
  wire [3:0] op = ins[11:8];
  wire [7:0] arg = ins[7:0];
  wire [1:0] sel = ins[1:0];
  wire [7:0] rv = (sel == 2'd0) ? r0 : (sel == 2'd1) ? r1 : (sel == 2'd2) ? r2 : r3;
  wire [7:0] alu = (op == 4'h1) ? arg :
                   (op == 4'h2) ? rv :
                   (op == 4'h4) ? acc + rv :
                   (op == 4'h5) ? acc - rv :
                   (op == 4'h6) ? (acc & rv) :
                   (op == 4'h7) ? (acc | rv) : (acc ^ rv);
  wire writes_acc = (op == 4'h1) || (op == 4'h2) || ((op >= 4'h4) && (op <= 4'h8));
  assign out = port;
  assign at = pc;
  assign rdata = half ? arg : {4'b0000, op};
  always @(posedge clk) begin
    if (rst) begin
      pc <= 4'd0; acc <= 8'd0; zero <= 1'b0; port <= 8'd0;
      r0 <= 8'd0; r1 <= 8'd0; r2 <= 8'd0; r3 <= 8'd0;
      half <= 1'b0; wrote <= 1'b0;
    end else if (load) begin
      half <= ~half;
      wrote <= 1'b0;
      if (half) pc <= pc + 4'd1;
      if (wen) case (pc)
        4'd0:  if (half) m0[7:0]  <= din; else m0[11:8]  <= din[3:0];
        4'd1:  if (half) m1[7:0]  <= din; else m1[11:8]  <= din[3:0];
        4'd2:  if (half) m2[7:0]  <= din; else m2[11:8]  <= din[3:0];
        4'd3:  if (half) m3[7:0]  <= din; else m3[11:8]  <= din[3:0];
        4'd4:  if (half) m4[7:0]  <= din; else m4[11:8]  <= din[3:0];
        4'd5:  if (half) m5[7:0]  <= din; else m5[11:8]  <= din[3:0];
        4'd6:  if (half) m6[7:0]  <= din; else m6[11:8]  <= din[3:0];
        4'd7:  if (half) m7[7:0]  <= din; else m7[11:8]  <= din[3:0];
        4'd8:  if (half) m8[7:0]  <= din; else m8[11:8]  <= din[3:0];
        4'd9:  if (half) m9[7:0]  <= din; else m9[11:8]  <= din[3:0];
        4'd10: if (half) m10[7:0] <= din; else m10[11:8] <= din[3:0];
        4'd11: if (half) m11[7:0] <= din; else m11[11:8] <= din[3:0];
        4'd12: if (half) m12[7:0] <= din; else m12[11:8] <= din[3:0];
        4'd13: if (half) m13[7:0] <= din; else m13[11:8] <= din[3:0];
        4'd14: if (half) m14[7:0] <= din; else m14[11:8] <= din[3:0];
        default: if (half) m15[7:0] <= din; else m15[11:8] <= din[3:0];
      endcase
    end else begin
      pc <= pc + 4'd1;
      wrote <= (op == 4'h9);
      half <= 1'b0;
      if (writes_acc) begin
        acc <= alu;
        zero <= (alu == 8'd0);
      end
      case (op)
        4'h3: case (sel)
                2'd0: r0 <= acc;
                2'd1: r1 <= acc;
                2'd2: r2 <= acc;
                default: r3 <= acc;
              endcase
        4'h9: port <= acc;
        4'hA: pc <= arg[3:0];
        4'hB: if (zero) pc <= arg[3:0];
      endcase
    end
  end
endmodule
