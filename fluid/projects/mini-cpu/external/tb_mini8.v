// Run mini8 for 120 cycles and write (cycle, at, out) after each clock edge.
// The same bench drives the RTL and every gate netlist; their traces must
// be identical. Reset is held for RESET_CYCLES edges (1, as in tests/cpu.rs).
// An unknown (x) value on the outputs after reset fails the run.
`timescale 1ns/1ps
`ifndef RESET_CYCLES
`define RESET_CYCLES 1
`endif
module tb;
  reg clk = 1'b0, rst = 1'b1;
  wire [7:0] out;
  wire [3:0] at;
  integer cycle, f;
  mini8 dut(.clk(clk), .rst(rst), .out(out), .at(at));
  initial begin
    f = $fopen(`TRACE, "w");
    $fwrite(f, "cycle,at,out\n");
    for (cycle = 0; cycle < 120; cycle = cycle + 1) begin
      rst = (cycle < `RESET_CYCLES);
      #5 clk = 1'b1;
      #1 if (cycle >= `RESET_CYCLES - 1 && ^{at, out} === 1'bx) begin
        $display("FAIL: unknown value after edge %0d", cycle);
        $fatal(1);
      end
      if (cycle >= `RESET_CYCLES - 1) $fwrite(f, "%0d,%0d,%0d\n", cycle, at, out);
      #4 clk = 1'b0;
    end
    $fclose(f);
    $finish;
  end
endmodule
