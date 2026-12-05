// Control design for the timing comparison: a registered 8-bit ripple adder.
// Every net drives at most a few pins, so every NLDM lookup stays inside the
// characterised 1-12 fF box and two STA engines on the same tables should agree.
module add8(input clk, input [7:0] a, input [7:0] b, output reg [8:0] s);
  reg [7:0] ra, rb;
  always @(posedge clk) begin
    ra <= a;
    rb <= b;
    s <= ra + rb;
  end
endmodule
