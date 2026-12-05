//! The designs that ship with the chip flow. The small ones are the sources
//! proven in `chip/tests/synthesis.rs`, copied verbatim; mini8 and the Tiny
//! Tapeout motor controller are read from the repository.

pub const BUNDLED: &[(&str, &str)] = &[
    (
        "acc8",
        "module acc8(input clk, input rst, input [7:0] x, input [1:0] op,
                     output [7:0] y, output reg [7:0] acc);
           wire [7:0] sum = acc + x;
           assign y = (op == 2'd0) ? sum : (op == 2'd1 ? acc & x : (op == 2'd2 ? acc ^ x : acc - x));
           always @(posedge clk) begin
             if (rst) acc <= 8'd0;
             else acc <= y;
           end
         endmodule",
    ),
    (
        "mul4",
        "module mul4(input [3:0] a, input [3:0] b, output [7:0] p);
           assign p = a * b;
         endmodule",
    ),
    (
        "shift",
        "module shift(input [7:0] a, input [2:0] s, input dir, output [7:0] y);
           assign y = dir ? a >> s : a << s;
         endmodule",
    ),
    (
        "cmp",
        "module cmp(input [5:0] a, input [5:0] b, output lt, output le, output gt, output ge, output eq, output [5:0] mx);
           assign lt = a < b; assign le = a <= b; assign gt = a > b; assign ge = a >= b; assign eq = a == b;
           assign mx = (a > b) ? a : b;
         endmodule",
    ),
    (
        "bits",
        "module bits(input [7:0] a, output p, output z, output all, output [3:0] hi, output [11:0] cat, output [7:0] neg);
           assign p = ^a; assign z = !a; assign all = &a; assign hi = a[7:4];
           assign cat = {a[3:0], {2{a[1:0]}}, 2'b10}; assign neg = -a;
         endmodule",
    ),
    (
        "light",
        "module light(input clk, input rst, input req, output [1:0] lamp, output reg [1:0] st, output reg [3:0] t);
           localparam GREEN = 2'd0, AMBER = 2'd1, RED = 2'd2;
           assign lamp = st;
           always @(posedge clk) begin
             if (rst) begin st <= GREEN; t <= 4'd0; end
             else begin
               t <= t + 4'd1;
               case (st)
                 GREEN: if (req && t >= 4'd5) begin st <= AMBER; t <= 4'd0; end
                 AMBER: if (t == 4'd2) begin st <= RED; t <= 4'd0; end
                 RED:   if (t == 4'd7) begin st <= GREEN; t <= 4'd0; end
                 default: st <= GREEN;
               endcase
             end
           end
         endmodule",
    ),
    (
        "add4",
        "module f(input [3:0] a, input [3:0] b, output [3:0] s, output c);
           assign {c, s} = a + b;
         endmodule",
    ),
    ("mini8", include_str!("../../../projects/mini-cpu/mini8.v")),
    ("tt_motor", include_str!("../../../../web/cad/data/tt_motor_controller.v")),
];

/// Is this 1-bit input a reset, and which value asserts it?
pub fn reset_level(name: &str) -> Option<u128> {
    let n = name.to_ascii_lowercase();
    if n.starts_with("rst") || n.starts_with("reset") {
        Some(if n.ends_with("_n") { 0 } else { 1 })
    } else {
        None
    }
}
