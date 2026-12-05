# OpenSTA on a mini8 netlist with the constraints of Emergence's own timing
# run (fluid/crates/chip/examples/export_eda.rs). LIB, NETLIST and TOP come
# from the environment; run.py derives the minimum period from the slack.
read_liberty $::env(LIB)
read_verilog $::env(NETLIST)
link_design $::env(TOP)
set period 2.5
create_clock -name clk -period $period [get_ports clk]
set_clock_transition 0.080 [get_clocks clk]
set data_in {}
foreach p [all_inputs] { if {[get_full_name $p] ne "clk"} { lappend data_in $p } }
set_input_delay 0.100 -clock clk $data_in
set_input_transition 0.080 $data_in
# Outputs: a setup requirement only; chip::sta checks hold at flip-flops alone.
set_output_delay -max 0.000 -clock clk [all_outputs]
set_load 0.005 [all_outputs]
# Wire: 1 fF per fan-out connection (cell input pin), as chip::sta does.
foreach net [get_nets *] {
  set k [llength [get_pins -quiet -of_objects $net -filter "direction == input"]]
  if {$k > 0} { set_load [expr {0.001 * $k}] $net }
}
puts "period_ns $period"
report_worst_slack -max -digits 4
report_worst_slack -min -digits 4
report_checks -path_delay max -fields {slew cap fanout} -digits 4
report_checks -path_delay min -digits 4
# Nets beyond the characterised tables (the Liberty's max_capacitance and
# max_transition are the tables' edges).
puts "== limits"
report_check_types -max_capacitance -max_slew -violators
