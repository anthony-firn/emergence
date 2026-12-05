//! Differential fuzzing of the chip flow.
//!
//! ```text
//!  stimulus fuzzing   bundled design ─► random inputs, resets, start state ─┐
//!  design fuzzing     random module (gen) ─► parse ─► synthesise ───────────┤
//!                                                                          ▼
//!                     RTL interpreter (chip::equiv::Interp)  ⇄  gate netlist (GateNet::eval)
//!                     cycle by cycle; optional: Icarus on the RTL, Icarus on Yosys's netlist
//! ```
//!
//! Every campaign is a proptest run with a fixed seed: a failure is shrunk
//! to a minimal input sequence or a minimal module, and the same seed
//! reproduces it. `mutate` measures what the stimulus fuzzer catches.

pub mod designs;
pub mod gen;
pub mod mutate;
pub mod oracle;
pub mod reduce;
pub mod run;
pub mod sim;
pub mod stim;
