//! Single-fault mutants of a netlist, to measure what the fuzzer catches.
//!
//! Two fault models per combinational cell: its kind swapped (NAND2 → NOR2
//! → XOR2 → NAND2, the existing `a_wrong_netlist_is_caught` mutation), and
//! each input pin stuck at 0 or at 1. Pins already tied to that constant
//! give the same netlist and are skipped.

use chip::synth::Netlist;
use semiconductor::gates::CellKind;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mutation {
    Kind { inst: usize, to: CellKind },
    StuckAt { inst: usize, pin: usize, value: bool },
}

impl std::fmt::Display for Mutation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Mutation::Kind { inst, to } => write!(f, "cell {inst} becomes {}", to.name()),
            Mutation::StuckAt { inst, pin, value } => write!(f, "cell {inst} input {pin} stuck at {}", *value as u8),
        }
    }
}

pub fn mutations(n: &Netlist) -> Vec<Mutation> {
    let mut out = Vec::new();
    for (inst, c) in n.comb.insts.iter().enumerate() {
        let to = match c.kind {
            CellKind::Nand2 => Some(CellKind::Nor2),
            CellKind::Nor2 => Some(CellKind::Xor2),
            CellKind::Xor2 => Some(CellKind::Nand2),
            _ => None,
        };
        if let Some(to) = to {
            out.push(Mutation::Kind { inst, to });
        }
        for (pin, &net) in c.ins.iter().enumerate() {
            for value in [false, true] {
                if net != if value { n.one } else { n.zero } {
                    out.push(Mutation::StuckAt { inst, pin, value });
                }
            }
        }
    }
    out
}

pub fn apply(n: &Netlist, mu: Mutation) -> Netlist {
    let mut n = n.clone();
    match mu {
        Mutation::Kind { inst, to } => n.comb.insts[inst].kind = to,
        Mutation::StuckAt { inst, pin, value } => n.comb.insts[inst].ins[pin] = if value { n.one } else { n.zero },
    }
    n
}
