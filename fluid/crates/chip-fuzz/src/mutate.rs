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

impl Mutation {
    pub fn inst(&self) -> usize {
        match *self {
            Mutation::Kind { inst, .. } | Mutation::StuckAt { inst, .. } => inst,
        }
    }
}

/// Which instances can affect a module output, through logic and
/// flip-flops. A fault anywhere else (e.g. in the update logic of a register
/// nothing reads, like mini8's `zero` flag) changes register state but no
/// output.
pub fn live(n: &Netlist) -> Vec<bool> {
    let mut net = vec![false; n.comb.n_nets];
    for (_, bits) in &n.outputs {
        for &b in bits {
            net[b] = true;
        }
    }
    let mut inst = vec![false; n.comb.insts.len()];
    loop {
        let mut changed = false;
        for f in &n.flops {
            if net[f.q] && !net[f.d] {
                net[f.d] = true;
                changed = true;
            }
        }
        // Instances are in topological order: one reverse pass per round.
        for (i, c) in n.comb.insts.iter().enumerate().rev() {
            if !inst[i] && c.outs.iter().any(|&o| net[o]) {
                inst[i] = true;
                changed = true;
                for &x in &c.ins {
                    net[x] = true;
                }
            }
        }
        if !changed {
            return inst;
        }
    }
}
