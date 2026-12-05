//! Cycle-by-cycle co-simulation of the RTL interpreter and a gate netlist.
//!
//! Both models are two-state. Each keeps its own register state; both start
//! from the same explicit initial state and see the same inputs every cycle.
//! A cycle compares the outputs (before the clock edge) and the next state
//! (after it). The first difference ends the run.

use std::collections::BTreeMap;

use chip::equiv::{netlist_step, Interp};
use chip::rtl::{Dir, Module};
use chip::synth::Netlist;

pub fn mask(w: usize) -> u128 {
    if w >= 128 { u128::MAX } else { (1u128 << w) - 1 }
}

/// Inputs the testbench drives each cycle: every input port but the clock.
pub fn data_inputs(m: &Module) -> Vec<(String, usize)> {
    m.ports.iter().filter(|p| p.dir == Dir::Input && Some(&p.name) != m.clock.as_ref()).map(|p| (p.name.clone(), p.width)).collect()
}

/// Registers and their widths, in netlist flop order.
pub fn registers(m: &Module) -> Vec<(String, usize)> {
    m.regs.iter().map(|r| (r.clone(), m.widths[r])).collect()
}

/// A run's stimulus: register values at cycle 0, then one value per data
/// input per cycle (masked to the port width when applied).
#[derive(Clone, Debug, PartialEq)]
pub struct Stimulus {
    pub init: Vec<u128>,
    pub cycles: Vec<Vec<u128>>,
}

/// What one model did in one cycle.
#[derive(Clone, Debug, PartialEq)]
pub struct Step {
    pub outs: BTreeMap<String, u128>,
    pub next: BTreeMap<String, u128>,
}

#[derive(Clone, Debug)]
pub struct Divergence {
    pub cycle: usize,
    pub inputs: BTreeMap<String, u128>,
    pub state: BTreeMap<String, u128>,
    pub rtl: Step,
    pub gates: Step,
}

impl std::fmt::Display for Divergence {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let diff = |a: &BTreeMap<String, u128>, b: &BTreeMap<String, u128>| -> Vec<String> {
            a.iter().filter(|(k, v)| b.get(*k) != Some(v)).map(|(k, v)| format!("{k}: rtl {v:#x}, gates {:#x}", b.get(k).copied().unwrap_or(0))).collect()
        };
        let mut d = diff(&self.rtl.outs, &self.gates.outs);
        d.extend(diff(&self.rtl.next, &self.gates.next).into_iter().map(|s| format!("next {s}")));
        write!(f, "cycle {}: {} (inputs {:?}, state {:?})", self.cycle, d.join("; "), self.inputs, self.state)
    }
}

fn values(names: &[(String, usize)], v: &[u128]) -> BTreeMap<String, u128> {
    names.iter().zip(v.iter().copied().chain(std::iter::repeat(0))).map(|((n, w), x)| (n.clone(), x & mask(*w))).collect()
}

/// The RTL interpreter's run: one `Step` per cycle.
pub fn rtl_trace(m: &Module, stim: &Stimulus) -> Result<Vec<Step>, String> {
    let ins = data_inputs(m);
    let mut state = values(&registers(m), &stim.init);
    let mut out = Vec::with_capacity(stim.cycles.len());
    for c in &stim.cycles {
        let mut vals = state.clone();
        vals.extend(values(&ins, c));
        let (outs, next) = Interp::new(m, vals).step()?;
        state = next.clone();
        out.push(Step { outs, next });
    }
    Ok(out)
}

/// Run both models; `Ok(None)` when they agree on every cycle. An error is
/// the RTL interpreter refusing the design.
pub fn cosim(m: &Module, n: &Netlist, stim: &Stimulus) -> Result<Option<Divergence>, String> {
    let ins = data_inputs(m);
    let regs = registers(m);
    let mut rs = values(&regs, &stim.init);
    let mut gs = rs.clone();
    for (cycle, c) in stim.cycles.iter().enumerate() {
        let inputs = values(&ins, c);
        let mut rv = rs.clone();
        rv.extend(inputs.clone());
        let (ro, rn) = Interp::new(m, rv).step()?;
        let mut gv = gs.clone();
        gv.extend(inputs.clone());
        let (go, gn) = netlist_step(n, m, &gv);
        if ro != go || rn != gn {
            return Ok(Some(Divergence { cycle, inputs, state: rs, rtl: Step { outs: ro, next: rn }, gates: Step { outs: go, next: gn } }));
        }
        rs = rn;
        gs = gn;
    }
    Ok(None)
}

/// One step of both models from `state` with `inputs`: do they differ?
pub fn step_differs(m: &Module, n: &Netlist, state: &[u128], inputs: &[u128]) -> Result<bool, String> {
    let mut v = values(&registers(m), state);
    v.extend(values(&data_inputs(m), inputs));
    let (ro, rn) = Interp::new(m, v.clone()).step()?;
    let (go, gn) = netlist_step(n, m, &v);
    Ok(ro != go || rn != gn)
}

/// The register states reachable from reset, by breadth-first search of
/// the RTL over every input vector, with those vectors. None when the
/// inputs total more than `max_input_bits`, the states exceed `max_states`,
/// or a reset does not set every register (the start would depend on X).
pub fn reachable(m: &Module, max_states: usize, max_input_bits: usize) -> Option<(Vec<Vec<u128>>, Vec<Vec<u128>>)> {
    use std::collections::{HashSet, VecDeque};
    let ins = data_inputs(m);
    let regs = registers(m);
    let bits: usize = ins.iter().map(|x| x.1).sum();
    if bits > max_input_bits || regs.is_empty() {
        return None;
    }
    let vectors: Vec<Vec<u128>> = (0..1u128 << bits)
        .map(|v| {
            let mut off = 0;
            ins.iter()
                .map(|(_, w)| {
                    let x = (v >> off) & mask(*w);
                    off += w;
                    x
                })
                .collect()
        })
        .collect();
    let mut reset_in = vec![0u128; ins.len()];
    let mut any = false;
    for (i, (name, w)) in ins.iter().enumerate() {
        if let (1, Some(on)) = (*w, crate::designs::reset_level(name)) {
            reset_in[i] = on;
            any = true;
        }
    }
    let next = |state: &[u128], inp: &[u128]| -> Option<Vec<u128>> {
        let mut v = values(&regs, state);
        v.extend(values(&ins, inp));
        let (_, n) = Interp::new(m, v).step().ok()?;
        Some(regs.iter().map(|(r, _)| n[r]).collect())
    };
    let start = next(&vec![0; regs.len()], &reset_in)?;
    if !any || next(&regs.iter().map(|(_, w)| mask(*w)).collect::<Vec<_>>(), &reset_in)? != start {
        return None;
    }
    let mut seen: HashSet<Vec<u128>> = HashSet::from([start.clone()]);
    let mut order = vec![start.clone()];
    let mut queue = VecDeque::from([start]);
    while let Some(s) = queue.pop_front() {
        for v in &vectors {
            let t = next(&s, v)?;
            if seen.insert(t.clone()) {
                if seen.len() > max_states {
                    return None;
                }
                order.push(t.clone());
                queue.push_back(t);
            }
        }
    }
    Some((order, vectors))
}
