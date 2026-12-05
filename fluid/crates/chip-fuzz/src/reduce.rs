//! A greedy reducer after proptest's shrinking (C-Reduce style, on the
//! module tree). Proptest shrinks each choice towards a simpler one, but it
//! cannot hoist a subtree: an `if` cannot become its own body, nor `a + b`
//! become `a`. This pass tries those edits, plus deleting any declaration,
//! statement or cycle and narrowing widths, and keeps every edit after
//! which the case still fails in the same way and prints shorter. It stops
//! when no edit helps.

use crate::gen::{Case, Parens, E, S};

/// Simpler replacements for one expression node.
fn simpler(e: &E) -> Vec<E> {
    match e {
        E::Un(_, a) | E::ShK(_, a, _) | E::Rep(_, a) => vec![(**a).clone()],
        E::Bin(_, a, b) => vec![(**a).clone(), (**b).clone()],
        E::Cond(c, a, b) => vec![(**a).clone(), (**b).clone(), (**c).clone()],
        E::Cat(p) => {
            let mut v: Vec<E> = p.clone();
            if p.len() > 1 {
                for i in 0..p.len() {
                    let mut q = p.clone();
                    q.remove(i);
                    v.push(E::Cat(q));
                }
            }
            v
        }
        E::Sel(k, _, _) => vec![E::Sig(*k)],
        E::Wide(w, v) => vec![E::Lit(*w, *v), E::Lit(1, 0)],
        E::Lit(1, 0) => vec![],
        E::Lit(w, _) => vec![E::Lit(1, 0), E::Lit(1, 1), E::Lit(*w, 0)],
        E::Sig(_) | E::Param(_) => vec![E::Lit(1, 0)],
    }
}

fn children(e: &mut E) -> Vec<&mut E> {
    match e {
        E::Un(_, a) | E::ShK(_, a, _) | E::Rep(_, a) => vec![&mut **a],
        E::Bin(_, a, b) => vec![&mut **a, &mut **b],
        E::Cond(c, a, b) => vec![&mut **c, &mut **a, &mut **b],
        E::Cat(p) => p.iter_mut().collect(),
        _ => vec![],
    }
}

/// Visit every expression node in pre-order.
fn walk_e(e: &mut E, f: &mut dyn FnMut(&mut E)) {
    f(e);
    for c in children(e) {
        walk_e(c, f);
    }
}

fn walk_s(s: &mut S, f: &mut dyn FnMut(&mut E)) {
    match s {
        S::Assign(_, _, e) => walk_e(e, f),
        S::If(c, a, b) => {
            walk_e(c, f);
            a.iter_mut().chain(b.iter_mut()).for_each(|s| walk_s(s, f));
        }
        S::Case(sel, arms, d) => {
            walk_e(sel, f);
            for (labels, body) in arms {
                labels.iter_mut().for_each(|l| walk_e(l, f));
                body.iter_mut().for_each(|s| walk_s(s, f));
            }
            d.iter_mut().for_each(|s| walk_s(s, f));
        }
    }
}

fn walk_exprs(c: &mut Case, f: &mut dyn FnMut(&mut E)) {
    let m = &mut c.module;
    for w in &mut m.wires {
        walk_e(&mut w.a, f);
        walk_e(&mut w.b, f);
    }
    m.outputs.iter_mut().for_each(|o| walk_e(&mut o.1, f));
    m.body.iter_mut().for_each(|s| walk_s(s, f));
}

/// Every statement list (the body and the lists nested in it).
fn walk_lists(list: &mut Vec<S>, f: &mut dyn FnMut(&mut Vec<S>)) {
    f(list);
    for s in list.iter_mut() {
        match s {
            S::Assign(..) => {}
            S::If(_, a, b) => {
                walk_lists(a, f);
                walk_lists(b, f);
            }
            S::Case(_, arms, d) => {
                arms.iter_mut().for_each(|(_, b)| walk_lists(b, f));
                walk_lists(d, f);
            }
        }
    }
}

/// Every one-edit simplification of `c`.
fn candidates(c: &Case) -> Vec<Case> {
    let mut out = Vec::new();
    // Delete one cycle, declaration or port.
    for i in 0..c.cycles.len() {
        if c.cycles.len() > 1 {
            let mut d = c.clone();
            d.cycles.remove(i);
            out.push(d);
        }
    }
    macro_rules! drop_each {
        ($field:ident, $min:expr) => {
            for i in 0..c.module.$field.len() {
                if c.module.$field.len() > $min {
                    let mut d = c.clone();
                    d.module.$field.remove(i);
                    out.push(d);
                }
            }
        };
    }
    drop_each!(outputs, 1);
    drop_each!(wires, 0);
    drop_each!(regs, 0);
    drop_each!(params, 0);
    drop_each!(inputs, 1);
    // Narrow a width to 1 bit or to half.
    macro_rules! narrow {
        ($field:ident, $w:tt) => {
            for i in 0..c.module.$field.len() {
                let w = c.module.$field[i].$w;
                for nw in [1, w / 2] {
                    if nw >= 1 && nw < w {
                        let mut d = c.clone();
                        d.module.$field[i].$w = nw;
                        out.push(d);
                    }
                }
            }
        };
    }
    narrow!(outputs, 0);
    narrow!(regs, 0);
    narrow!(params, 0);
    for i in 0..c.module.inputs.len() {
        let w = c.module.inputs[i];
        for nw in [1, w / 2] {
            if nw >= 1 && nw < w {
                let mut d = c.clone();
                d.module.inputs[i] = nw;
                out.push(d);
            }
        }
    }
    // Delete a statement, or replace it by the statements inside it.
    let mut nlists = 0;
    walk_lists(&mut c.clone().module.body, &mut |_| nlists += 1);
    for li in 0..nlists {
        let mut len = 0;
        let mut k = 0;
        walk_lists(&mut c.clone().module.body, &mut |l| {
            if k == li {
                len = l.len();
            }
            k += 1;
        });
        for si in 0..len {
            for hoist in [false, true] {
                let mut d = c.clone();
                let mut k = 0;
                let mut changed = false;
                walk_lists(&mut d.module.body, &mut |l| {
                    if k == li {
                        let s = l.remove(si);
                        if hoist {
                            let inner: Vec<S> = match s {
                                S::Assign(..) => vec![],
                                S::If(_, a, b) => a.into_iter().chain(b).collect(),
                                S::Case(_, arms, d) => arms.into_iter().flat_map(|(_, b)| b).chain(d).collect(),
                            };
                            changed = !inner.is_empty();
                            for (j, x) in inner.into_iter().enumerate() {
                                l.insert(si + j, x);
                            }
                        } else {
                            changed = true;
                        }
                    }
                    k += 1;
                });
                if changed {
                    out.push(d);
                }
            }
        }
    }
    // Replace one expression node by something simpler.
    let mut nodes = Vec::new();
    walk_exprs(&mut c.clone(), &mut |e| nodes.push(simpler(e)));
    for (ni, alts) in nodes.into_iter().enumerate() {
        for alt in alts {
            let mut d = c.clone();
            let mut k = 0;
            walk_exprs(&mut d, &mut |e| {
                if k == ni {
                    *e = alt.clone();
                }
                k += 1;
            });
            out.push(d);
        }
    }
    out
}

fn size(c: &Case) -> usize {
    c.module.render(Parens::Minimal).len() + 8 * c.cycles.len()
}

/// Reduce `c` while `fails` holds, for at most `budget`; returns the
/// smallest case found.
pub fn reduce(mut c: Case, budget: std::time::Duration, fails: &dyn Fn(&Case) -> bool) -> Case {
    let t = std::time::Instant::now();
    loop {
        if t.elapsed() > budget {
            return c;
        }
        let s = size(&c);
        match candidates(&c).into_iter().filter(|d| size(d) < s).find(|d| fails(d)) {
            Some(d) => c = d,
            None => return c,
        }
    }
}
