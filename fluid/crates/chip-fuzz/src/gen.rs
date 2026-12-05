//! Random well-formed modules inside the subset `chip::rtl` claims to
//! support (Csmith/VeriSmith style, much smaller).
//!
//! A module is a small tree of choices. Every reference is an index taken
//! modulo what is in scope when the module is printed, so any subtree can be
//! deleted or simplified and the module stays well formed: that is what lets
//! proptest shrink a failing module to a minimal one. Scoping rules out
//! combinational loops (a wire reads only earlier wires), every register is
//! reset synchronously, and every expression stays at most `MAX_W` bits wide.
//!
//! Generated: ANSI ports of mixed widths, `localparam` with and without a
//! range, wires (initialised, assigned, assigned in two part-selects, or as a
//! concatenated target), `output` and `output reg`, one `always @(posedge
//! clk)` block with a synchronous reset, `if`/`else`, `case` (constant or
//! expression labels, `default`), part-select targets; expressions with
//! sized literals, bit and part selects, unary `~ ! - & | ^ ~& ~| ~^ ^~`,
//! every binary operator of the subset (`~^`/`^~` included), shifts by
//! constants and by expressions, `?:`, concatenation and replication.
//!
//! Not generated: localparam values other than literals, unsized literals
//! other than shift amounts (the subset
//! sizes them by their value, not as 32-bit integers: a documented
//! deviation), selects of anything but a named signal, the clock as data,
//! multiple clocks, and everything the parser refuses.

use proptest::collection::vec;
use proptest::prelude::*;
use proptest::strategy::Union;

/// Widest expression the generator builds (by default; `Features::wide`
/// allows more).
pub const MAX_W: usize = 32;

#[derive(Clone, Debug)]
pub enum E {
    /// A signal in scope.
    Sig(u8),
    /// A bit or part select of a signal in scope.
    Sel(u8, u8, u8),
    /// A sized literal, its value fitting its width.
    Lit(u8, u64),
    /// A sized literal written with more digits than its width (legal
    /// Verilog: truncated from the left).
    Wide(u8, u64),
    /// A localparam.
    Param(u8),
    Un(&'static str, Box<E>),
    Bin(&'static str, Box<E>, Box<E>),
    /// Shift by an unsized constant.
    ShK(&'static str, Box<E>, u8),
    Cond(Box<E>, Box<E>, Box<E>),
    Cat(Vec<E>),
    Rep(u8, Box<E>),
}

#[derive(Clone, Debug)]
pub enum S {
    /// Register (index), optional part select, value.
    Assign(u8, Option<(u8, u8)>, E),
    If(E, Vec<S>, Vec<S>),
    Case(E, Vec<(Vec<E>, Vec<S>)>, Vec<S>),
}

/// How a wire is driven: 0 initialiser, 1 `assign`, 2 two part-select
/// assigns (`a` high part, `b` low part), 3 a pair of wires assigned as one
/// concatenated target.
#[derive(Clone, Debug)]
pub struct Wire {
    pub kind: u8,
    pub w: u8,
    pub w2: u8,
    pub a: E,
    pub b: E,
}

#[derive(Clone, Debug)]
pub struct GModule {
    pub inputs: Vec<u8>,
    /// (width, value, declared with a range)
    pub params: Vec<(u8, u64, bool)>,
    /// (width, reset value, is an output port)
    pub regs: Vec<(u8, u64, bool)>,
    pub wires: Vec<Wire>,
    pub outputs: Vec<(u8, E)>,
    /// The clocked block's non-reset branch.
    pub body: Vec<S>,
    /// Widest expression: wider concatenations and replications are cut.
    pub max_w: usize,
}

/// Constructs that can be switched off, e.g. while a bug they trigger is open.
#[derive(Clone, Copy, Debug)]
pub struct Features {
    pub params: bool,
    pub wide_literals: bool,
    pub case_expr_labels: bool,
    /// Signals up to 64 bits and expressions up to 128, the interpreter's
    /// word (default: 16 and `MAX_W`).
    pub wide: bool,
    /// NAND/NOR/XNOR reductions `~&x ~|x ~^x ^~x` and binary XNOR
    /// `a ~^ b`, `a ^~ b`.
    pub negated_ops: bool,
}

impl Features {
    pub const ALL: Features = Features { params: true, wide_literals: true, case_expr_labels: true, wide: false, negated_ops: true };
}

fn width(f: Features) -> BoxedStrategy<u8> {
    if f.wide {
        prop_oneof![1 => Just(1u8), 2 => 2u8..=8, 1 => 9u8..=16, 1 => 17u8..=64].boxed()
    } else {
        prop_oneof![1 => Just(1u8), 2 => 2u8..=8, 1 => 9u8..=16].boxed()
    }
}

fn lit(max_w: u8) -> BoxedStrategy<E> {
    (1u8..=max_w, any::<u64>()).prop_map(|(w, v)| E::Lit(w, v)).boxed()
}

fn leaf(f: Features) -> BoxedStrategy<E> {
    let mut v: Vec<(u32, BoxedStrategy<E>)> = vec![
        (4, any::<u8>().prop_map(E::Sig).boxed()),
        (2, (any::<u8>(), any::<u8>(), any::<u8>()).prop_map(|(s, a, b)| E::Sel(s, a, b)).boxed()),
        (2, lit(16)),
    ];
    if f.params {
        v.push((1, any::<u8>().prop_map(E::Param).boxed()));
    }
    if f.wide_literals {
        v.push((1, (1u8..=12, any::<u64>()).prop_map(|(w, v)| E::Wide(w, v)).boxed()));
    }
    Union::new_weighted(v).boxed()
}

pub fn expr(f: Features) -> BoxedStrategy<E> {
    static UN: [&str; 10] = ["~", "!", "-", "&", "|", "^", "~&", "~|", "~^", "^~"];
    static BIN: [&str; 18] = ["&", "|", "^", "+", "-", "*", "==", "!=", "<", "<=", ">", ">=", "&&", "||", "<<", ">>", "~^", "^~"];
    let (un, bin): (&'static [&str], &'static [&str]) = if f.negated_ops { (&UN, &BIN) } else { (&UN[..6], &BIN[..16]) };
    leaf(f)
        .prop_recursive(4, 24, 3, move |inner| {
            prop_oneof![
                2 => (prop::sample::select(un), inner.clone()).prop_map(|(o, a)| E::Un(o, Box::new(a))),
                6 => (prop::sample::select(bin), inner.clone(), inner.clone()).prop_map(|(o, a, b)| E::Bin(o, Box::new(a), Box::new(b))),
                1 => (prop::sample::select(&["<<", ">>"][..]), inner.clone(), 0u8..=20).prop_map(|(o, a, k)| E::ShK(o, Box::new(a), k)),
                2 => (inner.clone(), inner.clone(), inner.clone()).prop_map(|(c, a, b)| E::Cond(Box::new(c), Box::new(a), Box::new(b))),
                1 => vec(inner.clone(), 1..=3).prop_map(E::Cat),
                1 => (1u8..=3, inner).prop_map(|(n, a)| E::Rep(n, Box::new(a))),
            ]
        })
        .boxed()
}

pub fn stmt(f: Features) -> BoxedStrategy<S> {
    let e = expr(f);
    let label = if f.case_expr_labels { prop_oneof![3 => lit(4), 1 => e.clone()].boxed() } else { lit(4) };
    let part = prop::option::weighted(0.3, (any::<u8>(), any::<u8>()));
    (any::<u8>(), part, e.clone())
        .prop_map(|(r, p, x)| S::Assign(r, p, x))
        .prop_recursive(3, 12, 3, move |inner| {
            prop_oneof![
                (e.clone(), vec(inner.clone(), 0..=2), vec(inner.clone(), 0..=2)).prop_map(|(c, a, b)| S::If(c, a, b)),
                (e.clone(), vec((vec(label.clone(), 1..=2), vec(inner.clone(), 0..=2)), 1..=3), vec(inner.clone(), 0..=2))
                    .prop_map(|(s, arms, d)| S::Case(s, arms, d)),
            ]
        })
        .boxed()
}

pub fn module(f: Features) -> impl Strategy<Value = GModule> {
    let wire = (0u8..4, width(f), width(f), expr(f), expr(f)).prop_map(|(kind, w, w2, a, b)| Wire { kind, w, w2, a, b });
    (
        vec(width(f), 1..=4),
        vec((width(f), any::<u64>(), any::<bool>()), if f.params { 0..=2 } else { 0..=0 }),
        vec((width(f), any::<u64>(), any::<bool>()), 0..=3),
        vec(wire, 0..=4),
        vec((width(f), expr(f)), 1..=3),
        vec(stmt(f), 0..=4),
    )
        .prop_map(move |(inputs, params, regs, wires, outputs, body)| GModule { inputs, params, regs, wires, outputs, body, max_w: if f.wide { 128 } else { MAX_W } })
}

/// A generated module with its stimulus: register values at cycle 0 and,
/// per cycle, a reset roll (asserted when 0 mod 8) and one value per input.
#[derive(Clone, Debug)]
pub struct Case {
    pub module: GModule,
    pub init: Vec<u64>,
    pub cycles: Vec<(u8, Vec<u64>)>,
}

pub fn case(f: Features) -> impl Strategy<Value = Case> {
    (module(f), vec(any::<u64>(), 3), vec((any::<u8>(), vec(any::<u64>(), 4)), 1..=16)).prop_map(|(module, init, cycles)| Case { module, init, cycles })
}

// ---------------------------------------------------------------- printing

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Parens {
    /// Parenthesise only where Verilog's precedence requires it.
    Minimal,
    /// Parenthesise every operator: the parse must not change.
    Full,
}

#[derive(Clone, Debug)]
struct Named {
    name: String,
    w: usize,
}

struct Scope<'a> {
    sigs: &'a [Named],
    params: &'a [Named],
    mode: Parens,
    max_w: usize,
}

const PRIMARY: u8 = 13;
const UNARY: u8 = 12;

fn prec(op: &str) -> u8 {
    match op {
        "||" => 1,
        "&&" => 2,
        "|" => 3,
        "^" | "^~" | "~^" => 4,
        "&" => 5,
        "==" | "!=" => 6,
        "<" | "<=" | ">" | ">=" => 7,
        "<<" | ">>" => 8,
        "+" | "-" => 9,
        "*" => 10,
        _ => unreachable!("{op}"),
    }
}

fn lit_text(w: usize, v: u64) -> String {
    format!("{w}'h{v:x}")
}

fn mask64(w: usize) -> u64 {
    if w >= 64 { u64::MAX } else { (1u64 << w) - 1 }
}

/// A select `[msb:lsb]` inside a `w`-bit value (None for a scalar).
fn select(w: usize, a: u8, b: u8) -> Option<(usize, usize)> {
    if w == 1 {
        return None;
    }
    let (a, b) = (a as usize % w, b as usize % w);
    Some((a.max(b), a.min(b)))
}

fn sel_text(name: &str, s: Option<(usize, usize)>) -> String {
    match s {
        None => name.to_string(),
        Some((m, l)) if m == l => format!("{name}[{m}]"),
        Some((m, l)) => format!("{name}[{m}:{l}]"),
    }
}

impl Scope<'_> {
    /// Text, self-determined width and precedence of `e`.
    fn expr(&self, e: &E) -> (String, usize, u8) {
        match e {
            E::Sig(k) => {
                let s = &self.sigs[*k as usize % self.sigs.len()];
                (s.name.clone(), s.w, PRIMARY)
            }
            E::Sel(k, a, b) => {
                let s = &self.sigs[*k as usize % self.sigs.len()];
                let sel = select(s.w, *a, *b);
                (sel_text(&s.name, sel), sel.map_or(1, |(m, l)| m - l + 1), PRIMARY)
            }
            E::Lit(w, v) => (lit_text(*w as usize, v & mask64(*w as usize)), *w as usize, PRIMARY),
            E::Wide(w, v) => {
                // At least one digit beyond the width.
                let w = *w as usize;
                (lit_text(w, (v | 1u64 << w) & mask64(w + 8)), w, PRIMARY)
            }
            E::Param(k) => match self.params.len() {
                0 => (lit_text(1, *k as u64 & 1), 1, PRIMARY),
                n => {
                    let p = &self.params[*k as usize % n];
                    (p.name.clone(), p.w, PRIMARY)
                }
            },
            E::Un(op, a) => {
                let (t, w, _) = self.sub(a, PRIMARY);
                (format!("{op}{t}"), if matches!(*op, "~" | "-") { w } else { 1 }, UNARY)
            }
            E::Bin(op, a, b) => {
                let p = prec(op);
                let (ta, wa, _) = self.sub(a, p);
                let (tb, wb, _) = self.sub(b, p + 1);
                let w = match *op {
                    "&" | "|" | "^" | "^~" | "~^" | "+" | "-" | "*" => wa.max(wb),
                    "<<" | ">>" => wa,
                    _ => 1,
                };
                (format!("{ta} {op} {tb}"), w, p)
            }
            E::ShK(op, a, k) => {
                let (ta, wa, _) = self.sub(a, 8);
                (format!("{ta} {op} {k}"), wa, 8)
            }
            E::Cond(c, a, b) => {
                let (tc, _, _) = self.sub(c, 1);
                let (ta, wa, _) = self.sub(a, 0);
                let (tb, wb, _) = self.sub(b, 0);
                (format!("{tc} ? {ta} : {tb}"), wa.max(wb), 0)
            }
            E::Cat(parts) => {
                let mut txt = Vec::new();
                let mut w = 0;
                for p in parts {
                    let (t, pw, _) = self.sub(p, 0);
                    if !txt.is_empty() && w + pw > self.max_w {
                        break;
                    }
                    txt.push(t);
                    w += pw;
                }
                (format!("{{{}}}", txt.join(", ")), w, PRIMARY)
            }
            E::Rep(n, a) => {
                let (t, w, _) = self.sub(a, 0);
                let n = (*n as usize).min(self.max_w / w).max(1);
                (format!("{{{n}{{{t}}}}}"), n * w, PRIMARY)
            }
        }
    }

    /// `e` as an operand needing at least precedence `need`.
    fn sub(&self, e: &E, need: u8) -> (String, usize, u8) {
        let (t, w, p) = self.expr(e);
        let wrap = p < need || (self.mode == Parens::Full && p < PRIMARY);
        (if wrap { format!("({t})") } else { t }, w, if wrap { PRIMARY } else { p })
    }

    fn top(&self, e: &E) -> String {
        self.sub(e, 0).0
    }

    fn stmts(&self, regs: &[Named], body: &[S], ind: usize, out: &mut String) {
        for s in body {
            self.stmt(regs, s, ind, out);
        }
    }

    fn block(&self, regs: &[Named], body: &[S], ind: usize, out: &mut String) {
        out.push_str("begin\n");
        self.stmts(regs, body, ind + 2, out);
        out.push_str(&format!("{:ind$}end", ""));
    }

    fn stmt(&self, regs: &[Named], s: &S, ind: usize, out: &mut String) {
        let pad = format!("{:ind$}", "");
        match s {
            S::Assign(r, part, e) => {
                let reg = &regs[*r as usize % regs.len()];
                let sel = part.and_then(|(a, b)| select(reg.w, a, b));
                out.push_str(&format!("{pad}{} <= {};\n", sel_text(&reg.name, sel), self.top(e)));
            }
            S::If(c, a, b) => {
                out.push_str(&format!("{pad}if ({}) ", self.top(c)));
                self.block(regs, a, ind, out);
                if !b.is_empty() {
                    out.push_str(" else ");
                    self.block(regs, b, ind, out);
                }
                out.push('\n');
            }
            S::Case(sel, arms, default) => {
                out.push_str(&format!("{pad}case ({})\n", self.top(sel)));
                for (labels, body) in arms {
                    let l: Vec<String> = labels.iter().map(|l| self.top(l)).collect();
                    out.push_str(&format!("{pad}  {}: ", l.join(", ")));
                    self.block(regs, body, ind + 2, out);
                    out.push('\n');
                }
                out.push_str(&format!("{pad}  default: "));
                self.block(regs, default, ind + 2, out);
                out.push_str(&format!("\n{pad}endcase\n"));
            }
        }
    }
}

fn range(w: usize) -> String {
    if w == 1 { String::new() } else { format!("[{}:0] ", w - 1) }
}

impl GModule {
    /// The module as Verilog source.
    pub fn render(&self, mode: Parens) -> String {
        let sequential = !self.regs.is_empty();
        let named = |prefix: &str, ws: &mut dyn Iterator<Item = usize>| -> Vec<Named> { ws.enumerate().map(|(k, w)| Named { name: format!("{prefix}{k}"), w }).collect() };
        let inputs = named("i", &mut self.inputs.iter().map(|w| *w as usize));
        let regs = named("r", &mut self.regs.iter().map(|r| r.0 as usize));
        let params = named("P", &mut self.params.iter().map(|p| p.0 as usize));
        let mut ports: Vec<String> = Vec::new();
        if sequential {
            ports.push("input clk".into());
            ports.push("input rst".into());
        }
        ports.extend(inputs.iter().map(|s| format!("input {}{}", range(s.w), s.name)));
        let outs: Vec<Named> = self.outputs.iter().enumerate().map(|(k, (w, _))| Named { name: format!("o{k}"), w: *w as usize }).collect();
        ports.extend(outs.iter().map(|s| format!("output {}{}", range(s.w), s.name)));
        for (s, r) in regs.iter().zip(&self.regs) {
            if r.2 {
                ports.push(format!("output reg {}{}", range(s.w), s.name));
            }
        }
        let mut src = format!("module fz({});\n", ports.join(", "));
        for (p, (w, v, ranged)) in params.iter().zip(&self.params) {
            let v = lit_text(*w as usize, v & mask64(*w as usize));
            if *ranged {
                src.push_str(&format!("  localparam [{}:0] {} = {v};\n", p.w - 1, p.name));
            } else {
                src.push_str(&format!("  localparam {} = {v};\n", p.name));
            }
        }
        for (s, r) in regs.iter().zip(&self.regs) {
            if !r.2 {
                src.push_str(&format!("  reg {}{};\n", range(s.w), s.name));
            }
        }
        // In scope: rst (when there is one), inputs, registers, then wires as
        // they are declared.
        let mut sigs: Vec<Named> = Vec::new();
        if sequential {
            sigs.push(Named { name: "rst".into(), w: 1 });
        }
        sigs.extend(inputs.iter().cloned());
        sigs.extend(regs.iter().cloned());
        let mut nw = 0;
        for wire in &self.wires {
            let sc = Scope { sigs: &sigs, params: &params, mode, max_w: self.max_w };
            let w = wire.w as usize;
            let name = format!("w{nw}");
            nw += 1;
            match (wire.kind, w) {
                (0, _) | (2, 1) => src.push_str(&format!("  wire {}{name} = {};\n", range(w), sc.top(&wire.a))),
                (1, _) => src.push_str(&format!("  wire {}{name};\n  assign {name} = {};\n", range(w), sc.top(&wire.a))),
                (2, _) => {
                    let mid = w / 2;
                    src.push_str(&format!(
                        "  wire {}{name};\n  assign {name}[{}:{mid}] = {};\n  assign {} = {};\n",
                        range(w),
                        w - 1,
                        sc.top(&wire.a),
                        sel_text(&name, Some((mid - 1, 0))),
                        sc.top(&wire.b)
                    ));
                }
                _ => {
                    let w2 = wire.w2 as usize;
                    let second = format!("w{nw}");
                    nw += 1;
                    src.push_str(&format!("  wire {}{name};\n  wire {}{second};\n  assign {{{name}, {second}}} = {};\n", range(w), range(w2), sc.top(&wire.a)));
                    sigs.push(Named { name: name.clone(), w });
                    sigs.push(Named { name: second, w: w2 });
                    continue;
                }
            }
            sigs.push(Named { name, w });
        }
        let sc = Scope { sigs: &sigs, params: &params, mode, max_w: self.max_w };
        for (o, (_, e)) in outs.iter().zip(&self.outputs) {
            src.push_str(&format!("  assign {} = {};\n", o.name, sc.top(e)));
        }
        if sequential {
            src.push_str("  always @(posedge clk) begin\n    if (rst) begin\n");
            for (s, r) in regs.iter().zip(&self.regs) {
                src.push_str(&format!("      {} <= {};\n", s.name, lit_text(s.w, r.1 & mask64(s.w))));
            }
            src.push_str("    end else begin\n");
            sc.stmts(&regs, &self.body, 6, &mut src);
            src.push_str("    end\n  end\n");
        }
        src.push_str("endmodule\n");
        src
    }
}
