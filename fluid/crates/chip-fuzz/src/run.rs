//! Campaigns: proptest runners with a fixed seed, statistics, and the
//! minimal failing case when there is one.

use std::cell::{Cell, RefCell};
use std::panic::{catch_unwind, AssertUnwindSafe};

use proptest::test_runner::{Config, RngSeed, TestCaseError, TestError, TestRunner};

use chip::equiv::check;
use chip::rtl::{parse, Module};
use chip::buffer::{self, Plan};
use chip::synth::{synthesize_unbuffered, Netlist};

use crate::gen::{case, Case, Features, Parens};
use crate::oracle::Oracle;
use crate::reduce::reduce;
use crate::sim::{cosim, data_inputs, registers, Stimulus};
use crate::stim::stimulus;

thread_local!(static QUIET: Cell<bool> = const { Cell::new(false) });

/// Keep the panic hook from printing panics that a campaign catches and
/// reports as findings (shrinking can panic thousands of times).
pub fn quiet_panics() {
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        if !QUIET.with(|q| q.get()) {
            prev(info)
        }
    }));
}

/// Shrinking time limit (ms) when every check runs external tools.
pub const ORACLE_SHRINK_MS: u32 = 90_000;

pub fn config(seed: u64, cases: u32, shrink_ms: u32) -> Config {
    Config { cases, rng_seed: RngSeed::Fixed(seed), failure_persistence: None, max_shrink_iters: 20_000, max_shrink_time: shrink_ms, ..Config::default() }
}

/// A failure: its class, the reason for the minimal case, and that case.
#[derive(Debug)]
pub struct Failure<T> {
    pub class: String,
    pub reason: String,
    pub minimal: T,
    /// Cases generated up to and including the first failing one.
    pub found_at: u64,
}

/// Run `test` on `cases` values of `strategy`. Shrinking keeps to the class
/// of the first failure, so a minimal case shows the same bug, not a
/// different one met on the way. `test` is told whether the run is still
/// searching (false while shrinking), to keep statistics.
fn campaign<S: proptest::strategy::Strategy>(
    seed: u64,
    cases: u32,
    shrink_ms: u32,
    strategy: &S,
    test: impl Fn(&S::Value, bool) -> Result<(), (String, String)>,
) -> (u64, Option<Failure<S::Value>>) {
    let mut cfg = config(seed, cases, shrink_ms);
    if shrink_ms == 0 {
        cfg.max_shrink_iters = 0;
    }
    let mut runner = TestRunner::new(cfg);
    let first: RefCell<Option<String>> = RefCell::new(None);
    let calls = Cell::new(0u64);
    let found = Cell::new(0u64);
    let r = runner.run(strategy, |v| {
        let searching = first.borrow().is_none();
        if searching {
            calls.set(calls.get() + 1);
        }
        QUIET.with(|q| q.set(true));
        let r = catch_unwind(AssertUnwindSafe(|| test(&v, searching)));
        QUIET.with(|q| q.set(false));
        let r = r.unwrap_or_else(|p| {
            let msg = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
            Err(("panic".into(), msg))
        });
        match r {
            Ok(()) => Ok(()),
            Err((class, msg)) => {
                let mut f = first.borrow_mut();
                match &*f {
                    None => {
                        *f = Some(class.clone());
                        found.set(calls.get());
                    }
                    Some(c) if *c != class => return Ok(()),
                    _ => {}
                }
                Err(TestCaseError::fail(format!("[{class}] {msg}")))
            }
        }
    });
    let run = calls.get();
    match r {
        Ok(()) => (run, None),
        Err(TestError::Fail(reason, minimal)) => {
            (run, Some(Failure { class: first.into_inner().unwrap_or_default(), reason: reason.to_string(), minimal, found_at: found.get() }))
        }
        Err(TestError::Abort(reason)) => panic!("campaign aborted: {reason}"),
    }
}

// ------------------------------------------------------- stimulus fuzzing

pub struct StimulusReport {
    pub cases: u64,
    pub cycles: u64,
    pub failure: Option<Failure<Stimulus>>,
    /// The cycle of the first divergence in the first failing case.
    pub first_cycle: Option<usize>,
}

/// How stimulus campaigns draw their sequences.
#[derive(Clone, Copy, Debug)]
pub struct StimOpts {
    pub max_cycles: usize,
    /// Assert reset in cycle 0.
    pub from_reset: bool,
    /// Assert reset one cycle in this many at random (0: never).
    pub reset_one_in: u32,
    /// Shrink a failure (long sequences shrink slowly).
    pub shrink: bool,
}

impl Default for StimOpts {
    fn default() -> Self {
        StimOpts { max_cycles: 64, from_reset: false, reset_one_in: 8, shrink: true }
    }
}

/// Random input and reset sequences on a fixed design, RTL against `n`.
pub fn stimulus_campaign(m: &Module, n: &Netlist, seed: u64, cases: u32, o: StimOpts) -> StimulusReport {
    let cycles = Cell::new(0u64);
    let first_cycle = Cell::new(None);
    let (run, failure) = campaign(seed, cases, if o.shrink { 600_000 } else { 0 }, &stimulus(m, o.max_cycles, o.from_reset, o.reset_one_in), |s, searching| {
        if searching {
            cycles.set(cycles.get() + s.cycles.len() as u64);
        }
        match cosim(m, n, s) {
            Ok(None) => Ok(()),
            Ok(Some(d)) => {
                if searching {
                    first_cycle.set(Some(d.cycle));
                }
                Err(("cosim".into(), d.to_string()))
            }
            Err(e) => Err(("rtl".into(), e)),
        }
    });
    StimulusReport { cases: run, cycles: cycles.get(), failure, first_cycle: first_cycle.get() }
}

// --------------------------------------------------------- design fuzzing

#[derive(Default, Debug, Clone)]
pub struct DesignStats {
    pub cases: u64,
    pub sequential: u64,
    /// Small enough (≤ `EXHAUSTIVE_BITS` input + state bits) to check every
    /// (input, state) point as well.
    pub exhaustive: u64,
    pub cycles: u64,
    pub cells: u64,
    pub oracle: u64,
    /// Modules whose netlist needed fan-out repair (`chip::buffer`).
    pub repaired: u64,
}

/// Exhaustive single-step check when input + state bits are at most this.
pub const EXHAUSTIVE_BITS: usize = 12;

/// The stimulus a generated case applies to its parsed module. With
/// `force_reset` the reset is asserted in cycle 0 (for four-state oracles).
pub fn stimulus_of(c: &Case, m: &Module, force_reset: bool) -> Stimulus {
    let ins = data_inputs(m);
    let cycles = c
        .cycles
        .iter()
        .enumerate()
        .map(|(t, (roll, vals))| {
            ins.iter()
                .map(|(name, _)| match name.strip_prefix('i').and_then(|k| k.parse::<usize>().ok()) {
                    Some(k) => vals[k % vals.len()] as u128,
                    None => (roll % 8 == 0 || (force_reset && t == 0)) as u128,
                })
                .collect()
        })
        .collect();
    Stimulus { init: c.init.iter().map(|&v| v as u128).collect(), cycles }
}

/// Every check on one generated case; `Err((class, report))` on a finding.
pub fn check_case(c: &Case, oracle: Option<&Oracle>, plan: &Plan, stats: Option<&RefCell<DesignStats>>) -> Result<(), (String, String)> {
    let e = |class: &str| {
        let class = class.to_string();
        move |msg: String| (class, msg)
    };
    let src = c.module.render(Parens::Minimal);
    let m = parse(&src).map_err(e("parse"))?;
    let full = parse(&c.module.render(Parens::Full)).map_err(e("parse"))?;
    if m != full {
        return Err(("parens".into(), "minimal and full parenthesisation parse differently".into()));
    }
    // As chip::synth::synthesize_with does, keeping the repair's report.
    let (n, fix) = buffer::repair(synthesize_unbuffered(&m).map_err(e("synth"))?, &buffer::PinCaps::model(), plan);
    let stim = stimulus_of(c, &m, false);
    if let Some(d) = cosim(&m, &n, &stim).map_err(e("rtl"))? {
        return Err(("cosim".into(), d.to_string()));
    }
    let bits: usize = data_inputs(&m).iter().chain(registers(&m).iter()).map(|x| x.1).sum();
    let exhaustive = bits <= EXHAUSTIVE_BITS;
    if exhaustive {
        if let Some(x) = check(&m, &n, 0).map_err(e("rtl"))?.mismatch {
            return Err(("equiv".into(), x));
        }
    }
    if let Some(o) = oracle {
        o.compare(&m, &src, &stimulus_of(c, &m, true)).map_err(|(class, msg)| (class.to_string(), msg))?;
    }
    if let Some(s) = stats {
        let mut s = s.borrow_mut();
        s.cases += 1;
        s.sequential += !m.regs.is_empty() as u64;
        s.exhaustive += exhaustive as u64;
        s.cycles += stim.cycles.len() as u64;
        s.cells += (n.comb.insts.len() + n.flops.len()) as u64;
        s.oracle += oracle.is_some() as u64;
        s.repaired += (fix.nets > 0) as u64;
    }
    Ok(())
}

fn checked(c: &Case, oracle: Option<&Oracle>, plan: &Plan) -> Result<(), (String, String)> {
    QUIET.with(|q| q.set(true));
    let r = catch_unwind(AssertUnwindSafe(|| check_case(c, oracle, plan, None)));
    QUIET.with(|q| q.set(false));
    r.unwrap_or_else(|p| Err(("panic".into(), p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default())))
}

/// The class of the failure `c` shows, if any (a panic is class `panic`).
pub fn failure_class(c: &Case, oracle: Option<&Oracle>, plan: &Plan) -> Option<String> {
    checked(c, oracle, plan).err().map(|e| e.0)
}

fn failure_reason(c: &Case, oracle: Option<&Oracle>, plan: &Plan) -> String {
    checked(c, oracle, plan).err().map(|(class, msg)| format!("[{class}] {msg}")).unwrap_or_default()
}

pub struct DesignReport {
    pub stats: DesignStats,
    pub failure: Option<Failure<Case>>,
}

/// Random modules, each synthesised (with fan-out repair by `plan`) and
/// compared.
pub fn design_campaign(seed: u64, cases: u32, features: Features, oracle: Option<&Oracle>, plan: &Plan) -> DesignReport {
    let stats = RefCell::new(DesignStats::default());
    let shrink_ms = if oracle.is_some() { ORACLE_SHRINK_MS } else { 600_000 };
    let (_, failure) = campaign(seed, cases, shrink_ms, &case(features), |c, searching| check_case(c, oracle, plan, if searching { Some(&stats) } else { None }));
    // Proptest's shrinking, then the reducer, keeping to the same class.
    let failure = failure.map(|f| {
        let budget = std::time::Duration::from_millis(shrink_ms as u64);
        let minimal = reduce(f.minimal, budget, &|c| failure_class(c, oracle, plan).as_deref() == Some(f.class.as_str()));
        let reason = failure_reason(&minimal, oracle, plan);
        Failure { minimal, reason, ..f }
    });
    DesignReport { stats: stats.into_inner(), failure }
}
