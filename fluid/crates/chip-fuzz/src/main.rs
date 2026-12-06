//! `chip-fuzz`: long fuzzing campaigns (the tests run short fixed-seed ones).
//!
//! ```text
//! chip-fuzz stimulus [--seed S] [--cases N] [--cycles C] [--design NAME] [--from-reset] [--reset-one-in K]
//! chip-fuzz designs  [--seed S] [--cases N] [--oracle icarus,yosys,netlist|both|all] [--no-params] [--no-wide-literals] [--no-case-exprs] [--no-negated-ops] [--wide] [--max-load-ff F]
//! chip-fuzz mutants  [--seed S] [--cases N] [--cycles C] [--design NAME] [--mutants M] [--threads T] [--from-reset] [--reset-one-in K] [--no-shrink]
//! ```

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use chip::equiv::check;
use chip::rtl::parse;
use chip::synth::synthesize;
use chip_fuzz::designs::BUNDLED;
use chip_fuzz::gen::{Features, Parens};
use chip_fuzz::mutate::{apply, mutations};
use chip_fuzz::oracle::Oracle;
use chip_fuzz::run::{design_campaign, quiet_panics, stimulus_campaign, stimulus_of, StimOpts};
use chip_fuzz::sim::{data_inputs, mask, Stimulus};

struct Args(Vec<String>);

impl Args {
    fn flag(&self, f: &str) -> bool {
        self.0.iter().any(|a| a == f)
    }
    fn get<T: std::str::FromStr>(&self, f: &str, default: T) -> T {
        match self.0.iter().position(|a| a == f) {
            Some(i) => self.0.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or_else(|| die(&format!("{f} needs a value"))),
            None => default,
        }
    }
    fn str(&self, f: &str) -> Option<String> {
        self.0.iter().position(|a| a == f).map(|i| self.0.get(i + 1).cloned().unwrap_or_else(|| die(&format!("{f} needs a value"))))
    }
}

fn die(msg: &str) -> ! {
    eprintln!("{msg}");
    std::process::exit(2)
}

fn show_stimulus(s: &Stimulus, names: &[(String, usize)]) -> String {
    let mut t = format!("  initial state {:x?}\n", s.init);
    for (k, c) in s.cycles.iter().enumerate() {
        let v: Vec<String> = names.iter().zip(c).map(|((n, w), v)| format!("{n}={:#x}", v & mask(*w))).collect();
        t.push_str(&format!("  cycle {k}: {}\n", v.join(" ")));
    }
    t
}

fn designs_named(name: Option<String>) -> Vec<(&'static str, &'static str)> {
    let d: Vec<_> = BUNDLED.iter().copied().filter(|(n, _)| name.as_deref().is_none_or(|x| x == *n)).collect();
    if d.is_empty() {
        die(&format!("no bundled design {name:?}; have {:?}", BUNDLED.iter().map(|d| d.0).collect::<Vec<_>>()));
    }
    d
}

fn stimulus(a: &Args) -> bool {
    let (seed, cases, cycles) = (a.get("--seed", 1u64), a.get("--cases", 256u32), a.get("--cycles", 64usize));
    let mut ok = true;
    for (name, src) in designs_named(a.str("--design")) {
        let m = parse(src).unwrap();
        let n = synthesize(&m).unwrap();
        let r = stimulus_campaign(&m, &n, seed, cases, StimOpts { max_cycles: cycles, from_reset: a.flag("--from-reset"), reset_one_in: a.get("--reset-one-in", 8u32), shrink: true });
        println!("stimulus {name}: seed {seed}, {} cases, {} cycles, {}", r.cases, r.cycles, if r.failure.is_none() { "no mismatch" } else { "MISMATCH" });
        if let Some(f) = r.failure {
            ok = false;
            println!("  [{}] found at case {}; minimal: {}\n{}", f.class, f.found_at, f.reason, show_stimulus(&f.minimal, &data_inputs(&m)));
        }
    }
    ok
}

fn designs(a: &Args) -> bool {
    let (seed, cases) = (a.get("--seed", 1u64), a.get("--cases", 1000u32));
    let features = Features { params: !a.flag("--no-params"), wide_literals: !a.flag("--no-wide-literals"), case_expr_labels: !a.flag("--no-case-exprs"), wide: a.flag("--wide"), negated_ops: !a.flag("--no-negated-ops") };
    // A lower fan-out limit, so that random modules need inverter trees.
    let ff = a.str("--max-load-ff").map(|v| v.parse::<f64>().unwrap_or_else(|_| die("--max-load-ff needs a number of fF")));
    let plan = ff.map(chip::buffer::Plan::with_max_load_ff).unwrap_or_default();
    let oracle_name = a.str("--oracle");
    let oracle = oracle_name.as_deref().map(|o| {
        let o = o.replace("all", "icarus,yosys,netlist").replace("both", "icarus,yosys");
        let parts: Vec<&str> = o.split(',').collect();
        if parts.iter().any(|p| !matches!(*p, "icarus" | "yosys" | "netlist")) {
            die("--oracle takes a list of icarus, yosys, netlist (or both = icarus,yosys; all)");
        }
        let mut o = Oracle::new(parts.contains(&"icarus"), parts.contains(&"yosys"), parts.contains(&"netlist")).unwrap_or_else(|e| die(&e));
        o.max_load_ff = ff;
        o
    });
    let t = std::time::Instant::now();
    let r = design_campaign(seed, cases, features, oracle.as_ref(), &plan);
    let s = &r.stats;
    println!(
        "designs: seed {seed}, {} modules passed ({} sequential, {} also checked exhaustively, {} against {}, {} with fan-out repaired at {:.0} fF), {} cycles, {:.0} cells per module, {:.1} s; {features:?}",
        s.cases,
        s.sequential,
        s.exhaustive,
        s.oracle,
        oracle_name.as_deref().unwrap_or("no external oracle"),
        s.repaired,
        plan.max_load * 1e15,
        s.cycles,
        s.cells as f64 / s.cases.max(1) as f64,
        t.elapsed().as_secs_f64()
    );
    match r.failure {
        None => {
            println!("  no mismatch");
            true
        }
        Some(f) => {
            let src = f.minimal.module.render(Parens::Minimal);
            println!("  MISMATCH [{}] at case {}; minimal case: {}\n{src}", f.class, f.found_at, f.reason);
            if let Ok(m) = parse(&src) {
                let force = f.class == "oracle";
                println!("{}", show_stimulus(&stimulus_of(&f.minimal, &m, force), &data_inputs(&m)));
            }
            false
        }
    }
}

#[derive(Clone, Default)]
struct MutantResult {
    /// (cases to detection, first diverging cycle, shrunk length)
    fuzz: Option<(u64, usize, usize)>,
    check: bool,
    exhaustive: bool,
    /// Some input sequence from reset shows the fault (when the reachable
    /// states could be enumerated).
    from_reset: Option<bool>,
    /// The faulty cell reaches no output (`mutate::live`).
    dead: bool,
}

fn quantiles(mut v: Vec<usize>) -> String {
    if v.is_empty() {
        return "-".into();
    }
    v.sort();
    format!("median {}, 90th pct {}, max {}", v[v.len() / 2], v[v.len() * 9 / 10], v[v.len() - 1])
}

fn mutants(a: &Args) -> bool {
    let (seed, cases, cycles, threads) = (a.get("--seed", 1u64), a.get("--cases", 64u32), a.get("--cycles", 64usize), a.get("--threads", 4usize));
    let from_reset = a.flag("--from-reset");
    let reset_one_in = a.get("--reset-one-in", 8u32);
    let opts = StimOpts { max_cycles: cycles, from_reset, reset_one_in, shrink: !a.flag("--no-shrink") };
    for (name, src) in designs_named(Some(a.str("--design").unwrap_or_else(|| "mini8".into()))) {
        let m = parse(src).unwrap();
        let n = synthesize(&m).unwrap();
        let mut all = mutations(&n);
        let total = all.len();
        // A seeded shuffle, then the first M.
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        for i in (1..all.len()).rev() {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            all.swap(i, (x % (i as u64 + 1)) as usize);
        }
        all.truncate(a.get("--mutants", total));
        // Ground truth for faults seen from reset, where it can be enumerated.
        let reach = chip_fuzz::sim::reachable(&m, 200_000, 12);
        let live = chip_fuzz::mutate::live(&n);
        let results = Mutex::new(vec![MutantResult::default(); all.len()]);
        let next = AtomicUsize::new(0);
        let example = Mutex::new(None);
        std::thread::scope(|sc| {
            for _ in 0..threads.max(1) {
                sc.spawn(|| loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= all.len() {
                        break;
                    }
                    let mn = apply(&n, all[i]);
                    let r = stimulus_campaign(&m, &mn, seed, cases, opts);
                    let eq = check(&m, &mn, 20_000).unwrap();
                    let fuzz = r.failure.as_ref().map(|f| (f.found_at, r.first_cycle.unwrap_or(0), f.minimal.cycles.len()));
                    if let Some(f) = r.failure {
                        example.lock().unwrap().get_or_insert((all[i], f));
                    }
                    let from_reset = reach.as_ref().map(|(states, vectors)| states.iter().any(|s| vectors.iter().any(|v| chip_fuzz::sim::step_differs(&m, &mn, s, v).unwrap())));
                    results.lock().unwrap()[i] = MutantResult { fuzz, check: eq.mismatch.is_some(), exhaustive: eq.exhaustive, from_reset, dead: !live[all[i].inst()] };
                });
            }
        });
        let res = results.into_inner().unwrap();
        let caught = res.iter().filter(|r| r.fuzz.is_some()).count();
        let by_check = res.iter().filter(|r| r.check).count();
        let either = res.iter().filter(|r| r.check || r.fuzz.is_some()).count();
        let fuzz_only = res.iter().filter(|r| !r.check && r.fuzz.is_some()).count();
        let check_only = res.iter().filter(|r| r.check && r.fuzz.is_none()).count();
        let exhaustive = res.first().is_some_and(|r| r.exhaustive);
        println!(
            "mutants {name}: seed {seed}, {} of {total} mutants, {cases} cases of up to {cycles} cycles each, {}, reset {}",
            res.len(),
            if from_reset { "every case starting with a reset" } else { "random start state" },
            if reset_one_in == 0 { "never after that".to_string() } else { format!("one cycle in {reset_one_in}") }
        );
        println!("  caught by the stimulus fuzzer: {caught}");
        println!(
            "  caught by the single-step check ({}): {by_check}{}",
            if exhaustive { "exhaustive" } else { "20 000 sampled points" },
            if exhaustive { ", which is every mutant that changes the function" } else { "" }
        );
        println!("  fuzzer only: {fuzz_only}; check only: {check_only}; either: {either}; neither: {}", res.len() - either);
        if let Some((states, _)) = &reach {
            let visible = res.iter().filter(|r| r.from_reset == Some(true)).count();
            let caught_visible = res.iter().filter(|r| r.from_reset == Some(true) && r.fuzz.is_some()).count();
            let invisible_caught = res.iter().filter(|r| r.from_reset == Some(false) && r.fuzz.is_some()).count();
            println!(
                "  visible from reset (all {} reachable states x every input, enumerated): {visible}; of those caught by the fuzzer: {caught_visible}; caught though invisible from reset: {invisible_caught}",
                states.len()
            );
        }
        let dead: Vec<_> = res.iter().filter(|r| r.dead).collect();
        println!(
            "  in logic that reaches no output (seen only in register state): {}; caught by the fuzzer: {}; visible from reset: {}",
            dead.len(),
            dead.iter().filter(|r| r.fuzz.is_some()).count(),
            dead.iter().filter(|r| r.from_reset == Some(true)).count()
        );
        let f: Vec<_> = res.iter().filter_map(|r| r.fuzz).collect();
        println!("  cases to detection: {}", quantiles(f.iter().map(|x| x.0 as usize).collect()));
        println!("  first diverging cycle: {}", quantiles(f.iter().map(|x| x.1).collect()));
        if !a.flag("--no-shrink") {
            println!("  shrunk trace length (cycles): {}", quantiles(f.iter().map(|x| x.2).collect()));
        }
        if let Some((mu, f)) = example.into_inner().unwrap() {
            println!("  example: {mu}: {}\n{}", f.reason, show_stimulus(&f.minimal, &data_inputs(&m)));
        }
    }
    true
}

fn main() {
    let a = Args(std::env::args().skip(1).collect());
    quiet_panics();
    let ok = match a.0.first().map(|s| s.as_str()) {
        Some("stimulus") => stimulus(&a),
        Some("designs") => designs(&a),
        Some("mutants") => mutants(&a),
        _ => die("usage: chip-fuzz stimulus|designs|mutants [--seed S] [--cases N] ... (see src/main.rs)"),
    };
    std::process::exit(if ok { 0 } else { 1 })
}
