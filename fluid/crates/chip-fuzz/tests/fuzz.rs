//! Short fixed-seed fuzzing runs, for every change. Long campaigns and the
//! external oracles: `cargo run --release -p chip-fuzz -- ...` (see
//! analysis/chip_fuzz.md).

use chip::equiv::check;
use chip::rtl::parse;
use chip::synth::synthesize;
use chip_fuzz::designs::BUNDLED;
use chip_fuzz::gen::{Features, Parens};
use chip_fuzz::mutate::{apply, mutations};
use chip_fuzz::run::{design_campaign, quiet_panics, stimulus_campaign, StimOpts};

const SEED: u64 = 1;

#[test]
fn bundled_designs_agree_with_their_netlists_on_random_sequences() {
    quiet_panics();
    for (name, src) in BUNDLED {
        let m = parse(src).unwrap();
        let n = synthesize(&m).unwrap();
        for from_reset in [false, true] {
            let r = stimulus_campaign(&m, &n, SEED, 128, StimOpts { from_reset, ..StimOpts::default() });
            println!("{name}: {} cases, {} cycles{}", r.cases, r.cycles, if from_reset { ", from reset" } else { "" });
            if let Some(f) = r.failure {
                panic!("{name}: [{}] {}\nminimal stimulus: {:?}", f.class, f.reason, f.minimal);
            }
        }
    }
}

#[test]
fn random_modules_agree_with_their_netlists() {
    quiet_panics();
    let r = design_campaign(SEED, 1000, Features::ALL, None);
    println!("{:?}", r.stats);
    if let Some(f) = r.failure {
        panic!("[{}] {}\n{}", f.class, f.reason, f.minimal.module.render(Parens::Minimal));
    }
    assert_eq!(r.stats.cases, 1000);
}

/// The fuzzer is not vacuous: on single-gate mutants of the traffic light
/// (where the exhaustive check says which mutants change the function), it
/// raises no false alarm, catches nearly every real fault, and shrinks what
/// it catches to a few cycles.
#[test]
fn wrong_gates_are_caught_and_shrunk() {
    quiet_panics();
    let (_, src) = BUNDLED.iter().find(|d| d.0 == "light").unwrap();
    let m = parse(src).unwrap();
    let n = synthesize(&m).unwrap();
    let all = mutations(&n);
    let (mut real, mut caught, mut longest) = (0, 0, 0);
    for mu in all.iter().step_by(all.len() / 60) {
        let mn = apply(&n, *mu);
        let eq = check(&m, &mn, 0).unwrap();
        assert!(eq.exhaustive);
        let r = stimulus_campaign(&m, &mn, SEED, 64, StimOpts::default());
        if let Some(f) = &r.failure {
            assert!(eq.mismatch.is_some(), "{mu}: a false alarm on an equivalent netlist: {}", f.reason);
            caught += 1;
            longest = longest.max(f.minimal.cycles.len());
        }
        real += eq.mismatch.is_some() as usize;
    }
    println!("{caught} of {real} function-changing mutants caught; longest shrunk trace {longest} cycles");
    assert!(real >= 40 && caught * 100 >= real * 90, "{caught} of {real}");
    assert!(longest <= 32);
}
