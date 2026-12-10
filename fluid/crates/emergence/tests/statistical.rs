//! Statistical claims: the `Statistical` rigor, `Measurement` z-score checks,
//! and audits that test a rung's miss rate instead of each miss.
//!
//! The model rung adds Gaussian noise of a known standard deviation to an
//! exact value, so whether its error bars are right is known exactly.

use emergence::*;

/// SplitMix64 hash of `seed`, as a uniform number in (0, 1).
fn uniform(seed: u64) -> f64 {
    let mut z = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    (((z ^ (z >> 31)) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
}

/// A standard normal variate from a seed (Box-Muller).
fn gauss(seed: u64) -> f64 {
    let (u1, u2) = (uniform(2 * seed), uniform(2 * seed + 1));
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

/// A "Monte Carlo" rung for `exp(x)` with true noise `sigma` that claims a
/// standard error of `claimed`, plus `exp` itself as the reference.
fn noisy_ladder(sigma: f64, claimed: f64) -> Ladder<(f64, u64), f64> {
    let mut l = Ladder::new("noisy-exp", |a: &f64, b: &f64| (a - b).abs());
    l.push(
        FnRung::new(
            "monte-carlo",
            |_| 1.0,
            |_: &(f64, u64)| Assessment::Deferred,
            move |&(x, seed): &(f64, u64)| x.exp() + sigma * gauss(seed),
        )
        .with_certificate(move |_, _| Some(Claim::statistical(claimed))),
    );
    let r = l.push(FnRung::new(
        "exact",
        |_| 100.0,
        |&(x, _): &(f64, u64)| Assessment::Claim(Claim::rigorous(2.0 * f64::EPSILON * x.exp())),
        |&(x, _): &(f64, u64)| x.exp(),
    ));
    l.reference(r).audit(Audit::Every(1))
}

#[test]
fn statistical_rigor_sits_between_asymptotic_and_validated() {
    assert!(Rigor::Asymptotic < Rigor::Statistical);
    assert!(Rigor::Statistical < Rigor::Validated);
    assert_eq!(Rigor::Statistical.name(), "statistical");
    let c = Claim::statistical(2e-4);
    assert_eq!(c.rigor, Rigor::Statistical);
    assert!((c.error - 6e-4).abs() < 1e-18);
    assert!((c.sigma().unwrap() - 2e-4).abs() < 1e-18);
    assert_eq!(Claim::validated(1.0).sigma(), None);
    assert!(c.meets(&Request::with_rigor(1e-3, Rigor::Statistical)));
    assert!(c.meets(&Request::new(1e-3)));
    assert!(!c.meets(&Request::with_rigor(1e-3, Rigor::Validated)));
    assert!(!c.meets(&Request::with_rigor(5e-4, Rigor::Statistical)));
    // A statistical part makes a sum statistical.
    assert_eq!(c.plus(Claim::rigorous(1e-9)).rigor, Rigor::Statistical);
    // 2 (1 - Phi(3)) from the normal table.
    assert!((STATISTICAL_MISS_RATE - 0.002_699_796).abs() < 1e-9);
}

#[test]
fn measurement_from_batches_and_z_scores() {
    // Batches 1..=5: mean 3, sample variance 2.5, standard error sqrt(0.5).
    let m = Measurement::from_batches(&[1.0, 2.0, 3.0, 4.0, 5.0], "five batches");
    assert_eq!(m.value, 3.0);
    assert!((m.sigma - 0.5f64.sqrt()).abs() < 1e-15);
    assert_eq!(m.batches, 5);
    assert!((m.sigma_uncertainty() - 1.0 / 8f64.sqrt()).abs() < 1e-15);
    assert!(m.agreement().is_none());

    // Against an exact value: z = (3 - 1) / sqrt(0.5) = 2.83, agrees.
    let a = m.clone().against(Reference::exact(1.0, "test")).agreement().unwrap();
    assert!((a.difference - 2.0).abs() < 1e-15);
    assert!((a.z - 2.0 / 0.5f64.sqrt()).abs() < 1e-12);
    assert!(a.agrees);
    // Against 0: z = 4.24, disagrees.
    let a = m.clone().against(Reference::exact(0.0, "test")).agreement().unwrap();
    assert!(!a.agrees);

    // A published uncertainty adds in quadrature: sqrt(0.5 + 0.5) = 1.
    let a = m.clone().against(Reference::published(0.0, 0.5f64.sqrt(), "test")).agreement().unwrap();
    assert!((a.sigma - 1.0).abs() < 1e-15);
    assert!((a.z - 3.0).abs() < 1e-12 && a.agrees);

    let c = m.claim();
    assert_eq!(c.rigor, Rigor::Statistical);
    assert!((c.error - 3.0 * m.sigma).abs() < 1e-15);
    let s = m.against(Reference::exact(0.0, "zero")).summary();
    assert!(s.contains("DISAGREES") && s.contains("[zero]"), "{s}");
}

#[test]
fn binomial_tail_against_closed_forms() {
    let p = 0.3;
    for n in [1u64, 5, 40] {
        // P(X >= 1) = 1 - (1-p)^n; P(X >= n) = p^n.
        assert!((binomial_upper_tail(n, 1, p) - (1.0 - (1.0 - p).powi(n as i32))).abs() < 1e-14);
        assert!((binomial_upper_tail(n, n, p) - p.powi(n as i32)).abs() < 1e-12);
    }
    // P(X >= 2), n = 10, p = 1/2: 1 - 11/1024.
    assert!((binomial_upper_tail(10, 2, 0.5) - (1.0 - 11.0 / 1024.0)).abs() < 1e-14);
    assert_eq!(binomial_upper_tail(10, 0, 0.5), 1.0);
    assert_eq!(binomial_upper_tail(10, 11, 0.5), 0.0);
    // Large n stays finite: 3 misses in 10^6 audits is far below the
    // expected 2700, so the tail is 1.
    assert!((binomial_upper_tail(1_000_000, 3, STATISTICAL_MISS_RATE) - 1.0).abs() < 1e-12);
}

#[test]
fn correct_error_bars_miss_at_the_nominal_rate_and_are_not_recalibrated() {
    let sigma = 1e-3;
    let ladder = noisy_ladder(sigma, sigma);
    let req = Request::with_rigor(1.0, Rigor::Statistical);
    let n = 4000u64;
    let mut misses = 0;
    for i in 0..n {
        let x = 2.0 * uniform(1_000_000 + i) - 1.0;
        let s = ladder.solve(&(x, i), req);
        assert!(s.met && s.rung == 0);
        assert_eq!(s.claim.rigor, Rigor::Statistical);
        if s.audited.unwrap() > s.claim.error {
            misses += 1;
        }
    }
    let st = &ladder.stats()[0];
    assert_eq!(st.audits, n);
    assert_eq!(st.violations, misses);
    // Expected 4000 * 0.0027 = 10.8 misses; some misses must occur, and the
    // engine must not treat them as a broken error bar.
    assert!((1..=25).contains(&misses), "misses {misses}");
    assert_eq!(st.safety, 1.0, "a correct statistical rung was recalibrated");
    println!("{}", ladder.report());
}

#[test]
fn error_bars_three_times_too_small_are_caught_and_recalibrated() {
    let sigma = 1e-3;
    let ladder = noisy_ladder(sigma, sigma / 3.0);
    let req = Request::with_rigor(1.0, Rigor::Statistical);
    let n = 4000u64;
    let mut late_misses = 0;
    for i in 0..n {
        let x = 2.0 * uniform(2_000_000 + i) - 1.0;
        let s = ladder.solve(&(x, 10_000_000 + i), req);
        if i >= n - 1000 && s.audited.unwrap() > s.claim.error {
            late_misses += 1;
        }
    }
    let st = &ladder.stats()[0];
    // A claimed 3-sigma band that is really 1 sigma wide is missed ~32% of
    // the time; two misses in the first few audits already fail the
    // binomial test, so few misses get through before the bars are right.
    assert!((2..=40).contains(&st.violations), "violations {}", st.violations);
    // The true error bar is 3 times the claimed one: calibration must widen
    // it at least that much ...
    assert!(st.safety >= 3.0, "safety {}", st.safety);
    // ... after which the misses are back near the nominal 0.27%.
    assert!(late_misses <= 10, "late misses {late_misses} of 1000");
    println!("{}", ladder.report());
}
