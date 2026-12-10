//! Percolation against exact and published answers, at test-sized runs.
//!
//! The full-size runs (larger lattices, more samples, finite-size fits) are
//! in `examples/percolation_study.rs` and `analysis/percolation.md`. Here
//! every check is a z-test through `emergence::Measurement`, so a bias or a
//! wrong error bar fails the test.

use emergence::{Assessment, Audit, FnRung, Ladder, Measurement, Reference, Request, Rigor};
use statmech::graph::{erdos_renyi, random_regular, Lattice};
use statmech::known;
use statmech::percolation::{crossing, largest_crossing, sweep, wrapping_run, Kind};
use statmech::selfdual::{choose, crossing_counts, self_dual};

const THREADS: usize = 4;

fn check(m: &Measurement) {
    let a = m.agreement().unwrap();
    println!("{}: {}", m.method, m.summary());
    assert!(a.agrees, "{}: {}", m.method, m.summary());
}

#[test]
fn self_dual_crossing_counts_match_the_lean_file() {
    let n2 = crossing_counts(2, 1);
    assert_eq!(n2, vec![0, 0, 2, 8, 5, 1]);
    let n3 = crossing_counts(3, THREADS);
    assert_eq!(n3, vec![0, 0, 0, 3, 38, 209, 627, 1089, 1078, 677, 283, 78, 13, 1]);
    for c in [&n2, &n3] {
        assert!(self_dual(c));
        let m = c.len() - 1;
        assert_eq!(c.iter().sum::<u64>(), 1 << (m - 1));
    }
    // The Wheatstone bridge's reliability polynomial 2p^2 + 2p^3 - 5p^4 +
    // 2p^5, from the counts.
    for &p in &[0.1, 0.37, 0.5, 0.8] {
        let q: f64 = 1.0 - p;
        let from_counts: f64 = (0..=5).map(|k| n2[k] as f64 * p.powi(k as i32) * q.powi(5 - k as i32)).sum();
        let poly = 2.0 * p.powi(2) + 2.0 * p.powi(3) - 5.0 * p.powi(4) + 2.0 * p.powi(5);
        assert!((from_counts - poly).abs() < 1e-15);
    }
    assert_eq!(choose(13, 6), 1716);
}

#[test]
fn square_lattice_wrapping_thresholds() {
    // Bond: p_L solving R_L(p) = R_h, against Kesten's exact 1/2.
    let run = wrapping_run(&Lattice::Square.build(32), Kind::Bond, 6400, 32, THREADS, 1);
    let (p, se) = run.threshold(known::SQUARE_TORUS_R_H);
    let bond = Measurement::new(p, se, 32, "square bond, L = 32, R_L(p) = R_h").against(Reference::exact(known::SQUARE_BOND_PC, "Kesten 1980"));
    check(&bond);
    assert!(se < 4e-4, "se {se}");
    // Site, against the published 0.59274605079210(2).
    let run = wrapping_run(&Lattice::Square.build(32), Kind::Site, 6400, 32, THREADS, 2);
    let (p, se) = run.threshold(known::SQUARE_TORUS_R_H);
    let site = Measurement::new(p, se, 32, "square site, L = 32, R_L(p) = R_h")
        .against(Reference::published(known::SQUARE_SITE_PC, known::SQUARE_SITE_PC_SIGMA, "Jacobsen 2015"));
    check(&site);
}

#[test]
fn crossing_curves_find_thresholds_without_the_universal_value() {
    // Square bond: L = 16 and 32 cross at p_c, at height R_h.
    let a = wrapping_run(&Lattice::Square.build(16), Kind::Bond, 6400, 32, THREADS, 3);
    let b = wrapping_run(&Lattice::Square.build(32), Kind::Bond, 6400, 32, THREADS, 4);
    let ((p, sp), (r, sr)) = crossing(&a, &b);
    check(&Measurement::new(p, sp, 32, "square bond, crossing L = 16/32").against(Reference::exact(0.5, "Kesten 1980")));
    check(&Measurement::new(r, sr, 32, "square bond, R at the crossing").against(Reference::exact(known::SQUARE_TORUS_R_H, "Pinson 1994")));
    // Triangular site: exactly 1/2.
    let a = wrapping_run(&Lattice::Triangular.build(16), Kind::Site, 6400, 32, THREADS, 5);
    let b = wrapping_run(&Lattice::Triangular.build(32), Kind::Site, 6400, 32, THREADS, 6);
    let ((p, sp), _) = crossing(&a, &b);
    check(&Measurement::new(p, sp, 32, "triangular site, crossing L = 16/32").against(Reference::exact(known::TRIANGULAR_SITE_PC, "Sykes-Essam 1964, Kesten 1982")));
}

#[test]
fn giant_components_match_the_exact_equations() {
    // Erdos-Renyi, N = 10^5: the first k = c N / 2 edges of G(N, 1.5 N).
    let n = 100_000;
    let cs = [1.5, 2.0, 3.0];
    let cps: Vec<usize> = cs.iter().map(|c| (c * n as f64 / 2.0) as usize).collect();
    let s = sweep(&|r| erdos_renyi(n, 3 * n / 2, r), &cps, (0, 0), 2, 32, THREADS, 7);
    for (i, &c) in cs.iter().enumerate() {
        let m = Measurement::from_batches(&s.giant[i], format!("Erdos-Renyi giant, c = {c}, N = {n}"))
            .against(Reference::exact(known::er_giant(c), "S = 1 - exp(-cS)"));
        check(&m);
    }
    // Random 3-regular, bond percolation.
    let ps = [0.6, 0.75, 0.9];
    let m_edges = 3 * n / 2;
    let cps: Vec<usize> = ps.iter().map(|p| (p * m_edges as f64).round() as usize).collect();
    let s = sweep(&|r| random_regular(n, 3, r), &cps, (0, 0), 2, 32, THREADS, 8);
    for (i, &p) in ps.iter().enumerate() {
        let m = Measurement::from_batches(&s.giant[i], format!("random 3-regular giant, p = {p}, N = {n}"))
            .against(Reference::exact(known::regular_bond_giant(3, p), "1 - ((1-p)/p)^3"));
        check(&m);
    }
}

/// The rescaled largest clusters `S1 / N^(2/3)` of two network sizes cross
/// at the threshold: 1/(k-1) = 1/2 for random 3-regular graphs.
#[test]
fn largest_cluster_crossing_finds_the_network_threshold() {
    let window = |m: usize| ((0.30 * m as f64) as usize, (0.75 * m as f64) as usize);
    let sweeps: Vec<_> = [4_000usize, 16_000]
        .iter()
        .enumerate()
        .map(|(i, &n)| sweep(&|r| random_regular(n, 3, r), &[], window(3 * n / 2), 16, 32, THREADS, 20 + i as u64))
        .collect();
    let (p, se) = largest_crossing(&sweeps[0], &sweeps[1], 0.45, 0.56);
    let m = Measurement::new(p, se, 32, "random 3-regular threshold, S1/N^(2/3) crossing, N = 4000 / 16000")
        .against(Reference::exact(known::tree_threshold(3.0, 9.0), "1/(k-1)"));
    check(&m);
    assert!(se < 2e-3, "error bar {se} too wide to test anything");
}

/// The engine picks among Monte Carlo rungs by their own statistical
/// certificates and audits the answer against the exact value.
#[test]
fn ladder_unfolds_to_a_larger_lattice_until_the_error_bar_is_small_enough() {
    let mut ladder: Ladder<u64, Measurement> = Ladder::new("square bond threshold", |a: &Measurement, b: &Measurement| (a.value - b.value).abs());
    for l in [16usize, 32, 64] {
        ladder.push(
            FnRung::new(
                format!("Newman-Ziff L = {l}"),
                move |_| (2 * l * l) as f64,
                |_| Assessment::Deferred,
                move |&seed: &u64| {
                    let run = wrapping_run(&Lattice::Square.build(l), Kind::Bond, 2048, 32, THREADS, seed + l as u64);
                    let (p, se) = run.threshold(known::SQUARE_TORUS_R_H);
                    Measurement::new(p, se, 32, format!("L = {l}"))
                },
            )
            .with_certificate(|_, m: &Measurement| Some(m.claim())),
        );
    }
    let exact = ladder.push(FnRung::new(
        "Kesten 1980 (exact)",
        |_| 1e12,
        |_| Assessment::Claim(emergence::Claim::rigorous(0.0)),
        |_| Measurement::new(0.5, 0.0, 2, "exact"),
    ));
    let ladder = ladder.reference(exact).audit(Audit::Every(1));
    let s = ladder.solve(&100, Request::with_rigor(1.2e-3, Rigor::Statistical));
    println!("{}", ladder.report());
    println!("chose {}: {} (claim {:.1e})", ladder.rung_name(s.rung), s.value.summary(), s.claim.error);
    assert!(s.met, "no rung met the request");
    assert_eq!(s.claim.rigor, Rigor::Statistical);
    // The smaller lattices' error bars were too wide, so the engine unfolded.
    let st = ladder.stats();
    assert!(st[0].evaluations == 1 && st[s.rung].accepted == 1 && s.rung > 0, "rung {}", s.rung);
    // The audit measured the real error against 1/2 and found it inside the
    // claim.
    let err = s.audited.unwrap();
    assert!(err <= s.claim.error, "error {err:e} > claim {:e}", s.claim.error);
    assert_eq!(st[s.rung].violations, 0);
}
