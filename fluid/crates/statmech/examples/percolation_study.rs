//! Full-size percolation runs for `analysis/percolation.md`.
//!
//! ```text
//! cargo run --release -p statmech --example percolation_study -- <part> [threads] [out.json|-] [seed offset]
//! ```
//!
//! `<part>` is `square` (bond and site thresholds by the wrapping
//! estimator, the crossing height, and the fractal dimension), `lattices`
//! (triangular site, triangular bond and honeycomb bond thresholds from
//! curve crossings), `networks` (Erdos-Renyi and random 3-regular giant
//! components and thresholds) or `selfdual` (exhaustive counts for n = 2, 3,
//! 4). Each part takes 1 to 6 minutes on 4 threads of an i7-13620H. Every
//! result is printed with its standard error and the exact or published
//! value; the optional JSON file holds the curves for the figures.

use std::fmt::Write as _;
use std::time::Instant;

use emergence::{Measurement, Reference};
use statmech::fit::{finite_size, least_squares, Fit};
use statmech::graph::{erdos_renyi, random_regular, Graph, Lattice};
use statmech::known;
use statmech::percolation::{crossing, largest_at, largest_crossing, sweep, wrapping_run, Kind, Sweep, WrapRun};
use statmech::selfdual::{crossing_counts, self_dual};
use statmech::stats::mean_se;
use statmech::Rng;

const BATCHES: usize = 32;

/// Hand-written JSON (no dependency): a list of named fields.
#[derive(Default)]
struct Json(String);
impl Json {
    fn field(&mut self, key: &str, value: String) {
        if !self.0.is_empty() {
            self.0.push_str(",\n");
        }
        let _ = write!(self.0, "  \"{key}\": {value}");
    }
    fn finish(&self) -> String {
        format!("{{\n{}\n}}\n", self.0)
    }
}
fn arr(v: &[f64]) -> String {
    format!("[{}]", v.iter().map(|x| format!("{x:.10e}")).collect::<Vec<_>>().join(", "))
}

fn print_fit(label: &str, fit: &Fit, m: &Measurement) {
    println!(
        "  fit {label}: {}\n      chi2/dof = {:.2}/{}; error bar from the fit {:.1e}, scaled by sqrt(chi2/dof) when > 1: {:.1e}",
        m.summary(),
        fit.chi2,
        fit.dof,
        fit.se(0),
        fit.se_scaled(0)
    );
}

/// Extrapolate `values(sizes)` with `Q + a L^-omega`; the error bar is the
/// scaled one, so a poor fit widens it.
fn extrapolate(sizes: &[f64], vals: &[f64], ses: &[f64], omega: f64, batches: usize, method: String, reference: Reference) -> (Fit, Measurement) {
    let fit = finite_size(sizes, vals, ses, omega);
    let m = Measurement::new(fit.params[0], fit.se_scaled(0), batches, method).against(reference);
    (fit, m)
}

fn square(threads: usize, json: &mut Json) {
    let sizes = [32usize, 64, 128, 256, 512];
    let samples = [64_000usize, 64_000, 32_000, 16_000, 8_000];
    for kind in [Kind::Bond, Kind::Site] {
        let (reference, pc) = match kind {
            Kind::Bond => (Reference::exact(known::SQUARE_BOND_PC, "Kesten 1980"), known::SQUARE_BOND_PC),
            Kind::Site => (Reference::published(known::SQUARE_SITE_PC, known::SQUARE_SITE_PC_SIGMA, "Jacobsen 2015"), known::SQUARE_SITE_PC),
        };
        println!("\n== square {}: p_L solving R_L(p) = R_h = {} ==", kind.name(), known::SQUARE_TORUS_R_H);
        println!("  L     samples  p_L           +- se      p_L - p_c   (sigma)  seconds");
        let mut runs: Vec<WrapRun> = Vec::new();
        let (mut ps, mut ses) = (Vec::new(), Vec::new());
        for (i, (&l, &s)) in sizes.iter().zip(&samples).enumerate() {
            let t0 = Instant::now();
            let run = wrapping_run(&Lattice::Square.build(l), kind, s, BATCHES, threads, 1000 + 10 * i as u64 + (kind == Kind::Site) as u64);
            let (p, se) = run.threshold(known::SQUARE_TORUS_R_H);
            println!("  {l:<5} {s:<8} {p:.8}  {se:.2e}  {:+.2e}   ({:+.1})   {:.1}", p - pc, (p - pc) / se, t0.elapsed().as_secs_f64());
            ps.push(p);
            ses.push(se);
            runs.push(run);
        }
        let l_f: Vec<f64> = sizes.iter().map(|&l| l as f64).collect();
        let (fit, m) = extrapolate(
            &l_f,
            &ps,
            &ses,
            known::WRAP_SHIFT_EXPONENT,
            BATCHES,
            format!("square {} threshold, p_L = p_c + a L^-11/4, L = 32..512", kind.name()),
            reference,
        );
        print_fit("p_c", &fit, &m);
        println!("  tree (Bethe) rung 1/(z-1) = {:.4}: {:+.0}% from p_c; a rigorous lower bound (non-backtracking)", 1.0 / 3.0, 100.0 * (1.0 / 3.0 - pc) / pc);
        // Crossing heights of consecutive sizes: universal R_h.
        println!("  crossings of consecutive sizes (no R_h needed):");
        let mut cross = Vec::new();
        for w in runs.windows(2) {
            let ((p, sp), (r, sr)) = crossing(&w[0], &w[1]);
            println!("    {:>4}/{:<4} p* = {p:.7} +- {sp:.1e}   R* = {r:.5} +- {sr:.1e}", w[0].name.split(' ').nth(1).unwrap(), w[1].name.split(' ').nth(1).unwrap());
            cross.push((p, sp, r, sr));
        }
        let last = cross.last().unwrap();
        let rm = Measurement::new(last.2, last.3, BATCHES, format!("square {} wrapping probability where L = 256 and 512 cross", kind.name()))
            .against(Reference::exact(known::SQUARE_TORUS_R_H, "Pinson 1994"));
        println!("  R* (256/512): {}", rm.summary());

        // Curves for the figure: R_L(p) on a grid around p_c.
        let grid: Vec<f64> = (0..=120).map(|i| pc - 0.06 + 0.12 * i as f64 / 120.0).collect();
        let curves: Vec<String> = runs.iter().map(|r| {
            let micro = r.micro(None);
            arr(&grid.iter().map(|&p| statmech::stats::canonical(&micro, p)).collect::<Vec<_>>())
        }).collect();
        let k = kind.name();
        json.field(&format!("square_{k}_grid"), arr(&grid));
        json.field(&format!("square_{k}_curves"), format!("[{}]", curves.join(", ")));
        json.field(&format!("square_{k}_sizes"), arr(&l_f));
        json.field(&format!("square_{k}_pL"), arr(&ps));
        json.field(&format!("square_{k}_se"), arr(&ses));
        json.field(&format!("square_{k}_fit"), arr(&[fit.params[0], fit.params[1], fit.se_scaled(0), fit.chi2, fit.dof as f64]));
    }

    // Fractal dimension of the largest cluster at the bond threshold.
    println!("\n== square bond at p = 1/2: largest cluster M(L) ~ L^D, exact D = 91/48 ==");
    let sizes = [32usize, 64, 128, 256, 512];
    let samples = [16_000usize, 8_000, 4_000, 2_000, 1_000];
    let (mut lm, mut lse) = (Vec::new(), Vec::new());
    for (i, (&l, &s)) in sizes.iter().zip(&samples).enumerate() {
        let t0 = Instant::now();
        let per_batch = largest_at(&Lattice::Square.build(l), Kind::Bond, 0.5, s, BATCHES, threads, 5000 + i as u64);
        let (m, se) = mean_se(&per_batch);
        println!("  L = {l:<4} M = {m:.2} +- {se:.2}   ({:.1} s)", t0.elapsed().as_secs_f64());
        lm.push(m.ln());
        lse.push(se / m);
    }
    let ll: Vec<f64> = sizes.iter().map(|&l| (l as f64).ln()).collect();
    for from in [0usize, 1, 2] {
        let fit = least_squares(&ll[from..], &lm[from..], &lse[from..], &[&|_| 1.0, &|x| x]);
        let m = Measurement::new(fit.params[1], fit.se_scaled(1), BATCHES, format!("fractal dimension, fit L = {}..512", sizes[from]))
            .against(Reference::exact(known::FRACTAL_DIM_2D, "den Nijs 1979, Nienhuis 1982"));
        println!("  {}: {}  (chi2/dof {:.2}/{})", m.method, m.summary(), fit.chi2, fit.dof);
    }
    json.field("fractal_sizes", arr(&sizes.iter().map(|&l| l as f64).collect::<Vec<_>>()));
    json.field("fractal_lnM", arr(&lm));
}

fn lattices(threads: usize, json: &mut Json) {
    let cases: [(Lattice, Kind, f64, &str); 3] = [
        (Lattice::Triangular, Kind::Site, known::TRIANGULAR_SITE_PC, "Sykes-Essam 1964, Kesten 1982"),
        (Lattice::Triangular, Kind::Bond, known::triangular_bond_pc(), "2 sin(pi/18), Wierman 1981"),
        (Lattice::Honeycomb, Kind::Bond, known::honeycomb_bond_pc(), "1 - 2 sin(pi/18), Wierman 1981"),
    ];
    let pairs = [(32usize, 64usize, 64_000usize), (64, 128, 32_000), (128, 256, 16_000)];
    for (ci, &(lat, kind, pc, source)) in cases.iter().enumerate() {
        println!("\n== {} {}: crossings of R_L and R_2L (independent runs per pair) ==", lat.name(), kind.name());
        let (mut ls, mut ps, mut ses, mut rs, mut rses) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (pi, &(a, b, s)) in pairs.iter().enumerate() {
            let t0 = Instant::now();
            let seed = 20_000 + 100 * ci as u64 + 10 * pi as u64;
            let ra = wrapping_run(&lat.build(a), kind, s, BATCHES, threads, seed);
            let rb = wrapping_run(&lat.build(b), kind, s, BATCHES, threads, seed + 1);
            let ((p, sp), (r, sr)) = crossing(&ra, &rb);
            println!("  {a:>3}/{b:<3} samples {s:<6} p* = {p:.7} +- {sp:.1e} ({:+.1} sigma from exact)   R* = {r:.5} +- {sr:.1e}   {:.1} s", (p - pc) / sp, t0.elapsed().as_secs_f64());
            ls.push(a as f64);
            ps.push(p);
            ses.push(sp);
            rs.push(r);
            rses.push(sr);
        }
        let (fit, m) = extrapolate(
            &ls,
            &ps,
            &ses,
            known::WRAP_SHIFT_EXPONENT,
            BATCHES,
            format!("{} {} threshold, crossings fitted to p_c + a L^-11/4", lat.name(), kind.name()),
            Reference::exact(pc, source),
        );
        print_fit("p_c", &fit, &m);
        // Also the largest pair alone (no extrapolation).
        let last = Measurement::new(*ps.last().unwrap(), *ses.last().unwrap(), BATCHES, "largest pair alone").against(Reference::exact(pc, source));
        println!("  128/256 alone: {}", last.summary());
        let tree = 1.0 / (lat.coordination() as f64 - 1.0);
        println!("  tree (Bethe) rung 1/(z-1) = {tree:.4}: {:+.0}% from p_c", 100.0 * (tree - pc) / pc);
        let (rm, rse) = (*rs.last().unwrap(), *rses.last().unwrap());
        println!("  R* on the 60-degree rhombic torus (measured; should agree across these three lattices): {rm:.4} +- {rse:.1e}");
        let key = format!("{}_{}", lat.name(), kind.name());
        json.field(&format!("{key}_L"), arr(&ls));
        json.field(&format!("{key}_p"), arr(&ps));
        json.field(&format!("{key}_se"), arr(&ses));
        json.field(&format!("{key}_R"), arr(&rs));
        json.field(&format!("{key}_Rse"), arr(&rses));
        json.field(&format!("{key}_fit"), arr(&[fit.params[0], fit.params[1], fit.se_scaled(0), fit.chi2, fit.dof as f64]));
    }
}

/// Giant components and thresholds of one random-graph family.
#[allow(clippy::too_many_arguments)]
fn network(
    name: &str,
    build: &(dyn Fn(usize, &mut Rng) -> Graph + Sync),
    // occupation fractions of the edges at the checkpoints, and their exact giant fractions
    checks: &[(f64, f64, String)],
    window: (f64, f64),
    to_param: &dyn Fn(f64) -> f64,
    exact_threshold: (f64, &str),
    threads: usize,
    seed: u64,
    json: &mut Json,
    critical_fraction: Option<f64>,
) {
    let sizes = [10_000usize, 31_622, 100_000, 316_228, 1_000_000];
    let graphs_per_batch = [128usize, 64, 32, 16, 8];
    println!("\n== {name} ==");
    let (mut ns, mut peaks, mut pses, mut crit, mut crit_se) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut giants = Vec::new();
    let mut sweeps: Vec<Sweep> = Vec::new();
    for (i, (&n, &g)) in sizes.iter().zip(&graphs_per_batch).enumerate() {
        let t0 = Instant::now();
        let m_edges = build(n, &mut Rng::new(0)).edges.len();
        let mut cps: Vec<usize> = checks.iter().map(|c| (c.0 * m_edges as f64).round() as usize).collect();
        if let Some(f) = critical_fraction {
            cps.push((f * m_edges as f64).round() as usize);
        }
        let win = ((window.0 * m_edges as f64) as usize, (window.1 * m_edges as f64) as usize);
        let s = sweep(&|r| build(n, r), &cps, win, g, BATCHES, threads, seed + i as u64);
        let (q, qse) = s.peak_jackknife();
        let (x, xse) = (to_param(q), to_param(q + qse) - to_param(q));
        println!("  N = {n:<8} graphs {:<5} susceptibility peak at {x:.5} +- {xse:.1e}   ({:.1} s)", s.graphs, t0.elapsed().as_secs_f64());
        ns.push(n as f64);
        peaks.push(x);
        pses.push(xse);
        if critical_fraction.is_some() {
            let (mean, se) = mean_se(s.giant.last().unwrap());
            crit.push(mean * n as f64);
            crit_se.push(se * n as f64);
        }
        giants.push(s.giant.clone());
        sweeps.push(s);
    }
    let (fit, m) = extrapolate(
        &ns,
        &peaks,
        &pses,
        known::ER_WINDOW_EXPONENT,
        BATCHES,
        format!("{name} threshold, susceptibility peaks fitted to x_c + a N^-1/3"),
        Reference::exact(exact_threshold.0, exact_threshold.1),
    );
    print_fit("threshold, x_c + a N^-1/3", &fit, &m);
    // The critical window has corrections in powers of N^-1/3: add the next.
    let fit2 = least_squares(&ns, &peaks, &pses, &[&|_| 1.0, &|n: f64| n.powf(-1.0 / 3.0), &|n: f64| n.powf(-2.0 / 3.0)]);
    let m2 = Measurement::new(fit2.params[0], fit2.se_scaled(0), BATCHES, format!("{name} threshold, x_c + a N^-1/3 + b N^-2/3"))
        .against(Reference::exact(exact_threshold.0, exact_threshold.1));
    print_fit("threshold, x_c + a N^-1/3 + b N^-2/3", &fit2, &m2);
    // Crossings of S1 / N^(2/3) for consecutive sizes (neighbouring pairs
    // share a run, so the fit's error bar is somewhat optimistic).
    println!("  crossings of the rescaled largest cluster S1 / N^(2/3):");
    let bracket = (exact_threshold.0 * 0.9, exact_threshold.0 * 1.12);
    let to_q = |x: f64| x / to_param(1.0);
    let (mut cn, mut cx, mut cse) = (Vec::new(), Vec::new(), Vec::new());
    for w in sweeps.windows(2) {
        let (q, qse) = largest_crossing(&w[0], &w[1], to_q(bracket.0), to_q(bracket.1));
        let (x, xse) = (to_param(q), to_param(q + qse) - to_param(q));
        println!("    N = {:>7} / {:<7}  x* = {x:.5} +- {xse:.1e}  ({:+.1} sigma from exact)", w[0].n, w[1].n, (x - exact_threshold.0) / xse);
        cn.push(w[0].n as f64);
        cx.push(x);
        cse.push(xse);
    }
    let (cfit, cm) = extrapolate(
        &cn,
        &cx,
        &cse,
        2.0 / 3.0,
        BATCHES,
        format!("{name} threshold, S1/N^(2/3) crossings fitted to x_c + a N^-2/3"),
        Reference::exact(exact_threshold.0, exact_threshold.1),
    );
    print_fit("threshold from crossings", &cfit, &cm);
    let last = Measurement::new(*cx.last().unwrap(), *cse.last().unwrap(), BATCHES, "largest pair alone").against(Reference::exact(exact_threshold.0, exact_threshold.1));
    println!("  316,228 / 10^6 crossing alone: {}", last.summary());
    let mut measured = Vec::new();
    for (si, label) in [(3usize, "N = 316,228"), (4, "N = 10^6")] {
        println!("  giant fraction at {label}, {} graphs:", graphs_per_batch[si] * BATCHES);
        for (c, check) in checks.iter().enumerate() {
            let m = Measurement::from_batches(&giants[si][c], check.2.clone()).against(Reference::exact(check.1, "exact equation"));
            println!("    {}: {}", check.2, m.summary());
            if si == 4 {
                measured.push(m.value);
            }
        }
    }
    if critical_fraction.is_some() {
        let ln_n: Vec<f64> = ns.iter().map(|n| n.ln()).collect();
        let ln_s: Vec<f64> = crit.iter().map(|s| s.ln()).collect();
        let ln_se: Vec<f64> = crit.iter().zip(&crit_se).map(|(s, e)| e / s).collect();
        let fit = least_squares(&ln_n, &ln_s, &ln_se, &[&|_| 1.0, &|x| x]);
        let m = Measurement::new(fit.params[1], fit.se_scaled(1), BATCHES, "largest component at c = 1 ~ N^x")
            .against(Reference::exact(known::ER_CRITICAL_SIZE_EXPONENT, "Erdos-Renyi 1960, Aldous 1997"));
        println!("  largest component at the threshold: {}  (chi2/dof {:.2}/{})", m.summary(), fit.chi2, fit.dof);
        for (n, s) in ns.iter().zip(&crit) {
            println!("    N = {n:<9} largest = {s:.1}   largest / N^(2/3) = {:.4}", s / n.powf(2.0 / 3.0));
        }
    }
    let key = name.split_whitespace().next().unwrap().to_lowercase().replace('-', "_");
    json.field(&format!("{key}_N"), arr(&ns));
    json.field(&format!("{key}_peak"), arr(&peaks));
    json.field(&format!("{key}_peak_se"), arr(&pses));
    json.field(&format!("{key}_fit"), arr(&[fit.params[0], fit.params[1], fit.se_scaled(0), fit.chi2, fit.dof as f64]));
    json.field(&format!("{key}_cross_N"), arr(&cn));
    json.field(&format!("{key}_cross"), arr(&cx));
    json.field(&format!("{key}_cross_se"), arr(&cse));
    json.field(&format!("{key}_cross_fit"), arr(&[cfit.params[0], cfit.params[1], cfit.se_scaled(0), cfit.chi2, cfit.dof as f64]));
    json.field(&format!("{key}_check_x"), arr(&checks.iter().map(|c| to_param(c.0)).collect::<Vec<_>>()));
    json.field(&format!("{key}_check_measured"), arr(&measured));
}

fn networks(threads: usize, offset: u64, json: &mut Json) {
    // Erdos-Renyi: the first k edges of G(N, 1.5 N) have mean degree c = 2k/N
    // = 3 k/M.
    let er_checks: Vec<(f64, f64, String)> = [1.5, 2.0, 3.0].iter().map(|&c| (c / 3.0, known::er_giant(c), format!("Erdos-Renyi c = {c}"))).collect();
    network(
        "Erdos-Renyi G(N, M)",
        &|n, r| erdos_renyi(n, 3 * n / 2, r),
        &er_checks,
        (0.8 / 3.0, 1.25 / 3.0),
        &|q| 3.0 * q,
        (1.0, "c = 1, Erdos-Renyi 1960"),
        threads,
        30_000 + offset,
        json,
        Some(1.0 / 3.0),
    );
    let reg_checks: Vec<(f64, f64, String)> =
        [0.55, 0.6, 0.75, 0.9].iter().map(|&p| (p, known::regular_bond_giant(3, p), format!("random 3-regular p = {p}"))).collect();
    network(
        "Random 3-regular, bond percolation",
        &|n, r| random_regular(n, 3, r),
        &reg_checks,
        (0.4, 0.65),
        &|p| p,
        (0.5, "1/(k-1), tree-like graphs"),
        threads,
        40_000 + offset,
        json,
        None,
    );
}

fn selfdual(threads: usize) {
    println!("\n== self-dual n x (n+1) grid: N_k + N_(m-k) = C(m, k) ==");
    for n in 2..=4 {
        let t0 = Instant::now();
        let c = crossing_counts(n, threads);
        let m = c.len() - 1;
        println!(
            "  n = {n}: m = {m} bonds, {} configurations, {} cross (2^(m-1) = {}); identity holds: {}   ({:.1} s)",
            1u64 << m,
            c.iter().sum::<u64>(),
            1u64 << (m - 1),
            self_dual(&c),
            t0.elapsed().as_secs_f64()
        );
        if n <= 3 {
            println!("    N_k = {c:?}");
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let part = args.get(1).map(String::as_str).unwrap_or("selfdual");
    let threads: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(4);
    let out = args.get(3).filter(|s| s.as_str() != "-");
    // An independent replicate uses a different seed offset.
    let offset: u64 = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(0);
    let t0 = Instant::now();
    println!("percolation study: part {part}, {threads} threads, {BATCHES} batches per estimate");
    let mut json = Json::default();
    match part {
        "square" => square(threads, &mut json),
        "lattices" => lattices(threads, &mut json),
        "networks" => networks(threads, offset, &mut json),
        "selfdual" => selfdual(threads),
        other => panic!("unknown part {other}: use square, lattices, networks or selfdual"),
    }
    if let Some(path) = out {
        std::fs::write(path, json.finish()).expect("write JSON");
    }
    println!("\ntotal {:.1} s", t0.elapsed().as_secs_f64());
}
