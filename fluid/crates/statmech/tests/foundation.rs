//! The shared foundation against exact identities and brute force: the
//! generator's moments, lattice structure and winding, union-find against
//! breadth-first search, the jackknife and autocorrelation time against
//! closed forms, the least-squares covariance, and the exact answers.

use statmech::fit::{finite_size, least_squares};
use statmech::graph::{erdos_renyi, random_regular, Lattice};
use statmech::known;
use statmech::stats::{autocorrelation_time, binomial_weights, canonical, jackknife, mean_se};
use statmech::unionfind::{UnionFind, WrapUnionFind};
use statmech::Rng;

#[test]
fn generator_is_reproducible_and_uniform() {
    let (mut a, mut b) = (Rng::new(7), Rng::new(7));
    assert!((0..1000).all(|_| a.next_u64() == b.next_u64()));
    let (mut s0, mut s1) = (Rng::stream(7, 0), Rng::stream(7, 1));
    assert!((0..100).filter(|_| s0.next_u64() == s1.next_u64()).count() == 0);

    // Mean 1/2 and variance 1/12 of uniforms, within 5 standard errors.
    let mut r = Rng::new(42);
    let n = 1_000_000;
    let xs: Vec<f64> = (0..n).map(|_| r.uniform()).collect();
    let (m, se) = mean_se(&xs);
    assert!((m - 0.5).abs() < 5.0 * se, "mean {m}");
    let var = xs.iter().map(|x| (x - 0.5).powi(2)).sum::<f64>() / n as f64;
    // Var of (x - 1/2)^2 is 1/180 - 1/144 = 1/720.
    assert!((var - 1.0 / 12.0).abs() < 5.0 * (1.0 / 720.0 / n as f64).sqrt(), "var {var}");

    // below(10): chi-square with 9 degrees of freedom; 33.7 is the 99.99%
    // point.
    let mut counts = [0u64; 10];
    for _ in 0..n {
        counts[r.below(10) as usize] += 1;
    }
    let e = n as f64 / 10.0;
    let chi2: f64 = counts.iter().map(|&c| (c as f64 - e).powi(2) / e).sum();
    assert!(chi2 < 33.7, "chi2 {chi2}");

    // Shuffling 3 items: all 6 orders equally likely (5 dof; 99.99% point
    // 25.7).
    let mut perms = std::collections::HashMap::new();
    for _ in 0..60_000 {
        let mut v = [0u8, 1, 2];
        r.shuffle(&mut v);
        *perms.entry(v).or_insert(0u64) += 1;
    }
    assert_eq!(perms.len(), 6);
    let chi2: f64 = perms.values().map(|&c| (c as f64 - 1e4).powi(2) / 1e4).sum();
    assert!(chi2 < 25.7, "chi2 {chi2}");
}

#[test]
fn lattices_have_the_right_coordination_and_counts() {
    for (lat, sites_per_cell, bonds_per_cell) in [(Lattice::Square, 1, 2), (Lattice::Triangular, 1, 3), (Lattice::Honeycomb, 2, 3)] {
        let l = 7;
        let g = lat.build(l);
        assert_eq!(g.n, sites_per_cell * l * l);
        assert_eq!(g.edges.len(), bonds_per_cell * l * l);
        assert!(g.degrees().iter().all(|&k| k == lat.coordination()), "{}", lat.name());
        // No bond is listed twice.
        let mut seen = std::collections::HashSet::new();
        for &[a, b] in &g.edges {
            assert!(seen.insert((a.min(b), a.max(b))), "{} repeats a bond", lat.name());
        }
    }
}

/// Close loops on a lattice and check their winding.
#[test]
fn loops_wind_exactly_when_they_go_around_the_torus() {
    let l = 5;
    // Square: a plaquette does not wind; a row of l bonds winds in x only.
    let g = Lattice::Square.build(l);
    let bond = |a: u32, b: u32| g.edges.iter().position(|e| *e == [a, b]).unwrap();
    let site = |x: usize, y: usize| (y * l + x) as u32;
    let mut uf = WrapUnionFind::new(g.n);
    for (a, b) in [(site(0, 0), site(1, 0)), (site(1, 0), site(1, 1)), (site(0, 1), site(1, 1))] {
        let e = bond(a, b);
        assert_eq!(uf.join(a, b, g.shift[e]), Default::default());
    }
    let e = bond(site(0, 0), site(0, 1));
    let w = uf.join(site(0, 0), site(0, 1), g.shift[e]);
    assert!(!w.x && !w.y, "a plaquette wound");
    let mut uf = WrapUnionFind::new(g.n);
    for x in 0..l {
        let (a, b) = (site(x, 2), site((x + 1) % l, 2));
        let w = uf.join(a, b, g.shift[bond(a, b)]);
        assert_eq!((w.x, w.y), (x == l - 1, false));
    }
    // Triangular: l steps along (1,-1) wind both ways.
    let g = Lattice::Triangular.build(l);
    let mut uf = WrapUnionFind::new(g.n);
    for x in 0..l {
        let (a, b) = (site(x, (l - x) % l), site((x + 1) % l, (2 * l - x - 1) % l));
        let e = g.edges.iter().position(|e| *e == [a, b]).unwrap();
        assert_eq!(g.shift[e], [1, -1]);
        let w = uf.join(a, b, g.shift[e]);
        assert_eq!((w.x, w.y), (x == l - 1, x == l - 1));
    }
}

/// Union-find against breadth-first search on random graphs, and wrapping
/// detection against an unwrapped breadth-first search on random bond sets.
#[test]
fn union_find_matches_breadth_first_search() {
    let mut rng = Rng::new(3);
    for trial in 0..50 {
        let n = 200;
        let g = erdos_renyi(n, 60 + 4 * trial, &mut rng);
        let mut uf = UnionFind::new(n);
        for &[a, b] in &g.edges {
            uf.union(a, b);
        }
        let adj = g.adjacency();
        let mut comp = vec![usize::MAX; n];
        let mut sizes = Vec::new();
        for s in 0..n {
            if comp[s] != usize::MAX {
                continue;
            }
            let id = sizes.len();
            let mut stack = vec![s];
            comp[s] = id;
            let mut size = 0u64;
            while let Some(v) = stack.pop() {
                size += 1;
                for (t, _) in adj.of(v) {
                    if comp[t as usize] == usize::MAX {
                        comp[t as usize] = id;
                        stack.push(t as usize);
                    }
                }
            }
            sizes.push(size);
        }
        assert_eq!(uf.largest() as u64, *sizes.iter().max().unwrap());
        assert_eq!(uf.sum_sq(), sizes.iter().map(|s| s * s).sum::<u64>());
    }

    for lat in [Lattice::Square, Lattice::Triangular, Lattice::Honeycomb] {
        let g = lat.build(6);
        let adj_all = g.adjacency();
        for trial in 0..300 {
            let p = 0.2 + 0.6 * (trial % 10) as f64 / 10.0;
            let open: Vec<bool> = (0..g.edges.len()).map(|_| rng.bernoulli(p)).collect();
            let mut uf = WrapUnionFind::new(g.n);
            let (mut wx, mut wy) = (false, false);
            for (e, &[a, b]) in g.edges.iter().enumerate() {
                if open[e] {
                    let w = uf.join(a, b, g.shift[e]);
                    wx |= w.x;
                    wy |= w.y;
                }
            }
            // Brute force: give each vertex an unwrapped position by search;
            // reaching a vertex again at another position means a loop wraps.
            let mut pos: Vec<Option<[i32; 2]>> = vec![None; g.n];
            let (mut bx, mut by) = (false, false);
            let edge_open = |v: usize, k: usize| -> bool {
                let t = adj_all.targets[k];
                let d = adj_all.shifts[k];
                g.edges.iter().enumerate().any(|(e, &[a, b])| {
                    open[e] && ((a as usize == v && b == t && g.shift[e] == d) || (b as usize == v && a == t && g.shift[e] == [-d[0], -d[1]]))
                })
            };
            for s in 0..g.n {
                if pos[s].is_some() {
                    continue;
                }
                pos[s] = Some([0, 0]);
                let mut stack = vec![s];
                while let Some(v) = stack.pop() {
                    let pv = pos[v].unwrap();
                    for k in adj_all.offsets[v] as usize..adj_all.offsets[v + 1] as usize {
                        if !edge_open(v, k) {
                            continue;
                        }
                        let t = adj_all.targets[k] as usize;
                        let d = adj_all.shifts[k];
                        let pt = [pv[0] + d[0], pv[1] + d[1]];
                        match pos[t] {
                            None => {
                                pos[t] = Some(pt);
                                stack.push(t);
                            }
                            Some(q) => {
                                bx |= q[0] != pt[0];
                                by |= q[1] != pt[1];
                            }
                        }
                    }
                }
            }
            assert_eq!((wx, wy), (bx, by), "{} trial {trial}", lat.name());
        }
    }
}

#[test]
fn jackknife_autocorrelation_and_binomial_transform_against_closed_forms() {
    // The jackknife error of a mean is exactly the standard error.
    let xs = [1.0, 4.0, 2.0, 8.0, 5.0, 7.0];
    let (m, se) = mean_se(&xs);
    let (jm, jse) = jackknife(xs.len(), |skip| {
        let v: Vec<f64> = xs.iter().enumerate().filter(|(i, _)| Some(*i) != skip).map(|(_, x)| *x).collect();
        v.iter().sum::<f64>() / v.len() as f64
    });
    assert!((jm - m).abs() < 1e-14 && (jse - se).abs() < 1e-14);

    // AR(1) x_t = rho x_{t-1} + noise: tau = (1 + rho) / (2 (1 - rho)).
    let mut rng = Rng::new(11);
    let rho: f64 = 0.8;
    let mut x = 0.0;
    let series: Vec<f64> = (0..400_000)
        .map(|_| {
            let u = rng.uniform() - 0.5;
            x = rho * x + u;
            x
        })
        .collect();
    let tau = autocorrelation_time(&series, 6.0);
    let exact = (1.0 + rho) / (2.0 * (1.0 - rho));
    assert!((tau - exact).abs() / exact < 0.05, "tau {tau} vs {exact}");

    // Binomial weights: normalised, mean n p, variance n p (1-p); the
    // canonical average of k/n is p.
    for &(n, p) in &[(10usize, 0.3), (1000, 0.5), (500_000, 0.59)] {
        let (first, w) = binomial_weights(n, p);
        let s: f64 = w.iter().sum();
        let mean: f64 = w.iter().enumerate().map(|(i, wi)| (first + i) as f64 * wi).sum();
        let var: f64 = w.iter().enumerate().map(|(i, wi)| ((first + i) as f64 - mean).powi(2) * wi).sum();
        assert!((s - 1.0).abs() < 1e-12);
        assert!((mean - n as f64 * p).abs() < 1e-8 * n as f64);
        assert!((var / (n as f64 * p * (1.0 - p)) - 1.0).abs() < 1e-8);
        let q: Vec<f64> = (0..=n).map(|k| k as f64 / n as f64).collect();
        assert!((canonical(&q, p) - p).abs() < 1e-12);
    }
}

#[test]
fn least_squares_recovers_lines_and_their_covariance() {
    // Exact data: the fit is exact with zero chi-square.
    let x = [32.0, 64.0, 128.0, 256.0, 512.0];
    let y: Vec<f64> = x.iter().map(|l: &f64| 0.5 + 0.3 * l.powf(-2.75)).collect();
    let s = [1e-4; 5];
    let f = finite_size(&x, &y, &s, 2.75);
    assert!((f.params[0] - 0.5).abs() < 1e-13 && (f.params[1] - 0.3).abs() < 1e-9);
    assert!(f.chi2 < 1e-12 && f.dof == 3);
    // Straight-line covariance: Var(intercept) = Sxx / D, D = S Sxx - Sx^2
    // (equal weights 1/sigma^2).
    let xs = [0.0, 1.0, 2.0, 3.0];
    let ys = [1.0, 3.2, 4.9, 7.1];
    let sig = [0.1; 4];
    let f = least_squares(&xs, &ys, &sig, &[&|_| 1.0, &|x| x]);
    let w = 1.0 / 0.01;
    let (sw, sx, sxx) = (4.0 * w, 6.0 * w, 14.0 * w);
    let d = sw * sxx - sx * sx;
    assert!((f.cov[0][0] - sxx / d).abs() < 1e-14);
    assert!((f.cov[1][1] - sw / d).abs() < 1e-14);
    // Scaled errors grow only when chi^2/dof > 1.
    assert!(f.se_scaled(0) >= f.se(0));
}

#[test]
fn exact_answers_satisfy_their_equations() {
    // Erdos-Renyi: S = 1 - exp(-c S).
    for &c in &[1.2, 1.5, 2.0, 3.0, 5.0] {
        let s = known::er_giant(c);
        assert!((s - (1.0 - (-c * s).exp())).abs() < 1e-15 && s > 0.0);
    }
    assert!((known::er_giant(2.0) - 0.796_812_130_020_02).abs() < 1e-13);
    assert_eq!(known::er_giant(0.9), 0.0);
    // Random 3-regular: 1 - ((1-p)/p)^3 above p = 1/2, zero below.
    for &p in &[0.55f64, 0.6, 0.75, 0.9] {
        let exact = 1.0 - ((1.0 - p) / p).powi(3);
        assert!((known::regular_bond_giant(3, p) - exact).abs() < 1e-12, "p {p}");
    }
    assert!(known::regular_bond_giant(3, 0.45) < 1e-9);
    // A Poisson degree distribution with mean c, thinned to p, is an
    // Erdos-Renyi graph with mean degree c p.
    let c: f64 = 4.0;
    let mut pk = vec![(-c).exp()];
    for k in 1..80 {
        pk.push(pk[k - 1] * c / k as f64);
    }
    assert!((known::configuration_bond_giant(&pk, 0.5) - known::er_giant(2.0)).abs() < 1e-10);
    // Tree threshold on a z-regular graph is 1/(z-1); on Poisson it is 1/c.
    assert!((known::tree_threshold(3.0, 9.0) - 0.5).abs() < 1e-15);
    assert!((known::tree_threshold(c, c * c + c) - 1.0 / c).abs() < 1e-15);
    // Triangular and honeycomb bond thresholds are duals.
    assert!((known::triangular_bond_pc() - 0.347_296_355_333_860_7).abs() < 1e-15);
    assert!((known::triangular_bond_pc() + known::honeycomb_bond_pc() - 1.0).abs() < 1e-15);
    assert!((known::WRAP_SHIFT_EXPONENT - 2.75).abs() < 1e-15);

    // Graph builders: G(n, m) has m edges and no self-loops; random regular
    // graphs have every degree k.
    let mut rng = Rng::new(5);
    let g = erdos_renyi(1000, 1500, &mut rng);
    assert_eq!(g.edges.len(), 1500);
    assert!(g.edges.iter().all(|e| e[0] != e[1]));
    let g = random_regular(1000, 3, &mut rng);
    assert!(g.degrees().iter().all(|&k| k == 3));
    let (k1, k2) = g.degree_moments();
    assert_eq!((k1, k2), (3.0, 9.0));
}
