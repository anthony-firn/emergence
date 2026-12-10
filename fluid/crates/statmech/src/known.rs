//! Exact and published answers that the measurements are checked against.
//!
//! Each constant cites its source. "Exact" means proved or a closed form;
//! "published" means a numerical value with a quoted uncertainty.

use std::f64::consts::PI;

/// Square-lattice bond threshold, exactly 1/2 (Kesten, Commun. Math. Phys.
/// 74, 41 (1980)).
pub const SQUARE_BOND_PC: f64 = 0.5;

/// Square-lattice site threshold 0.59274605079210(2) (Jacobsen, J. Phys. A
/// 48, 454003 (2015), transfer matrices; cited by Mertens, arXiv:2109.12102).
pub const SQUARE_SITE_PC: f64 = 0.592_746_050_792_10;
/// Quoted one-sigma uncertainty of [`SQUARE_SITE_PC`].
pub const SQUARE_SITE_PC_SIGMA: f64 = 2e-14;

/// Triangular-lattice site threshold, exactly 1/2 (Sykes and Essam, J. Math.
/// Phys. 5, 1117 (1964); proved by Kesten 1982).
pub const TRIANGULAR_SITE_PC: f64 = 0.5;

/// Triangular-lattice bond threshold `2 sin(pi/18)` (Sykes and Essam 1964;
/// proved by Wierman, Adv. Appl. Probab. 13, 298 (1981)).
pub fn triangular_bond_pc() -> f64 {
    2.0 * (PI / 18.0).sin()
}

/// Honeycomb-lattice bond threshold `1 - 2 sin(pi/18)` (same sources; the
/// honeycomb is the triangular lattice's planar dual).
pub fn honeycomb_bond_pc() -> f64 {
    1.0 - triangular_bond_pc()
}

/// Probability that a square torus has a cluster wrapping one given
/// direction, at the threshold and as `L -> infinity`: 0.521058290 (Pinson,
/// J. Stat. Phys. 75, 1167 (1994); value quoted by Newman and Ziff, Phys.
/// Rev. E 64, 016706 (2001)). Universal: the same for site and bond
/// percolation on any lattice whose torus has the square's shape.
pub const SQUARE_TORUS_R_H: f64 = 0.521_058_290;

/// The 2D correlation-length exponent `nu = 4/3` (den Nijs 1979, Nienhuis
/// 1982; proved for triangular site percolation by Smirnov and Werner 2001).
pub const NU_2D: f64 = 4.0 / 3.0;

/// Finite-size shift of the wrapping estimate when the exact universal
/// `R_h` is used: `p_L - p_c ~ L^-(2 + 1/nu) = L^-11/4` (Newman and Ziff
/// 2001, measured; the same exponent governs where the curves of two sizes
/// cross).
pub const WRAP_SHIFT_EXPONENT: f64 = 2.0 + 1.0 / NU_2D;

/// Fractal dimension of the incipient infinite cluster in 2D, `91/48`
/// (den Nijs 1979; Nienhuis 1982).
pub const FRACTAL_DIM_2D: f64 = 91.0 / 48.0;

/// Erdos-Renyi giant-component fraction: the root `S > 0` of
/// `S = 1 - exp(-c S)` for mean degree `c > 1`, else 0 (Erdos and Renyi
/// 1960). Newton's method from `S = 1` decreases monotonically to the root
/// because `S - 1 + exp(-c S)` is convex.
pub fn er_giant(c: f64) -> f64 {
    if c <= 1.0 {
        return 0.0;
    }
    let mut s = 1.0f64;
    for _ in 0..200 {
        let g = s - 1.0 + (-c * s).exp();
        let dg = 1.0 - c * (-c * s).exp();
        let next = s - g / dg;
        if (next - s).abs() < 1e-16 {
            return next;
        }
        s = next;
    }
    s
}

/// Erdos-Renyi giant component: at `c = 1` the largest component grows as
/// `N^(2/3)`, and the critical window is `c - 1 = O(N^-1/3)` (Bollobas
/// 1984; Aldous, Ann. Probab. 25, 812 (1997)).
pub const ER_CRITICAL_SIZE_EXPONENT: f64 = 2.0 / 3.0;
pub const ER_WINDOW_EXPONENT: f64 = 1.0 / 3.0;

/// Giant-component fraction of bond percolation (occupation `p`) on a
/// configuration-model graph with degree distribution `pk[k]`, as
/// `N -> infinity`: `S = 1 - G0(u)`, where `u` is the smallest root in
/// `[0, 1]` of `u = 1 - p + p G1(u)` (Callaway, Newman, Strogatz and Watts,
/// Phys. Rev. Lett. 85, 5468 (2000)). `G0(x) = sum p_k x^k` and
/// `G1(x) = G0'(x) / G0'(1)`.
pub fn configuration_bond_giant(pk: &[f64], p: f64) -> f64 {
    let g0 = |x: f64| pk.iter().enumerate().map(|(k, &q)| q * x.powi(k as i32)).sum::<f64>();
    let mean: f64 = pk.iter().enumerate().map(|(k, &q)| k as f64 * q).sum();
    let g1 = |x: f64| pk.iter().enumerate().skip(1).map(|(k, &q)| k as f64 * q * x.powi(k as i32 - 1)).sum::<f64>() / mean;
    let dg1 = |x: f64| {
        pk.iter().enumerate().skip(2).map(|(k, &q)| (k * (k - 1)) as f64 * q * x.powi(k as i32 - 2)).sum::<f64>() / mean
    };
    // The iteration from u = 0 rises monotonically to the smallest root.
    let mut u = 0.0f64;
    for _ in 0..100_000 {
        let next = 1.0 - p + p * g1(u);
        if (next - u).abs() < 1e-13 {
            u = next;
            break;
        }
        u = next;
    }
    // Polish with Newton steps on f(u) = 1 - p + p G1(u) - u, unless at the
    // trivial root u = 1.
    for _ in 0..20 {
        let f = 1.0 - p + p * g1(u) - u;
        let df = p * dg1(u) - 1.0;
        if df.abs() < 1e-300 {
            break;
        }
        let next = (u - f / df).clamp(0.0, 1.0);
        if (next - u).abs() < 1e-16 {
            break;
        }
        u = next;
    }
    (1.0 - g0(u)).max(0.0)
}

/// Bond percolation on a random `k`-regular graph. For `k = 3` it is
/// `1 - ((1-p)/p)^3` above `p = 1/2`.
pub fn regular_bond_giant(k: u32, p: f64) -> f64 {
    let mut pk = vec![0.0; k as usize + 1];
    pk[k as usize] = 1.0;
    configuration_bond_giant(&pk, p)
}

/// Tree (Bethe) threshold of a locally tree-like graph,
/// `p_c = <k> / (<k^2> - <k>)` (Cohen, Erez, ben-Avraham and Havlin, Phys.
/// Rev. Lett. 85, 4626 (2000); Callaway et al. 2000); `1/(z-1)` for degree
/// `z`. On a graph with loops it is a lower bound: the non-backtracking
/// bound of Hamilton and Pryadko (Phys. Rev. Lett. 113, 208701 (2014)) is
/// `1/(z-1)` on a `z`-regular lattice.
pub fn tree_threshold(mean_k: f64, mean_k2: f64) -> f64 {
    mean_k / (mean_k2 - mean_k)
}
