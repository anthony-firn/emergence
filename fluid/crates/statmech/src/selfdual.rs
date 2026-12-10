//! The self-dual crossing identity by exhaustive enumeration.
//!
//! On the `n x (n+1)` bond grid of `lean/SelfDualCrossing.lean` (vertices
//! `(x, y)` with `0 <= x <= n`, `0 <= y < n`; all horizontal bonds, and
//! vertical bonds only in the interior columns), let `N_k` count the sets of
//! `k` open bonds that connect the left column to the right one. Planar
//! self-duality gives `N_k + N_(m-k) = C(m, k)`, so the crossing probability
//! at `p = 1/2` is exactly 1/2. The Lean file proves this for `n = 2, 3` by
//! kernel evaluation with bit-mask growth; this module counts with
//! union-find (a different algorithm), and also handles `n = 4`
//! (`2^25` configurations), which is too large for the kernel.

use crate::unionfind::UnionFind;

/// The grid's bonds as vertex pairs, in the Lean file's order: horizontal
/// bonds row by row, then the vertical bonds of columns `1..n-1`.
pub fn grid_bonds(n: usize) -> Vec<[u32; 2]> {
    let w = n + 1;
    let mut bonds = Vec::new();
    for y in 0..n {
        for x in 0..n {
            bonds.push([(y * w + x) as u32, (y * w + x + 1) as u32]);
        }
    }
    for x in 1..n {
        for y in 0..n - 1 {
            bonds.push([(y * w + x) as u32, ((y + 1) * w + x) as u32]);
        }
    }
    bonds
}

/// `N_k` for `k = 0..=m`, enumerating all `2^m` configurations on
/// `threads` threads.
pub fn crossing_counts(n: usize, threads: usize) -> Vec<u64> {
    assert!(n >= 1);
    let bonds = grid_bonds(n);
    let m = bonds.len();
    assert!(m <= 40, "2^{m} configurations is too many");
    let w = n + 1;
    let nv = w * n;
    // Two extra vertices stand for the left and right columns.
    let (left, right) = (nv as u32, nv as u32 + 1);
    let total = 1u64 << m;
    let threads = threads.max(1);
    let chunk = total.div_ceil(threads as u64);
    let parts: Vec<Vec<u64>> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..threads as u64)
            .map(|t| {
                let bonds = &bonds;
                s.spawn(move || {
                    let mut counts = vec![0u64; m + 1];
                    let mut uf = UnionFind::new(nv + 2);
                    for mask in t * chunk..((t + 1) * chunk).min(total) {
                        uf.reset();
                        for y in 0..n {
                            uf.union(left, (y * w) as u32);
                            uf.union(right, (y * w + n) as u32);
                        }
                        for (i, &[a, b]) in bonds.iter().enumerate() {
                            if mask >> i & 1 == 1 {
                                uf.union(a, b);
                            }
                        }
                        if uf.find(left) == uf.find(right) {
                            counts[mask.count_ones() as usize] += 1;
                        }
                    }
                    counts
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    (0..=m).map(|k| parts.iter().map(|p| p[k]).sum()).collect()
}

/// Binomial coefficient `C(m, k)` (exact for the sizes used here).
pub fn choose(m: usize, k: usize) -> u64 {
    (0..k).fold(1u128, |c, i| c * (m - i) as u128 / (i + 1) as u128) as u64
}

/// Whether `N_k + N_(m-k) = C(m, k)` for every `k`.
pub fn self_dual(counts: &[u64]) -> bool {
    let m = counts.len() - 1;
    (0..=m).all(|k| counts[k] + counts[m - k] == choose(m, k))
}
