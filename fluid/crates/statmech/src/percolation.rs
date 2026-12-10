//! Percolation by the Newman-Ziff method.
//!
//! Newman and Ziff (Phys. Rev. E 64, 016706 (2001)) occupy the sites or
//! bonds of a graph one at a time in random order and update the clusters
//! with union-find, so one sweep measures an observable at every occupation
//! number `n` at once. The binomial transform ([`crate::stats::canonical`])
//! turns those fixed-`n` averages into averages at a fixed occupation
//! probability `p`.
//!
//! Three estimators live here:
//!
//! * [`wrapping_run`]: on a torus, the occupation at which a cluster first
//!   wraps each direction. The probability `R(p)` of wrapping one given
//!   direction is universal at the threshold, so solving `R_L(p) = R*`
//!   gives a threshold estimate `p_L` that converges as `L^-11/4` when the
//!   exact `R*` is known (the square torus), and the point where the curves
//!   of two sizes cross converges at the same rate when it is not.
//! * [`sweep`] on random graphs: the largest-cluster fraction at chosen
//!   occupations (checked against the exact giant-component equations), and
//!   the mean size of the other clusters, whose peak marks the finite-size
//!   threshold `p_N = p_c + a N^-1/3`.
//! * [`largest_at`]: the largest cluster at a fixed `p`, for the fractal
//!   dimension at the threshold.

use std::sync::Mutex;

use crate::graph::{Adjacency, Graph};
use crate::rng::Rng;
use crate::stats::{binomial_weights, jackknife};
use crate::unionfind::{UnionFind, Winding, WrapUnionFind};

/// What is occupied at random.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Site,
    Bond,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Site => "site",
            Kind::Bond => "bond",
        }
    }
}

/// Run `work(batch)` for every batch on `threads` threads; results come back
/// in batch order. Each batch draws from its own stream, so results do not
/// depend on the number of threads.
fn par_batches<T: Send>(batches: usize, threads: usize, work: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let out: Mutex<Vec<Option<T>>> = Mutex::new((0..batches).map(|_| None).collect());
    std::thread::scope(|s| {
        for t in 0..threads.max(1).min(batches) {
            let (out, work) = (&out, &work);
            s.spawn(move || {
                let mut b = t;
                while b < batches {
                    let r = work(b);
                    out.lock().unwrap()[b] = Some(r);
                    b += threads.max(1);
                }
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|r| r.unwrap()).collect()
}

/// First-wrapping histograms of a torus, per batch.
#[derive(Clone, Debug)]
pub struct WrapRun {
    pub name: String,
    pub kind: Kind,
    /// Sites (site percolation) or bonds (bond percolation): the `N` of the
    /// binomial transform.
    pub n_total: usize,
    pub samples: usize,
    /// `hist[b][n]`: wrap events of batch `b` first seen at occupation `n`.
    /// Each sample contributes two events, one per direction; directions
    /// equivalent by symmetry are pooled.
    pub hist: Vec<Vec<u32>>,
}

/// One Newman-Ziff sweep on a torus: the occupation numbers at which a
/// cluster first wraps the x and the y direction.
fn wrap_sample(g: &Graph, adj: &Adjacency, kind: Kind, uf: &mut WrapUnionFind, occ: &mut [bool], order: &mut [u32], rng: &mut Rng) -> (u32, u32) {
    uf.reset();
    rng.shuffle(order);
    let (mut nx, mut ny) = (0u32, 0u32);
    fn note(w: Winding, n: u32, nx: &mut u32, ny: &mut u32) {
        if w.x && *nx == 0 {
            *nx = n;
        }
        if w.y && *ny == 0 {
            *ny = n;
        }
    }
    match kind {
        Kind::Site => {
            occ.fill(false);
            for (i, &s) in order.iter().enumerate() {
                occ[s as usize] = true;
                for (t, e) in adj.of(s as usize) {
                    if occ[t as usize] {
                        note(uf.join(s, t, e), i as u32 + 1, &mut nx, &mut ny);
                    }
                }
                if nx > 0 && ny > 0 {
                    break;
                }
            }
        }
        Kind::Bond => {
            for (i, &b) in order.iter().enumerate() {
                let [a, c] = g.edges[b as usize];
                note(uf.join(a, c, g.shift[b as usize]), i as u32 + 1, &mut nx, &mut ny);
                if nx > 0 && ny > 0 {
                    break;
                }
            }
        }
    }
    (nx, ny)
}

/// Newman-Ziff wrapping sweeps: `samples` sweeps in `batches` batches.
pub fn wrapping_run(g: &Graph, kind: Kind, samples: usize, batches: usize, threads: usize, seed: u64) -> WrapRun {
    assert!(g.is_periodic(), "wrapping needs a periodic lattice");
    let n_total = match kind {
        Kind::Site => g.n,
        Kind::Bond => g.edges.len(),
    };
    let adj = g.adjacency();
    let per = samples / batches;
    let hist = par_batches(batches, threads, |b| {
        let mut rng = Rng::stream(seed, b as u64);
        let mut uf = WrapUnionFind::new(g.n);
        let mut occ = vec![false; g.n];
        let mut order: Vec<u32> = (0..n_total as u32).collect();
        let mut h = vec![0u32; n_total + 1];
        for _ in 0..per {
            let (nx, ny) = wrap_sample(g, &adj, kind, &mut uf, &mut occ, &mut order, &mut rng);
            // Every sweep eventually wraps both ways (the full torus does).
            h[nx as usize] += 1;
            h[ny as usize] += 1;
        }
        h
    });
    WrapRun { name: g.name.clone(), kind, n_total, samples: per * batches, hist }
}

impl WrapRun {
    pub fn batches(&self) -> usize {
        self.hist.len()
    }

    /// Microcanonical wrapping probability `R_n` (fraction of events at
    /// occupation `<= n`), from every batch except `skip`.
    pub fn micro(&self, skip: Option<usize>) -> Vec<f64> {
        let mut tot = vec![0u64; self.n_total + 1];
        for (b, h) in self.hist.iter().enumerate() {
            if Some(b) != skip {
                for (t, &v) in tot.iter_mut().zip(h) {
                    *t += v as u64;
                }
            }
        }
        let events: u64 = tot.iter().sum();
        let mut acc = 0u64;
        tot.iter()
            .map(|&v| {
                acc += v;
                acc as f64 / events as f64
            })
            .collect()
    }

    /// Solve `R(p) = target` on the canonical curve of `micro` by bisection
    /// (`R` rises monotonically from 0 to 1).
    fn solve_micro(micro: &[f64], target: f64) -> f64 {
        let (mut a, mut b) = (0.0f64, 1.0f64);
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if canonical_curve(micro, m) < target {
                a = m;
            } else {
                b = m;
            }
        }
        0.5 * (a + b)
    }

    /// Canonical `R(p)`, all batches.
    pub fn r(&self, p: f64) -> f64 {
        canonical_curve(&self.micro(None), p)
    }

    /// Threshold estimate `p_L` solving `R_L(p) = target`, with its
    /// jackknife standard error.
    pub fn threshold(&self, target: f64) -> (f64, f64) {
        jackknife(self.batches(), |skip| Self::solve_micro(&self.micro(skip), target))
    }
}

/// Canonical average of a microcanonical curve.
fn canonical_curve(micro: &[f64], p: f64) -> f64 {
    crate::stats::canonical(micro, p)
}

/// Where the canonical wrapping curves of two sizes cross, `(p*, R(p*))`,
/// each with a jackknife standard error (batch `i` of both runs is left out
/// together; the runs are independent).
pub fn crossing(small: &WrapRun, large: &WrapRun) -> ((f64, f64), (f64, f64)) {
    assert_eq!(small.batches(), large.batches());
    let find = |skip: Option<usize>| -> (f64, f64) {
        let (ms, ml) = (small.micro(skip), large.micro(skip));
        // Bracket between where the small curve is at 10% and at 90%.
        let (mut a, mut b) = (WrapRun::solve_micro(&ms, 0.1), WrapRun::solve_micro(&ms, 0.9));
        let diff = |p: f64| canonical_curve(&ml, p) - canonical_curve(&ms, p);
        assert!(diff(a) < 0.0 && diff(b) > 0.0, "the wrapping curves of {} and {} do not cross between 10% and 90%", small.name, large.name);
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if diff(m) < 0.0 {
                a = m;
            } else {
                b = m;
            }
        }
        let p = 0.5 * (a + b);
        (p, canonical_curve(&ml, p))
    };
    let p = jackknife(small.batches(), |s| find(s).0);
    let r = jackknife(small.batches(), |s| find(s).1);
    (p, r)
}

/// Results of bond-percolation sweeps over random graphs of one size.
#[derive(Clone, Debug)]
pub struct Sweep {
    pub n: usize,
    /// Edges in each graph (all graphs of a sweep have the same count).
    pub m: usize,
    /// `giant[c][b]`: the mean largest-cluster fraction at checkpoint `c`
    /// over the graphs of batch `b`.
    pub giant: Vec<Vec<f64>>,
    /// Occupied-edge range `[lo, hi]` over which `chi` is recorded.
    pub window: (usize, usize),
    /// `chi[b][k - lo]`: per batch, the mean over graphs of
    /// `(sum of squared cluster sizes - largest^2) / N` after `k` edges.
    pub chi: Vec<Vec<f64>>,
    /// `s1[b][k - lo]`: per batch, the mean largest-cluster fraction after
    /// `k` edges.
    pub s1: Vec<Vec<f64>>,
    pub graphs: usize,
}

/// Bond-percolation sweeps: for each graph from `build`, occupy its edges
/// in random order and record (a) the largest-cluster fraction after
/// `checkpoints[c]` edges, (b) the mean size of the other clusters for
/// every edge count in `window`.
pub fn sweep(
    build: &(dyn Fn(&mut Rng) -> Graph + Sync),
    checkpoints: &[usize],
    window: (usize, usize),
    graphs_per_batch: usize,
    batches: usize,
    threads: usize,
    seed: u64,
) -> Sweep {
    let results = par_batches(batches, threads, |b| {
        let mut rng = Rng::stream(seed, b as u64);
        let mut giant = vec![0.0; checkpoints.len()];
        let mut chi = vec![0.0; window.1 - window.0 + 1];
        let mut s1 = vec![0.0; window.1 - window.0 + 1];
        let mut dims = (0, 0);
        for _ in 0..graphs_per_batch {
            let mut g = build(&mut rng);
            rng.shuffle(&mut g.edges);
            let n = g.n;
            dims = (n, g.edges.len());
            assert!(window.1 <= g.edges.len() && checkpoints.iter().all(|&c| c <= g.edges.len()));
            let mut uf = UnionFind::new(n);
            let record = |k: usize, uf: &UnionFind, giant: &mut [f64], chi: &mut [f64], s1c: &mut [f64]| {
                for (c, &cp) in checkpoints.iter().enumerate() {
                    if cp == k {
                        giant[c] += uf.largest() as f64 / n as f64;
                    }
                }
                if (window.0..=window.1).contains(&k) {
                    let s1 = uf.largest() as f64;
                    chi[k - window.0] += (uf.sum_sq() as f64 - s1 * s1) / n as f64;
                    s1c[k - window.0] += s1 / n as f64;
                }
            };
            for (k, &[a, c]) in g.edges.iter().enumerate() {
                record(k, &uf, &mut giant, &mut chi, &mut s1);
                uf.union(a, c);
            }
            record(g.edges.len(), &uf, &mut giant, &mut chi, &mut s1);
        }
        let inv = 1.0 / graphs_per_batch as f64;
        giant.iter_mut().for_each(|x| *x *= inv);
        chi.iter_mut().for_each(|x| *x *= inv);
        s1.iter_mut().for_each(|x| *x *= inv);
        (giant, chi, s1, dims)
    });
    let (n, m) = results[0].3;
    let giant = (0..checkpoints.len()).map(|c| results.iter().map(|r| r.0[c]).collect()).collect();
    let chi = results.iter().map(|r| r.1.clone()).collect();
    let s1 = results.into_iter().map(|r| r.2).collect();
    Sweep { n, m, giant, window, chi, s1, graphs: graphs_per_batch * batches }
}

impl Sweep {
    /// Canonical `chi(p)` for occupation probability `p` of the `m` edges,
    /// from all batches but `skip`. Panics if the binomial weights reach
    /// outside the recorded window.
    pub fn chi_at(&self, p: f64, skip: Option<usize>) -> f64 {
        self.canonical(&self.chi, p, skip)
    }

    /// Canonical largest-cluster fraction at occupation probability `p`.
    pub fn s1_at(&self, p: f64, skip: Option<usize>) -> f64 {
        self.canonical(&self.s1, p, skip)
    }

    /// Whether the binomial weights at `p` stay inside the recorded window.
    pub fn covers(&self, p: f64) -> bool {
        let (first, w) = binomial_weights(self.m, p);
        first >= self.window.0 && first + w.len() - 1 <= self.window.1
    }

    fn canonical(&self, curves: &[Vec<f64>], p: f64, skip: Option<usize>) -> f64 {
        let (first, w) = binomial_weights(self.m, p);
        assert!(first >= self.window.0 && first + w.len() - 1 <= self.window.1, "p = {p} reaches outside the recorded window");
        let used = curves.len() - skip.is_some() as usize;
        let mut s = 0.0;
        for (b, curve) in curves.iter().enumerate() {
            if Some(b) == skip {
                continue;
            }
            s += w.iter().zip(&curve[first - self.window.0..]).map(|(wi, c)| wi * c).sum::<f64>();
        }
        s / used as f64
    }

    /// Occupation probability where the canonical `chi` peaks: a grid scan,
    /// then golden-section refinement.
    pub fn peak(&self, skip: Option<usize>) -> f64 {
        // Keep 10 binomial standard deviations inside the window.
        let margin = |p: f64| 10.0 * (self.m as f64 * p * (1.0 - p)).sqrt() / self.m as f64;
        let mid = 0.5 * (self.window.0 + self.window.1) as f64 / self.m as f64;
        let lo = self.window.0 as f64 / self.m as f64 + margin(mid);
        let hi = self.window.1 as f64 / self.m as f64 - margin(mid);
        assert!(lo < hi, "window too narrow for this graph size");
        let grid = 200;
        let step = (hi - lo) / grid as f64;
        let best = (0..=grid).map(|i| lo + i as f64 * step).max_by(|&a, &b| self.chi_at(a, skip).total_cmp(&self.chi_at(b, skip))).unwrap();
        let (mut a, mut b) = ((best - step).max(lo), (best + step).min(hi));
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
        let (mut fc, mut fd) = (self.chi_at(c, skip), self.chi_at(d, skip));
        for _ in 0..60 {
            if fc > fd {
                b = d;
                d = c;
                fd = fc;
                c = b - g * (b - a);
                fc = self.chi_at(c, skip);
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + g * (b - a);
                fd = self.chi_at(d, skip);
            }
        }
        0.5 * (a + b)
    }

    /// The peak with its jackknife standard error.
    pub fn peak_jackknife(&self) -> (f64, f64) {
        jackknife(self.chi.len(), |skip| self.peak(skip))
    }
}

/// Where the rescaled largest clusters `S1 / N^(2/3)` of two graph sizes
/// cross, with a jackknife standard error. At the threshold the rescaled
/// largest cluster is size-independent to leading order, so the crossing
/// converges as `N^-2/3`, a power of `N^-1/3` faster than the susceptibility
/// peak (the same idea as a Binder-cumulant crossing). `lo..hi` brackets the
/// crossing in occupation probability.
pub fn largest_crossing(small: &Sweep, large: &Sweep, lo: f64, hi: f64) -> (f64, f64) {
    assert_eq!(small.s1.len(), large.s1.len());
    let (fs, fl) = ((small.n as f64).cbrt(), (large.n as f64).cbrt());
    let find = |skip: Option<usize>| -> f64 {
        // S1/N^(2/3) = (S1/N) N^(1/3); the larger graph's curve is steeper.
        let diff = |p: f64| large.s1_at(p, skip) * fl - small.s1_at(p, skip) * fs;
        let (mut a, mut b) = (lo, hi);
        assert!(small.covers(a) && small.covers(b) && large.covers(a) && large.covers(b), "bracket outside the recorded windows");
        assert!(diff(a) < 0.0 && diff(b) > 0.0, "the rescaled largest clusters of N = {} and {} do not cross in [{lo}, {hi}]", small.n, large.n);
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if diff(m) < 0.0 {
                a = m;
            } else {
                b = m;
            }
        }
        0.5 * (a + b)
    };
    jackknife(small.s1.len(), find)
}

/// Mean largest-cluster size at occupation probability `p` (each site or
/// bond occupied independently), per batch.
pub fn largest_at(g: &Graph, kind: Kind, p: f64, samples: usize, batches: usize, threads: usize, seed: u64) -> Vec<f64> {
    let adj = g.adjacency();
    let per = samples / batches;
    par_batches(batches, threads, |b| {
        let mut rng = Rng::stream(seed, b as u64);
        let mut uf = UnionFind::new(g.n);
        let mut occ = vec![false; g.n];
        let mut sum = 0.0;
        for _ in 0..per {
            uf.reset();
            let largest = match kind {
                Kind::Bond => {
                    for &[a, c] in &g.edges {
                        if rng.bernoulli(p) {
                            uf.union(a, c);
                        }
                    }
                    uf.largest()
                }
                Kind::Site => {
                    for o in occ.iter_mut() {
                        *o = rng.bernoulli(p);
                    }
                    for v in 0..g.n {
                        if occ[v] {
                            for (t, _) in adj.of(v) {
                                if (t as usize) > v && occ[t as usize] {
                                    uf.union(v as u32, t);
                                }
                            }
                        }
                    }
                    // Empty sites are singletons in the union-find: count
                    // only clusters of occupied sites.
                    (0..g.n as u32).filter(|&v| occ[v as usize]).map(|v| uf.size_of(v)).max().unwrap_or(0)
                }
            };
            sum += largest as f64;
        }
        sum / per as f64
    })
}
