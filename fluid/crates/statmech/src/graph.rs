//! Lattices and random graphs.
//!
//! A [`Graph`] is a list of edges. Periodic lattices also record, for every
//! edge, the displacement from its first end to its second in unit cells,
//! measured without wrapping. Summing displacements around a closed loop of
//! occupied edges gives its winding: zero for a loop that can be shrunk to a
//! point, a non-zero multiple of the period for one that wraps the torus.
//! [`crate::unionfind::WrapUnionFind`] uses that to detect wrapping clusters.
//!
//! Random graphs are multigraphs: the configuration model keeps its rare
//! self-loops and repeated edges (O(1) of them in expectation for bounded
//! degrees, so they do not change any fraction of N as N grows).

use crate::rng::Rng;

/// A graph on vertices `0..n`.
#[derive(Clone, Debug)]
pub struct Graph {
    pub n: usize,
    pub edges: Vec<[u32; 2]>,
    /// Per-edge unwrapped displacement `end1 - end0` in unit cells (periodic
    /// lattices only; empty for random graphs).
    pub shift: Vec<[i32; 2]>,
    /// Name for reports.
    pub name: String,
}

/// Neighbour lists in compressed form, with each neighbour's displacement.
#[derive(Clone, Debug)]
pub struct Adjacency {
    pub offsets: Vec<u32>,
    pub targets: Vec<u32>,
    pub shifts: Vec<[i32; 2]>,
}

impl Adjacency {
    /// Neighbours of `v` with the displacement from `v` to each.
    #[inline]
    pub fn of(&self, v: usize) -> impl Iterator<Item = (u32, [i32; 2])> + '_ {
        let (a, b) = (self.offsets[v] as usize, self.offsets[v + 1] as usize);
        self.targets[a..b].iter().copied().zip(self.shifts[a..b].iter().copied())
    }
}

impl Graph {
    pub fn is_periodic(&self) -> bool {
        !self.shift.is_empty()
    }

    pub fn degrees(&self) -> Vec<u32> {
        let mut d = vec![0u32; self.n];
        for &[a, b] in &self.edges {
            d[a as usize] += 1;
            d[b as usize] += 1;
        }
        d
    }

    /// `(<k>, <k^2>)` over vertices.
    pub fn degree_moments(&self) -> (f64, f64) {
        let d = self.degrees();
        let n = self.n as f64;
        let k1 = d.iter().map(|&k| k as f64).sum::<f64>() / n;
        let k2 = d.iter().map(|&k| (k as f64).powi(2)).sum::<f64>() / n;
        (k1, k2)
    }

    /// Neighbour lists (both directions of every edge).
    pub fn adjacency(&self) -> Adjacency {
        let deg = self.degrees();
        let mut offsets = Vec::with_capacity(self.n + 1);
        offsets.push(0u32);
        for &k in &deg {
            offsets.push(offsets.last().unwrap() + k);
        }
        let total = *offsets.last().unwrap() as usize;
        let mut fill: Vec<u32> = offsets[..self.n].to_vec();
        let mut targets = vec![0u32; total];
        let mut shifts = vec![[0i32; 2]; total];
        for (e, &[a, b]) in self.edges.iter().enumerate() {
            let d = if self.is_periodic() { self.shift[e] } else { [0, 0] };
            let ia = fill[a as usize] as usize;
            targets[ia] = b;
            shifts[ia] = d;
            fill[a as usize] += 1;
            let ib = fill[b as usize] as usize;
            targets[ib] = a;
            shifts[ib] = [-d[0], -d[1]];
            fill[b as usize] += 1;
        }
        Adjacency { offsets, targets, shifts }
    }
}

/// Periodic lattices on an `l x l` torus of unit cells.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lattice {
    /// Coordination 4; one site per cell.
    Square,
    /// Coordination 6; one site per cell, bonds along (1,0), (0,1), (1,-1).
    Triangular,
    /// Coordination 3; two sites per cell (the brick-wall form).
    Honeycomb,
}

impl Lattice {
    pub fn name(self) -> &'static str {
        match self {
            Lattice::Square => "square",
            Lattice::Triangular => "triangular",
            Lattice::Honeycomb => "honeycomb",
        }
    }
    pub fn coordination(self) -> u32 {
        match self {
            Lattice::Square => 4,
            Lattice::Triangular => 6,
            Lattice::Honeycomb => 3,
        }
    }
    pub fn build(self, l: usize) -> Graph {
        match self {
            Lattice::Square => cell_lattice(l, &[[1, 0], [0, 1]], "square"),
            Lattice::Triangular => cell_lattice(l, &[[1, 0], [0, 1], [1, -1]], "triangular"),
            Lattice::Honeycomb => honeycomb(l),
        }
    }
}

/// A Bravais lattice with one site per cell and the given bond vectors.
fn cell_lattice(l: usize, bonds: &[[i32; 2]], name: &str) -> Graph {
    assert!(l >= 3, "a torus needs at least 3 cells per side to avoid double bonds");
    let li = l as i32;
    let site = |x: i32, y: i32| (y.rem_euclid(li) * li + x.rem_euclid(li)) as u32;
    let mut edges = Vec::with_capacity(l * l * bonds.len());
    let mut shift = Vec::with_capacity(l * l * bonds.len());
    for y in 0..li {
        for x in 0..li {
            for &[dx, dy] in bonds {
                edges.push([site(x, y), site(x + dx, y + dy)]);
                shift.push([dx, dy]);
            }
        }
    }
    Graph { n: l * l, edges, shift, name: format!("{name} {l}x{l}") }
}

/// Honeycomb lattice: site `A` of cell `(x, y)` is `2 (y l + x)`, site `B` is
/// that plus one; `A(x, y)` bonds to `B(x, y)`, `B(x-1, y)` and `B(x, y-1)`.
fn honeycomb(l: usize) -> Graph {
    assert!(l >= 3, "a torus needs at least 3 cells per side");
    let li = l as i32;
    let cell = |x: i32, y: i32| (y.rem_euclid(li) * li + x.rem_euclid(li)) as u32;
    let mut edges = Vec::with_capacity(3 * l * l);
    let mut shift = Vec::with_capacity(3 * l * l);
    for y in 0..li {
        for x in 0..li {
            let a = 2 * cell(x, y);
            for [dx, dy] in [[0, 0], [-1, 0], [0, -1]] {
                edges.push([a, 2 * cell(x + dx, y + dy) + 1]);
                shift.push([dx, dy]);
            }
        }
    }
    Graph { n: 2 * l * l, edges, shift, name: format!("honeycomb {l}x{l}") }
}

/// Erdos-Renyi `G(n, m)`: `m` edges between independent uniform pairs of
/// distinct vertices (repeated pairs allowed). The first `k` edges of the
/// list are themselves a `G(n, k)`, so adding them in order sweeps the mean
/// degree `c = 2k/n`.
pub fn erdos_renyi(n: usize, m: usize, rng: &mut Rng) -> Graph {
    assert!(n >= 2);
    let mut edges = Vec::with_capacity(m);
    while edges.len() < m {
        let a = rng.below(n as u64) as u32;
        let b = rng.below(n as u64) as u32;
        if a != b {
            edges.push([a, b]);
        }
    }
    Graph { n, edges, shift: Vec::new(), name: format!("Erdos-Renyi G({n}, {m})") }
}

/// Configuration model: each vertex gets `degrees[v]` stubs and the stubs are
/// paired uniformly at random. The edge list comes out in random order.
pub fn configuration_model(degrees: &[u32], rng: &mut Rng) -> Graph {
    let mut stubs: Vec<u32> = Vec::with_capacity(degrees.iter().map(|&k| k as usize).sum());
    for (v, &k) in degrees.iter().enumerate() {
        stubs.extend(std::iter::repeat_n(v as u32, k as usize));
    }
    assert!(stubs.len().is_multiple_of(2), "the degree sum must be even");
    rng.shuffle(&mut stubs);
    let edges = stubs.chunks_exact(2).map(|c| [c[0], c[1]]).collect();
    Graph { n: degrees.len(), edges, shift: Vec::new(), name: format!("configuration model, n = {}", degrees.len()) }
}

/// Random `k`-regular multigraph (configuration model with every degree `k`).
pub fn random_regular(n: usize, k: u32, rng: &mut Rng) -> Graph {
    let mut g = configuration_model(&vec![k; n], rng);
    g.name = format!("random {k}-regular, n = {n}");
    g
}
