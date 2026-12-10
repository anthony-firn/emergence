//! Statistical mechanics on lattices and networks.
//!
//! The shared foundation for the emergent phase transitions (percolation
//! first; Ising and synchronisation can reuse every module):
//!
//! * [`rng`]: one seeded generator (xoshiro256**) with independent streams;
//! * [`graph`]: periodic lattices (square, triangular, honeycomb) that keep
//!   each bond's displacement, and random graphs (Erdos-Renyi, configuration
//!   model, random regular);
//! * [`unionfind`]: cluster bookkeeping, plus a variant that tracks
//!   displacements so it can tell when a cluster wraps around a torus;
//! * [`stats`]: batch means, the jackknife, integrated autocorrelation times
//!   and the binomial (canonical-ensemble) transform;
//! * [`fit`]: weighted least squares and finite-size extrapolation;
//! * [`known`]: the exact and published answers, with sources;
//! * [`percolation`]: Newman-Ziff site and bond percolation, wrapping
//!   thresholds, giant components and susceptibility peaks;
//! * [`selfdual`]: exhaustive enumeration of the self-dual crossing identity
//!   (the Rust twin of `lean/SelfDualCrossing.lean`).
//!
//! Every measured number comes back as an [`emergence::Measurement`]: value,
//! standard error, method and the reference it is checked against. See
//! `analysis/percolation.md` for the results.

pub mod fit;
pub mod graph;
pub mod known;
pub mod percolation;
pub mod rng;
pub mod selfdual;
pub mod stats;
pub mod unionfind;

pub use graph::Graph;
pub use rng::Rng;
