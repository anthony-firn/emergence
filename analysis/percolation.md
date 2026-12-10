# Percolation: when does a lattice or a network connect?

Implementation: `fluid/crates/statmech` (the shared foundation and
percolation), a statistical claim type in `fluid/crates/emergence`
(`Rigor::Statistical`, `Measurement`), and a kernel-checked finite statement
in `lean/SelfDualCrossing.lean`. The full-size runs are
`statmech/examples/percolation_study.rs`; the figure is made by
`analysis/percolation_plots.py`.

Fill sites or links of a graph at random with probability `p`. Below a sharp
threshold `p_c` every cluster is small; above it one giant cluster holds a
finite share of everything. It is the simplest emergent transition: pure
geometry, no energy and no dynamics. The same union-find code runs on a grid
and on a random network, and the two disagree about where the threshold is
(1/2 against 1/3 for the examples below), which is the point of the page
draft.

All timings: i7-13620H, 4 threads, `nice -n 10`, release build.

## The ladder

Every threshold has the engine's ladder shape: a cheap model, a cheap
indicator of where it fails, and an unfold to a finer model.

| rung | model | rigor | square bond | square site |
|---|---|---|---|---|
| tree (Bethe) | `p_c = <k>/(<k^2> - <k>)`, `1/(z-1)` on a lattice | exact on locally tree-like graphs; on a lattice a rigorous **lower bound** (non-backtracking walks, Hamilton and Pryadko 2014) | 1/3 (33% low) | 1/3 (44% low) |
| Monte Carlo | Newman-Ziff sweeps on `L x L` tori, finite-size extrapolation | `Statistical`: value with a standard error from 32 independent batches | 0.500013 +- 0.000023 | 0.592781 +- 0.000025 |
| exact / published | Kesten 1980; Jacobsen 2015 transfer matrices | exact; published `+- 2e-14` | 1/2 | 0.59274605079210(2) |

The tree rung is exact for random graphs (they are locally tree-like) and
33 to 44% low on the square lattice, where short loops are everywhere. The
indicator that should flag this is the short-loop density; calibrating that
indicator across graph families is the open question listed at the end.

## Results against known answers

"sigma" is (measured - known) / (combined standard error). Every row is an
`emergence::Measurement` with its reference; a row is flagged when `|z| > 3`.

**Lattices.** Square: wrapping on `L x L` tori, `L` = 32 to 512, fitted
in `L^-11/4`. Triangular and honeycomb: crossings of `R_L` and `R_2L`, `L` =
32 to 256, fitted in the same power.

| quantity | measured | known | sigma |
|---|---|---|---|
| square bond `p_c` | 0.500013 +- 0.000023 | 1/2, exact (Kesten 1980) | +0.6 |
| square site `p_c` | 0.592781 +- 0.000025 | 0.59274605079210, published (Jacobsen 2015) | +1.4 |
| triangular site `p_c` | 0.50003 +- 0.00037 | 1/2, exact (Sykes and Essam 1964) | +0.1 |
| triangular bond `p_c` | 0.34746 +- 0.00010 | `2 sin(pi/18)` = 0.347296, exact (Wierman 1981) | +1.6 |
| honeycomb bond `p_c` | 0.65279 +- 0.00010 | `1 - 2 sin(pi/18)` = 0.652704, exact (Wierman 1981) | +0.8 |
| `R_h` from the 256/512 bond crossing | 0.528 +- 0.013 | 0.521058290, exact (Pinson 1994) | +0.5 |
| `R_h` from the 256/512 site crossing | 0.529 +- 0.009 | 0.521058290 | +0.9 |
| fractal dimension of the largest cluster at `p = 1/2`, `M ~ L^D`, `L` = 32 to 512 | 1.8952 +- 0.0020 | 91/48 = 1.895833, exact | -0.3 |

The fractal dimension moves with the fit range (1.8932 +- 0.0037 from
`L` = 64, 1.9017 +- 0.0050 from `L` = 128), all within 1.2 sigma.

**Random networks.** `N` = 10^4 to 10^6 (five sizes, `10^(1/2)` apart);
two independent replicates with disjoint random streams (seed offsets 0 and
500), shown as "replicate A / replicate B".

| quantity | measured | known | sigma |
|---|---|---|---|
| Erdos-Renyi threshold, `S1/N^(2/3)` crossings fitted in `N^-2/3` | 0.9990 +- 0.0015 / 0.9983 +- 0.0032 | `c = 1`, exact | -0.7 / -0.5 |
| random 3-regular threshold, same estimator | 0.50012 +- 0.00036 / 0.50030 +- 0.00041 | `1/(k-1)` = 1/2, exact | +0.3 / +0.7 |
| largest cluster at `c = 1` grows as `N^x` | 0.6726 +- 0.0052 / 0.6709 +- 0.0083 | 2/3, exact (Aldous 1997) | +1.1 / +0.5 |
| Erdos-Renyi giant, `N = 10^6`, `c = 1.5` | 0.58268 +- 0.00004 / 0.58283 +- 0.00005 | 0.582812 (`S = 1 - e^(-cS)`) | **-3.1** / +0.3 |
| same, `c = 2` | 0.796819 +- 0.000029 / 0.796838 +- 0.000024 | 0.796812 | +0.2 / +1.1 |
| same, `c = 3` | 0.940477 +- 0.000013 / 0.940482 +- 0.000015 | 0.940480 | -0.2 / +0.2 |
| 3-regular giant, `N = 10^6`, `p = 0.55` | 0.45235 +- 0.00018 / 0.45226 +- 0.00016 | `1 - ((1-p)/p)^3` = 0.452292 | +0.3 / -0.2 |
| same, `p = 0.6` | 0.70372 +- 0.00006 / 0.70361 +- 0.00007 | 19/27 = 0.703704 | +0.2 / -1.5 |
| same, `p = 0.75` | 0.962944 +- 0.000020 / 0.962944 +- 0.000018 | 26/27 = 0.962963 | -1.0 / -1.1 |
| same, `p = 0.9` | 0.998626 +- 0.000003 / 0.998627 +- 0.000002 | 0.998628 | -0.7 / -0.7 |

The giant fractions at `N = 316,228` (not shown) agree within 1.4 sigma in
both replicates. A second threshold estimator, the peak of the mean size of
the non-largest clusters, is kept as a cross-check; it is not reliable at
these sizes (below).

Run time on 4 threads: square 7 min, other lattices 3 min, each network
replicate 1 min (480 MB).

![Square-lattice wrapping curves, the finite-size extrapolation, and the network thresholds](percolation.jpg)

## Methods

**Newman-Ziff sweeps.** Occupy the sites or bonds of a graph one at a time
in a random order, and merge clusters with union-find. One sweep then
measures an observable at every occupation number `n`. The binomial
transform `Q(p) = sum_n B(N, n, p) Q_n` (`stats::canonical`) turns those into
averages at fixed `p` (Newman and Ziff, Phys. Rev. E 64, 016706 (2001)).

**Wrapping on a torus.** The union-find also stores each vertex's
displacement to its cluster root (`WrapUnionFind`). A bond that closes a loop
inside one cluster reveals the loop's winding; a non-zero winding means the
cluster wraps the torus. Tested against a brute-force search that assigns
unwrapped positions (`tests/foundation.rs`, 900 random configurations on
three lattices).

**Thresholds on the square lattice.** The probability `R_h` that a cluster
wraps one given direction is universal at `p_c`: 0.521058290 on a square
torus (Pinson 1994). Solving `R_L(p) = R_h` gives `p_L`, which approaches
`p_c` as `L^-11/4` (Newman and Ziff 2001). A weighted fit
`p_L = p_c + a L^-11/4` over `L = 32 ... 512` extrapolates; the error bar is
inflated by `sqrt(chi^2/dof)` whenever the fit is worse than its error bars.

**Thresholds without the universal value.** For the triangular and
honeycomb lattices the torus is a 60-degree rhombus, whose `R_h` I do not
have. The point where the curves `R_L(p)` and `R_2L(p)` cross converges at
the same rate and needs no universal value; each pair uses two independent
runs. On the square lattice the crossings also measure `R_h` itself, a check
of universality.

**Random graphs.** Erdos-Renyi `G(N, M)`: the first `k` of `1.5 N` random
edges are a `G(N, k)` with mean degree `c = 2k/N`. Random 3-regular: the
configuration model, edges occupied in random order (bond percolation
`p = k/M`). Per sweep, the largest-cluster fraction is recorded at fixed
occupations and compared with the exact equations `S = 1 - exp(-cS)` and
`S = 1 - G0(u)`, `u = 1 - p + p G1(u)` (Callaway et al. 2000). For the
threshold, two finite-size estimators, both extrapolated in `N`:
the peak of the mean size of the clusters other than the largest
(shift `N^-1/3`), and the crossing of the rescaled largest cluster
`S1/N^(2/3)` of consecutive sizes (shift `N^-2/3`, the percolation analogue
of a Binder crossing).

**Error bars.** 32 independent batches per estimate, each with its own
random stream (`Rng::stream`), so results do not depend on the thread count.
Non-linear estimators (a threshold solved from pooled histograms, a peak, a
crossing) get jackknife errors. With 32 batches an error bar is itself
uncertain by about 13%.

## The engine change: statistical claims

The engine's `Claim` held an error bound and its rigor (`Asymptotic`,
`Validated`, `Rigorous`). A Monte Carlo result is none of these: it has a
standard error, and a correct error bar is still missed now and then.

- `Rigor::Statistical` sits between `Asymptotic` and `Validated`.
  `Claim::statistical(sigma)` claims `3 sigma`; a correct claim is missed at
  the Gaussian rate `2 (1 - Phi(3)) = 0.27%` (`STATISTICAL_MISS_RATE`). It does
  not cover bias the samples cannot see (finite-size drift): a rung folds
  that in before it claims.
- `Measurement` is the new claim type for statistical results: value,
  standard error, number of independent batches, method, and the `Reference`
  (`Exact` or `Published` with its uncertainty) it is checked against.
  `agreement()` is a z-test with the two uncertainties added in quadrature.
- **Audits test the miss rate, not each miss.** For the other rigors one
  miss means the indicator was too optimistic, and the rung's later claims
  are widened. For a statistical rung that would ratchet the error bars up
  forever. The ladder now recalibrates a statistical rung only when its
  misses since the last recalibration are improbable for a correct error bar
  (one-sided binomial test at `1e-3`, `binomial_upper_tail`), and then starts
  the test afresh.

Tests (`emergence/tests/statistical.rs`): a rung with correct error bars,
4000 audits: 11 misses (10.8 expected), never recalibrated. A rung whose
error bars are 3 times too small: caught after 9 misses, widened by 3.4
(the truth is 3), then at most 10 misses in the last 1000 audits.
`statmech/tests/percolation.rs` puts three Monte Carlo rungs (`L` = 16, 32,
64) on a ladder for the square bond threshold: the engine runs `L = 16`,
finds its certified error bar too wide for a `1.2e-3` request, unfolds to 32
and then 64, accepts `0.50005 +- 0.00025`, and the audit against Kesten's 1/2
finds the error at 0.07 of the claim.

## Kernel-checked: the self-dual crossing identity

On the `n x (n+1)` bond grid (horizontal bonds everywhere, vertical bonds in
the interior columns, `m = n^2 + (n-1)^2` bonds), let `N_k` count the sets of
`k` open bonds that connect the left column to the right one. Planar
self-duality says `N_k + N_(m-k) = C(m, k)` for every `k`, which is the
coefficient form of `P(p) + P(1-p) = 1`, so the crossing probability at
`p = 1/2` is exactly 1/2. That is the finite seed of Kesten's `p_c = 1/2`.

`lean/SelfDualCrossing.lean` proves it for `n = 2` (the Wheatstone bridge,
32 configurations) and `n = 3` (8192 configurations), with core Lean 4.15.0
and no Mathlib, by `decide +kernel`: the Lean kernel itself evaluates every
configuration (no `native_decide`, so the compiler is not trusted). Axioms
used: `propext` and `Quot.sound` only. It also proves the counts
`[0, 0, 2, 8, 5, 1]` and `[0, 0, 0, 3, 38, 209, 627, 1089, 1078, 677, 283, 78,
13, 1]` and that exactly half the configurations cross. For `n = 2` the counts
give the textbook bridge reliability polynomial `2p^2 + 2p^3 - 5p^4 + 2p^5`,
a check that the encoding means what it says. The kernel run takes 50 to
80 s and 3.5 GB of memory. The Rust twin (`statmech::selfdual`, union-find
instead of the Lean file's bit-mask growth) gets the same counts and also
checks `n = 4` (2^25 configurations, 4 s). The identity for every `n` needs
planar duality and is not proved here.

## Honest misses and limits

- **One check disagrees.** The Erdos-Renyi giant at `c = 1.5`,
  `N = 10^6`, is 3.1 sigma low in replicate A. Replicate B at the same point
  is +0.3 sigma, and both replicates at `N = 316,228` are within 1.1 sigma.
  Each pair of replicates makes 28 giant-component checks; at least one
  beyond 3 sigma happens by chance 7% of the time. It stays in the table
  rather than being rerun away.
- **The susceptibility peak is biased at these sizes.** Fitted as
  `x_c + a N^-1/3`, the random 3-regular threshold comes out +3.3 sigma
  (0.50123 +- 0.00038) and +2.5 sigma (0.50056 +- 0.00023) high; adding an
  `N^-2/3` term gives +0.4 and +2.7 sigma, so the two replicates do not even
  agree on the correction. For Erdos-Renyi: -2.8 / -0.5 (one term) and
  -1.3 / -1.4 (two terms). The peak's correction terms are not under control
  at the `1e-3` level for `N <= 10^6`. That is why the table uses the
  rescaled-largest-cluster crossing, whose shift is a power of `N^-1/3`
  smaller and whose fits are consistent (chi^2/dof 0.07 to 1.0), with one
  exception:
- **Erdos-Renyi crossings, replicate B,** scatter more than their error
  bars (chi^2/dof = 11.8/2; the error bar is scaled up 2.5 times), and its
  last pair alone (316,228 / 10^6) is -2.7 sigma. Neighbouring pairs share a
  run (the `N = 316,228` sweep is in two pairs), so the points of each fit are
  correlated and its error bar is somewhat optimistic.
- **The lattice thresholds all lean high:** +0.1 to +1.6 sigma, all five
  on the same side of the exact value (1 chance in 16 if unbiased). A correction to
  scaling that the single-power fits leave out is the likely cause; it is
  inside the error bars today and would show first with more samples.
- **Few degrees of freedom.** The triangular and honeycomb fits have three
  points and two parameters; the triangular site fit has chi^2 = 5.05 on one
  degree of freedom (error bar scaled 2.3 times). With 32 batches every
  error bar is itself uncertain by about 13%.
- **`R_h` on the rhombic torus is measured, not checked.** The three
  lattices give 0.547 +- 0.010, 0.574 +- 0.008 and 0.570 +- 0.008. Universality says they are equal;
  the spread is chi^2 = 5.0 on 2 degrees of freedom (p = 0.08). I have no
  exact value for this torus to compare with.
- **The tree rung's failure indicator is not calibrated.** The tree
  threshold is exact on random graphs and 23 to 60% low on lattices. The
  natural indicator is the density of short loops; it is not yet built, so
  the ladder test uses Monte Carlo rungs only.
- **Lean cost.** The kernel check takes 3.5 GB and 50 to 80 s for `n = 3`;
  `n = 4` (2^25 configurations) is out of the kernel's reach this way, and the
  identity for every `n` is not proved.
- **The generator is not shared yet.** `statmech::Rng` is the one seeded
  generator for new work; the existing magnetism, granular and molecular
  dynamics crates keep their own.

## What option 2 (Ising) reuses

- `Rng` (one generator with independent streams), the lattice builders
  (square, triangular, honeycomb tori) and the random-graph builders (for
  the Bethe `Tc` checks on random regular graphs).
- `UnionFind` is the core of Swendsen-Wang and Wolff cluster updates.
- `stats::autocorrelation_time` (tested on AR(1) against the exact
  `(1+rho)/(2(1-rho))`), `jackknife`, `mean_se`; `fit::finite_size` and
  `least_squares` for Binder-crossing extrapolations; the curve-crossing and
  `largest_crossing` pattern is a Binder crossing.
- `emergence::Measurement` and the statistical audits, unchanged.
- The study-example, JSON and figure pipeline, and the page layout.

## Reproduce

```
cd fluid
cargo test -p emergence -p statmech
cargo run --release -p statmech --example percolation_study -- square 4 square.json
cargo run --release -p statmech --example percolation_study -- lattices 4 lattices.json
cargo run --release -p statmech --example percolation_study -- networks 4 networks.json 0
cargo run --release -p statmech --example percolation_study -- networks 4 - 500
cargo run --release -p statmech --example percolation_study -- selfdual 4
python3 ../analysis/percolation_plots.py square.json networks.json percolation.png
cd ../lean && lean SelfDualCrossing.lean
```

## Sources

- Newman and Ziff, Phys. Rev. E 64, 016706 (2001), arXiv:cond-mat/0101295
  (algorithm, wrapping estimator, `L^-11/4`).
- Pinson, J. Stat. Phys. 75, 1167 (1994) (`R_h` = 0.521058290).
- Kesten, Commun. Math. Phys. 74, 41 (1980) (square bond 1/2).
- Jacobsen, J. Phys. A 48, 454003 (2015) (square site 0.59274605079210(2)),
  as cited by Mertens, arXiv:2109.12102.
- Sykes and Essam, J. Math. Phys. 5, 1117 (1964); Wierman, Adv. Appl. Probab.
  13, 298 (1981) (triangular and honeycomb thresholds).
- den Nijs (1979), Nienhuis (1982) (`nu = 4/3`, `D = 91/48`).
- Erdos and Renyi (1960); Aldous, Ann. Probab. 25, 812 (1997) (critical
  window, `N^(2/3)`).
- Callaway, Newman, Strogatz and Watts, Phys. Rev. Lett. 85, 5468 (2000);
  Cohen, Erez, ben-Avraham and Havlin, Phys. Rev. Lett. 85, 4626 (2000)
  (configuration-model percolation, tree threshold).
- Hamilton and Pryadko, Phys. Rev. Lett. 113, 208701 (2014) (non-backtracking
  lower bound).
- Blackman and Vigna, ACM Trans. Math. Softw. 47, 36 (2021) (xoshiro256**).
- Sokal, Monte Carlo methods in statistical mechanics (1996 lectures)
  (autocorrelation window).
