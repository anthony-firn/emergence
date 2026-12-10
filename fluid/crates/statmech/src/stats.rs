//! Error bars.
//!
//! * [`mean_se`]: mean and standard error of independent values.
//! * [`jackknife`]: the standard error of a non-linear estimator (a
//!   threshold solved from pooled histograms, a peak position) from
//!   leave-one-batch-out estimates (Efron and Stein, Ann. Stat. 9, 586
//!   (1981)).
//! * [`autocorrelation_time`]: the integrated autocorrelation time of a
//!   Markov-chain series with Sokal's self-consistent window (Sokal, "Monte
//!   Carlo methods in statistical mechanics", 1996 Cargese lectures). Not
//!   needed for percolation, whose samples are independent; it is here for
//!   the Ising and other Markov-chain rungs.
//! * [`binomial_weights`] and [`canonical`]: Newman and Ziff's transform from
//!   a fixed number of occupied sites or bonds (microcanonical) to a fixed
//!   occupation probability (canonical): `Q(p) = sum_n B(N, n, p) Q_n`.

/// Mean and standard error of independent values.
pub fn mean_se(values: &[f64]) -> (f64, f64) {
    let n = values.len();
    assert!(n >= 2, "a standard error needs at least two values");
    let m = values.iter().sum::<f64>() / n as f64;
    let var = values.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (n - 1) as f64;
    (m, (var / n as f64).sqrt())
}

/// Jackknife over `batches` independent batches. `estimate(None)` uses all
/// batches; `estimate(Some(i))` leaves batch `i` out. Returns the all-batch
/// estimate and its jackknife standard error
/// `sqrt((B-1)/B * sum_i (theta_i - mean)^2)`.
pub fn jackknife(batches: usize, estimate: impl Fn(Option<usize>) -> f64) -> (f64, f64) {
    assert!(batches >= 2, "the jackknife needs at least two batches");
    let full = estimate(None);
    let loo: Vec<f64> = (0..batches).map(|i| estimate(Some(i))).collect();
    let m = loo.iter().sum::<f64>() / batches as f64;
    let ss = loo.iter().map(|t| (t - m) * (t - m)).sum::<f64>();
    (full, ((batches - 1) as f64 / batches as f64 * ss).sqrt())
}

/// Integrated autocorrelation time `tau = 1/2 + sum_{t>=1} rho(t)`, summed
/// up to the first window `W >= c tau(W)` (Sokal's choice `c` is about 5 to
/// 6). The standard error of the mean of `n` correlated values is
/// `sqrt(2 tau var / n)`.
pub fn autocorrelation_time(x: &[f64], c: f64) -> f64 {
    let n = x.len();
    assert!(n >= 4);
    let m = x.iter().sum::<f64>() / n as f64;
    let var = x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / n as f64;
    if var == 0.0 {
        return 0.5;
    }
    let mut tau = 0.5;
    for t in 1..n / 2 {
        let r = x[..n - t].iter().zip(&x[t..]).map(|(a, b)| (a - m) * (b - m)).sum::<f64>() / ((n - t) as f64 * var);
        tau += r;
        if t as f64 >= c * tau {
            break;
        }
    }
    tau
}

/// The binomial distribution `B(n, k, p)` over the `k` where it exceeds
/// `1e-17` of its mode, as `(first k, weights)`, normalised to sum 1.
/// Computed by ratios outward from the mode, so it neither overflows nor
/// underflows for large `n`.
pub fn binomial_weights(n: usize, p: f64) -> (usize, Vec<f64>) {
    assert!((0.0..=1.0).contains(&p));
    if p == 0.0 {
        return (0, vec![1.0]);
    }
    if p == 1.0 {
        return (n, vec![1.0]);
    }
    let mode = (((n + 1) as f64 * p).floor() as usize).min(n);
    let r = p / (1.0 - p);
    let mut up = vec![1.0f64];
    let (mut v, mut k) = (1.0, mode);
    while k < n {
        v *= (n - k) as f64 / (k + 1) as f64 * r;
        if v < 1e-17 {
            break;
        }
        up.push(v);
        k += 1;
    }
    let mut down = Vec::new();
    let (mut v, mut k) = (1.0, mode);
    while k > 0 {
        v *= k as f64 / ((n - k + 1) as f64 * r);
        if v < 1e-17 {
            break;
        }
        down.push(v);
        k -= 1;
    }
    let first = mode - down.len();
    let mut w: Vec<f64> = down.into_iter().rev().collect();
    w.extend(up);
    let s: f64 = w.iter().sum();
    w.iter_mut().for_each(|x| *x /= s);
    (first, w)
}

/// Canonical average `sum_k B(n, k, p) q[k]` of a microcanonical curve
/// `q[0..=n]`.
pub fn canonical(q: &[f64], p: f64) -> f64 {
    let n = q.len() - 1;
    let (first, w) = binomial_weights(n, p);
    w.iter().zip(&q[first..]).map(|(wi, qi)| wi * qi).sum()
}
