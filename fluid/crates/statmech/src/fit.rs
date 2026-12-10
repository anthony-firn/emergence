//! Weighted least squares and finite-size extrapolation.
//!
//! A finite system shows a transition shifted and smeared by its size. Where
//! theory gives the form of the leading correction, `Q_L = Q + a L^-omega`,
//! a weighted straight-line fit in `L^-omega` extrapolates to the infinite
//! system. The fit returns its covariance and chi-square: when
//! `chi^2 / dof > 1` the scatter exceeds the error bars, and
//! [`Fit::se_scaled`] inflates the parameter errors by `sqrt(chi^2/dof)`
//! (the Particle Data Group convention), so a bad fit cannot hide behind
//! small error bars.

/// A linear least-squares fit `y = sum_j beta_j f_j(x)`.
#[derive(Clone, Debug)]
pub struct Fit {
    pub params: Vec<f64>,
    /// Covariance of the parameters (from the input error bars).
    pub cov: Vec<Vec<f64>>,
    pub chi2: f64,
    pub dof: usize,
}

impl Fit {
    /// Standard error of parameter `j` from the input error bars alone.
    pub fn se(&self, j: usize) -> f64 {
        self.cov[j][j].sqrt()
    }
    /// Standard error of parameter `j`, inflated by `sqrt(chi^2/dof)` when
    /// that exceeds 1.
    pub fn se_scaled(&self, j: usize) -> f64 {
        let s = if self.dof > 0 { (self.chi2 / self.dof as f64).max(1.0).sqrt() } else { 1.0 };
        self.se(j) * s
    }
}

/// Weighted least squares with one-sigma errors `sigma` and basis functions
/// `basis`. Solves the normal equations by Gauss-Jordan elimination (the
/// fits here have two or three parameters).
pub fn least_squares(x: &[f64], y: &[f64], sigma: &[f64], basis: &[&dyn Fn(f64) -> f64]) -> Fit {
    let (n, k) = (x.len(), basis.len());
    assert!(n == y.len() && n == sigma.len() && n >= k && k >= 1);
    let mut a = vec![vec![0.0; k]; k];
    let mut b = vec![0.0; k];
    for i in 0..n {
        let w = 1.0 / (sigma[i] * sigma[i]);
        let f: Vec<f64> = basis.iter().map(|g| g(x[i])).collect();
        for r in 0..k {
            b[r] += w * f[r] * y[i];
            for c in 0..k {
                a[r][c] += w * f[r] * f[c];
            }
        }
    }
    let cov = invert(a);
    let params: Vec<f64> = (0..k).map(|r| (0..k).map(|c| cov[r][c] * b[c]).sum()).collect();
    let chi2 = (0..n)
        .map(|i| {
            let fit: f64 = basis.iter().zip(&params).map(|(g, p)| p * g(x[i])).sum();
            ((y[i] - fit) / sigma[i]).powi(2)
        })
        .sum();
    Fit { params, cov, chi2, dof: n - k }
}

/// Fit `Q_L = Q + a L^-omega` and return the fit (`params[0]` is `Q`).
pub fn finite_size(sizes: &[f64], values: &[f64], sigma: &[f64], omega: f64) -> Fit {
    least_squares(sizes, values, sigma, &[&|_| 1.0, &|l: f64| l.powf(-omega)])
}

/// Inverse of a small symmetric positive-definite matrix (Gauss-Jordan with
/// partial pivoting).
fn invert(mut a: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
    let k = a.len();
    let mut inv: Vec<Vec<f64>> = (0..k).map(|i| (0..k).map(|j| (i == j) as u8 as f64).collect()).collect();
    for col in 0..k {
        let piv = (col..k).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs())).unwrap();
        assert!(a[piv][col].abs() > 0.0, "singular normal equations");
        a.swap(col, piv);
        inv.swap(col, piv);
        let d = a[col][col];
        for j in 0..k {
            a[col][j] /= d;
            inv[col][j] /= d;
        }
        for r in 0..k {
            if r != col {
                let f = a[r][col];
                for j in 0..k {
                    a[r][j] -= f * a[col][j];
                    inv[r][j] -= f * inv[col][j];
                }
            }
        }
    }
    inv
}
