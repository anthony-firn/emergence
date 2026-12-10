//! Statistical results checked against known answers.
//!
//! A [`Measurement`] is what a Monte Carlo rung returns: a value, its
//! standard error, how many independent batches that error came from, the
//! method, and the exact or published value it is checked against. The
//! check is a z-score, not "the error is at most the claim": a correct
//! 1-sigma error bar is missed one time in three, and a correct 3-sigma claim
//! about one time in 370 ([`STATISTICAL_MISS_RATE`]).
//!
//! [`STATISTICAL_MISS_RATE`]: crate::claim::STATISTICAL_MISS_RATE

use std::fmt::Write;

use crate::claim::{Claim, STATISTICAL_Z};

/// What a measurement is checked against.
#[derive(Clone, Debug, PartialEq)]
pub enum Reference {
    /// A value known exactly: a theorem or a closed form.
    Exact { value: f64, source: String },
    /// A published value with its quoted one-sigma uncertainty.
    Published { value: f64, sigma: f64, source: String },
}

impl Reference {
    pub fn exact(value: f64, source: impl Into<String>) -> Self {
        Reference::Exact { value, source: source.into() }
    }
    pub fn published(value: f64, sigma: f64, source: impl Into<String>) -> Self {
        assert!(sigma >= 0.0 && sigma.is_finite(), "a published uncertainty must be finite and non-negative");
        Reference::Published { value, sigma, source: source.into() }
    }
    pub fn value(&self) -> f64 {
        match self {
            Reference::Exact { value, .. } | Reference::Published { value, .. } => *value,
        }
    }
    /// One-sigma uncertainty of the reference (zero when exact).
    pub fn sigma(&self) -> f64 {
        match self {
            Reference::Exact { .. } => 0.0,
            Reference::Published { sigma, .. } => *sigma,
        }
    }
    pub fn source(&self) -> &str {
        match self {
            Reference::Exact { source, .. } | Reference::Published { source, .. } => source,
        }
    }
    pub fn kind(&self) -> &'static str {
        match self {
            Reference::Exact { .. } => "exact",
            Reference::Published { .. } => "published",
        }
    }
}

/// The outcome of checking a measurement against its reference.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Agreement {
    /// Measured minus reference.
    pub difference: f64,
    /// Combined one-sigma uncertainty of the difference (the two added in
    /// quadrature: the measurement and the reference are independent).
    pub sigma: f64,
    /// `difference / sigma`.
    pub z: f64,
    /// `|z| <= STATISTICAL_Z`.
    pub agrees: bool,
}

/// A statistical result: value, uncertainty, method and reference.
#[derive(Clone, Debug, PartialEq)]
pub struct Measurement {
    pub value: f64,
    /// One standard error, from independent batches (or corrected for
    /// autocorrelation).
    pub sigma: f64,
    /// Independent batches behind `sigma`. With `b` batches the error bar is
    /// itself uncertain by about `1/sqrt(2 (b - 1))` (25% for 9 batches,
    /// 13% for 32).
    pub batches: usize,
    /// How the value was measured (estimator, sizes, samples, fit).
    pub method: String,
    pub reference: Option<Reference>,
}

impl Measurement {
    pub fn new(value: f64, sigma: f64, batches: usize, method: impl Into<String>) -> Self {
        assert!(sigma >= 0.0 && sigma.is_finite(), "a standard error must be finite and non-negative");
        Self { value, sigma, batches, method: method.into(), reference: None }
    }

    /// Mean and standard error of independent batch values.
    pub fn from_batches(values: &[f64], method: impl Into<String>) -> Self {
        let n = values.len();
        assert!(n >= 2, "a standard error needs at least two batches");
        let mean = values.iter().sum::<f64>() / n as f64;
        let var = values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1) as f64;
        Self::new(mean, (var / n as f64).sqrt(), n, method)
    }

    /// Attach the value this measurement is checked against.
    pub fn against(mut self, reference: Reference) -> Self {
        self.reference = Some(reference);
        self
    }

    /// The engine claim: `STATISTICAL_Z` standard errors, rigor
    /// `Statistical`.
    pub fn claim(&self) -> Claim {
        Claim::statistical(self.sigma)
    }

    /// Relative uncertainty of the standard error itself.
    pub fn sigma_uncertainty(&self) -> f64 {
        if self.batches >= 2 {
            1.0 / (2.0 * (self.batches - 1) as f64).sqrt()
        } else {
            f64::INFINITY
        }
    }

    /// The z-score check against the reference, if there is one.
    pub fn agreement(&self) -> Option<Agreement> {
        let r = self.reference.as_ref()?;
        let difference = self.value - r.value();
        let sigma = self.sigma.hypot(r.sigma());
        let z = if sigma > 0.0 {
            difference / sigma
        } else if difference == 0.0 {
            0.0
        } else {
            difference.signum() * f64::INFINITY
        };
        Some(Agreement { difference, sigma, z, agrees: z.abs() <= STATISTICAL_Z })
    }

    /// One line: value, error bar, reference, difference in sigma.
    pub fn summary(&self) -> String {
        let mut s = format!("{:.8} +- {:.1e} (measured, {} batches)", self.value, self.sigma, self.batches);
        if let (Some(r), Some(a)) = (&self.reference, self.agreement()) {
            let _ = write!(
                s,
                "; {} {:.8} [{}]; difference {:+.1e} = {:+.1} sigma{}",
                r.kind(),
                r.value(),
                r.source(),
                a.difference,
                a.z,
                if a.agrees { "" } else { " (DISAGREES)" }
            );
        }
        s
    }
}
