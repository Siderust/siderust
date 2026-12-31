//! Parameter-vector covariance.
//!
//! State-only, frame/center-aware covariance lives in `siderust` as
//! `crate::astro::dynamics::covariance::StateCovariance` and is re-used
//! directly. This module adds [`ParameterCovariance`] for the *full*
//! estimator parameter vector, which mixes state, receiver clocks, biases,
//! scales, and ambiguities (see [`crate::pod::problem::parameter::ParameterOrdering`]).

use crate::pod::problem::parameter::ParameterOrdering;
#[cfg(not(feature = "std"))]
use crate::qtty::{Real, Scalar};
use alloc::vec::Vec;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

/// Covariance data over an ordered estimator parameter vector.
///
/// Entries are finite and stored in row-major order. Each entry uses the
/// product of the engineering units of its row and column parameters.
/// Use [`Self::validate_symmetric`] and [`Self::validate_diagonal_nonneg`]
/// to check necessary covariance properties. Positive semi-definiteness
/// requires a separate matrix test.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "serde", serde(try_from = "ParameterCovarianceData"))]
pub struct ParameterCovariance {
    params: ParameterOrdering,
    data: Vec<f64>,
}

#[cfg(feature = "serde")]
#[derive(Deserialize)]
#[serde(rename = "ParameterCovariance")]
struct ParameterCovarianceData {
    params: ParameterOrdering,
    data: Vec<f64>,
}

#[cfg(feature = "serde")]
impl TryFrom<ParameterCovarianceData> for ParameterCovariance {
    type Error = CovarianceError;

    fn try_from(raw: ParameterCovarianceData) -> Result<Self, Self::Error> {
        Self::new(raw.params, raw.data)
    }
}

/// Errors when validating or transforming a parameter covariance.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum CovarianceError {
    /// Row/column count does not match the expected square dimension.
    #[error("dimension mismatch: expected {expected}x{expected}, got {actual} entries")]
    Dimension {
        /// Expected dimension (will be squared for matrix size).
        expected: usize,
        /// Actual number of elements provided.
        actual: usize,
    },
    /// A matrix entry is not finite.
    #[error("covariance entry {index} in row-major storage is not finite")]
    NonFiniteEntry {
        /// Zero-based row-major index.
        index: usize,
    },
    /// The absolute symmetry tolerance is negative or non-finite.
    #[error("covariance symmetry tolerance must be finite and non-negative, got {0}")]
    InvalidTolerance(f64),
    /// Matrix is not symmetric within tolerance.
    #[error("not symmetric: |C[{i},{j}] - C[{j},{i}]| = {delta} > tol {tol}")]
    NotSymmetric {
        /// Row index.
        i: usize,
        /// Column index.
        j: usize,
        /// Absolute difference between symmetric pairs.
        delta: f64,
        /// Tolerance threshold that was exceeded.
        tol: f64,
    },
    /// Diagonal element is negative, violating positive semi-definiteness.
    #[error("not positive semi-definite: diagonal entry {i} = {value} < 0")]
    NotPsdDiagonal {
        /// Diagonal index.
        i: usize,
        /// Negative diagonal value.
        value: f64,
    },
}

impl ParameterCovariance {
    /// Construct a covariance matrix with one row and column per parameter.
    ///
    /// # Errors
    ///
    /// Rejects inconsistent dimensions and any non-finite entry. Symmetry
    /// and diagonal non-negativity can be checked with their own methods.
    pub fn new(params: ParameterOrdering, data: Vec<f64>) -> Result<Self, CovarianceError> {
        let matrix = Self { params, data };
        matrix.validate_dim()?;
        if let Some(index) = matrix.data.iter().position(|entry| !entry.is_finite()) {
            return Err(CovarianceError::NonFiniteEntry { index });
        }
        Ok(matrix)
    }

    /// Parameter ordering defining the row and column correspondence.
    #[must_use]
    pub const fn parameters(&self) -> &ParameterOrdering {
        &self.params
    }

    /// Row-major entries with `n()` rows and columns.
    #[must_use]
    pub fn data(&self) -> &[f64] {
        &self.data
    }

    /// Dimension of the parameter covariance matrix (number of parameters).
    pub fn n(&self) -> usize {
        self.params.len()
    }

    /// Verify dimensions match `n x n`.
    pub fn validate_dim(&self) -> Result<(), CovarianceError> {
        let n = self.n();
        if n.checked_mul(n) != Some(self.data.len()) {
            return Err(CovarianceError::Dimension {
                expected: n,
                actual: self.data.len(),
            });
        }
        Ok(())
    }

    /// Verify symmetry element-wise using a finite, non-negative absolute
    /// tolerance in the engineering units of each compared pair.
    ///
    /// # Errors
    ///
    /// Rejects an invalid tolerance or asymmetry larger than the tolerance.
    pub fn validate_symmetric(&self, tol: f64) -> Result<(), CovarianceError> {
        if !tol.is_finite() || tol < 0.0 {
            return Err(CovarianceError::InvalidTolerance(tol));
        }
        let n = self.n();
        for i in 0..n {
            for j in (i + 1)..n {
                let a = self.data[i * n + j];
                let b = self.data[j * n + i];
                let delta = (a - b).abs();
                if delta > tol {
                    return Err(CovarianceError::NotSymmetric { i, j, delta, tol });
                }
            }
        }
        Ok(())
    }

    /// Cheap PSD necessary-condition check: all diagonal entries non-negative.
    ///
    /// # Errors
    ///
    /// Returns [`CovarianceError::NotPsdDiagonal`] for a negative diagonal.
    pub fn validate_diagonal_nonneg(&self) -> Result<(), CovarianceError> {
        let n = self.n();
        for i in 0..n {
            let v = self.data[i * n + i];
            if v < 0.0 {
                return Err(CovarianceError::NotPsdDiagonal { i, value: v });
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pod::problem::parameter::{Parameter, ParameterKind};

    fn ord(n: usize) -> ParameterOrdering {
        ParameterOrdering {
            params: (0..n)
                .map(|_| Parameter {
                    kind: ParameterKind::DragScale,
                    initial_value: 1.0,
                    apriori_sigma: None,
                })
                .collect(),
        }
    }

    #[test]
    fn validates_symmetry() {
        let cov = ParameterCovariance::new(ord(2), vec![1.0, 0.5, 0.5, 2.0]).unwrap();
        cov.validate_symmetric(1e-12).unwrap();
        cov.validate_diagonal_nonneg().unwrap();
    }

    #[test]
    fn detects_asymmetry() {
        let cov = ParameterCovariance::new(ord(2), vec![1.0, 0.5, 0.6, 2.0]).unwrap();
        assert!(cov.validate_symmetric(1e-12).is_err());
    }

    #[test]
    fn detects_negative_diagonal() {
        let cov = ParameterCovariance::new(ord(1), vec![-1.0]).unwrap();
        assert!(cov.validate_diagonal_nonneg().is_err());
    }

    #[test]
    fn rejects_nonfinite_values_and_tolerances() {
        for entry in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                ParameterCovariance::new(ord(2), vec![1.0, entry, 0.0, 1.0]),
                Err(CovarianceError::NonFiniteEntry { index: 1 })
            ));
        }
        let cov = ParameterCovariance::new(ord(1), vec![1.0]).unwrap();
        for tolerance in [f64::NAN, f64::INFINITY, -1.0] {
            assert!(matches!(
                cov.validate_symmetric(tolerance),
                Err(CovarianceError::InvalidTolerance(_))
            ));
        }
    }

    #[test]
    #[cfg(feature = "serde")]
    fn legacy_shape_round_trips_and_rejects_bad_dimensions() {
        let legacy = serde_json::json!({ "params": ord(2), "data": [1.0, 0.0, 0.0, 4.0] });
        let matrix: ParameterCovariance = serde_json::from_value(legacy.clone()).unwrap();
        assert_eq!(matrix.parameters(), &ord(2));
        assert_eq!(matrix.data(), &[1.0, 0.0, 0.0, 4.0]);
        assert_eq!(serde_json::to_value(matrix).unwrap(), legacy);
        let invalid = serde_json::json!({ "params": ord(2), "data": [1.0] });
        assert!(serde_json::from_value::<ParameterCovariance>(invalid).is_err());
    }
}
