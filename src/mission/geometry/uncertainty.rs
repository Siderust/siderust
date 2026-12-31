//! First-order uncertainty of an instantaneous geometric observation.
//!
//! The target's Cartesian error is mapped through the local derivative H
//! of the observation, giving P_obs = H P_state Hᵀ. A transverse position
//! error shifts the sight line by that error divided by range. The same
//! tilt also changes the measured radial component of relative velocity.
//! Keeping those terms together preserves the angular/range-rate covariance.
//!
//! Both states must share a TT epoch. Supply the target covariance at that
//! epoch in the same frame and center, in (km, km/s) Cartesian order.
//! [`StateCovariance`] carries the frame only. Its epoch and association
//! with the target are the caller's responsibility. The observer, time and
//! orientation are exact. No light-time, refraction or propagation is applied.
//!
//! The input type stores symmetric blocks. Use its checked constructor
//! when importing an external matrix, since the unchecked constructor
//! discards the lower triangle. The projection accepts rank deficiency.
//! Residuals within 64 machine epsilons in the normalized correlation
//! matrix are treated as zero during pivoted factorization.
//!
//! Use for small position errors compared with range. The first two errors
//! are offsets in an orthonormal tangent plane at the nominal direction.
//! They stay local across the longitude wrap. Converting back to longitude
//! uncertainty near an axis is ill-conditioned. For large errors or strongly
//! curved error distributions, sample the nonlinear model directly.
//!
//! See Tapley, Schutz & Born, *Statistical Orbit Determination* (2004),
//! chapter 4, and the independent checks in `tests/observation_covariance.rs`.

use super::{azimuth_elevation_range, AzElRange, LocalFrame, MetersPerSecond};
use crate::astro::dynamics::{OrbitState, StateCovariance};
use crate::coordinates::{
    centers::Geocentric,
    frames::{Horizontal, ECEF, GCRS},
};
#[cfg(not(feature = "std"))]
use crate::qtty::Real;
use affn::{spherical::Direction, ReferenceFrame};
use core::{array::from_fn, marker::PhantomData};
use qtty::{angular::Radians, length::Meters};
use tempoch::{Time, TT};

/// Errors in the linearization point, covariance or arithmetic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// Observer and target are not simultaneous.
    #[error("different TT epochs")]
    EpochMismatch,
    /// Non-finite input, invalid latitude or unrepresentable result.
    #[error("invalid geometry or numerical overflow")]
    InvalidGeometry,
    /// The line of sight or its longitude basis is unresolved.
    #[error("undefined line of sight or angular basis")]
    Singular,
    /// Covariance must be finite and positive semidefinite.
    #[error("invalid target covariance")]
    InvalidCovariance,
}

/// Symmetric covariance in the observing frame F at the common TT epoch.
/// The angular components are ordered along increasing longitude, then
/// increasing latitude. See [`equatorial`] and [`horizontal`] for axes.
#[derive(Debug, Clone, Copy)]
pub struct ObservationCovariance<F: ReferenceFrame> {
    epoch: Time<TT>,
    matrix: [[f64; 4]; 4],
    frame: PhantomData<F>,
}

impl<F: ReferenceFrame> ObservationCovariance<F> {
    /// Linearization epoch.
    pub fn epoch(&self) -> Time<TT> {
        self.epoch
    }
    /// Full covariance in longitude tangent (rad), latitude tangent (rad),
    /// range (m), range rate (m/s) order. Entry (i,j) has the product
    /// of the two indicated units. No angular wrapping is applied to errors.
    pub fn to_row_major(&self) -> [[f64; 4]; 4] {
        self.matrix
    }
    /// One standard deviation along each tangent axis, in matrix order.
    pub fn angular_sigmas(&self) -> [Radians; 2] {
        from_fn(|i| Radians::new(self.matrix[i][i].sqrt()))
    }
    /// Slant range standard deviation.
    pub fn range_sigma(&self) -> Meters {
        Meters::new(self.matrix[2][2].sqrt())
    }
    /// Radial velocity standard deviation (positive rate is receding).
    pub fn range_rate_sigma(&self) -> MetersPerSecond {
        MetersPerSecond::new(self.matrix[3][3].sqrt())
    }
}

/// Observer-relative GCRS direction and covariance. The angular offsets
/// are cos(dec) dRA and dDec. RA increases from +X towards +Y.
///
/// # Errors
/// Returns [`Error`] for mismatched epochs, invalid geometry or covariance,
/// coincident positions, or an unresolved celestial pole (see [`horizontal`]).
pub fn equatorial(
    observer: &OrbitState,
    target: &OrbitState,
    covariance: &StateCovariance<GCRS>,
) -> Result<(Direction<GCRS>, ObservationCovariance<GCRS>), Error> {
    let (direction, matrix) = project(
        observer,
        target,
        covariance,
        [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    )?;
    Ok((direction.to_spherical(), matrix))
}

/// Geometric [`AzElRange`] and covariance in cos(el) dAz, dEl, range
/// and range rate. Azimuth increases from local north towards east.
/// Supply ECEF velocities as time derivatives of rotating coordinates.
/// The local geodetic basis must correspond to the observer.
///
/// # Errors
/// Returns [`Error`] for mismatched epochs, non-finite quantities, invalid
/// latitude or covariance, or coincident positions. At zenith or nadir
/// (celestial poles for [`equatorial`]) the longitude axis is arbitrary.
/// Reject projected unit lengths at or below sqrt(machine epsilon), where
/// the vertical component can round to unity.
pub fn horizontal(
    observer: &OrbitState<Geocentric, ECEF>,
    target: &OrbitState<Geocentric, ECEF>,
    covariance: &StateCovariance<ECEF>,
    frame: LocalFrame,
) -> Result<(AzElRange, ObservationCovariance<Horizontal>), Error> {
    if !frame.lat.value().is_finite()
        || frame.lat.value().abs() > core::f64::consts::FRAC_PI_2
        || !frame.lon.value().is_finite()
    {
        return Err(Error::InvalidGeometry);
    }
    let [east, north, up] = frame.basis::<ECEF>().map_err(|_| Error::InvalidGeometry)?;
    let axes = [north, east, up].map(|d| [d.x(), d.y(), d.z()]);
    let (_, matrix) = project(observer, target, covariance, axes)?;
    let op = observer.position.to_unit();
    let tp = target.position.to_unit();
    // Check the metre representation used by the deterministic solver too.
    if (tp - op).normalize().is_err() {
        return Err(Error::Singular);
    }
    let nominal = azimuth_elevation_range(
        &op,
        &observer.velocity.to_unit(),
        &tp,
        &target.velocity.to_unit(),
        frame,
    )
    .map_err(|_| Error::InvalidGeometry)?;
    if !nominal.range.value().is_finite()
        || !nominal.range_rate.value().is_finite()
        || !nominal.pointing.polar_angle().value().is_finite()
        || !nominal.pointing.azimuth_angle().value().is_finite()
    {
        return Err(Error::InvalidGeometry);
    }
    Ok((nominal, matrix))
}

type Row = [f64; 6];

fn project<F: ReferenceFrame, O: ReferenceFrame>(
    observer: &OrbitState<Geocentric, F>,
    target: &OrbitState<Geocentric, F>,
    covariance: &StateCovariance<F>,
    axes: [[f64; 3]; 3],
) -> Result<(affn::cartesian::Direction<F>, ObservationCovariance<O>), Error> {
    if !observer.epoch.raw().value().is_finite() || !target.epoch.raw().value().is_finite() {
        return Err(Error::InvalidGeometry);
    }
    if observer.epoch != target.epoch {
        return Err(Error::EpochMismatch);
    }
    let r = target.position - observer.position;
    let v = target.velocity - observer.velocity;
    let range = r.magnitude().value();
    let velocity = [v.x().value(), v.y().value(), v.z().value()];
    if !range.is_finite() || !velocity.iter().all(|x| x.is_finite()) {
        return Err(Error::InvalidGeometry);
    }
    let dir = r.normalize().map_err(|_| Error::Singular)?;
    let u = [dir.x(), dir.y(), dir.z()];
    let dot = |a: [f64; 3]| a[0] * u[0] + a[1] * u[1] + a[2] * u[2];
    let [x, y, z] = axes.map(dot);
    let xy = (x * x + y * y).sqrt();
    if xy <= f64::EPSILON.sqrt() {
        return Err(Error::Singular);
    }
    let radial = dot(velocity);
    let mut h = [[0.; 6]; 4];
    // State columns are km and km/s. Only the two linear outputs use SI.
    for i in 0..3 {
        h[0][i] = (x * axes[1][i] - y * axes[0][i]) / xy / range;
        h[1][i] = (xy * axes[2][i] - z * (x * axes[0][i] + y * axes[1][i]) / xy) / range;
        h[2][i] = 1000. * u[i];
        h[3][i] = 1000. * (velocity[i] - radial * u[i]) / range;
        h[3][i + 3] = 1000. * u[i];
    }
    let matrix = propagate(covariance.to_row_major(), h)?;
    Ok((
        dir,
        ObservationCovariance {
            epoch: target.epoch,
            matrix,
            frame: PhantomData,
        },
    ))
}

// Factor the correlation matrix by complete diagonal pivoting. Unlike
// strictly positive-definite solves this permits known state components
// and rank-deficient covariances. Accumulate (H L)(H L)ᵀ directly so a
// near-cancelling projection cannot create negative marginal variances.
fn propagate(mut p: [Row; 6], h: [Row; 4]) -> Result<[[f64; 4]; 4], Error> {
    let sigma: [f64; 6] = from_fn(|i| p[i][i].sqrt());
    if !sigma.iter().all(|s| s.is_finite()) {
        return Err(Error::InvalidCovariance);
    }
    for i in 0..6 {
        for j in i..6 {
            let mut c = p[i][j];
            if c != 0. {
                c = c / sigma[i] / sigma[j];
            }
            if !c.is_finite() {
                return Err(Error::InvalidCovariance);
            }
            p[i][j] = c;
            p[j][i] = c;
        }
    }
    let mut out = [[0.; 4]; 4];
    // Roundoff floor for six outer-product updates in correlation units.
    const TOL: f64 = 64. * f64::EPSILON;
    for _ in 0..6 {
        let k = (1..6).fold(0, |best, i| if p[i][i] > p[best][best] { i } else { best });
        if p[k][k] <= TOL {
            if p.iter().flatten().any(|c| c.abs() > TOL) {
                return Err(Error::InvalidCovariance);
            }
            break;
        }
        let root = p[k][k].sqrt();
        let col = p[k].map(|c| c / root);
        for (i, row) in p.iter_mut().enumerate() {
            for (j, c) in row.iter_mut().enumerate() {
                *c -= col[i] * col[j];
                if !c.is_finite() || (i == j && *c < -TOL) {
                    return Err(Error::InvalidCovariance);
                }
            }
        }
        let projected = h.map(|row| (0..6).map(|i| row[i] * sigma[i] * col[i]).sum::<f64>());
        for (i, row) in out.iter_mut().enumerate() {
            for (j, c) in row.iter_mut().enumerate() {
                *c += projected[i] * projected[j];
                if !c.is_finite() {
                    return Err(Error::InvalidGeometry);
                }
            }
        }
    }
    Ok(out)
}
