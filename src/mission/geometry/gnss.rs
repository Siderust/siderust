// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Instantaneous GNSS sky geometry for a terrestrial receiver (feature `gnss`).
//!
//! A signal must clear the local horizon, minimum elevation and optional
//! terrain mask to contribute. This tests geometry only. It cannot establish
//! antenna gain, satellite health, signal acquisition or tracking. Supply
//! simultaneous geometric positions, without light-time or refraction.
//!
//! Each pseudorange row is `[-east, -north, -up, 1]` for the unit ray from
//! receiver to transmitter. The unknowns are local position corrections and
//! one common clock bias in metres (speed of light times receiver clock
//! offset). All transmitters must share a time reference. Independent,
//! equally precise ranges give dimensionless dilution factors. These are
//! not a weighted covariance estimate or a position solution.
//!
//! For design matrix `G = U S Vᵀ`, the geometry cofactor matrix is
//! `V S⁻² Vᵀ`. Computing its diagonal from the thin SVD avoids forming
//! normal equations. See [ESA Navipedia, Positioning Error](https://gssc.esa.int/navipedia/index.php/Positioning_Error).

use super::TerrainMask;
use crate::coordinates::{
    cartesian::Position,
    centers::{Geocentric, Geodetic},
    frames::ECEF,
    surface::EnuBasis,
    transform::surface_horizontal::angles_from_horizontal_cartesian,
};
use crate::qtty::{Meter, Meters, Radians};
use crate::time::JulianDate;
use core::f64::consts::FRAC_PI_2;
use std::collections::BTreeSet;

/// One satellite at the common observation epoch.
#[derive(Debug, Clone)]
pub struct Transmitter<Id> {
    /// Unique identifier, for example a constellation and PRN.
    pub id: Id,
    /// Geocentric ECEF position in metres, or None for missing data.
    pub position: Option<Position<Geocentric, ECEF, Meter>>,
}

/// Decision for a satellite with a valid line of sight.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Visibility {
    /// Included in the design matrix.
    Used,
    /// Below the minimum elevation, including below the local horizon.
    BelowElevation,
    /// Clears minimum elevation but falls below the terrain profile.
    BelowTerrain,
}

/// Local observation before any signal or propagation corrections.
#[derive(Debug, Clone, Copy)]
pub struct Sightline {
    /// Clockwise from geodetic north through east, in [0, 2π) radians.
    /// Numerically unresolved vertical directions use zero.
    pub azimuth: Radians,
    /// Above the geodetic tangent plane in radians.
    pub elevation: Radians,
    /// Straight-line slant range.
    pub range: Meters,
    /// Mask decision for this satellite.
    pub visibility: Visibility,
}

/// A satellite for which no usable ray could be formed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum StateError {
    /// The caller supplied no position.
    #[error("missing transmitter position")]
    Missing,
    /// Invalid or coincident position.
    #[error("no finite nonzero line of sight")]
    Invalid,
}

/// Geometric precision multipliers for a full-rank solution.
#[derive(Debug, Clone, Copy)]
pub struct Dop {
    /// East and north combined.
    pub hdop: f64,
    /// Local up.
    pub vdop: f64,
    /// Three-dimensional position.
    pub pdop: f64,
    /// Clock bias expressed as a range.
    pub tdop: f64,
    /// Position and clock combined.
    pub gdop: f64,
    /// Spectral condition number of the four-column design matrix.
    pub condition_number: f64,
}

/// Why the visible set does not support a reliable DOP calculation.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum DopError {
    /// Four unknowns require at least four measurements.
    #[error("only {used} usable satellites")]
    Insufficient {
        /// Number passing the masks.
        used: usize,
    },
    /// Numerical rank counts singular values above `n ε σ_max` for n rows.
    #[error("geometry has rank {rank} of 4")]
    RankDeficient {
        /// Number of numerically independent columns.
        rank: usize,
    },
    /// Reject condition numbers exceeding `1/√ε` to retain at least
    /// roughly half the f64 digits against first-order perturbations.
    #[error("ill-conditioned design matrix (condition number {condition_number})")]
    IllConditioned {
        /// Ratio of largest to smallest singular value.
        condition_number: f64,
    },
    /// The singular value decomposition failed or produced invalid values.
    #[error("geometry decomposition failed")]
    Decomposition,
}

/// Per-satellite decisions remain available when DOP is undefined.
#[derive(Debug, Clone)]
pub struct SkyGeometry<Id> {
    /// Common TT Julian date.
    pub epoch: JulianDate,
    /// Input order and IDs, including excluded and missing satellites.
    pub satellites: Vec<(Id, Result<Sightline, StateError>)>,
    /// Unweighted DOP for the satellites marked [`Visibility::Used`].
    pub dop: Result<Dop, DopError>,
}

/// Invalid shared inputs to [`analyze`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum GeometryError {
    /// A finite TT date is required.
    #[error("invalid observation epoch")]
    InvalidEpoch,
    /// Non-finite coordinates or invalid geodetic latitude.
    #[error("invalid ground receiver")]
    InvalidReceiver,
    /// The floor must be within [0, π/2] and the terrain profile valid.
    #[error("invalid elevation or terrain mask")]
    InvalidMask,
    /// Counting one transmitter twice would bias the solution.
    #[error("duplicate transmitter identifier")]
    DuplicateId,
}

/// Analyze one snapshot at a WGS84 ground site. All ECEF positions must
/// refer to `epoch` (TT). No propagation or frame conversion is performed.
/// The floor and terrain thresholds are inclusive. The minimum is in
/// [0, π/2] radians. Terrain elevations must be within ±π/2 with finite
/// bearings unique modulo 2π. This local horizon
/// model does not support spaceborne receivers.
///
/// # Errors
/// Returns [`GeometryError`] for invalid common inputs or duplicate IDs.
/// Missing and invalid positions produce individual [`StateError`] results.
/// See [`DopError`] for diagnostics on the remaining geometry.
pub fn analyze<Id: Ord + Clone>(
    epoch: JulianDate,
    site: &Geodetic<ECEF>,
    transmitters: &[Transmitter<Id>],
    minimum: Radians,
    terrain: Option<&TerrainMask>,
) -> Result<SkyGeometry<Id>, GeometryError> {
    if !epoch.raw().value().is_finite() {
        return Err(GeometryError::InvalidEpoch);
    }
    if !site.longitude().value().is_finite()
        || !(-90.0..=90.0).contains(&site.latitude().value())
        || !site.ellipsoidal_height().value().is_finite()
    {
        return Err(GeometryError::InvalidReceiver);
    }
    if !(0.0..=FRAC_PI_2).contains(&minimum.value())
        || terrain.is_some_and(|mask| !mask.valid_profile())
    {
        return Err(GeometryError::InvalidMask);
    }
    let receiver = site
        .to_cartesian::<Meter>()
        .expect("valid Cartesian projection");
    let radius = receiver.distance().value();
    if !radius.is_finite() || radius <= 0.0 {
        return Err(GeometryError::InvalidReceiver);
    }
    let basis = EnuBasis::geodetic(site.longitude(), site.latitude());
    let mut ids = BTreeSet::new();
    let mut rows = Vec::new();
    let mut satellites = Vec::with_capacity(transmitters.len());
    for tx in transmitters {
        if !ids.insert(&tx.id) {
            return Err(GeometryError::DuplicateId);
        }
        let observation = tx
            .position
            .as_ref()
            .ok_or(StateError::Missing)
            .and_then(|position| {
                let delta = position - receiver;
                let range = delta.magnitude();
                if !range.value().is_finite() || range.value() <= 0.0 {
                    return Err(StateError::Invalid);
                }
                let ray = delta.normalize().map_err(|_| StateError::Invalid)?;
                let [north, east, up] = basis.to_horizontal(ray.as_array());
                let (alt, az) = angles_from_horizontal_cartesian(north, east, up);
                let elevation = Radians::from(alt);
                let azimuth = Radians::from(az);
                let visibility = if elevation < minimum {
                    Visibility::BelowElevation
                } else if terrain.is_some_and(|mask| !mask.clears(azimuth, elevation)) {
                    Visibility::BelowTerrain
                } else {
                    rows.push([-east, -north, -up, 1.0]);
                    Visibility::Used
                };
                Ok(Sightline {
                    azimuth,
                    elevation,
                    range,
                    visibility,
                })
            });
        satellites.push((tx.id.clone(), observation));
    }
    Ok(SkyGeometry {
        epoch,
        satellites,
        dop: dilution(&rows),
    })
}

fn dilution(rows: &[[f64; 4]]) -> Result<Dop, DopError> {
    let n = rows.len();
    if n < 4 {
        return Err(DopError::Insufficient { used: n });
    }
    let matrix = faer::Mat::from_fn(n, 4, |i, j| rows[i][j]);
    let svd = matrix.thin_svd().map_err(|_| DopError::Decomposition)?;
    let s = svd.S();
    if !(0..4).all(|j| s[j].is_finite()) {
        return Err(DopError::Decomposition);
    }
    let cutoff = n as f64 * f64::EPSILON * s[0];
    let rank = (0..4).filter(|&j| s[j] > cutoff).count();
    if rank < 4 {
        return Err(DopError::RankDeficient { rank });
    }
    let condition_number = s[0] / s[3];
    if condition_number > 1.0 / f64::EPSILON.sqrt() {
        return Err(DopError::IllConditioned { condition_number });
    }
    // Standard deviations are row norms of V S⁻¹.
    let [east, north, vdop, tdop] = core::array::from_fn(|i| {
        (0..4)
            .map(|j| (svd.V()[(i, j)] / s[j]).powi(2))
            .sum::<f64>()
            .sqrt()
    });
    let hdop = east.hypot(north);
    let pdop = hdop.hypot(vdop);
    let gdop = pdop.hypot(tdop);
    if !gdop.is_finite() {
        return Err(DopError::Decomposition);
    }
    Ok(Dop {
        hdop,
        vdop,
        pdop,
        tdop,
        gdop,
        condition_number,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qtty::{DEG, M};
    use crate::J2000;
    use approx::assert_abs_diff_eq;

    fn site() -> Geodetic<ECEF> {
        Geodetic::new(0.0 * DEG, 0.0 * DEG, 0.0 * M).expect("valid geodetic coordinates")
    }

    // At Greenwich on the equator ECEF axes are up, east, north.
    fn tx(id: u8, up: f64, east: f64, north: f64) -> Transmitter<u8> {
        let r = site()
            .to_cartesian::<Meter>()
            .expect("valid Cartesian projection")
            .x()
            .value();
        Transmitter {
            id,
            position: Some(Position::new(r + up, east, north)),
        }
    }

    fn ring(height: f64, radius: f64, angle: f64) -> Vec<Transmitter<u8>> {
        let (s, c) = angle.sin_cos();
        let (a, b) = (radius * c, radius * s);
        vec![
            tx(1, height, a, b),
            tx(2, height, -b, a),
            tx(3, height, -a, -b),
            tx(4, height, b, -a),
        ]
    }

    #[test]
    fn cardinal_horizon_and_zenith_match_analytic_solution_under_rotation() {
        // Four orthogonal horizon bearings give east/north variances 1/2.
        // Their mean determines the clock (variance 1/4). Subtracting the
        // independent zenith measurement gives up variance 1 + 1/4.
        for angle in [0., 0.73, 2.45] {
            let mut sats = ring(0., 24e6, angle);
            sats.push(tx(5, 20e6, 0., 0.));
            let sky = analyze(J2000, &site(), &sats, Radians::new(0.), None).unwrap();
            let dop = sky.dop.unwrap();
            // Allow f64 roundoff in the well-conditioned five-row SVD.
            for (actual, expected) in [
                (dop.hdop, 1.),
                (dop.vdop, 1.25_f64.sqrt()),
                (dop.pdop, 1.5),
                (dop.tdop, 0.5),
                (dop.gdop, 2.5_f64.sqrt()),
            ] {
                assert_abs_diff_eq!(actual, expected, epsilon = 1e-13);
            }
            assert!(dop.condition_number.is_finite());
            let zenith = sky.satellites[4].1.unwrap();
            assert_eq!(zenith.range, Meters::new(20e6));
            assert_eq!(zenith.azimuth, Radians::new(0.));
            assert_abs_diff_eq!(zenith.elevation.value(), FRAC_PI_2, epsilon = 1e-14);
        }
    }

    #[test]
    fn rotating_receiver_and_constellation_about_earth_axis_preserves_geometry() {
        let mut sats = ring(12e6, 16e6, 0.3);
        sats.push(tx(5, 20e6, 0., 0.));
        let floor = Radians::new(0.1);
        let original = analyze(J2000, &site(), &sats, floor, None).unwrap();
        let rotated = Geodetic::<ECEF>::new(90. * DEG, 0. * DEG, 0. * M).unwrap();
        for sat in &mut sats {
            let p = sat.position.as_ref().unwrap();
            sat.position = Some(Position::new(-p.y(), p.x(), p.z()));
        }
        let other = analyze(J2000, &rotated, &sats, floor, None).unwrap();
        let (a, b) = (original.dop.unwrap(), other.dop.unwrap());
        assert_abs_diff_eq!(a.hdop, b.hdop, epsilon = 1e-13);
        assert_abs_diff_eq!(a.vdop, b.vdop, epsilon = 1e-13);
        for ((id, lhs), (other_id, rhs)) in original.satellites.into_iter().zip(other.satellites) {
            assert_eq!(id, other_id);
            let (lhs, rhs) = (lhs.unwrap(), rhs.unwrap());
            assert_abs_diff_eq!(
                lhs.elevation.value(),
                rhs.elevation.value(),
                epsilon = 1e-14
            );
            assert_abs_diff_eq!(lhs.azimuth.value(), rhs.azimuth.value(), epsilon = 1e-14);
        }
    }

    #[test]
    fn distinguish_masks_and_missing_or_bad_positions() {
        let mask = TerrainMask::new(vec![
            (Radians::new(0.), Radians::new(0.)),
            (Radians::new(FRAC_PI_2), Radians::new(1.)),
        ]);
        let sats = [
            tx(1, 12e6, 16e6, 0.),
            tx(2, 12e6, 0., 16e6),
            tx(3, 0., 0., 24e6),
            Transmitter {
                id: 4,
                position: None,
            },
            tx(5, 0., 0., 0.),
            tx(6, 0., f64::NAN, 0.),
        ];
        let sky = analyze(J2000, &site(), &sats, Radians::new(0.1), Some(&mask)).unwrap();
        assert_eq!(sky.dop.unwrap_err(), DopError::Insufficient { used: 1 });
        let east = sky.satellites[0].1.unwrap();
        assert_eq!(east.visibility, Visibility::BelowTerrain);
        assert_abs_diff_eq!(east.azimuth.value(), FRAC_PI_2, epsilon = 1e-14);
        assert_abs_diff_eq!(east.elevation.value(), 0.75_f64.atan(), epsilon = 1e-14);
        assert_eq!(east.range, Meters::new(20e6));
        assert_eq!(sky.satellites[1].1.unwrap().visibility, Visibility::Used);
        assert_eq!(
            sky.satellites[2].1.unwrap().visibility,
            Visibility::BelowElevation
        );
        assert_eq!(sky.satellites[3].1.unwrap_err(), StateError::Missing);
        for (id, result) in &sky.satellites[4..] {
            assert!(*id == 5 || *id == 6);
            assert_eq!(result.unwrap_err(), StateError::Invalid);
        }
    }

    #[test]
    fn coplanar_and_clustered_sets_fail_differently() {
        let coplanar = ring(12e6, 16e6, 0.);
        let solve = |sats: &[Transmitter<u8>]| {
            analyze(J2000, &site(), sats, Radians::new(0.), None)
                .unwrap()
                .dop
        };
        assert_eq!(
            solve(&coplanar).unwrap_err(),
            DopError::RankDeficient { rank: 3 }
        );
        let mut clustered = ring(20e6, 2000., 0.);
        clustered.push(tx(5, 20e6, 0., 0.));
        assert!(
            matches!(solve(&clustered),Err(DopError::IllConditioned{condition_number}) if condition_number > 1e8)
        );
    }

    #[test]
    fn reject_invalid_shared_inputs_and_duplicate_ids() {
        let sats = [tx(1, 20e6, 0., 0.), tx(1, 0., 20e6, 0.)];
        let floor = Radians::new(0.);
        assert_eq!(
            analyze(J2000, &site(), &sats, floor, None).unwrap_err(),
            GeometryError::DuplicateId
        );
        assert_eq!(
            analyze(JulianDate::new(f64::INFINITY), &site(), &sats, floor, None).unwrap_err(),
            GeometryError::InvalidEpoch
        );
        assert!(Geodetic::<ECEF>::from_canonical(0. * DEG, 95. * DEG, 0. * M).is_err());
        for angle in [-0.1, 2., f64::NAN] {
            assert_eq!(
                analyze(J2000, &site(), &sats, Radians::new(angle), None).unwrap_err(),
                GeometryError::InvalidMask
            );
        }
        let duplicate = TerrainMask::new(vec![(floor, floor), (floor, floor)]);
        assert_eq!(
            analyze(J2000, &site(), &sats, floor, Some(&duplicate)).unwrap_err(),
            GeometryError::InvalidMask
        );
    }
}
