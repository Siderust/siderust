// SPDX-License-Identifier: AGPL-3.0-only
//! Independent no_std + alloc workloads. No clock, file or runtime data service.
use siderust::astro::{
    eop::EopProvider,
    nutation::Iau2000B,
    sgp4::{GravityModel, Sgp4Error, Sgp4Propagator, TemeState},
};
use siderust::coordinates::{
    centers::Geodetic,
    frames::{EquatorialMeanJ2000, Horizontal, ECEF},
    spherical::Direction,
    transform::{
        horizontal::batch::{at_epoch, ProjectionError},
        providers::FrameRotationProvider,
        AstroContext,
    },
};
use siderust::ephemeris::{CompactEphemeris, Ephemeris, EphemerisError};
use siderust::event::altitude::{OrbitalAltitudeError, OrbitalAltitudeTarget};
use siderust::formats::tle::TLE;
use siderust::qtty::{Kilometers, Minutes, Radians};
use siderust::time::{JulianDate, ModifiedJulianDate, TimeContext};
use siderust::trajectory::BoundedTrajectory;

/// Geometric sightline at TT using supplied UTC Earth orientation and IAU 2000B.
/// Missing coverage is a projection error. No refraction or parallax.
pub fn horizon(
    target: Direction<EquatorialMeanJ2000>,
    site: &Geodetic<ECEF>,
    tt: JulianDate,
    provider: impl EopProvider,
) -> Result<Direction<Horizontal>, ProjectionError> {
    let context = AstroContext::<CompactEphemeris, _>::from_eop(provider);
    let model = context.with_model::<Iau2000B>();
    let targets = [target];
    let mut projected = at_epoch(&targets, site, tt, &model);
    projected.next().expect("one result per input direction")
}

/// Geocentric geometric range from compact ELP, checked against TDB coverage.
pub fn lunar_range(tt: JulianDate) -> Result<Kilometers, EphemerisError> {
    Ok(CompactEphemeris::try_moon_geocentric(tt)?.distance())
}

/// Near-Earth or deep-space TEME state at nominal UTC minutes from TLE epoch.
pub fn propagate(tle: &TLE, time: TimeContext, offset: Minutes) -> Result<TemeState, Sgp4Error> {
    Sgp4Propagator::from_tle_with_model_and_context(tle, GravityModel::Wgs72, time)?
        .propagate_minutes(offset)
}

/// Geometric elevation of any trajectory with motion bounds.
///
/// The caller selects the Earth orientation. Trajectory and orientation
/// failures stay distinct in the result.
pub fn elevation<T, F: siderust::affn::ReferenceFrame>(
    orbit: T,
    site: &Geodetic<ECEF>,
    tt: ModifiedJulianDate,
    provider: impl EopProvider,
) -> Result<Radians, OrbitalAltitudeError<T::Error>>
where
    T: BoundedTrajectory<F>,
    (): FrameRotationProvider<F, ECEF>,
{
    OrbitalAltitudeTarget::with_eop(orbit, provider)
        .try_look_angles_at(site, tt)
        .map(|look| look.elevation)
}

#[cfg(any(test, feature = "offline-firmware"))]
pub mod checks;

#[cfg(test)]
mod tests {
    use super::*;
    use siderust::astro::{dynamics::GM_EARTH, eop::NullEop};
    use siderust::coordinates::{cartesian::Position, centers::Geocentric, frames::GCRS};
    use siderust::prelude::*;
    use siderust::principia::{state::Velocity, DynamicsState};
    use siderust::qtty::{unit::Kilometer, Seconds, DEG, M};
    use siderust::trajectory::{KeplerTrajectory, OrbitMotionBounds};

    /// A provider written outside Siderust, with its own error type.
    struct Truncated(KeplerTrajectory<GCRS>, Time<TT>);

    #[derive(Debug, PartialEq)]
    struct PastEnd;

    impl core::fmt::Display for PastEnd {
        fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
            f.write_str("past the end of the arc")
        }
    }

    impl core::error::Error for PastEnd {}

    impl siderust::trajectory::Trajectory<Position<Geocentric, GCRS, Kilometer>> for Truncated {
        type Error = PastEnd;

        fn evaluate(
            &self,
            epoch: Time<TT>,
        ) -> Result<Position<Geocentric, GCRS, Kilometer>, PastEnd> {
            if epoch > self.1 {
                return Err(PastEnd);
            }
            Ok(self.0.position_at(epoch).expect("bound two-body orbit"))
        }
    }

    impl BoundedTrajectory<GCRS> for Truncated {
        fn motion_bounds(&self) -> OrbitMotionBounds {
            self.0.motion_bounds()
        }
    }

    #[test]
    fn external_provider_uses_the_contracts_without_std() {
        let start: Time<TT> = J2000.into();
        let kepler = KeplerTrajectory::<GCRS>::new(
            DynamicsState::new(
                start,
                Position::new(7_000.0, 0.0, 0.0),
                Velocity::new(0.0, 5.0, 5.6),
            ),
            GM_EARTH,
        )
        .unwrap();
        let site = Geodetic::new(0. * DEG, 45. * DEG, 0. * M).unwrap();
        let end = start + Seconds::new(600.0);
        let own = Truncated(kepler, end);
        let at = |epoch: Time<TT>| elevation(&own, &site, epoch.to::<MJD>(), NullEop);
        assert_eq!(
            at(start).unwrap(),
            elevation(&kepler, &site, J2000.to::<MJD>(), NullEop).unwrap()
        );
        assert!(matches!(
            at(end + Seconds::new(1.0)),
            Err(OrbitalAltitudeError::Trajectory(PastEnd))
        ));
    }
}
