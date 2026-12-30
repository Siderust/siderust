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
        AstroContext,
    },
};
use siderust::ephemeris::{CompactEphemeris, Ephemeris, EphemerisError};
use siderust::formats::tle::TLE;
use siderust::qtty::{Kilometers, Minutes};
use siderust::time::{JulianDate, TimeContext};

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

#[cfg(any(test, feature = "offline-firmware"))]
pub mod checks;
