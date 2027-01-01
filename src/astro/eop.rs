// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! # Earth Orientation Parameters (EOP)
//!
//! Loading, representation and provider abstraction for Earth Orientation
//! Parameters used throughout the Earth-rotation pipeline.
//!
//! ## Scientific scope
//!
//! Earth Orientation Parameters connect the celestial (GCRS) and terrestrial
//! (ITRS) reference frames by accounting for irregularities in Earth's
//! rotation that cannot be predicted from theory alone. The relevant
//! quantities are:
//!
//! | Parameter | Description |
//! |-----------|-------------|
//! | **UT1 − UTC** | Difference between Universal Time and Coordinated Universal Time |
//! | **xₚ, yₚ** | Pole coordinates, position of the CIP in the ITRS |
//! | **dX, dY** | Celestial pole offsets, corrections to the IAU precession-nutation model |
//! | **LOD** | Length Of Day excess (deviation from 86400 SI seconds) |
//!
//! These are published by the IERS in Bulletins A/B and the
//! `finals2000A.all` series, and are required at the sub-arcsecond level for
//! VLBI, GNSS and astrometric reductions.
//!
//! ## Technical scope
//!
//! The [`EopProvider`] trait abstracts over data sources (zero-correction
//! placeholder, bundled IERS tables, custom feeds). [`EopValues`] holds the
//! parameters in their natural IERS units (`Seconds`, `Arcseconds`,
//! `MilliArcseconds`); converting to radians for computation goes through
//! the standard `qtty` machinery.
//!
//! ## Partial samples
//!
//! UT1 − UTC and the pole coordinates are mandatory: a provider that cannot
//! supply them returns an error. dX, dY and LOD are optional, because IERS
//! publishes them over shorter spans than UT1. `finals2000A.all` has no LOD
//! on prediction rows, and its dX/dY predictions end months before its UT1
//! predictions. A missing value is `None` in [`EopValues`].
//!
//! No Siderust rotation reads LOD. The GCRS ↔ CIRS rotation uses dX and dY.
//! When one is `None`, it applies the IAU 2006/2000A model without that
//! correction. The omitted offset is typically about 0.3 mas, which is about
//! 1 cm at the Earth's surface. Wrap the provider in [`RequireCipOffsets`]
//! when a calculation must fail instead.
//!
//! **Time-scale contract:** all Julian Dates passed to EOP lookups are in
//! **UTC**. IERS Bulletin A/B tables are indexed by UTC civil date; passing
//! TT or UT1 would introduce ~70 s of error in the interpolation index and
//! corrupt the returned `dUT1`, `xp`, `yp` values.
//!
//! ## References
//!
//! * IERS Conventions (2010), Chapter 5
//! * IERS Technical Note 36

use crate::qtty::*;
use alloc::{boxed::Box, sync::Arc};
use tempoch::{JulianDate, UTC};

/// A set of Earth Orientation Parameters at a given epoch.
///
/// Field units match IERS publications for natural construction from
/// Bulletin A/B data:
/// - `dut1` in [`Seconds`] (UT1 − UTC)
/// - `xp`, `yp` in [`Arcseconds`] (pole coordinates)
/// - `dx`, `dy` in [`crate::qtty::MilliArcseconds`] (celestial pole offsets)
///
/// Use `.to::<Radian>()` on any angular field to get radians for computation.
#[derive(Debug, Clone, Copy)]
pub struct EopValues {
    /// UT1 − UTC.
    pub dut1: Seconds,
    /// Pole x-coordinate.
    pub xp: Arcseconds,
    /// Pole y-coordinate.
    pub yp: Arcseconds,
    /// Celestial pole offset dX, or `None` when the source publishes none.
    pub dx: Option<MilliArcseconds>,
    /// Celestial pole offset dY, or `None` when the source publishes none.
    pub dy: Option<MilliArcseconds>,
    /// Length-of-day excess (deviation from 86400 SI seconds), or `None` when
    /// the source publishes none.
    pub lod: Option<Seconds>,
}

impl Default for EopValues {
    fn default() -> Self {
        Self {
            dut1: Seconds::new(0.0),
            xp: Arcseconds::new(0.0),
            yp: Arcseconds::new(0.0),
            dx: Some(MilliArcseconds::new(0.0)),
            dy: Some(MilliArcseconds::new(0.0)),
            lod: Some(Seconds::new(0.0)),
        }
    }
}

/// EOP lookup error.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EopError {
    /// A time-format or scale conversion failed.
    TimeConversion(tempoch::ConversionError),
    /// An EOP entry exists but lacks a parameter that the provider requires.
    Incomplete {
        /// Requested UTC epoch.
        epoch: JulianDate<UTC>,
        /// Missing parameter, in IERS notation.
        parameter: &'static str,
    },
    /// The provider failed for a reason other than epoch coverage.
    ProviderFailure {
        /// Domain-specific explanation from the provider.
        reason: &'static str,
    },
    /// A provider returned a non-finite value.
    NonFinite,
    /// No EOP entry covers the requested UTC epoch.
    NoData {
        /// Requested UTC epoch.
        epoch: JulianDate<UTC>,
    },
}

impl core::fmt::Display for EopError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match *self {
            Self::TimeConversion(e) => write!(f, "EOP time conversion: {e}"),
            Self::Incomplete { epoch, parameter } => {
                let tt = epoch.to::<tempoch::TT>().to::<tempoch::JD>();
                write!(
                    f,
                    "Earth orientation at JD {tt} (TT) is missing {parameter}"
                )
            }
            Self::ProviderFailure { reason } => {
                write!(f, "Earth orientation provider failed: {reason}")
            }
            Self::NonFinite => f.write_str("non-finite Earth orientation parameter"),
            Self::NoData { epoch } => {
                let tt = epoch.to::<tempoch::TT>().to::<tempoch::JD>();
                write!(f, "no Earth Orientation Parameters cover JD {tt} (TT)")
            }
        }
    }
}

impl core::error::Error for EopError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            #[cfg(feature = "std")]
            Self::TimeConversion(error) => Some(error),
            // Tempoch 0.12 implements `Error` for its conversion failure only
            // with `std`. The cause stays available in the variant.
            #[cfg(not(feature = "std"))]
            Self::TimeConversion(_) => None,
            Self::NoData { .. }
            | Self::Incomplete { .. }
            | Self::ProviderFailure { .. }
            | Self::NonFinite => None,
        }
    }
}

impl From<tempoch::ConversionError> for EopError {
    fn from(error: tempoch::ConversionError) -> Self {
        Self::TimeConversion(error)
    }
}

/// Trait for providing Earth Orientation Parameters at a given epoch.
///
/// Implementors might read from IERS data files, interpolate tables,
/// or return zero corrections for simplified calculations.
///
/// # Time-scale contract
///
/// **All `jd_*` arguments throughout this trait and its implementations are
/// UTC Julian Dates.**  Callers must not pass TT, TDB, or UT1 Julian Dates
/// without first converting to UTC (via the appropriate Δt tables).
///
/// The reason is that IERS Bulletin A/B tables are indexed by UTC civil date;
/// using the wrong time scale introduces a bias of up to ~70 s (≈ accumulated
/// leap seconds + TT–TAI) in the interpolation, which can shift the looked-up
/// `dUT1` by several milliseconds and shift `xp`/`yp` by a perceptible amount.
///
/// # Implementing a provider
///
/// Implement [`try_eop_at`](Self::try_eop_at) to return a sample with UT1 and
/// polar motion, or a structured failure. Leave dX, dY and LOD as `None` when
/// the source does not publish them. The separate infallible [`eop_at`](Self::eop_at)
/// convenience method uses zero corrections on failure by default. Override
/// it only to provide a different approximation for infallible callers.
///
/// Shared references, `Box` and `Arc` forward the trait. The same
/// `Arc<dyn EopProvider + Send + Sync>` can therefore serve a transform
/// context and a [`DynamicsContext`](crate::astro::dynamics::DynamicsContext).
pub trait EopProvider {
    /// Look up EOP values for the given **UTC** Julian Date.
    ///
    /// # Errors
    ///
    /// [`EopError::NoData`] when the provider does not cover the epoch and
    /// [`EopError::Incomplete`] when a parameter it requires is missing. A
    /// provider must not replace missing data with zero corrections here.
    fn try_eop_at(&self, jd_utc: JulianDate<UTC>) -> Result<EopValues, EopError>;

    /// EOP values under the provider's documented fallback policy.
    ///
    /// This infallible form exists for transforms that accept a coarser
    /// value. Each provider documents what it returns outside its coverage.
    ///
    /// # Time-scale contract
    /// `jd_utc` **must** be a UTC Julian Date.  Passing a TT or UT1 Julian
    /// Date will silently produce incorrect EOP values due to the offset
    /// between UTC and those scales (up to ~70 s accumulated).
    fn eop_at(&self, jd_utc: JulianDate<UTC>) -> EopValues {
        self.try_eop_at(jd_utc).unwrap_or_default()
    }
}

/// Obtain and validate the sample needed by the terrestrial rotation chain.
pub(crate) fn strict_eop_at_tt(
    provider: &(impl EopProvider + ?Sized),
    tt: crate::time::JulianDate,
) -> Result<EopValues, EopError> {
    let utc = tt.try_to::<UTC>()?;
    let offset = tempoch::TimeContext::new()
        .allow_pre_definition_utc()
        .tai_minus_utc(utc)?;
    let sample = provider.try_eop_at(utc)?;
    if ![sample.dut1.value(), sample.xp.value(), sample.yp.value()]
        .into_iter()
        .chain(sample.dx.map(|v| v.value()))
        .chain(sample.dy.map(|v| v.value()))
        .chain(sample.lod.map(|v| v.value()))
        .all(f64::is_finite)
    {
        return Err(EopError::NonFinite);
    }
    let (hi, lo) = utc.to::<tempoch::TAI>().raw_seconds_pair();
    tempoch::Time::<tempoch::UT1>::try_from_raw_j2000_seconds_split(hi, lo - offset + sample.dut1)?;
    Ok(sample)
}

/// Reuse a checked sample at its evaluation epoch in infallible primitives.
pub(crate) struct FixedEop(pub(crate) EopValues);

impl EopProvider for FixedEop {
    fn try_eop_at(&self, _: JulianDate<UTC>) -> Result<EopValues, EopError> {
        Ok(self.0)
    }
}

macro_rules! forward_eop_provider {
    ($($pointer:ty),+ $(,)?) => {$(
        impl<T: EopProvider + ?Sized> EopProvider for $pointer {
            #[inline]
            fn try_eop_at(&self, jd_utc: JulianDate<UTC>) -> Result<EopValues, EopError> {
                (**self).try_eop_at(jd_utc)
            }

            #[inline]
            fn eop_at(&self, jd_utc: JulianDate<UTC>) -> EopValues {
                (**self).eop_at(jd_utc)
            }
        }
    )+};
}

forward_eop_provider!(&T, Box<T>, Arc<T>);

/// Provider that also requires the celestial pole offsets.
///
/// [`try_eop_at`](EopProvider::try_eop_at) returns [`EopError::Incomplete`]
/// when the wrapped provider has no dX or dY, so checked routes do not fall
/// back to the uncorrected IAU 2006/2000A model. It applies to every checked
/// route that uses this provider, including routes that do not read the
/// offsets. The infallible [`eop_at`](EopProvider::eop_at) keeps the policy of
/// the wrapped provider. LOD stays optional.
///
/// ```
/// use siderust::astro::eop::{IersEop, RequireCipOffsets};
/// use siderust::coordinates::transform::context::{AstroContext, DefaultEphemeris};
///
/// let strict: AstroContext<DefaultEphemeris, _> =
///     AstroContext::from_eop(RequireCipOffsets(IersEop::new()));
/// ```
#[derive(Debug, Clone, Copy, Default)]
pub struct RequireCipOffsets<P>(pub P);

impl<P: EopProvider> EopProvider for RequireCipOffsets<P> {
    fn try_eop_at(&self, jd_utc: JulianDate<UTC>) -> Result<EopValues, EopError> {
        let sample = self.0.try_eop_at(jd_utc)?;
        for (value, parameter) in [(sample.dx, "dX"), (sample.dy, "dY")] {
            if value.is_none() {
                return Err(EopError::Incomplete {
                    epoch: jd_utc,
                    parameter,
                });
            }
        }
        Ok(sample)
    }

    fn eop_at(&self, jd_utc: JulianDate<UTC>) -> EopValues {
        self.0.eop_at(jd_utc)
    }
}

/// Null EOP provider: returns zero for all parameters.
///
/// This is suitable when:
/// - EOP data is unavailable
/// - Accuracy requirements are < 1″ (polar motion effect)
/// - UTC ≈ UT1 is acceptable (|dUT1| < 0.9 s)
#[derive(Debug, Clone, Copy, Default)]
pub struct NullEop;

impl EopProvider for NullEop {
    #[inline]
    fn try_eop_at(&self, _jd_utc: JulianDate<UTC>) -> Result<EopValues, EopError> {
        Ok(EopValues::default())
    }

    #[inline]
    fn eop_at(&self, _jd_utc: JulianDate<UTC>) -> EopValues {
        EopValues::default()
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// IERS EOP provider (runtime-loaded via tempoch)
// ═══════════════════════════════════════════════════════════════════════════

/// EOP provider backed by tempoch's active IERS `finals2000A.all` bundle.
///
/// Uses the time-data bundle that `tempoch` has loaded at runtime.  EOP data
/// is **not** compiled into the binary; it is loaded on demand via
/// `tempoch`'s runtime-data mechanisms.  Runtime refreshes performed through
/// `tempoch` are immediately visible to newly constructed providers because
/// `IersEop` always reads from tempoch's active bundle.
///
/// To keep a fixed snapshot for a calculation, pass
/// [`tempoch::TimeContext::with_builtin_eop()`] as the provider. A captured
/// context is unaffected by subsequent refreshes of the active bundle.
///
/// The provider interpolates linearly between daily entries for any epoch
/// within the bundle's MJD range. [`IersEop::try_eop_at`] requires UT1 and
/// polar motion, and returns `None` for dX, dY or LOD where the series has no
/// value. For epochs outside the range,
/// [`IersEop::try_eop_at`] returns [`EopError::NoData`]. The infallible
/// [`IersEop::eop_at`] convenience policy instead derives DUT1 from tempoch's
/// monthly ΔT model, with zero polar-motion and celestial-pole corrections
/// when no daily sample is available. If a day has a partial sample, available
/// quantities are retained, missing pole coordinates are set to zero and
/// missing dX, dY or LOD stay `None`.
/// It therefore retains the model's limited accuracy rather than assuming
/// that UT1 equals UTC when observations are unavailable.
#[derive(Debug, Clone, Copy, Default)]
pub struct IersEop;

impl IersEop {
    /// Create an `IersEop` provider.
    ///
    /// EOP data is not embedded at compile time; the provider reads from
    /// whichever `tempoch` time-data bundle is active at the time of lookup.
    #[inline]
    pub fn new() -> Self {
        Self
    }

    /// MJD range covered by the active table.
    ///
    /// # Returns
    ///
    /// * `Some((first_mjd, last_mjd))` when the table has at least one
    ///   entry; the typed [`Days`] values are the first and last MJD entries,
    ///   inclusive on both ends.
    /// * `None` when no runtime EOP bundle has been loaded.
    pub fn mjd_range(&self) -> Option<(Days, Days)> {
        let start = tempoch::eop::eop_start()?;
        let end = tempoch::eop::eop_end()?;
        Some((start, end))
    }

    /// Number of entries in the active table.
    #[inline]
    pub fn len(&self) -> usize {
        match self.mjd_range() {
            Some((start, end)) => (end - start).value().floor() as usize + 1,
            None => 0,
        }
    }

    /// Whether the table is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.mjd_range().is_none()
    }
}

impl EopProvider for IersEop {
    fn try_eop_at(&self, jd_utc: JulianDate<UTC>) -> Result<EopValues, EopError> {
        tempoch::TimeContext::with_builtin_eop().try_eop_at(jd_utc)
    }

    fn eop_at(&self, jd_utc: JulianDate<UTC>) -> EopValues {
        EopProvider::eop_at(&tempoch::TimeContext::with_builtin_eop(), jd_utc)
    }
}

/// A captured time-data snapshot supplies EOP without observing later
/// refreshes to the active Tempoch data bundle. Select daily observations
/// with [`tempoch::TimeContext::with_builtin_eop`].
impl EopProvider for tempoch::TimeContext {
    fn try_eop_at(&self, jd_utc: JulianDate<UTC>) -> Result<EopValues, EopError> {
        let mjd = jd_utc.to_with::<tempoch::MJD>(self)?.try_raw_with(self)?;

        let e = self.eop_at(mjd).ok_or(EopError::NoData { epoch: jd_utc })?;

        Ok(EopValues {
            dut1: e.ut1_minus_utc,
            xp: Arcseconds::new(
                e.pm_xp
                    .ok_or(EopError::Incomplete {
                        epoch: jd_utc,
                        parameter: "xp",
                    })?
                    .value(),
            ),
            yp: Arcseconds::new(
                e.pm_yp
                    .ok_or(EopError::Incomplete {
                        epoch: jd_utc,
                        parameter: "yp",
                    })?
                    .value(),
            ),
            dx: e.dx,
            dy: e.dy,
            lod: e.lod.map(|v| Seconds::new(v.value() / 1_000.0)),
        })
    }

    fn eop_at(&self, jd_utc: JulianDate<UTC>) -> EopValues {
        if let Ok(mjd) = jd_utc
            .to_with::<tempoch::MJD>(self)
            .and_then(|mjd| mjd.try_raw_with(self))
        {
            if let Some(e) = self.eop_at(mjd) {
                return EopValues {
                    dut1: e.ut1_minus_utc,
                    xp: e.pm_xp.unwrap_or_else(Quantity::zero),
                    yp: e.pm_yp.unwrap_or_else(Quantity::zero),
                    dx: e.dx,
                    dy: e.dy,
                    lod: e.lod.map(|v| Seconds::new(v.value() / 1_000.0)),
                };
            }
        }
        // The coarse policy uses the monthly UT1 model. Express its result
        // as DUT1 so callers can apply supplied observations and model values
        // with the same physical UT1 = TAI - (TAI-UTC) + DUT1 identity.
        let ctx = self.clone().allow_pre_definition_utc();
        let model = jd_utc
            .to::<tempoch::TT>()
            .to_with::<tempoch::UT1>(&ctx)
            .expect("monthly UT1 model must cover an infallible EOP request");
        let offset = ctx
            .tai_minus_utc(jd_utc)
            .expect("UTC offset must be representable for an infallible EOP request");
        let (model_hi, model_lo) = model.raw_seconds_pair();
        let (tai_hi, tai_lo) = jd_utc.to::<tempoch::TAI>().raw_seconds_pair();
        EopValues {
            dut1: (model_hi - tai_hi) + (model_lo - tai_lo) + offset,
            dx: None,
            dy: None,
            lod: None,
            ..EopValues::default()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn null_eop_returns_zeros() {
        let eop = NullEop;
        let vals = eop.eop_at(crate::J2000.to::<UTC>());
        assert_eq!(vals.dut1.value(), 0.0);
        assert_eq!(vals.xp.value(), 0.0);
        assert_eq!(vals.yp.value(), 0.0);
        assert_eq!(vals.dx, Some(MilliArcseconds::new(0.0)));
        assert_eq!(vals.dy, Some(MilliArcseconds::new(0.0)));
    }

    #[test]
    fn eop_unit_conversions() {
        let as2rad = core::f64::consts::PI / (180.0 * 3600.0);
        let vals = EopValues {
            xp: Arcseconds::new(0.1),
            yp: Arcseconds::new(0.2),
            dx: Some(MilliArcseconds::new(0.3)),
            dy: Some(MilliArcseconds::new(0.4)),
            ..Default::default()
        };
        assert!((vals.xp.to::<Radian>().value() - 0.1 * as2rad).abs() < 1e-20);
        assert!((vals.yp.to::<Radian>().value() - 0.2 * as2rad).abs() < 1e-20);
        assert!((vals.dx.unwrap().to::<Radian>().value() - 0.3e-3 * as2rad).abs() < 1e-20);
        assert!((vals.dy.unwrap().to::<Radian>().value() - 0.4e-3 * as2rad).abs() < 1e-20);
    }

    #[test]
    fn iers_eop_returns_no_data_without_runtime_bundle() {
        // tempoch no longer embeds EOP at compile time; IersEop.try_eop_at
        // returns Err(NoData) when no runtime bundle has been loaded.
        let eop = IersEop::new();
        let result = eop.try_eop_at(crate::J2000.to::<UTC>());
        assert!(
            matches!(result, Err(EopError::NoData { .. })),
            "expected NoData without runtime EOP bundle, got {result:?}"
        );
    }

    #[test]
    fn iers_eop_falls_back_to_monthly_ut1_without_runtime_bundle() {
        // The coarse fallback must reproduce the monthly UT1 coordinate.
        let eop = IersEop::new();
        let vals = eop.eop_at(crate::J2000.to::<UTC>());
        let ctx = tempoch::TimeContext::new();
        let supplied = crate::astro::earth_rotation::jd_ut1_from_tt_eop(crate::J2000, &vals);
        let model = crate::J2000.to_with::<tempoch::UT1>(&ctx).unwrap();
        let (s_hi, s_lo) = supplied.raw_seconds_pair();
        let (m_hi, m_lo) = model.raw_seconds_pair();
        assert!(((s_hi - m_hi) + (s_lo - m_lo)).value().abs() < 1e-8);
        assert_eq!(vals.xp.value(), 0.0);
    }

    #[test]
    fn shared_pointers_forward_the_provider() {
        fn lookup(provider: impl EopProvider) -> Result<EopValues, EopError> {
            provider.try_eop_at(crate::J2000.to::<UTC>())
        }
        let shared: Arc<dyn EopProvider + Send + Sync> = Arc::new(IersEop);
        assert!(matches!(lookup(&shared), Err(EopError::NoData { .. })));
        assert!(matches!(lookup(shared), Err(EopError::NoData { .. })));
        assert!(lookup(Box::new(NullEop)).is_ok());
    }

    #[test]
    fn iers_eop_mjd_range_is_none_without_runtime_bundle() {
        let eop = IersEop::new();
        // EOP is runtime-loaded; without a bundle the range is undefined.
        assert!(eop.mjd_range().is_none());
        assert!(eop.is_empty());
    }
}
