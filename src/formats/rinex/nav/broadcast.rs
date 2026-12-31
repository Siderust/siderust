//! GPS LNAV broadcast ephemerides at signal transmission.
//!
//! Implements [IS-GPS-200N](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-200N.pdf),
//! §20.3.3.3.3 and Table 20-IV, using the full weeks of
//! [RINEX 3.05](https://files.igs.org/pub/data/format/rinex305.pdf), table A6.
//! Supply GPS system time at transmission, after solving for light time
//! and satellite clock offset if starting from a receiver observation.
//! ECEF axes are those at transmission. No rotation to reception time,
//! receiver clock or propagation delay is included.
//!
//! Expect metre-scale orbit accuracy under normal conditions, dependent
//! on message age and uploaded predictions. The reported accuracy field
//! is a range accuracy indicator, not a position error bound. See
//! `tests/gps_broadcast.rs` for RTKLIB and IGS comparisons.
//!
//! POD's GCRS state requires an epoch-dependent Earth orientation transform
//! including its time derivative for velocity. Its infallible clock contract
//! cannot express selection failures. No implicit POD or SP3 fallback is used.

use super::{coefficients, parse_d, GpsNavRecord};
use crate::coordinates::{
    cartesian::{Position, Velocity},
    centers::Geocentric,
    frames::ECEF,
};
use apside::{
    anomaly::{kepler_elliptic, AnomalyOptions, MeanAnomaly},
    Eccentricity,
};
use chrono::{NaiveDate, Timelike};
use qtty::{
    length::{Meter, Meters},
    time::Seconds,
    unit::Second,
    Per,
};
use tempoch::{qtty::u32 as units, GnssWeek, Time, GPST};

/// Strict GPS message ingestion and evaluation failures.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// Expected RINEX 3 GPS LNAV.
    #[error("unsupported navigation message")]
    Unsupported,
    /// Missing, malformed or inconsistent broadcast parameters.
    #[error("invalid GPS navigation data at line {0}")]
    Invalid(usize),
    /// No message for the requested GPS PRN.
    #[error("missing GPS satellite")]
    Missing,
    /// Message not yet transmitted or outside the declared fit.
    #[error("outside broadcast coverage")]
    Coverage,
    /// Non-zero health bits in the selected message.
    #[error("unhealthy GPS satellite")]
    Unhealthy,
    /// Multiple distinct messages share a transmission epoch.
    #[error("ambiguous GPS message")]
    Ambiguous,
    /// Unrepresentable epoch, non-finite result or failed Kepler solve.
    #[error("broadcast evaluation failed")]
    Numerical,
}

/// One validated GPS message. The full week and Toe offset resolve
/// the ephemeris epoch without folding arbitrary queries into that week.
#[derive(Debug, Clone, PartialEq)]
pub struct Message {
    record: GpsNavRecord<GPST>,
    toe: Time<GPST>,
    transmitted: Time<GPST>,
    fit: Seconds,
    iodc: u16,
    health: u8,
    accuracy: Meters,
    tgd: Seconds,
}

/// Clock correction relative to GPST, excluding signal and receiver terms.
#[derive(Debug, Clone, Copy)]
pub struct Clock {
    /// SV clock minus GPS time, polynomial plus eccentricity term.
    pub bias: Seconds,
    /// Derivative of bias in seconds per second, including relativity.
    pub drift: f64,
    /// Broadcast group delay. Subtract once from bias for legacy L1
    /// single-frequency use. Do not apply to the ionosphere-free clock.
    pub tgd: Seconds,
}

/// WGS 84 Earth-fixed state and satellite clock at transmission.
#[derive(Debug, Clone, Copy)]
pub struct State {
    /// Signal transmission epoch.
    pub epoch: Time<GPST>,
    /// Antenna position in metres.
    pub position: Position<Geocentric, ECEF, Meter>,
    /// Time derivative in rotating axes, metres per second.
    pub velocity: Velocity<ECEF, Per<Meter, Second>>,
    /// Broadcast satellite clock.
    pub clock: Clock,
}

/// Parse fixed-width RINEX 3 GPS navigation records, including adjacent
/// signed D/E fields. Mixed headers are allowed only for GPS-only bodies.
/// The transmission offset must already refer to Toe's full GPS week as
/// specified by RINEX, including negative values at a week boundary.
///
/// # Errors
/// Rejects unsupported systems, incomplete data, truncated weeks,
/// inconsistent IODE/IODC and absent or invalid fit durations. No default
/// duration is inferred. Supported fits are 4, 6, 8, 14 and 26 hours
/// with corresponding IODC ranges from IS-GPS-200N Table 20-XII.
pub fn parse(text: &str) -> Result<Vec<Message>, Error> {
    let mut lines = text.lines().enumerate();
    let (_, version) = lines.next().ok_or(Error::Invalid(1))?;
    if !version.trim_start().starts_with("3.")
        || version.as_bytes().get(20) != Some(&b'N')
        || !version.contains("RINEX VERSION / TYPE")
    {
        return Err(Error::Unsupported);
    }
    if !lines
        .by_ref()
        .any(|(_, l)| l.trim_end().ends_with("END OF HEADER"))
    {
        return Err(Error::Invalid(1));
    }
    let mut messages = Vec::new();
    while let Some((index, line)) = lines.next() {
        if line.trim().is_empty() {
            continue;
        }
        let n = index + 1;
        if !line.starts_with('G') {
            return Err(Error::Unsupported);
        }
        let prn = line
            .get(1..3)
            .and_then(|s| s.parse::<u8>().ok())
            .filter(|p| (1..=32).contains(p))
            .ok_or(Error::Invalid(n))?;
        let date = line.get(3..23).ok_or(Error::Invalid(n))?;
        let calendar = chrono::NaiveDateTime::parse_from_str(date.trim(), "%Y %m %d %H %M %S")
            .map_err(|_| Error::Invalid(n))?;
        let origin = NaiveDate::from_ymd_opt(1980, 1, 6)
            .unwrap()
            .and_hms_opt(0, 0, 0)
            .unwrap();
        let elapsed = (calendar - origin).num_seconds();
        if elapsed < 0 || calendar.nanosecond() != 0 {
            return Err(Error::Invalid(n));
        }
        let toc = epoch((elapsed / 604800) as u32, (elapsed % 604800) as u32, n)?;
        let clock = [
            field(line, 23, n)?,
            field(line, 42, n)?,
            field(line, 61, n)?,
        ];
        let mut rows = [[0.; 4]; 7];
        for (i, row) in rows.iter_mut().enumerate() {
            let (_, body) = lines.next().ok_or(Error::Invalid(n + i + 1))?;
            if !body.starts_with("    ") {
                return Err(Error::Invalid(n + i + 1));
            }
            let count = [4, 4, 4, 4, 3, 4, 2][i];
            for (j, v) in row.iter_mut().enumerate().take(count) {
                if i == 4 && j == 1 {
                    continue;
                }
                *v = field(body, 4 + 19 * j, n + i + 1)?;
            }
        }
        let [a, b, c, d, e, f, g] = &rows;
        let record = coefficients(prn, toc, clock, [a, b, c, d, e]);
        let week = integer(e[2], 65535, n + 5)?;
        let toe = epoch(week, integer(c[0], 604799, n + 3)?, n + 3)?;
        // RINEX allows a signed offset, but the unknown-time sentinel
        // (.999999999999E+09) cannot identify a valid transmission.
        if (g[0] - record.toe.value()).abs() > 302400. {
            return Err(Error::Invalid(n + 7));
        }
        let transmitted = epoch(week, 0, n + 7)? + Seconds::new(g[0]);
        let iodc = integer(f[3], 1023, n + 6)? as u16;
        let health = integer(f[1], 63, n + 6)? as u8;
        if integer(a[0], 255, n + 1)? != u32::from(iodc & 255)
            || !(0.0..1.0).contains(&record.e)
            || record.sqrt_a <= 0.
            || f[0] < 0.
        {
            return Err(Error::Invalid(n));
        }
        let valid_fit = match integer(g[1], 26, n + 7)? {
            4 | 6 => iodc & 255 < 240,
            8 => (240..=247).contains(&iodc),
            14 => matches!(iodc, 248..=255 | 496),
            26 => matches!(iodc, 497..=503 | 1021..=1023),
            _ => false,
        };
        if !valid_fit || (toc - toe).value().abs() > 302400. {
            return Err(Error::Invalid(n + 7));
        }
        messages.push(Message {
            record,
            toe,
            transmitted,
            fit: Seconds::new(g[1] * 3600.),
            iodc,
            health,
            accuracy: Meters::new(f[0]),
            tgd: Seconds::new(f[2]),
        });
    }
    Ok(messages)
}

fn epoch(week: u32, sow: u32, line: usize) -> Result<Time<GPST>, Error> {
    let w = GnssWeek::new(
        units::Week::new(week),
        units::Second::new(sow),
        units::Nanosecond::new(0),
    )
    .map_err(|_| Error::Invalid(line))?;
    Time::<GPST>::from_gnss_week(w).map_err(|_| Error::Invalid(line))
}

fn integer(v: f64, max: u32, n: usize) -> Result<u32, Error> {
    if v.fract() != 0. || v < 0. || v > f64::from(max) {
        return Err(Error::Invalid(n));
    }
    Ok(v as u32)
}

fn field(line: &str, start: usize, n: usize) -> Result<f64, Error> {
    let raw = line.get(start..start + 19).ok_or(Error::Invalid(n))?;
    parse_d(raw.trim(), n, "GPS")
        .ok()
        .filter(|v| v.is_finite())
        .ok_or(Error::Invalid(n))
}

/// Select the most recently transmitted message for this PRN at or
/// before the requested signal transmission time. Issue numbers wrap,
/// so they are checked for consistency rather than sorted by magnitude.
///
/// # Errors
/// Returns [`Error::Missing`] for an unknown PRN, [`Error::Ambiguous`]
/// for conflicting latest messages, and the same validity errors as
/// [`Message::evaluate`]. Never falls back to an older healthy issue.
pub fn select(messages: &[Message], prn: u8, time: Time<GPST>) -> Result<&Message, Error> {
    if !time.raw().value().is_finite() {
        return Err(Error::Numerical);
    }
    let mut found = false;
    let mut latest: Option<&Message> = None;
    let mut conflict = false;
    for m in messages.iter().filter(|m| m.record.prn == prn) {
        found = true;
        if m.transmitted > time {
            continue;
        }
        match latest {
            Some(old) if old.transmitted > m.transmitted => continue,
            Some(old) if old.transmitted == m.transmitted => conflict |= old != m,
            _ => {
                latest = Some(m);
                conflict = false;
            }
        }
    }
    let message = latest.ok_or(if found {
        Error::Coverage
    } else {
        Error::Missing
    })?;
    if conflict {
        return Err(Error::Ambiguous);
    }
    message.check(time)?;
    Ok(message)
}

impl Message {
    /// Original orbit and clock coefficients with a GPST clock epoch.
    pub fn record(&self) -> &GpsNavRecord<GPST> {
        &self.record
    }
    /// Full ephemeris reference epoch.
    pub fn toe(&self) -> Time<GPST> {
        self.toe
    }
    /// Navigation message transmission epoch.
    pub fn transmitted(&self) -> Time<GPST> {
        self.transmitted
    }
    /// Total fit duration centered on Toe.
    pub fn fit(&self) -> Seconds {
        self.fit
    }
    /// Six health bits, zero when healthy.
    pub fn health(&self) -> u8 {
        self.health
    }
    /// Issue of data, clock. The low byte matches IODE.
    pub fn iodc(&self) -> u16 {
        self.iodc
    }
    /// RINEX SV accuracy in metres.
    pub fn accuracy(&self) -> Meters {
        self.accuracy
    }
    /// Broadcast group delay.
    pub fn tgd(&self) -> Seconds {
        self.tgd
    }

    fn check(&self, time: Time<GPST>) -> Result<(), Error> {
        if !time.raw().value().is_finite() {
            return Err(Error::Numerical);
        }
        let half_fit = self.fit.value() / 2.;
        if time < self.transmitted
            || (time - self.toe).value().abs() > half_fit
            || (time - self.record.toc).value().abs() > half_fit
        {
            return Err(Error::Coverage);
        }
        if self.health != 0 {
            return Err(Error::Unhealthy);
        }
        Ok(())
    }

    /// Evaluate this issue at signal transmission in GPST. Velocity and
    /// drift are analytic derivatives, including the periodic corrections.
    /// Full epochs give signed elapsed seconds across Sunday midnight.
    ///
    /// # Errors
    /// Rejects requests before message transmission or outside the closed
    /// fit windows centered separately on Toe and Toc, nonzero health
    /// and numerical failure. These windows assume nominal fit midpoints.
    /// RINEX does not identify every operational cutover.
    pub fn evaluate(&self, time: Time<GPST>) -> Result<State, Error> {
        self.check(time)?;
        let t = (time - self.toe).value();
        let p = &self.record;
        // IS-GPS-200N values in m³/s², rad/s and s/√m respectively.
        const MU: f64 = 3.986005e14;
        const EARTH_RATE: f64 = 7.2921151467e-5;
        const RELATIVITY: f64 = -4.442807633e-10;
        let a = p.sqrt_a * p.sqrt_a;
        let n = (MU / a.powi(3)).sqrt() + p.delta_n.value();
        let mean = MeanAnomaly::new(apside::qtty::angular::Radians::new(p.m0.value() + n * t));
        let ecc = Eccentricity::new_elliptic(p.e).map_err(|_| Error::Numerical)?;
        let anomaly =
            kepler_elliptic(mean, ecc, AnomalyOptions::default()).map_err(|_| Error::Numerical)?;
        let (se, ce) = anomaly.value().sin_cos();
        let denom = 1. - p.e * ce;
        let edot = n / denom;
        let beta = (1. - p.e * p.e).sqrt();
        let phi = (beta * se).atan2(ce - p.e) + p.omega.value();
        let phi_dot = beta * edot / denom;
        // All three harmonics use the uncorrected latitude argument.
        let (s, c) = (2. * phi).sin_cos();
        let correction =
            |cos: f64, sin: f64| (cos * c + sin * s, 2. * phi_dot * (sin * c - cos * s));
        let (du, du_dot) = correction(p.cuc.value(), p.cus.value());
        let (dr, dr_dot) = correction(p.crc.value(), p.crs.value());
        let (di, di_dot) = correction(p.cic.value(), p.cis.value());
        let (su, cu) = (phi + du).sin_cos();
        let u_dot = phi_dot + du_dot;
        let r = a * denom + dr;
        let r_dot = a * p.e * se * edot + dr_dot;
        let (si, ci) = (p.i0.value() + t * p.idot.value() + di).sin_cos();
        let i_dot = p.idot.value() + di_dot;
        let node_dot = p.omega_dot.value() - EARTH_RATE;
        let (sn, cn) = (p.omega0.value() + node_dot * t - EARTH_RATE * p.toe.value()).sin_cos();
        let (x, y) = (r * cu, r * su);
        let dx = r_dot * cu - y * u_dot;
        let dy = r_dot * su + x * u_dot;
        let (px, py, pz) = (x * cn - y * ci * sn, x * sn + y * ci * cn, y * si);
        let projected_dot = dy * ci - pz * i_dot;
        let vx = dx * cn - projected_dot * sn - py * node_dot;
        let vy = dx * sn + projected_dot * cn + px * node_dot;
        let vz = dy * si + y * ci * i_dot;
        let dt = (time - p.toc).value();
        let rel = RELATIVITY * p.e * p.sqrt_a;
        let bias = p.af0.value() + dt * (p.af1 + dt * p.af2) + rel * se;
        let drift = p.af1 + 2. * dt * p.af2 + rel * ce * edot;
        if r <= 0.
            || ![px, py, pz, vx, vy, vz, bias, drift]
                .iter()
                .all(|v| v.is_finite())
        {
            return Err(Error::Numerical);
        }
        Ok(State {
            epoch: time,
            position: Position::new(px, py, pz),
            velocity: Velocity::new(vx, vy, vz),
            clock: Clock {
                bias: Seconds::new(bias),
                drift,
                tgd: self.tgd,
            },
        })
    }
}
