use super::{Channel, Policy, Report, Sample, Signal, Tracker};
use crate::formats::{rinex::obs::read_header, FormatError};
use chrono::NaiveDate;
use qtty::{Meter, Second};
use std::{
    collections::BTreeMap,
    io::{BufRead, BufReader, Read},
};
use tempoch::GpsTime;

fn invalid(message: &str) -> FormatError {
    FormatError::Format(format!("GPS tracking: {message}"))
}

/// Preprocess one receiver's RINEX 3 stream in GPS system time.
///
/// Input must use unscaled observation fields and GPS calendar dates
/// (also assumed when the time tag is omitted). Only epoch flags 0 and 1
/// are supported. Data must already have consistent phase shifts.
/// Missing satellites and blank/zero phases break continuity immediately.
/// Blank/zero code disables only the code-dependent detector for both
/// adjacent differences. Unsupported signals are listed once per header.
/// An absent marker leaves the report scoped to this input stream.
///
/// # Errors
/// Returns an error for nonpositive or nonfinite gates, I/O failures,
/// unsupported time tags, corrections or event flags, malformed GPS
/// observations, duplicate satellites or non-increasing epochs.
pub fn read_gps(input: impl Read, policy: Policy) -> Result<Report, FormatError> {
    if [
        policy.max_gap.value(),
        policy.geometry_free.value(),
        policy.melbourne_wubbena.value(),
    ]
    .iter()
    .any(|v| !v.is_finite() || *v <= 0.)
    {
        return Err(invalid("expected finite positive gates"));
    }
    let mut reader = BufReader::new(input);
    let header = read_header(&mut reader, true)?;
    let mut report = Report {
        marker: header.marker,
        unsupported: vec![],
        samples: vec![],
        arcs: vec![],
        events: vec![],
    };
    let mut fields = BTreeMap::new();
    for (&sys, types) in &header.obs_types {
        for (i, ty) in types.iter().enumerate() {
            if !ty.starts_with(['C', 'L']) {
                continue;
            }
            if sys == 'G' {
                if let Some(signal) = [Signal::L1C, Signal::L2W]
                    .into_iter()
                    .find(|s| ty == s.code() || ty == s.phase())
                {
                    let pair = fields.entry(signal).or_insert([None; 2]);
                    if pair[usize::from(ty.starts_with('L'))].replace(i).is_some() {
                        return Err(invalid("duplicate observable"));
                    }
                    continue;
                }
            }
            report.unsupported.push((sys, ty.clone()));
        }
    }
    report.unsupported.sort();
    let mut tracker = Tracker::default();
    let mut lines = reader.lines();
    while let Some(line) = lines.next() {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let parts: Vec<_> = line.split_whitespace().collect();
        if parts.len() < 9 || parts[0] != ">" {
            return Err(invalid("invalid epoch"));
        }
        let time = gps_time(&parts)?;
        let reset = match parts[7] {
            "0" => false,
            "1" => true,
            _ => return Err(invalid("unsupported event flag")),
        };
        let count: usize = parts[8]
            .parse()
            .map_err(|_| invalid("invalid satellite count"))?;
        let mut rows = BTreeMap::new();
        let mut seen = [false; 100];
        for _ in 0..count {
            let row = lines.next().ok_or_else(|| invalid("truncated epoch"))??;
            if !row.is_ascii() || row.len() < 3 || !row.as_bytes()[0].is_ascii_uppercase() {
                return Err(invalid("invalid satellite record"));
            }
            let sys = row.as_bytes()[0] as char;
            if !header.obs_types.contains_key(&sys) {
                return Err(invalid("undeclared constellation"));
            }
            if sys != 'G' {
                continue;
            }
            let prn: u8 = row[1..3]
                .trim()
                .parse()
                .map_err(|_| invalid("invalid GPS PRN"))?;
            if prn == 0 || std::mem::replace(&mut seen[prn as usize], true) {
                return Err(invalid("invalid or duplicate GPS PRN"));
            }
            for (&signal, &[code, phase]) in &fields {
                let channel = Channel { prn, signal };
                let code = value(&row[3..], code)?.map(Meter::new);
                if code.is_some_and(|v| v.value() < 0.) {
                    return Err(invalid("negative pseudorange"));
                }
                let cycles = value(&row[3..], phase)?;
                let lli = match phase.and_then(|i| row.as_bytes().get(3 + 16 * i + 14)) {
                    None | Some(b' ') => None,
                    Some(d @ b'0'..=b'7') => Some(d - b'0'),
                    _ => return Err(invalid("invalid LLI")),
                };
                rows.insert(
                    channel,
                    Sample {
                        channel,
                        time,
                        code,
                        cycles,
                        lli,
                        arc: None,
                    },
                );
            }
        }
        tracker.epoch(&mut report, time, reset, rows, policy)?;
    }
    Ok(report)
}

fn value(payload: &str, field: Option<usize>) -> Result<Option<f64>, FormatError> {
    let Some(tail) = field.and_then(|i| payload.get(16 * i..)) else {
        return Ok(None);
    };
    let raw = tail[..tail.len().min(14)].trim();
    if raw.is_empty() {
        return Ok(None);
    }
    let v = raw
        .parse::<f64>()
        .map_err(|_| invalid("invalid observation"))?;
    if !v.is_finite() || v.abs() >= 1e14 {
        return Err(invalid("observation outside F14.3 range"));
    }
    Ok((v != 0.).then_some(v))
}

fn gps_time(parts: &[&str]) -> Result<GpsTime, FormatError> {
    let bad = || invalid("invalid GPS date");
    let number = |i: usize| parts[i].parse::<u32>().map_err(|_| bad());
    let date =
        NaiveDate::from_ymd_opt(parts[1].parse().map_err(|_| bad())?, number(2)?, number(3)?)
            .ok_or_else(bad)?;
    let origin = NaiveDate::from_ymd_opt(1980, 1, 6).unwrap();
    let minute = date
        .and_hms_opt(number(4)?, number(5)?, 0)
        .ok_or_else(bad)?;
    let seconds: f64 = parts[6].parse().map_err(|_| bad())?;
    if date < origin || !(0.0..60.).contains(&seconds) {
        return Err(bad());
    }
    // GPS calendar days always contain 86400 seconds, including UTC leap days.
    Ok(
        GpsTime::new((minute - origin.and_hms_opt(0, 0, 0).unwrap()).num_seconds() as f64)
            + Second::new(seconds),
    )
}
