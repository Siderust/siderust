//! Carrier continuity for a single receiver in GPS time.
//!
//! GPS L1 C/A and L2 W tracking use the nominal frequencies of IS-GPS-200.
//! Phase is a range in cycles with an unknown integer offset. A change in that
//! offset invalidates a shared ambiguity parameter across the boundary.
//! Geometry-free phase (L1 range minus L2 range) cancels common motion but
//! retains ionospheric drift. Melbourne–Wübbena (wide-lane phase minus
//! narrow-lane code) cancels first-order ionosphere but inherits code noise.
//! Both are compared between adjacent epochs. See
//! [ESA Navipedia](https://gssc.esa.int/navipedia/index.php/Detector_based_in_code_and_carrier_phase_data%3A_The_Melbourne-W%C3%BCbbena_combination)
//! and [RINEX 3.05, tables A2–A3](https://files.igs.org/pub/data/format/rinex305.pdf).
//!
//! A threshold crossing implicates the pair. Both arcs restart because
//! neither detector reliably attributes the change to one carrier. Small or
//! cancelling slips can escape detection. Multipath and rapid ionosphere can
//! trigger false alarms. No event establishes an integer change.
//! See the `29_gnss_tracking` example and `tests/gnss_tracking.rs`.

mod reader;
pub use reader::read_gps;

use qtty::{Hertz, Meter, Second};
use std::collections::BTreeMap;
use tempoch::GpsTime;

/// Supported GPS tracking signals in RINEX notation.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum Signal {
    /// L1 C/A.
    L1C,
    /// L2 Z-tracking.
    L2W,
}

impl Signal {
    /// Nominal carrier frequency.
    pub fn frequency(self) -> Hertz {
        Hertz::new(match self {
            Self::L1C => 1_575_420_000.,
            Self::L2W => 1_227_600_000.,
        })
    }

    /// Matching pseudorange observable.
    pub fn code(self) -> &'static str {
        match self {
            Self::L1C => "C1C",
            Self::L2W => "C2W",
        }
    }
    /// Carrier phase observable.
    pub fn phase(self) -> &'static str {
        match self {
            Self::L1C => "L1C",
            Self::L2W => "L2W",
        }
    }
}

/// One satellite and signal, scoped to the receiver in a report.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct Channel {
    /// GPS satellite number (G01 through G99).
    pub prn: u8,
    /// RINEX tracking identity.
    pub signal: Signal,
}

/// Receiver-specific gates. Set for the sampling cadence, expected
/// ionospheric variation, elevation mask and measured code/phase noise.
/// A single policy applies to the whole input, without elevation weighting.
#[derive(Clone, Copy, Debug)]
pub struct Policy {
    /// Largest continuous spacing, inclusive. Allow for timestamp rounding.
    pub max_gap: Second,
    /// Absolute geometry-free change tolerated between samples.
    pub geometry_free: Meter,
    /// Absolute Melbourne–Wübbena change tolerated between samples.
    pub melbourne_wubbena: Meter,
}

/// Observations and diagnostics in epoch, PRN and signal order.
#[derive(Debug)]
pub struct Report {
    /// Receiver marker as supplied in the header.
    pub marker: String,
    /// Unsupported code and phase types by constellation.
    pub unsupported: Vec<(char, String)>,
    /// Includes incomplete measurements. Only phase samples have arc IDs.
    pub samples: Vec<Sample>,
    /// Indexed by the arc ID in each sample.
    pub arcs: Vec<Arc>,
    /// Continuity boundaries and pair alarms.
    pub events: Vec<Event>,
}

/// Continuous phase span with inclusive endpoints.
#[derive(Debug)]
pub struct Arc {
    /// Satellite and carrier.
    pub channel: Channel,
    /// First accepted epoch.
    pub start: GpsTime,
    /// Last accepted epoch.
    pub end: GpsTime,
    /// Number of accepted phases.
    pub count: usize,
}

/// One declared signal at an observed satellite epoch. Absent or zero
/// fields are represented by None. Code is usable independently of phase.
#[derive(Debug)]
pub struct Sample {
    /// GPS observation epoch.
    pub time: GpsTime,
    /// Satellite and tracking code.
    pub channel: Channel,
    /// Pseudorange.
    pub code: Option<Meter>,
    /// Signed phase in whole and fractional cycles.
    pub cycles: Option<f64>,
    /// Raw RINEX loss-of-lock indicator (0–7), including explicit zero.
    pub lli: Option<u8>,
    /// Index into the report's arcs, absent for missing phase.
    pub arc: Option<usize>,
}

/// Reason for a continuity boundary.
#[derive(Debug, PartialEq)]
#[non_exhaustive]
pub enum Reason {
    /// Epoch flag 1 (power failure).
    ReceiverReset,
    /// Signal loss of lock (LLI bit 0).
    LossOfLock,
    /// Half-cycle ambiguity state changed (LLI bit 1).
    HalfCycle,
    /// Elapsed time exceeded the configured maximum.
    Gap(Second),
    /// Missing phase or absent satellite interrupted tracking.
    MissingPhase,
    /// At least one absolute change exceeded its gate. Signed differences
    /// are current minus previous, with L1 first in both combinations.
    SuspectedSlip {
        /// Geometry-free phase change.
        geometry_free: Meter,
        /// Wide-lane phase minus narrow-lane code change when available.
        melbourne_wubbena: Option<Meter>,
    },
}

/// A pair alarm applies to both carriers. Other events are per signal.
#[derive(Debug)]
pub struct Event {
    /// First affected epoch.
    pub time: GpsTime,
    /// GPS satellite.
    pub prn: u8,
    /// None for a pair alarm.
    pub signal: Option<Signal>,
    /// Evidence for the boundary.
    pub reason: Reason,
}

#[derive(Default)]
struct Tracker {
    active: BTreeMap<Channel, usize>,
    previous: Option<GpsTime>,
}

impl Tracker {
    fn epoch(
        &mut self,
        report: &mut Report,
        time: GpsTime,
        reset: bool,
        rows: BTreeMap<Channel, Sample>,
        policy: Policy,
    ) -> Result<(), super::FormatError> {
        let spacing = self.previous.replace(time).map(|t| time - t);
        if spacing.is_some_and(|dt| dt.value() <= 0.) {
            return Err(super::FormatError::Format(
                "duplicate or reversed GPS epoch".into(),
            ));
        }
        let mut current = BTreeMap::new();
        for channel in self.active.keys() {
            if !rows.contains_key(channel) {
                report.events.push(Event {
                    time,
                    prn: channel.prn,
                    signal: Some(channel.signal),
                    reason: Reason::MissingPhase,
                });
            }
        }
        let mut continuous = BTreeMap::new();
        for (channel, mut sample) in rows {
            let previous = self.active.get(&channel).map(|&i| &report.samples[i]);
            let mut uninterrupted = previous.is_some();
            let mut boundary = |reason| {
                uninterrupted = false;
                report.events.push(Event {
                    time,
                    prn: channel.prn,
                    signal: Some(channel.signal),
                    reason,
                });
            };
            if reset {
                boundary(Reason::ReceiverReset);
            }
            if let Some(dt) = spacing.filter(|dt| previous.is_some() && *dt > policy.max_gap) {
                boundary(Reason::Gap(dt));
            }
            let lli = sample.lli.unwrap_or_default();
            if lli & 1 != 0 {
                boundary(Reason::LossOfLock);
            }
            if previous.is_some_and(|s| (s.lli.unwrap_or_default() ^ lli) & 2 != 0) {
                boundary(Reason::HalfCycle);
            }
            if sample.cycles.is_none() {
                if previous.is_some() {
                    boundary(Reason::MissingPhase);
                }
            } else {
                if uninterrupted {
                    continuous.insert(channel, self.active[&channel]);
                    sample.arc = previous.and_then(|s| s.arc);
                }
                current.insert(channel, report.samples.len());
            }
            report.samples.push(sample);
        }
        for (&a, &old_a) in &continuous {
            if a.signal != Signal::L1C {
                continue;
            }
            let b = Channel {
                prn: a.prn,
                signal: Signal::L2W,
            };
            let Some(&old_b) = continuous.get(&b) else {
                continue;
            };
            let (i, j) = (current[&a], current[&b]);
            let samples = &mut report.samples;
            let (gf, mw) = changes(&samples[old_a], &samples[old_b], &samples[i], &samples[j]);
            if gf.value().abs() > policy.geometry_free.value()
                || mw.is_some_and(|v| v.value().abs() > policy.melbourne_wubbena.value())
            {
                samples[i].arc = None;
                samples[j].arc = None;
                report.events.push(Event {
                    time,
                    prn: a.prn,
                    signal: None,
                    reason: Reason::SuspectedSlip {
                        geometry_free: gf,
                        melbourne_wubbena: mw,
                    },
                });
            }
        }
        for (&channel, &i) in &current {
            let sample = &mut report.samples[i];
            if let Some(id) = sample.arc {
                let arc = &mut report.arcs[id];
                arc.end = time;
                arc.count += 1;
            } else {
                sample.arc = Some(report.arcs.len());
                report.arcs.push(Arc {
                    channel,
                    start: time,
                    end: time,
                    count: 1,
                });
            }
        }
        self.active = current;
        Ok(())
    }
}

fn changes(old_a: &Sample, old_b: &Sample, a: &Sample, b: &Sample) -> (Meter, Option<Meter>) {
    // Difference first to avoid subtracting two large absolute ranges.
    let f = Signal::L1C.frequency().value();
    let g = Signal::L2W.frequency().value();
    let c = 299_792_458.; // exact SI m/s

    // Only continuous phase pairs enter this kernel.
    let da = a.cycles.unwrap() - old_a.cycles.unwrap();
    let db = b.cycles.unwrap() - old_b.cycles.unwrap();
    let gf = Meter::new(c * (da / f - db / g));
    let mw = || {
        let pa = a.code? - old_a.code?;
        let pb = b.code? - old_b.code?;
        Some(Meter::new(c * (da - db) / (f - g)) - (pa * f + pb * g) / (f + g))
    };
    (gf, mw())
}
