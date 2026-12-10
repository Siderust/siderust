#!/usr/bin/env python3
"""Generate independent Skyfield reference passes for tests/satellite_visibility.rs.

Usage (from the repository root):

    python3 -m venv /tmp/skyenv
    /tmp/skyenv/bin/pip install skyfield sgp4 numpy
    /tmp/skyenv/bin/python scripts/validation/satellite_visibility_skyfield.py \
        > tests/reference_data/satellite_visibility_skyfield.rs

Reference method (deliberately simple and independent of Siderust):

* Orbit: sgp4 (WGS-72, AFSPC) through ``skyfield.api.EarthSatellite``.
* Geometry: ``(satellite - wgs84.latlon(...)).at(t).altaz()`` - geometric
  elevation, no refraction (pressure/temperature not supplied).
* Earth orientation: UT1 is forced equal to UTC and polar motion is zero, which
  is the convention of ``siderust::astro::eop::NullEop``.  The remaining
  differences between the two stacks are the TEME->ITRS reduction and the
  nutation/precession model.
* Event search: dense 1 s elevation grid over the window, sign-change
  detection, bisection of every bracket to 1 ms, local maximum refinement on a
  10 ms grid.  A pass shorter than the 1 s grid and entirely between samples
  would be missed, so grazing cases use thresholds that give passes longer
  than ~5 s.

Every instant is emitted as a TT Modified Julian Date.
"""

import sys

import numpy as np
from skyfield.api import EarthSatellite, load, wgs84
from skyfield.timelib import Timescale

DAY = 86400.0


def make_timescale(delta_t_seconds):
    """Timescale with TT - UT1 = ``delta_t_seconds`` (constant), i.e. UT1 == UTC.

    The built-in leap-second table is kept so UTC <-> TT conversions (needed by
    sgp4) are correct; the cases below never span a leap second.
    """
    builtin = load.timescale(builtin=True)
    delta_t_recent = np.array([[2400000.5, 2500000.5], [delta_t_seconds, delta_t_seconds]])
    return Timescale(
        delta_t_recent,
        leap_dates=builtin.leap_dates,
        leap_offsets=builtin.leap_offsets,
    )


CASES = [
    # name, TLE, site (lat, lon, height m), window start (TT MJD) offset from epoch, days, threshold
    dict(
        name="leo_iss_madrid",
        l1="1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
        l2="2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
        site=(40.4168, -3.7038, 650.0),
        days=1.0,
        threshold=10.0,
        tai_utc=33.0,
    ),
    dict(
        name="leo_sun_synchronous_svalbard",
        l1="1 28057U 03049A   06177.78615833  .00000060  00000-0  35940-4 0  1836",
        l2="2 28057  98.4283 247.6961 0000884  88.1964 271.9322 14.35478080140550",
        site=(78.2232, 15.6267, 450.0),
        days=1.0,
        threshold=5.0,
        tai_utc=33.0,
    ),
    dict(
        name="meo_gps_pretoria",
        l1="1 28129U 03058A   06175.57071136 -.00000104  00000-0  10000-3 0   459",
        l2="2 28129  54.7298 324.8098 0048506 266.2640  93.1663  2.00562768 18443",
        site=(-25.7461, 28.1881, 1300.0),
        days=1.0,
        threshold=10.0,
        tai_utc=33.0,
    ),
    dict(
        name="heo_molniya_moscow",
        l1="1 08195U 75081A   06176.33215444  .00000099  00000-0  11873-3 0   813",
        l2="2 08195  64.1586 279.0717 6877146 264.7651  20.2257  2.00491383225656",
        site=(55.7558, 37.6173, 150.0),
        days=2.0,
        threshold=10.0,
        tai_utc=33.0,
    ),
    dict(
        name="heo_elliptical_leo_mcmurdo",
        l1="1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753",
        l2="2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667",
        site=(-30.0, 25.0, 100.0),
        days=1.0,
        threshold=0.0,
        tai_utc=32.0,
    ),
    dict(
        name="geo_inclined_diurnal_dip",
        l1="1 24208U 96044A   06177.04061740 -.00000094  00000-0  10000-3 0  1600",
        l2="2 24208   3.8536  80.0121 0026640 311.0977  48.3000  1.00778054 36119",
        site=("subsatellite", 0.0, 78.0),
        days=4.0,
        threshold="auto_mid",
        tai_utc=33.0,
    ),
    dict(
        name="geo_stationary_continuous",
        l1="1 26900U 01039A   06106.74503247  .00000045  00000-0  10000-3 0  8290",
        l2="2 26900   0.0164 266.5378 0003319  86.1794 182.2590  1.00273847 16981",
        site=("subsatellite", 0.0, 20.0),
        days=2.0,
        threshold=5.0,
        tai_utc=33.0,
    ),
    dict(
        name="geo_stationary_never_visible",
        l1="1 26900U 01039A   06106.74503247  .00000045  00000-0  10000-3 0  8290",
        l2="2 26900   0.0164 266.5378 0003319  86.1794 182.2590  1.00273847 16981",
        site=("subsatellite", 0.0, 160.0),
        days=2.0,
        threshold=0.0,
        tai_utc=33.0,
    ),
    dict(
        name="leo_iss_grazing",
        l1="1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
        l2="2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
        site=(40.4168, -3.7038, 650.0),
        days=1.0,
        threshold="auto_graze",
        tai_utc=33.0,
    ),
]


def tt_mjd(t):
    return float(t.tt) - 2400000.5


def main():
    print("// @generated by scripts/validation/satellite_visibility_skyfield.py -- do not edit.")
    print("// Reference: Skyfield", __import__("skyfield").__version__,
          "/ sgp4", __import__("sgp4").__version__, "(UT1 == UTC, no polar motion, no refraction)")
    print("pub(crate) struct RefPass {")
    print("    pub start_mjd_tt: f64,")
    print("    pub end_mjd_tt: f64,")
    print("    pub clipped_start: bool,")
    print("    pub clipped_end: bool,")
    print("    pub max_mjd_tt: f64,")
    print("    pub max_elevation_deg: f64,")
    print("    pub max_is_interior: bool,")
    print("}")
    print("pub(crate) struct RefCase {")
    print("    pub name: &'static str,")
    print("    pub line1: &'static str,")
    print("    pub line2: &'static str,")
    print("    pub lat_deg: f64,")
    print("    pub lon_deg: f64,")
    print("    pub height_m: f64,")
    print("    pub window_start_mjd_tt: f64,")
    print("    pub window_end_mjd_tt: f64,")
    print("    pub threshold_deg: f64,")
    print("    pub passes: &'static [RefPass],")
    print("}")
    print("pub(crate) const CASES: &[RefCase] = &[")
    for case in CASES:
        emit_case(case)
    print("];")


def emit_case(case):
    ts = make_timescale(case["tai_utc"] + 32.184)
    sat = EarthSatellite(case["l1"], case["l2"], case["name"], ts)
    if case["site"][0] == "subsatellite":
        # Place the station at a fixed longitude offset from the sub-satellite
        # point at the TLE epoch (rounded to 0.001 deg so the value is exact in the file).
        sub = wgs84.subpoint_of(sat.at(sat.epoch))
        lat = case["site"][1]
        lon = round(float((sub.longitude.degrees + case["site"][2] + 180.0) % 360.0) - 180.0, 3)
        h = 0.0
    else:
        lat, lon, h = case["site"]
    site = wgs84.latlon(lat, lon, elevation_m=h)
    rel = sat - site

    epoch_tt = float(sat.epoch.tt)
    # Window starts at the TLE epoch, rounded to the nearest second in TT.
    start_jd = round(epoch_tt * DAY) / DAY
    end_jd = start_jd + case["days"]

    def elevation(jd_tt):
        t = ts.tt_jd(jd_tt)
        return rel.at(t).altaz()[0].degrees

    grid = start_jd + np.arange(0, int(case["days"] * DAY) + 1) / DAY
    elev = np.asarray(elevation(grid))

    threshold = case["threshold"]
    if threshold == "auto_mid":
        # Elevation of an inclined GEO oscillates daily on top of a slow drift;
        # pick the level of the first-day extremes so the threshold is crossed
        # repeatedly (clipped passes included).
        day = elev[: int(DAY)]
        threshold = round(0.5 * (day.min() + day.max()), 3)
    elif threshold == "auto_graze":
        # Choose the pass with the lowest maximum above 15 deg and set the
        # threshold 0.05 deg below its refined maximum.
        peaks = [(i, elev[i]) for i in range(1, len(elev) - 1)
                 if elev[i] >= elev[i - 1] and elev[i] > elev[i + 1] and elev[i] > 15.0]
        i, _ = min(peaks, key=lambda p: p[1])
        fine = grid[i] + np.arange(-1000, 1001) / (1000.0 * DAY)
        threshold = round(float(np.max(elevation(fine))) - 0.05, 4)

    above = elev > threshold
    crossings = np.nonzero(above[1:] != above[:-1])[0]

    def refine(i):
        lo, hi = grid[i], grid[i + 1]
        flo = elevation(lo) - threshold
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            fm = elevation(mid) - threshold
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        return 0.5 * (lo + hi)

    roots = [(float(refine(i)), bool(not above[i])) for i in crossings]  # (jd, rising)

    # Assemble passes: [start, end] clipped to the window.
    passes = []
    cur = start_jd if above[0] else None
    clipped_start = bool(above[0])
    for jd, rising in roots:
        if rising:
            cur, clipped_start = jd, False
        else:
            passes.append((cur, jd, clipped_start, False))
            cur = None
    if cur is not None:
        passes.append((cur, end_jd, clipped_start, True))

    print("    RefCase {")
    print(f'        name: "{case["name"]}",')
    print(f'        line1: "{case["l1"]}",')
    print(f'        line2: "{case["l2"]}",')
    print(f"        lat_deg: {lat!r},")
    print(f"        lon_deg: {lon!r},")
    print(f"        height_m: {h!r},")
    print(f"        window_start_mjd_tt: {start_jd - 2400000.5!r},")
    print(f"        window_end_mjd_tt: {end_jd - 2400000.5!r},")
    print(f"        threshold_deg: {float(threshold)!r},")
    print("        passes: &[")
    for s, e, cs, ce in passes:
        fine_t = np.linspace(s, e, 2001)
        fe = np.asarray(elevation(fine_t))
        k = int(np.argmax(fe))
        k0, k1 = max(k - 1, 0), min(k + 1, len(fine_t) - 1)
        ft = np.linspace(fine_t[k0], fine_t[k1], 4001)
        fe2 = np.asarray(elevation(ft))
        k2 = int(np.argmax(fe2))
        interior = 0 < k2 < len(ft) - 1 and (not (cs and k0 == 0)) and (not (ce and k1 == len(fine_t) - 1))
        print("            RefPass {")
        print(f"                start_mjd_tt: {float(s) - 2400000.5!r},")
        print(f"                end_mjd_tt: {float(e) - 2400000.5!r},")
        print(f"                clipped_start: {str(cs).lower()},")
        print(f"                clipped_end: {str(ce).lower()},")
        print(f"                max_mjd_tt: {float(ft[k2]) - 2400000.5!r},")
        print(f"                max_elevation_deg: {float(fe2[k2])!r},")
        print(f"                max_is_interior: {str(bool(interior)).lower()},")
        print("            },")
    print("        ],")
    print("    },")
    print(f"// {case['name']}: {len(passes)} passes, threshold {float(threshold)} deg, "
          f"elevation range [{elev.min():.3f}, {elev.max():.3f}] deg", file=sys.stderr)


if __name__ == "__main__":
    main()
