#!/usr/bin/env python3
"""Independent GeographicLib fixtures for spherical overflight and coverage.

Usage (from the repository root), with geographiclib==2.1:

    python3 scripts/validation/surface_windows.py
    python3 scripts/validation/surface_windows.py --write \\
        tests/reference_data/surface_windows_geographiclib.rs

The synthetic trajectories are Earth-fixed: geocentric latitude is constant
and longitude increases by 1° per TT second. The reference never calls
Siderust, affn or sinum. GeographicLib supplies spherical inverse geodesics
and azimuths on a 6371 km sphere. Membership uses azimuth winding. Distance
to a minor-arc edge uses the spherical cross-track formula. A circular
radial-nadir footprint uses the Washburn central-angle formulae, clipped by
the visible limb. Window edges are found by dense sampling and bisection.

This isolates spherical geometry and timing from orbit propagation and
measured Earth orientation. Agreement with earlier analytic checks is not
treated as independent evidence; those checks remain regression tests.
"""

from __future__ import annotations

import argparse
import math
import sys
from geographiclib.geodesic import Geodesic

R_KM = 6371.0
EARTH = Geodesic(R_KM * 1000.0, 0.0)
BOUNDARY_DEG = 1e-9
SCAN_STEP_S = 0.02
BISECT_STEPS = 40
# Isolated contacts have no duration. Drop windows shorter than 1 µs so
# boundary rounding cannot invent a positive-duration overflight.
MIN_DURATION_S = 1e-6
# Historical off-track GeographicLib contact, retained as a generator check.
OFFTRACK_ENTRY_S = 27.723060588
OFFTRACK_EXIT_S = 32.276939412


def dist_point_edge_deg(point, start, end):
    """Central angle from a point to a minor geodesic arc, in degrees."""
    inv_ab = EARTH.Inverse(start[0], start[1], end[0], end[1])
    inv_ap = EARTH.Inverse(start[0], start[1], point[0], point[1])
    d_ap = math.radians(inv_ap["a12"])
    azi_diff = math.radians(inv_ap["azi1"] - inv_ab["azi1"])
    cross = math.asin(max(-1.0, min(1.0, math.sin(d_ap) * math.sin(azi_diff))))
    along = math.atan2(math.sin(d_ap) * math.cos(azi_diff), math.cos(d_ap))
    arc = math.radians(inv_ab["a12"])
    if 0.0 <= along <= arc:
        return abs(math.degrees(cross))
    dist_end = EARTH.Inverse(end[0], end[1], point[0], point[1])["a12"]
    return min(inv_ap["a12"], dist_end)


def winding_total(lat, lon, vertices):
    azimuths = [EARTH.Inverse(lat, lon, vlat, vlon)["azi1"] for vlat, vlon in vertices]
    total = 0.0
    count = len(vertices)
    for i in range(count):
        delta = azimuths[(i + 1) % count] - azimuths[i]
        total += (delta + 180.0) % 360.0 - 180.0
    return total


def on_ring_boundary(point, vertices):
    count = len(vertices)
    return any(
        dist_point_edge_deg(point, vertices[i], vertices[(i + 1) % count]) <= BOUNDARY_DEG
        for i in range(count)
    )


def in_oriented_closed(point, vertices):
    if on_ring_boundary(point, vertices):
        return True
    # Counter-clockwise rings, interior on the left, wind negatively.
    return winding_total(point[0], point[1], vertices) < -180.0


def in_oriented_open(point, vertices):
    if on_ring_boundary(point, vertices):
        return False
    return winding_total(point[0], point[1], vertices) < -180.0


def in_region(point, polygons):
    for outer, holes in polygons:
        if in_oriented_closed(point, outer) and not any(
            in_oriented_open(point, hole) for hole in holes
        ):
            return True
    return False


def dist_region_deg(point, polygons):
    if in_region(point, polygons):
        return 0.0
    best = 180.0
    for outer, holes in polygons:
        for ring in (outer, *holes):
            count = len(ring)
            for i in range(count):
                best = min(
                    best, dist_point_edge_deg(point, ring[i], ring[(i + 1) % count])
                )
    return best


def footprint_radius_deg(radius_km, half_angle_deg):
    half = math.radians(half_angle_deg)
    ratio = R_KM / radius_km
    limb = math.asin(ratio)
    if half >= limb:
        central = math.acos(ratio)
    else:
        central = math.asin(math.sin(half) / ratio) - half
    return math.degrees(central)


def lonlat_to_latlon(vertices):
    return [(lat, lon) for lon, lat in vertices]


def strip(west, east):
    return {
        "outer": [(west, -5.0), (east, -5.0), (east, 5.0), (west, 5.0)],
        "holes": [],
    }


def polygon(vertices, holes=None):
    return {"outer": vertices, "holes": holes or []}


def as_latlon_region(polygons):
    converted = []
    for item in polygons:
        converted.append(
            (
                lonlat_to_latlon(item["outer"]),
                [lonlat_to_latlon(hole) for hole in item["holes"]],
            )
        )
    return converted


def wrap_lon(lon):
    return (lon + 180.0) % 360.0 - 180.0


def track_point(time_s, lon0, lat):
    return (lat, wrap_lon(lon0 + time_s))


def is_active(time_s, case):
    point = track_point(time_s, case["lon0"], case["lat"])
    region = as_latlon_region(case["polygons"])
    if case["fov"] is None:
        return in_region(point, region)
    radius = footprint_radius_deg(case["radius_km"], case["fov"])
    return dist_region_deg(point, region) <= radius + 1e-12


def bisect_entry(case, inactive, active):
    lo, hi = inactive, active
    for _ in range(BISECT_STEPS):
        mid = 0.5 * (lo + hi)
        if is_active(mid, case):
            hi = mid
        else:
            lo = mid
    return hi


def bisect_exit(case, active, inactive):
    lo, hi = active, inactive
    for _ in range(BISECT_STEPS):
        mid = 0.5 * (lo + hi)
        if is_active(mid, case):
            lo = mid
        else:
            hi = mid
    return lo


def windows(case):
    start, end = case["query"]
    samples = []
    time_s = start
    while time_s < end:
        samples.append(time_s)
        time_s += SCAN_STEP_S
    samples.append(end)
    flags = [is_active(sample, case) for sample in samples]
    found = []
    i = 0
    count = len(samples)
    while i < count:
        if not flags[i]:
            i += 1
            continue
        j = i
        while j + 1 < count and flags[j + 1]:
            j += 1
        window_start = start if i == 0 else bisect_entry(case, samples[i - 1], samples[i])
        window_end = end if j == count - 1 else bisect_exit(case, samples[j], samples[j + 1])
        if window_end - window_start > MIN_DURATION_S:
            found.append((window_start, window_end))
        i = j + 1
    return found


HOLED = [
    polygon(
        [(-20.0, -15.0), (5.0, -15.0), (5.0, 15.0), (-20.0, 15.0)],
        holes=[strip(-10.0, -5.0)["outer"]],
    ),
    strip(10.0, 20.0),
]
TRIANGLE = [polygon([(0.0, 1.0), (2.0, 5.0), (-2.0, 5.0)])]
VERTEX = [polygon([(0.0, 0.0), (2.0, 5.0), (-2.0, 5.0)])]
POLAR = [polygon([(0.0, 80.0), (120.0, 80.0), (-120.0, 80.0)])]

CASES = [
    {
        "name": "equatorial_strip_overflight",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": None,
        "query": (0.0, 60.0),
        "step": 1.0,
        "polygons": [strip(-5.0, 5.0)],
    },
    {
        "name": "equatorial_strip_coverage_10",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": 10.0,
        "query": (0.0, 60.0),
        "step": 1.0,
        "polygons": [strip(-5.0, 5.0)],
    },
    {
        "name": "off_track_triangle_overflight",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": None,
        "query": (0.0, 60.0),
        "step": 1.0,
        "polygons": TRIANGLE,
    },
    {
        "name": "off_track_triangle_coverage_23_5",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": 23.5,
        "query": (0.0, 60.0),
        "step": 1.0,
        "polygons": TRIANGLE,
    },
    {
        "name": "antimeridian_overflight",
        "lon0": 150.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": None,
        "query": (0.0, 60.0),
        "step": 2.0,
        "polygons": [strip(175.0, -175.0)],
    },
    {
        "name": "polar_overflight",
        "lon0": -30.0,
        "lat": 90.0,
        "radius_km": 7000.0,
        "fov": None,
        "query": (0.0, 60.0),
        "step": 2.0,
        "polygons": POLAR,
    },
    {
        "name": "polar_coverage_from_equator",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": 90.0,
        "query": (0.0, 60.0),
        "step": 2.0,
        "polygons": POLAR,
    },
    {
        "name": "horizon_coverage_70",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 12742.0,
        "fov": 70.0,
        "query": (0.0, 60.0),
        "step": 1.0,
        "polygons": [strip(65.0, 70.0)],
    },
    {
        "name": "short_strip_overflight",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": None,
        "query": (0.0, 60.0),
        "step": 0.04,
        "polygons": [strip(0.1, 0.2)],
    },
    {
        "name": "holed_region_overflight",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": None,
        "query": (15.0, 45.0),
        "step": 1.0,
        "polygons": HOLED,
    },
    {
        "name": "holed_region_coverage_10",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": 10.0,
        "query": (15.0, 45.0),
        "step": 1.0,
        "polygons": HOLED,
    },
    {
        "name": "isolated_vertex_overflight",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": None,
        "query": (0.0, 60.0),
        "step": 1.0,
        "polygons": VERTEX,
    },
    {
        "name": "isolated_vertex_coverage_5",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 7000.0,
        "fov": 5.0,
        "query": (0.0, 60.0),
        "step": 1.0,
        "polygons": VERTEX,
    },
    {
        "name": "high_altitude_coverage_15",
        "lon0": -30.0,
        "lat": 0.0,
        "radius_km": 9000.0,
        "fov": 15.0,
        "query": (0.0, 60.0),
        "step": 1.0,
        "polygons": TRIANGLE,
    },
]


def format_float(value):
    return f"{value:.12f}"


def rust_vertices(vertices):
    inner = ", ".join(f"({format_float(lon)}, {format_float(lat)})" for lon, lat in vertices)
    return f"&[{inner}]"


def rust_holes(holes):
    if not holes:
        return "&[]"
    inner = ", ".join(rust_vertices(hole) for hole in holes)
    return f"&[{inner}]"


def rust_polygons(polygons):
    parts = []
    for item in polygons:
        parts.append(
            "PolygonDef { outer: "
            + rust_vertices(item["outer"])
            + ", holes: "
            + rust_holes(item["holes"])
            + " }"
        )
    return "&[" + ", ".join(parts) + "]"


def rust_windows(found):
    if not found:
        return "&[]"
    inner = ", ".join(
        f"({format_float(start)}, {format_float(end)})" for start, end in found
    )
    return f"&[{inner}]"


def rust_fov(fov):
    return "None" if fov is None else f"Some({format_float(fov)})"


def render_fixture(results):
    lines = [
        "// @generated by scripts/validation/surface_windows.py -- do not edit.",
        "// Reference: GeographicLib 2.1 spherical inverse geodesics on a 6371 km sphere.",
        "pub(crate) struct PolygonDef {",
        "    pub outer: &'static [(f64, f64)],",
        "    pub holes: &'static [&'static [(f64, f64)]],",
        "}",
        "pub(crate) struct RefCase {",
        "    pub name: &'static str,",
        "    pub lon0_deg: f64,",
        "    pub lat_deg: f64,",
        "    pub radius_km: f64,",
        "    pub fov_deg: Option<f64>,",
        "    pub query_start_s: f64,",
        "    pub query_end_s: f64,",
        "    pub step_s: f64,",
        "    pub polygons: &'static [PolygonDef],",
        "    pub windows: &'static [(f64, f64)],",
        "}",
        "pub(crate) const CASES: &[RefCase] = &[",
    ]
    for case, found in results:
        query_start, query_end = case["query"]
        lines.extend(
            [
                "    RefCase {",
                f'        name: "{case["name"]}",',
                f"        lon0_deg: {format_float(case['lon0'])},",
                f"        lat_deg: {format_float(case['lat'])},",
                f"        radius_km: {format_float(case['radius_km'])},",
                f"        fov_deg: {rust_fov(case['fov'])},",
                f"        query_start_s: {format_float(query_start)},",
                f"        query_end_s: {format_float(query_end)},",
                f"        step_s: {format_float(case['step'])},",
                f"        polygons: {rust_polygons(case['polygons'])},",
                f"        windows: {rust_windows(found)},",
                "    },",
            ]
        )
    lines.append("];")
    lines.append("")
    return "\n".join(lines)


def check_reference(results):
    by_name = {case["name"]: found for case, found in results}
    strip = by_name["equatorial_strip_overflight"]
    if len(strip) != 1 or abs(strip[0][0] - 25.0) > 1e-6 or abs(strip[0][1] - 35.0) > 1e-6:
        raise SystemExit(f"analytic strip overflight drifted: {strip}")
    if by_name["off_track_triangle_overflight"]:
        raise SystemExit("off-track triangle should have empty overflight")
    coverage = by_name["off_track_triangle_coverage_23_5"]
    if (
        len(coverage) != 1
        or abs(coverage[0][0] - OFFTRACK_ENTRY_S) > 1e-8
        or abs(coverage[0][1] - OFFTRACK_EXIT_S) > 1e-8
    ):
        raise SystemExit(f"off-track coverage drifted: {coverage}")
    if by_name["isolated_vertex_overflight"]:
        raise SystemExit("isolated vertex contact must have zero duration")
    polar_empty = by_name["polar_coverage_from_equator"]
    if polar_empty:
        raise SystemExit(f"equatorial horizon cannot reach the polar triangle: {polar_empty}")
    horizon = by_name["horizon_coverage_70"]
    if len(horizon) != 1 or abs(horizon[0][0] - 35.0) > 1e-6:
        raise SystemExit(f"horizon-limited coverage drifted: {horizon}")


def evaluate():
    results = []
    for case in CASES:
        found = windows(case)
        results.append((case, found))
        windows_txt = ", ".join(f"[{start:.9f}, {end:.9f})" for start, end in found) or "none"
        print(f"{case['name']}: {windows_txt}")
    check_reference(results)
    return results


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        metavar="PATH",
        help="write the Rust fixture used by tests/surface_windows_reference.rs",
    )
    args = parser.parse_args(argv)
    results = evaluate()
    if args.write:
        with open(args.write, "w", encoding="utf-8") as handle:
            handle.write(render_fixture(results))
        print(f"wrote {args.write}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
