//! Independent nonlinear observations for first-order covariance checks.
use affn::ReferenceFrame;
use core::array::from_fn;
use siderust::astro::dynamics::{OrbitState, Position, StateCovariance, Velocity};
use siderust::coordinates::{
    centers::Geocentric,
    frames::{ECEF, GCRS},
};
use siderust::mission::geometry::{
    uncertainty::{equatorial, horizontal, Error},
    LocalFrame,
};
use siderust::qtty::Radians;
use siderust::JulianDate;

type State = [f64; 6];
type Matrix = [[f64; 4]; 4];
// Independent snapshots in each frame. In ECEF this moving observer
// passes the WGS84 surface at latitude 0.4 rad, longitude -0.2 rad.
const SITE: State = [
    5760.475965964218,
    -1167.706287607461,
    2468.3895289522325,
    0.,
    0.46,
    0.,
];
const TARGET: State = [6382., -1598., 2788., 1., 7., -2.];
// Independent one-sigma perturbation directions. Shared components induce
// both position-position and position-velocity correlations.
const MODES: [State; 6] = [
    [0.002, 0.001, 0., 0.00001, 0., 0.],
    [0., 0.003, 0., 0., -0.00002, 0.],
    [0., 0., 0.004, 0., 0., 0.00003],
    [0., 0., 0., 0.00001, 0., 0.],
    [0., 0., 0., 0., 0.00001, 0.],
    [0., 0., 0., 0., 0., 0.00001],
];

fn state<F: ReferenceFrame>(s: State) -> OrbitState<Geocentric, F> {
    OrbitState::new(
        JulianDate::new(2451545.).to_j2000s(),
        Position::new(s[0], s[1], s[2]),
        Velocity::new(s[3], s[4], s[5]),
    )
}
fn covariance<F: ReferenceFrame>() -> StateCovariance<F> {
    StateCovariance::from_row_major(from_fn(|i| {
        from_fn(|j| MODES.iter().map(|m| m[i] * m[j]).sum())
    }))
}
fn local() -> LocalFrame {
    LocalFrame::new(Radians::new(0.4), Radians::new(-0.2))
}

// Direct scalar observation, independent of production direction and ENU code.
fn observe(s: State, horizon: bool) -> [f64; 4] {
    let [x, y, z, vx, vy, vz] = from_fn(|i| s[i] - SITE[i]);
    let range = x.hypot(y).hypot(z);
    let rate = (x * vx + y * vy + z * vz) / range;
    let (a, b, c) = if horizon {
        let (sl, cl) = (-0.2_f64).sin_cos();
        let (sp, cp) = 0.4_f64.sin_cos();
        let meridian = x * cl + y * sl;
        (
            z * cp - meridian * sp,
            y * cl - x * sl,
            z * sp + meridian * cp,
        )
    } else {
        (x, y, z)
    };
    [b.atan2(a), c.atan2(a.hypot(b)), range * 1000., rate * 1000.]
}
fn offsets(s: State, horizon: bool) -> [f64; 4] {
    let origin = observe(TARGET, horizon);
    let point = observe(s, horizon);
    let mut delta = from_fn(|i| point[i] - origin[i]);
    delta[0] *= origin[1].cos();
    delta
}
fn check(actual: Matrix, reference: Matrix, tol: f64) {
    for i in 0..4 {
        for j in 0..4 {
            assert_eq!(actual[i][j], actual[j][i]);
            let scale = (actual[i][i] * actual[j][j]).sqrt();
            assert!(
                (actual[i][j] - reference[i][j]).abs() <= tol * scale,
                "({i},{j}) {} vs {}",
                actual[i][j],
                reference[i][j]
            );
        }
    }
}

#[test]
fn central_differences_in_both_frames() {
    let (sky, eq) = equatorial(&state(SITE), &state(TARGET), &covariance()).unwrap();
    let (azel, hz) = horizontal(&state(SITE), &state(TARGET), &covariance(), local()).unwrap();
    assert!((sky.polar_angle().value() - observe(TARGET, false)[1].to_degrees()).abs() < 1e-12);
    assert!((azel.range.value() - observe(TARGET, true)[2]).abs() < 1e-8);
    assert!((azel.range_rate.value() - observe(TARGET, true)[3]).abs() < 1e-9);
    for (horizon, matrix) in [(false, eq.to_row_major()), (true, hz.to_row_major())] {
        let mut reference = [[0.; 4]; 4];
        for mode in MODES {
            let plus = offsets(from_fn(|i| TARGET[i] + mode[i]), horizon);
            let minus = offsets(from_fn(|i| TARGET[i] - mode[i]), horizon);
            let d: [f64; 4] = from_fn(|i| (plus[i] - minus[i]) / 2.);
            for i in 0..4 {
                for j in 0..4 {
                    reference[i][j] += d[i] * d[j];
                }
            }
        }
        // Metre steps over ~820 km. Allow for cancellation in the
        // scalar differences, scaled by the two output sigmas.
        check(matrix, reference, 1e-7);
    }
}

#[test]
fn seeded_monte_carlo() {
    let (_, expected) = equatorial(&state(SITE), &state(TARGET), &covariance()).unwrap();
    let mut seed = 131_u64;
    let mut sum = [0.; 4];
    let mut second = [[0.; 4]; 4];
    const N: usize = 65536;
    for _ in 0..N {
        let mut s = TARGET;
        for mode in MODES {
            // Seeded unit-variance uniform variates.
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let w = ((seed >> 32) as f64 / 4294967296. - 0.5) * 12_f64.sqrt();
            for i in 0..6 {
                s[i] += mode[i] * w;
            }
        }
        let d = offsets(s, false);
        for i in 0..4 {
            sum[i] += d[i];
            for j in 0..4 {
                second[i][j] += d[i] * d[j];
            }
        }
    }
    let n = N as f64;
    let sample = from_fn(|i| from_fn(|j| (second[i][j] - sum[i] * sum[j] / n) / (n - 1.)));
    // Roughly five times the Gaussian variance sampling error sqrt(2/N).
    check(expected.to_row_major(), sample, 0.03);
}

#[test]
fn rank_one_at_ra_wrap_and_near_pole() {
    let observer = state([0.; 6]);
    let mut p = [[0.; 6]; 6];
    p[1][1] = 1e-6;
    let cov = StateCovariance::from_row_major(p);
    let target = state([1000., 0., 0., 0., 7., 0.]);
    let (_, r) = equatorial(&observer, &target, &cov).unwrap();
    assert_eq!(r.epoch(), target.epoch);
    assert!((r.angular_sigmas()[0].value() - 1e-6).abs() < 1e-18);
    assert_eq!(r.range_sigma().value(), 0.);
    assert!((r.range_rate_sigma().value() - 0.007).abs() < 1e-14);
    assert!((r.to_row_major()[0][3] - 7e-9).abs() < 1e-20);
    let (_, pole) = equatorial(&observer, &state([0.001, 0., 1000., 0., 0., 0.]), &cov).unwrap();
    assert!((pole.angular_sigmas()[0].value() - 1e-6).abs() < 1e-17);
}

#[test]
fn rejects_bad_geometry_and_indefinite_or_nonfinite_covariance() {
    let o = state::<GCRS>([0.; 6]);
    let mut t = state(TARGET);
    let err = |s: &OrbitState| equatorial(&o, s, &covariance()).unwrap_err();
    assert_eq!(err(&o), Error::Singular);
    assert_eq!(err(&state([0., 0., 10., 0., 0., 0.])), Error::Singular);
    assert_eq!(err(&state([f64::NAN; 6])), Error::InvalidGeometry);
    t.epoch = JulianDate::new(2451546.).to_j2000s();
    assert_eq!(err(&t), Error::EpochMismatch);
    let zenith = horizontal(
        &state::<ECEF>([0.; 6]),
        &state([1., 0., 0., 0., 0., 0.]),
        &covariance(),
        LocalFrame::new(Radians::new(0.), Radians::new(0.)),
    );
    assert_eq!(zenith.unwrap_err(), Error::Singular);
    for (i, j, v) in [
        (0, 0, -1.),
        (1, 1, f64::INFINITY),
        (0, 3, 1.),
        (2, 5, f64::NAN),
    ] {
        let mut p = covariance::<GCRS>().to_row_major();
        p[i][j] = v;
        assert_eq!(
            equatorial(&o, &state(TARGET), &StateCovariance::from_row_major(p)).unwrap_err(),
            Error::InvalidCovariance
        );
    }
}

#[test]
fn known_components_and_perfect_correlation() {
    let o = state([0.; 6]);
    let t = state([1000., 0., 0., 0., 0., 0.]);
    let mut p = [[0.; 6]; 6];
    let project = |m| equatorial(&o, &t, &StateCovariance::from_row_major(m));
    assert_eq!(project(p).unwrap().1.to_row_major(), [[0.; 4]; 4]);
    p[0][3] = 1e-10;
    assert_eq!(project(p).unwrap_err(), Error::InvalidCovariance);
    p[0][0] = 1e-6;
    p[3][3] = 1e-14;
    let m = project(p).unwrap().1.to_row_major();
    assert!((m[2][3] - 1e-4).abs() < 1e-18);
    assert!((m[3][3] - 1e-8).abs() < 1e-21);
    p[0][3] *= 1.001;
    assert_eq!(project(p).unwrap_err(), Error::InvalidCovariance);
}

#[test]
fn rejects_jointly_indefinite_even_with_valid_pairwise_correlations() {
    // All two-axis minors are positive, but the common-mode eigenvalue
    // of the position block is 1 + 2*(-0.75) = -0.5.
    let mut p = [[0.; 6]; 6];
    for (i, row) in p.iter_mut().take(3).enumerate() {
        row[..3].fill(-0.75);
        row[i] = 1.;
    }
    let bad = StateCovariance::from_row_major(p);
    assert_eq!(
        equatorial(&state(SITE), &state(TARGET), &bad).unwrap_err(),
        Error::InvalidCovariance
    );
    let frame = LocalFrame::new(Radians::new(2.), Radians::new(0.));
    assert_eq!(
        horizontal(&state(SITE), &state(TARGET), &covariance(), frame).unwrap_err(),
        Error::InvalidGeometry
    );
}
