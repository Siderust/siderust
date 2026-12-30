// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Propagate a two-body DSST trajectory and print the osculating sample.
//!
//! Run with: `cargo run --locked --features dsst --example 38_dsst_trajectory`
//!
//! The example initializes a circular LEO state in ICRS at J2000 TT, keeps
//! the mean and osculating outputs distinct, and compares the one-hour
//! osculating position with two-body Kepler propagation. No external data
//! are required.

#![allow(clippy::print_stdout)]

use siderust::apside::{
    anomaly::AnomalyOptions, conversion::Tolerance, dsst::Integration, problem::KeplerProblem,
    state::CartesianState,
};
use siderust::{
    astro::{
        dsst::trajectory::{DsstTrajectory, DsstTrajectoryPolicy},
        dynamics::gravity::TwoBodyEarth,
    },
    coordinates::centers::Geocentric,
    coordinates::frames::ICRS,
    event::altitude::OrbitMotionBounds,
    principia::{DynamicsState, GravityFieldProvider},
    qtty::{Days, Kilometers, Radians, Second},
    time::{JulianDate, TT},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let epoch = JulianDate::new(2_451_545.0).into();
    let field = TwoBodyEarth;
    let mu = field.mu();
    let radius = 7_000.0_f64;
    let state = DynamicsState::<TT, Geocentric, ICRS>::new(
        epoch,
        siderust::affn::cartesian::Position::new(radius, 0.0, 0.0),
        siderust::affn::cartesian::Velocity::new(0.0, (mu.value() / radius).sqrt(), 0.0),
    );
    let conversion = Tolerance {
        axis: Kilometers::new(1.0e-8),
        eccentricity: 1.0e-12,
        inclination: 1.0e-12,
        longitude: Radians::new(1.0e-12),
    };
    let policy = DsstTrajectoryPolicy {
        integration: Integration {
            tolerance: conversion,
            minimum: Second::new(1.0e-6),
            maximum: Second::new(600.0),
            steps: 10_000,
            rejections: 100,
        },
        conversion,
        conversion_updates: 12,
        anomaly: AnomalyOptions::default(),
    };
    let period_s = std::f64::consts::TAU * (radius.powi(3) / mu.value()).sqrt();
    let bounds = OrbitMotionBounds::new(
        Days::new(period_s / 86_400.0),
        Kilometers::new(6_900.0),
        Kilometers::new(7_100.0),
        siderust::qtty::KmPerSeconds::new(8.0),
    )?;
    let trajectory = DsstTrajectory::from_osculating(&[], &state, mu, policy, bounds)?;
    let later = epoch + Second::new(3_600.0);
    let mean = trajectory.mean_at(later)?;
    let osculating = trajectory.osculating_at(later)?;
    let kepler = KeplerProblem::<Geocentric, ICRS>::new(mu).propagate(
        &CartesianState::new(state.position, state.velocity),
        Second::new(3_600.0),
    )?;
    let dx = osculating.position.x().value() - kepler.position.x().value();
    let dy = osculating.position.y().value() - kepler.position.y().value();
    let dz = osculating.position.z().value() - kepler.position.z().value();

    println!("mean epoch TT seconds: {:?}", mean.context().epoch);
    println!(
        "osculating ICRS position (km): [{:.6}, {:.6}, {:.6}]",
        osculating.position.x().value(),
        osculating.position.y().value(),
        osculating.position.z().value()
    );
    println!(
        "Kepler residual (km): {:.3e}",
        (dx * dx + dy * dy + dz * dz).sqrt()
    );
    Ok(())
}
