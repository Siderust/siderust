// SPDX-License-Identifier: AGPL-3.0-only
// Copyright (C) 2026 Vallés Puig, Ramon

//! Compare geometric star projections with scalar calls, excluding input
//! generation and using the same preallocated output on both paths.

use criterion::{criterion_group, criterion_main, Criterion, Throughput};
use siderust::astro::eop::NullEop;
use siderust::coordinates::{
    centers::Geodetic,
    frames::{EquatorialMeanJ2000, EquatorialTrueOfDate, ECEF},
    spherical::Direction,
    transform::{
        context::DefaultEphemeris,
        horizontal::{batch, project_direction_with},
        AstroContext, SphericalDirectionAstroExt,
    },
};
use siderust::qtty::{DEG, M};
use siderust::{JulianDate, J2000};
use std::hint::black_box;

fn horizon(c: &mut Criterion) {
    let site = Geodetic::<ECEF>::new(-17.9 * DEG, 28.8 * DEG, 2300.0 * M).unwrap();
    let ctx = AstroContext::<DefaultEphemeris, NullEop>::default();
    let stars: Vec<_> = (0..128)
        .map(|i| {
            Direction::<EquatorialMeanJ2000>::new(
                (i as f64 * 2.8) * DEG,
                ((i * 37 % 160) as f64 - 80.) * DEG,
            )
            .unwrap()
        })
        .collect();
    let epochs: Vec<_> = (0..128)
        .map(|i| JulianDate::new(2451545.0 + i as f64 / 128.))
        .collect();
    let scalar = |star: &Direction<EquatorialMeanJ2000>, tt| {
        let of_date = star.to_frame_with::<EquatorialTrueOfDate, _>(&tt, &ctx);
        project_direction_with(&of_date, &site, tt, &ctx)
    };
    // Check both angles for every timed input before measuring throughput.
    let catalog = batch::at_epoch(&stars, &site, J2000, &ctx);
    let series = batch::over_epochs(&stars[0], &site, &epochs, &ctx);
    assert_eq!(catalog.len(), stars.len());
    assert_eq!(series.len(), epochs.len());
    for (actual, expected) in catalog
        .zip(stars.iter().map(|s| scalar(s, J2000)))
        .chain(series.zip(epochs.iter().map(|&tt| scalar(&stars[0], tt))))
    {
        let actual = actual.unwrap();
        assert_eq!(actual.alt(), expected.alt());
        assert_eq!(actual.az(), expected.az());
    }
    let mut group = c.benchmark_group("horizon");
    group.throughput(Throughput::Elements(128));
    for many_stars in [true, false] {
        let workload = if many_stars { "stars" } else { "epochs" };
        let mut output = Vec::with_capacity(128);
        let mut run = |batched: bool| {
            output.clear();
            match (many_stars, batched) {
                (true, false) => output.extend(stars.iter().map(|s| scalar(s, J2000))),
                (true, true) => {
                    output.extend(batch::at_epoch(&stars, &site, J2000, &ctx).map(Result::unwrap))
                }
                (false, false) => output.extend(epochs.iter().map(|&tt| scalar(&stars[0], tt))),
                (false, true) => output.extend(
                    batch::over_epochs(&stars[0], &site, &epochs, &ctx).map(Result::unwrap),
                ),
            }
            black_box(&output);
        };
        for (label, batched) in [("scalar", false), ("batch", true)] {
            group.bench_function(format!("{workload}/{label}"), |b| b.iter(|| run(batched)));
        }
    }
    group.finish();
}

criterion_group!(benches, horizon);
criterion_main!(benches);
