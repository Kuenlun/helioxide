// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Median time per SPA call over a fixed set of UTC instants and observers.

#![expect(
    unused_crate_dependencies,
    reason = "Only the library derives errors with thiserror."
)]

mod parity;

use helioxide::{Observer, SolarDay, SolarPosition, SpaDateTime, SpaTimeError, Surface};
use jiff::{civil::date, tz::TimeZone};
use std::hint::black_box;
use std::time::Instant;

const CASES: u32 = 4096;
const DELTA_T: f64 = 67.0;

type Input = (SpaDateTime, Observer);

#[expect(
    clippy::arithmetic_side_effects,
    reason = "The largest product is 4095 * 79. All divisors are positive constants."
)]
fn inputs() -> Result<Vec<Input>, Box<dyn std::error::Error>> {
    (0..CASES)
        .map(|i| {
            let instant = date(
                i16::try_from(1990 + i * 17 % 60)?,
                i8::try_from(1 + i * 31 % 12)?,
                i8::try_from(1 + i * 53 % 28)?,
            )
            .at(
                i8::try_from(i * 19 % 24)?,
                i8::try_from(i * 37 % 60)?,
                i8::try_from(i * 23 % 60)?,
                0,
            )
            .to_zoned_datetime(TimeZone::UTC)?;
            let site = Observer::try_new(
                f64::from(i * 73 % 13_000).mul_add(0.01, -65.0),
                f64::from(i * 79 % 36_000).mul_add(0.01, -180.0),
                1830.14,
                820.0,
                11.0,
            )?;
            Ok((SpaDateTime::new(instant), site))
        })
        .collect()
}

fn measure<T>(
    cases: &[Input],
    repeats: u32,
    compute: impl Fn(&SpaDateTime, Observer) -> Result<T, SpaTimeError>,
) -> Result<f64, SpaTimeError> {
    let mut samples = [0.0_f64; 9];
    for sample in &mut samples {
        let start = Instant::now();
        for _ in 0..repeats {
            for (time, site) in cases {
                drop(black_box(compute(time, *site)?));
            }
        }
        *sample = start.elapsed().as_secs_f64() * 1e9_f64 / (f64::from(CASES) * f64::from(repeats));
    }
    samples.sort_by(f64::total_cmp);
    let [_, _, _, _, median, _, _, _, _] = samples;
    Ok(median)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Cargo also invokes custom harnesses during all-target tests.
    let check_rattle = std::env::args_os().any(|arg| arg == "--check-rattle");
    if !check_rattle && !std::env::args_os().any(|arg| arg == "--bench") {
        return Ok(());
    }
    let cases = inputs()?;
    let surface = Surface::try_new(30.0, -10.0)?;
    if check_rattle {
        return parity::check(&cases, surface);
    }
    let position =
        |time: &SpaDateTime, site| SolarPosition::compute_with_delta_t(time, DELTA_T, site);
    let za = measure(&cases, 8, position)?;
    let all = measure(&cases, 2, |time, site| {
        let sun = position(time, site)?;
        let day = SolarDay::compute_with_delta_t(time, DELTA_T, site)?;
        Ok((sun, sun.surface_incidence(surface), day))
    })?;
    #[expect(clippy::print_stdout, reason = "Report the benchmark result.")]
    {
        println!("SPA_ZA {za:.2} ns/call\nSPA_ALL {all:.2} ns/call");
    }
    Ok(())
}
