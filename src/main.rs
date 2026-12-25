// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Print the current solar position and daily events for the example observer.

#![cfg_attr(coverage_nightly, feature(coverage_attribute))]

use std::io::{self, Write};

use helioxide::{Horizon, Observer, SolarDay, SolarPosition, SpaDateTime, Surface};
use jiff::Timestamp;

fn horizon() -> Result<Horizon, &'static str> {
    let mut args = std::env::args_os().skip(1);
    let Some(option) = args.next() else {
        return Ok(Horizon::STANDARD);
    };
    if option != "--horizon-refraction" || args.len() != 1 {
        return Err("Usage: helioxide [--horizon-refraction DEGREES]");
    }
    args.next()
        .and_then(|value| value.to_str()?.parse().ok())
        .and_then(Horizon::from_refraction)
        .ok_or("Horizon refraction must be between -1 and 1 degrees")
}

#[cfg_attr(coverage_nightly, coverage(off))]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let horizon = horizon()?;
    let observer = Observer::try_new(38.346_02, -0.490_68, 3.0, 1015.0, 18.0)?;
    let surface = Surface::try_new(observer.latitude(), 0.0)?;
    let now = SpaDateTime::new(Timestamp::now().in_tz("Europe/Madrid")?);
    let position = SolarPosition::compute_with_horizon(&now, observer, horizon)?;
    let day = SolarDay::compute_with_horizon(&now, observer, horizon)?;
    let mut out = io::stdout().lock();
    writeln!(
        out,
        "Now: {}\n{position}\nSurface incidence angle I: {}°\n{day}",
        now.datetime(),
        position.surface_incidence(surface)
    )?;
    out.flush()?;
    Ok(())
}
