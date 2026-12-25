// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

#![expect(
    unused_crate_dependencies,
    reason = "Cargo supplies thiserror for the library's error types, but this executable does not use it directly."
)]

//! Print the current solar position and daily events for the example observer.

#![cfg_attr(coverage_nightly, feature(coverage_attribute))]

use std::io::{self, Write};

use helioxide::{Observer, SolarDay, SolarPosition, SpaDateTime, Surface};
use jiff::Timestamp;

#[cfg_attr(coverage_nightly, coverage(off))]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let observer = Observer::try_new(38.346_02, -0.490_68, 3.0, 1015.0, 18.0)?;
    let surface = Surface::try_new(observer.latitude(), 0.0)?;
    let now = SpaDateTime::new(Timestamp::now().in_tz("Europe/Madrid")?);
    let position = SolarPosition::compute(&now, observer)?;
    let day = SolarDay::compute(&now, observer)?;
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
