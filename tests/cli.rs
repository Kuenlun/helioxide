// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

#![expect(
    unused_crate_dependencies,
    reason = "This test runs the executable as a subprocess and does not directly use the library or its dependencies."
)]

//! Verify the example executable's solar report.

use std::process::Command;

#[test]
fn closed_output_pipe_returns_an_error() -> std::io::Result<()> {
    const EXIT_FAILURE: i32 = 1;

    let (reader, writer) = std::io::pipe()?;
    drop(reader);
    let output = Command::new(env!("CARGO_BIN_EXE_helioxide"))
        .stdout(writer)
        .output()?;
    assert_eq!(
        output.status.code(),
        Some(EXIT_FAILURE),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(!output.stderr.is_empty());
    Ok(())
}

#[test]
fn binary_runs_and_prints_expected_output_markers() -> Result<(), Box<dyn std::error::Error>> {
    let output = Command::new(env!("CARGO_BIN_EXE_helioxide")).output()?;

    assert!(
        output.status.success(),
        "binary exited with status {:?}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stderr),
    );

    let stdout = String::from_utf8(output.stdout)?;
    for marker in [
        "Now:",
        "Julian Day:",
        "Julian Ephemeris Day:",
        "Julian Century:",
        "Julian Ephemeris Century:",
        "Julian Ephemeris Millennium:",
        "Earth heliocentric longitude L:",
        "Earth heliocentric latitude B:",
        "Earth radius vector R:",
        "Sun geocentric longitude Θ:",
        "Sun geocentric latitude β:",
        "Mean elongation (moon-sun) X₀:",
        "Mean anomaly (sun) X₁:",
        "Mean anomaly (moon) X₂:",
        "Argument latitude (moon) X₃:",
        "Ascending longitude (moon) X₄:",
        "Nutation in longitude Δψ:",
        "Nutation in obliquity Δε:",
        "Ecliptic mean obliquity ε₀:",
        "True obliquity of the ecliptic ε:",
        "Aberration correction Δτ:",
        "Apparent sun longitude λ:",
        "Mean sidereal time at Greenwich ν₀:",
        "Apparent sidereal time at Greenwich ν:",
        "Sun geocentric right ascension α:",
        "Sun geocentric declination δ:",
        "Observer local hour angle H:",
        "Sun equatorial horizontal parallax ξ:",
        "Sun right ascension parallax Δα:",
        "Topocentric sun right ascension α':",
        "Topocentric sun declination δ':",
        "Topocentric local hour angle H':",
        "Topocentric elevation without refraction e₀:",
        "Atmospheric refraction Δe:",
        "Topocentric elevation (corrected) e:",
        "Topocentric zenith angle θ:",
        "Topocentric astronomers' azimuth Γ:",
        "Topocentric azimuth (westward from south, signed) Γ′:",
        "Topocentric azimuth Φ:",
        "Surface incidence angle I:",
        "Equation of time E:",
        "Sunrise:",
        "Sun transit:",
        "Sunset:",
        "Sunrise hour angle:",
        "Sunset hour angle:",
        "Sun transit altitude:",
    ] {
        assert!(
            stdout.contains(marker),
            "stdout missing marker {marker:?}\nfull stdout:\n{stdout}",
        );
    }

    Ok(())
}
