// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Verify the example executable's solar report.

use std::process::Command;

use helioxide::{Horizon, Observer, SolarDay, SpaDateTime, julian::julian_day};
use jiff::ZonedDateTime;

const EXIT_FAILURE: i32 = 1;

#[test]
fn closed_output_pipe_returns_an_error() -> std::io::Result<()> {
    let (reader, writer) = std::io::pipe()?;
    drop(reader);
    let output = Command::new(env!("CARGO_BIN_EXE_helioxide"))
        .stdout(writer)
        .output()?;
    let diagnostic = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(EXIT_FAILURE), "{diagnostic}");
    assert!(diagnostic.starts_with("Error: "), "{diagnostic}");
    Ok(())
}

#[test]
fn report_uses_the_requested_horizon() -> Result<(), Box<dyn std::error::Error>> {
    let output = Command::new(env!("CARGO_BIN_EXE_helioxide"))
        .args(["--horizon-refraction", "0.75"])
        .output()?;
    assert!(output.status.success());
    let report = String::from_utf8(output.stdout)?;
    let now = report
        .lines()
        .next()
        .and_then(|line| line.strip_prefix("Now: "))
        .ok_or("missing timestamp")?
        .parse::<ZonedDateTime>()?;
    let site = Observer::try_new(38.346_02, -0.490_68, 3.0, 1015.0, 18.0)?;
    let horizon = Horizon::from_refraction(0.75).ok_or("invalid horizon")?;
    let day = SolarDay::compute_with_horizon(&SpaDateTime::new(now), site, horizon)?;
    assert!(report.contains(&day.to_string()));
    Ok(())
}

#[test]
fn invalid_horizon_arguments_fail_before_printing() -> std::io::Result<()> {
    for args in [
        &["--unknown"][..],
        &["--horizon-refraction"],
        &["--horizon-refraction", "0", "1"],
        &["--horizon-refraction", "abc"],
        &["--horizon-refraction", "NaN"],
        &["--horizon-refraction", "1.01"],
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_helioxide"))
            .args(args)
            .output()?;
        assert!(!output.status.success(), "{args:?}");
        assert!(output.stdout.is_empty());
        assert!(!output.stderr.is_empty());
    }
    Ok(())
}

#[cfg(any(unix, windows))]
#[test]
fn non_unicode_refraction_is_rejected_without_panicking() -> std::io::Result<()> {
    use std::ffi::OsString;
    #[cfg(unix)]
    use std::os::unix::ffi::OsStringExt;
    #[cfg(windows)]
    use std::os::windows::ffi::OsStringExt;

    #[cfg(unix)]
    let invalid = OsString::from_vec(vec![0xff]);
    #[cfg(windows)]
    let invalid = OsString::from_wide(&[0xd800]);
    let output = Command::new(env!("CARGO_BIN_EXE_helioxide"))
        .arg("--horizon-refraction")
        .arg(invalid)
        .output()?;
    assert_eq!(output.status.code(), Some(EXIT_FAILURE));
    assert!(String::from_utf8_lossy(&output.stderr).contains("Horizon refraction"));
    Ok(())
}

#[test]
fn report_matches_the_printed_instant() -> Result<(), Box<dyn std::error::Error>> {
    let output = Command::new(env!("CARGO_BIN_EXE_helioxide")).output()?;

    assert!(
        output.status.success(),
        "binary exited with status {:?}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stderr),
    );

    let stdout = String::from_utf8(output.stdout)?;
    let mut lines = stdout.lines();
    let now = lines
        .next()
        .and_then(|line| line.strip_prefix("Now: "))
        .ok_or("missing report timestamp")?
        .parse::<ZonedDateTime>()?;
    let expected = format!("Julian Day: {}", julian_day(&SpaDateTime::new(now)));
    assert_eq!(lines.next(), Some(expected.as_str()));

    for marker in [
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
