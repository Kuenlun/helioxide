// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Compare the verified Rattle export against Rust outside the timed loops.

use super::{DELTA_T, Input, SolarDay, SolarPosition, Surface};
use std::io::{self, Write};

type Check = Result<(), Box<dyn std::error::Error>>;

// The clock inputs and derived time scales follow identical binary64 steps.
// The remaining tolerances cover the fixed corpus and its two math libraries.
fn agrees(column: &str, rust: f64, rattle: f64) -> bool {
    const TURN: f64 = 360.0;
    const HALF: f64 = TURN / 2.0;
    const ANGLE_ERROR: f64 = 1e-10;
    if !rust.is_finite() || !rattle.is_finite() {
        return false;
    }
    let distance = (rust - rattle).abs();
    let circular = distance.min(TURN - distance);
    match column {
        "case"
        | "year"
        | "month"
        | "day"
        | "hour"
        | "minute"
        | "second"
        | "latitude"
        | "longitude"
        | "julian_day"
        | "julian_ephemeris_day"
        | "julian_century"
        | "julian_ephemeris_century"
        | "julian_ephemeris_millennium" => rust.to_bits() == rattle.to_bits(),
        "earth_heliocentric_longitude"
        | "geocentric_longitude"
        | "mean_sidereal_time"
        | "geocentric_right_ascension"
        | "observer_local_hour_angle"
        | "astronomers_azimuth"
        | "topocentric_azimuth" => {
            (0.0..TURN).contains(&rust) && (0.0..TURN).contains(&rattle) && circular <= ANGLE_ERROR
        }
        "astronomers_azimuth_signed" | "sunrise_hour_angle" | "sunset_hour_angle" => {
            let valid = |angle| -HALF < angle && angle <= HALF;
            valid(rust) && valid(rattle) && circular <= ANGLE_ERROR
        }
        "earth_radius_vector" => distance <= 1e-12,
        "sunrise_s" | "transit_s" | "sunset_s" => {
            // Recover the integral ticks before subtracting fractional seconds.
            const MAX_TICK_DIFFERENCE: f64 = 2.0;
            let nanos = |seconds: f64| (seconds * 1e9).round();
            (nanos(rust) - nanos(rattle)).abs() <= MAX_TICK_DIFFERENCE
        }
        _ => distance <= ANGLE_ERROR,
    }
}

fn coordinates(sun: &SolarPosition) -> impl IntoIterator<Item = (&'static str, f64)> + use<> {
    macro_rules! fields {
        ($($name:ident),+ $(,)?) => { [ $((stringify!($name), sun.$name)),+ ] };
    }
    fields!(
        julian_day,
        julian_ephemeris_day,
        julian_century,
        julian_ephemeris_century,
        julian_ephemeris_millennium,
        earth_heliocentric_longitude,
        earth_heliocentric_latitude,
        earth_radius_vector,
        geocentric_longitude,
        geocentric_latitude,
        mean_elongation_moon_sun,
        mean_anomaly_sun,
        mean_anomaly_moon,
        argument_latitude_moon,
        ascending_longitude_moon,
        nutation_in_longitude,
        nutation_in_obliquity,
        mean_obliquity_arcseconds,
        true_obliquity,
        aberration_correction,
        apparent_sun_longitude,
        mean_sidereal_time,
        apparent_sidereal_time,
        geocentric_right_ascension,
        geocentric_declination,
        observer_local_hour_angle,
        equatorial_horizontal_parallax,
        parallax_in_right_ascension,
        topocentric_right_ascension,
        topocentric_declination,
        topocentric_local_hour_angle,
        topocentric_elevation_unrefracted,
        atmospheric_refraction,
        topocentric_elevation_corrected,
        topocentric_zenith,
        astronomers_azimuth,
        astronomers_azimuth_signed,
        topocentric_azimuth,
        equation_of_time,
    )
}

fn compare(
    index: u32,
    header: &str,
    row: &str,
    expected: impl Iterator<Item = (&'static str, f64)>,
) -> Check {
    let mut names = header.split(',');
    let mut values = row.split(',');
    for (name, rust) in expected {
        if names.next() != Some(name) {
            return Err(format!("Expected column {name} in the Rattle export").into());
        }
        let Some(rattle) = values.next().and_then(|v| v.parse::<f64>().ok()) else {
            return Err(format!("Missing or invalid {name} in Rattle case {index}").into());
        };
        if !agrees(name, rust, rattle) {
            return Err(format!("Case {index}, {name} has Rust {rust} and Rattle {rattle}").into());
        }
    }
    if names.next().is_some() || values.next().is_some() {
        return Err(format!("Unexpected column in case {index}").into());
    }
    Ok(())
}

pub(super) fn check(cases: &[Input], surface: Surface) -> Check {
    let mut lines = io::stdin().lines();
    let header = lines.next().ok_or("Missing Rattle header")??;
    for (i, (time, site)) in cases.iter().enumerate() {
        let i = u32::try_from(i)?;
        let instant = time.datetime();
        let midnight = instant.start_of_day()?;
        let inputs = [
            ("case", f64::from(i)),
            ("year", f64::from(instant.year())),
            ("month", f64::from(instant.month())),
            ("day", f64::from(instant.day())),
            ("hour", f64::from(instant.hour())),
            ("minute", f64::from(instant.minute())),
            ("second", f64::from(instant.second())),
            ("latitude", site.latitude()),
            ("longitude", site.longitude()),
        ];
        let sun = SolarPosition::compute_with_delta_t(time, DELTA_T, *site)?;
        let day = SolarDay::compute_with_delta_t(time, DELTA_T, *site)?;
        let seconds = |event: &jiff::ZonedDateTime| event.duration_since(&midnight).as_secs_f64();
        let events = [
            ("surface_incidence", sun.surface_incidence(surface)),
            ("sunrise_s", seconds(&day.sunrise.ok_or("Missing sunrise")?)),
            ("transit_s", seconds(&day.transit)),
            ("sunset_s", seconds(&day.sunset.ok_or("Missing sunset")?)),
            (
                "sunrise_hour_angle",
                day.sunrise_hour_angle.ok_or("Missing sunrise angle")?,
            ),
            (
                "sunset_hour_angle",
                day.sunset_hour_angle.ok_or("Missing sunset angle")?,
            ),
            ("sun_transit_altitude", day.sun_transit_altitude),
        ];
        let row = lines.next().ok_or("Missing Rattle case")??;
        compare(
            i,
            &header,
            &row,
            inputs.into_iter().chain(coordinates(&sun)).chain(events),
        )?;
    }
    if lines.next().transpose()?.is_some() {
        Err("Unexpected Rattle case".into())
    } else {
        writeln!(
            io::stdout(),
            "Checked {} Rattle cases against Rust.",
            cases.len()
        )?;
        Ok(())
    }
}
