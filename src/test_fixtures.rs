// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Inputs and intermediate results from NREL table A5.1.

use crate::julian::{
    julian_day, julian_ephemeris_century, julian_ephemeris_day, julian_ephemeris_millennium,
};
use crate::{Observer, SpaDateTime};
use core::fmt::{self, Write};
use jiff::{ZonedDateTime, civil::date, tz::TimeZone};

pub(crate) fn utc(
    year: i16,
    month: i8,
    day: i8,
    hour: i8,
    minute: i8,
    second: i8,
) -> ZonedDateTime {
    date(year, month, day)
        .at(hour, minute, second, 0)
        .to_zoned_datetime(TimeZone::UTC)
        .unwrap()
}

pub(crate) const REFERENCE_DELTA_T_SECONDS: f64 = 67.0;
pub(crate) const REFERENCE_SURFACE_SLOPE_DEGREES: f64 = 30.0;
pub(crate) const REFERENCE_SURFACE_AZIMUTH_ROTATION_DEGREES: f64 = -10.0;
pub(crate) const REFERENCE_LATITUDE_DEGREES: f64 = 39.742_476;
pub(crate) const REFERENCE_LONGITUDE_DEGREES: f64 = -105.178_6;
pub(crate) const REFERENCE_ELEVATION_METRES: f64 = 1830.14;
pub(crate) const REFERENCE_PRESSURE_MILLIBARS: f64 = 820.0;
pub(crate) const REFERENCE_TEMPERATURE_CELSIUS: f64 = 11.0;

pub(crate) fn reference_datetime() -> SpaDateTime {
    SpaDateTime::new(utc(2003, 10, 17, 19, 30, 30))
}

pub(crate) fn reference_observer() -> Observer {
    Observer::try_new(
        REFERENCE_LATITUDE_DEGREES,
        REFERENCE_LONGITUDE_DEGREES,
        REFERENCE_ELEVATION_METRES,
        REFERENCE_PRESSURE_MILLIBARS,
        REFERENCE_TEMPERATURE_CELSIUS,
    )
    .unwrap()
}

// The printed JD loses enough digits to change the last decimals of L1.
pub(crate) fn reference_jd() -> f64 {
    julian_day(&reference_datetime())
}

pub(crate) fn reference_jce() -> f64 {
    julian_ephemeris_century(julian_ephemeris_day(
        reference_jd(),
        REFERENCE_DELTA_T_SECONDS,
    ))
}

pub(crate) fn reference_jme() -> f64 {
    julian_ephemeris_millennium(reference_jce())
}

pub(crate) const GEOCENTRIC_RIGHT_ASCENSION: f64 = 202.227_41;
pub(crate) const TRUE_OBLIQUITY: f64 = 23.440_465;
pub(crate) const LOCAL_HOUR_ANGLE: f64 = 11.105_900;
pub(crate) const TOPOCENTRIC_HOUR_ANGLE: f64 = 11.106_29;
pub(crate) const TOPOCENTRIC_DECLINATION: f64 = -9.316_179;
pub(crate) const ZENITH: f64 = 50.111_62;
pub(crate) const AZIMUTH: f64 = 194.340_24;

#[track_caller]
pub(crate) fn assert_same_bits(actual: f64, expected: f64) {
    assert!(
        expected.is_finite(),
        "non-finite reference value {expected:?}"
    );
    assert_eq!(
        actual.to_bits(),
        expected.to_bits(),
        "{actual:?} != {expected:?}"
    );
}

pub(crate) fn assert_display_errors(value: &impl fmt::Display) {
    struct Budget(usize);

    impl Write for Budget {
        fn write_str(&mut self, s: &str) -> fmt::Result {
            self.0 = self.0.checked_sub(s.len()).ok_or(fmt::Error)?;
            Ok(())
        }
    }

    let total = value.to_string().len();
    for remaining in 0..total {
        assert!(write!(Budget(remaining), "{value}").is_err());
    }
    assert!(write!(Budget(total), "{value}").is_ok());
}
