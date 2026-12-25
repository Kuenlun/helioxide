// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Time inputs for the SPA pipeline.

use core::{error::Error, fmt};

use jiff::{ZonedDateTime, civil::DateTime, tz::Offset};

/// IERS bound on `|DUT1| < 1 s` (leap seconds keep UT1 within this band).
const DUT1_LIMIT_SECONDS: f64 = 1.0;

/// Earliest UTC year covered by the SPA model.
pub const MIN_SPA_YEAR: i32 = -2000;
/// Latest UTC year covered by the SPA model.
pub const MAX_SPA_YEAR: i32 = 6000;
/// One day bounds the TT shift while retaining the polynomial estimates
/// throughout the SPA year range, including ancient dates.
pub const MAX_ABS_DELTA_T_SECONDS: f64 = SECONDS_PER_DAY;

pub(crate) const SECONDS_PER_DAY: f64 = 86_400.0;

/// Invalid time input or unrepresentable solar event.
#[derive(Debug, Clone, PartialEq)]
pub enum SpaTimeError {
    /// DUT1 is non-finite or outside the open interval (-1, 1) seconds.
    Dut1OutOfRange(f64),
    /// UTC year lies outside the SPA model's supported interval.
    YearOutOfRange(i32),
    /// Calendar label belongs to the skipped Gregorian reform dates.
    GregorianReformGap,
    /// Delta T is non-finite or exceeds one day in magnitude.
    DeltaTOutOfRange(f64),
    /// An event lies outside the bounded search interval or date range.
    EventOutOfRange,
}

impl fmt::Display for SpaTimeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Dut1OutOfRange(value) => write!(
                f,
                "DUT1 must lie in the open interval (-{DUT1_LIMIT_SECONDS}, {DUT1_LIMIT_SECONDS}) s, got {value}"
            ),
            Self::YearOutOfRange(year) => write!(
                f,
                "UTC year {year} must lie in [{MIN_SPA_YEAR}, {MAX_SPA_YEAR}]"
            ),
            Self::GregorianReformGap => f.write_str(
                "dates 1582-10-05 through 1582-10-14 do not exist in the SPA mixed calendar",
            ),
            Self::DeltaTOutOfRange(value) => write!(
                f,
                "delta T {value} s must be finite and lie in [-{MAX_ABS_DELTA_T_SECONDS}, {MAX_ABS_DELTA_T_SECONDS}]"
            ),
            Self::EventOutOfRange => {
                f.write_str("solar event is outside the representable date or search interval")
            }
        }
    }
}

impl Error for SpaTimeError {}

pub(crate) fn validate_spa_time(utc: DateTime, delta_t: f64) -> Result<(), SpaTimeError> {
    let year = i32::from(utc.year());
    if !(MIN_SPA_YEAR..=MAX_SPA_YEAR).contains(&year) {
        return Err(SpaTimeError::YearOutOfRange(year));
    }
    if crate::julian::is_gregorian_reform_gap(utc.date()) {
        return Err(SpaTimeError::GregorianReformGap);
    }
    if !(-MAX_ABS_DELTA_T_SECONDS..=MAX_ABS_DELTA_T_SECONDS).contains(&delta_t) {
        return Err(SpaTimeError::DeltaTOutOfRange(delta_t));
    }
    Ok(())
}

/// Instant tagged with `DUT1 = UT1 − UTC` (seconds).
///
/// Default DUT1 is `0`. Use [`Self::try_new`] to attach an IERS value.
/// Solar calculations validate the UTC year and ΔT before evaluating SPA.
#[derive(Debug, Clone, PartialEq)]
pub struct SpaDateTime {
    datetime: ZonedDateTime,
    dut1: f64,
}

impl SpaDateTime {
    /// Build with `dut1 = 0`.
    #[must_use]
    pub const fn new(datetime: ZonedDateTime) -> Self {
        Self {
            datetime,
            dut1: 0.0,
        }
    }

    /// # Errors
    /// [`SpaTimeError::Dut1OutOfRange`] if `dut1` is non-finite or `|dut1| >= 1`.
    pub fn try_new(datetime: ZonedDateTime, dut1: f64) -> Result<Self, SpaTimeError> {
        Self::new(datetime).try_with_dut1(dut1)
    }

    /// # Errors
    /// [`SpaTimeError::Dut1OutOfRange`] if `dut1` is non-finite or `|dut1| >= 1`.
    pub fn try_with_dut1(mut self, dut1: f64) -> Result<Self, SpaTimeError> {
        if !dut1.is_finite() || dut1.abs() >= DUT1_LIMIT_SECONDS {
            return Err(SpaTimeError::Dut1OutOfRange(dut1));
        }
        self.dut1 = dut1;
        Ok(self)
    }

    pub(crate) fn utc(&self) -> DateTime {
        if self.datetime.offset() == Offset::UTC {
            self.datetime.datetime()
        } else {
            Offset::UTC.to_datetime(self.datetime.timestamp())
        }
    }

    /// Civil instant and its time zone.
    #[must_use]
    pub const fn datetime(&self) -> &ZonedDateTime {
        &self.datetime
    }

    /// UT1 minus UTC, in seconds.
    #[must_use]
    pub const fn dut1(&self) -> f64 {
        self.dut1
    }

    /// Change the instant while retaining DUT1.
    #[must_use]
    pub const fn with_datetime(&self, datetime: ZonedDateTime) -> Self {
        Self {
            datetime,
            dut1: self.dut1,
        }
    }
}

impl From<ZonedDateTime> for SpaDateTime {
    fn from(datetime: ZonedDateTime) -> Self {
        Self::new(datetime)
    }
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::*;
    use crate::test_fixtures::utc;
    use jiff::{Timestamp, tz::TimeZone};

    fn dt() -> ZonedDateTime {
        utc(2026, 5, 9, 12, 9, 30)
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "These cases require exact preservation of stored values or exact boundary results."
    )]
    fn new_defaults_dut1_to_zero() {
        assert_eq!(SpaDateTime::new(dt()).dut1(), 0.0_f64);
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "These cases require exact preservation of stored values or exact boundary results."
    )]
    fn try_with_dut1_accepts_open_unit_interval() {
        for dut1 in [-0.999_f64, -0.5_f64, 0.0_f64, 0.5_f64, 0.999_f64] {
            let stored = SpaDateTime::new(dt()).try_with_dut1(dut1).unwrap().dut1();
            assert_eq!(stored, dut1);
        }
    }

    #[test]
    fn try_with_dut1_rejects_boundary_and_beyond() {
        for dut1 in [-1.5_f64, -1.0_f64, 1.0_f64, 1.5_f64] {
            let error = SpaDateTime::new(dt()).try_with_dut1(dut1).unwrap_err();
            assert_eq!(error, SpaTimeError::Dut1OutOfRange(dut1));
        }
    }

    #[test]
    fn try_with_dut1_rejects_non_finite() {
        for dut1 in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                SpaDateTime::new(dt()).try_with_dut1(dut1),
                Err(SpaTimeError::Dut1OutOfRange(_)),
            ));
        }
    }

    #[test]
    fn from_datetime_equals_new() {
        let via_into: SpaDateTime = dt().into();
        assert_eq!(SpaDateTime::new(dt()), via_into);
    }

    #[test]
    fn try_new_validates_like_try_with_dut1() {
        assert!(SpaDateTime::try_new(dt(), 0.5).is_ok());
        assert!(matches!(
            SpaDateTime::try_new(dt(), 1.0),
            Err(SpaTimeError::Dut1OutOfRange(_))
        ));
        assert!(matches!(
            SpaDateTime::try_new(dt(), f64::NAN),
            Err(SpaTimeError::Dut1OutOfRange(_))
        ));
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "These cases require exact preservation of stored values or exact boundary results."
    )]
    fn with_datetime_preserves_dut1_and_swaps_instant() {
        let original = SpaDateTime::try_new(dt(), 0.25).unwrap();
        let new_instant = utc(2030, 1, 2, 3, 4, 5);
        let retargeted = original.with_datetime(new_instant.clone());
        assert_eq!(retargeted.dut1(), 0.25_f64);
        assert_eq!(retargeted.datetime(), &new_instant);
    }

    #[test]
    fn solar_calculations_reject_unsupported_dates_and_non_finite_delta_t() {
        use crate::{Observer, SolarDay, SolarPosition};

        let observer = Observer::try_at_sea_level_isa(0.0, -179.0).unwrap();
        for invalid in [Timestamp::MIN, Timestamp::MAX] {
            let datetime = SpaDateTime::new(invalid.to_zoned_datetime(TimeZone::UTC));
            assert!(matches!(
                SolarPosition::compute(&datetime, observer),
                Err(SpaTimeError::YearOutOfRange(_))
            ));
            assert!(matches!(
                SolarDay::compute(&datetime, observer),
                Err(SpaTimeError::YearOutOfRange(_))
            ));
        }
        let datetime = SpaDateTime::new(dt());
        for delta_t in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -86_400.001_f64,
            86_400.001_f64,
        ] {
            assert!(matches!(
                SolarPosition::compute_with_delta_t(&datetime, delta_t, observer),
                Err(SpaTimeError::DeltaTOutOfRange(_))
            ));
            assert!(matches!(
                SolarDay::compute_with_delta_t(&datetime, delta_t, observer),
                Err(SpaTimeError::DeltaTOutOfRange(_))
            ));
        }
    }

    #[test]
    fn solar_position_supports_the_model_endpoints_and_polynomial_delta_t() {
        use crate::{Observer, SolarPosition};

        let observer = Observer::try_at_sea_level_isa(0.0, 0.0).unwrap();
        for year in [MIN_SPA_YEAR, MAX_SPA_YEAR] {
            let year = i16::try_from(year).unwrap();
            let datetime = SpaDateTime::new(utc(year, 1, 1, 12, 0, 0));
            assert!(
                SolarPosition::compute(&datetime, observer)
                    .unwrap()
                    .topocentric_zenith
                    .is_finite()
            );
            for delta_t in [-MAX_ABS_DELTA_T_SECONDS, MAX_ABS_DELTA_T_SECONDS] {
                assert!(
                    SolarPosition::compute_with_delta_t(&datetime, delta_t, observer)
                        .unwrap()
                        .topocentric_azimuth
                        .is_finite()
                );
            }
        }
    }

    #[test]
    fn time_errors_describe_the_invalid_quantity() {
        for (error, word) in [
            (SpaTimeError::Dut1OutOfRange(1.0), "DUT1"),
            (SpaTimeError::YearOutOfRange(6001), "year"),
            (SpaTimeError::GregorianReformGap, "1582-10-05"),
            (SpaTimeError::DeltaTOutOfRange(f64::NAN), "delta T"),
            (SpaTimeError::EventOutOfRange, "event"),
        ] {
            assert!(error.to_string().contains(word));
        }
    }
}
