// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Julian Day and derived time scales. Section 3.1 plus appendix A.3.

use jiff::{
    SignedDuration, ZonedDateTime,
    civil::{Date, DateTime, Time},
    tz::{Offset, TimeZone},
};

use crate::SpaDateTime;
use crate::helper::int;
use crate::time::SECONDS_PER_DAY;

const LAST_JULIAN_DATE: (i16, i8, i8) = (1582, 10, 4);
const FIRST_GREGORIAN_DATE: (i16, i8, i8) = (1582, 10, 15);
pub(crate) const J2000: f64 = 2_451_545.0;
pub(crate) const DAYS_PER_CENTURY: f64 = 36_525.0;
const NANOS_PER_SECOND: f64 = 1_000_000_000.0;
pub(crate) const NANOS_PER_DAY: f64 = SECONDS_PER_DAY * NANOS_PER_SECOND;

/// A full Gregorian year leaves several months between its start and the reform,
/// so adjacent-day event and timezone shifts use Jiff's calendar directly.
pub(crate) const fn is_fully_gregorian_year(year: i16) -> bool {
    year > FIRST_GREGORIAN_DATE.0
}

pub(crate) fn is_gregorian_reform_gap(date: Date) -> bool {
    let fields = (date.year(), date.month(), date.day());
    fields > LAST_JULIAN_DATE && fields < FIRST_GREGORIAN_DATE
}

/// `Z = INT(JD + 0.5)` at the first Gregorian-calendar day (1582-10-15).
const GREGORIAN_REFORM_Z: f64 = 2_299_161.0;

/// Julian Day from `datetime`, with `UT = UTC + DUT1`. Equation 4.
///
/// Uses Julian calendar labels through 1582-10-04 and Gregorian labels
/// from 1582-10-15. Returns NaN for the skipped dates between them.
#[must_use]
pub fn julian_day(datetime: &SpaDateTime) -> f64 {
    julian_day_utc(datetime.utc(), datetime.dut1())
}

fn julian_day_utc(dt: DateTime, dut1: f64) -> f64 {
    julian_parts(dt, dut1).day()
}

/// Elapsed whole days and year length on the mixed SPA calendar.
pub(crate) fn year_days(date: Date) -> (f64, f64) {
    let midnight = |day: Date| julian_day_utc(day.at(0, 0, 0, 0), 0.0);
    let start = midnight(date.first_of_year());
    (
        midnight(date) - start,
        midnight(date.last_of_year()) - start + 1.0_f64,
    )
}

/// A binary64 Julian day can lose about 20 microseconds near J2000. Keep
/// fractions separate until the integral days have been reduced to the epoch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct JulianDate {
    pub(crate) noon: f64,
    pub(crate) phase: f64,
}

impl JulianDate {
    pub(crate) const fn day(self) -> f64 {
        self.noon + self.phase
    }

    pub(crate) const fn add_seconds(self, seconds: f64) -> Self {
        Self {
            phase: self.phase + seconds / SECONDS_PER_DAY,
            ..self
        }
    }

    pub(crate) const fn days_since_j2000(self, offset_days: f64) -> f64 {
        (self.noon - J2000) + (self.phase + offset_days)
    }

    pub(crate) const fn century_at(self, offset_days: f64) -> f64 {
        self.days_since_j2000(offset_days) / DAYS_PER_CENTURY
    }
}

pub(crate) fn day_fraction(dt: DateTime) -> f64 {
    dt.time().duration_since(Time::MIN).as_secs_f64() / SECONDS_PER_DAY
}

pub(crate) fn julian_parts(dt: DateTime, correction_seconds: f64) -> JulianDate {
    if is_gregorian_reform_gap(dt.date()) {
        return JulianDate {
            noon: f64::NAN,
            phase: f64::NAN,
        };
    }

    // January and February count as months 13 and 14 of the previous year.
    let (year, month) = if dt.month() < 3 {
        (
            f64::from(dt.year()) - 1.0_f64,
            f64::from(dt.month()) + 12.0_f64,
        )
    } else {
        (f64::from(dt.year()), f64::from(dt.month()))
    };

    let mut noon = (365.25 * (year + 4716.0)).floor()
        + int(30.6001 * (month + 1.0))
        + (f64::from(dt.day()) - 1_524.0_f64);
    if (dt.year(), dt.month(), dt.day()) >= FIRST_GREGORIAN_DATE {
        let a = int(year / 100.0);
        noon += 2.0_f64 - a + int(a / 4.0);
    }
    JulianDate {
        noon,
        phase: day_fraction(dt) - 0.5_f64,
    }
    .add_seconds(correction_seconds)
}

/// Calendar date corresponding to `julian_day` (UT), projected onto `tz`.
///
/// Returns [`None`] when the date or its rounded time is outside Jiff's
/// representable range, or is valid only in the Julian calendar (for example
/// `-1000-02-29`, Table A4.1).
///
/// Equations A15 to A23.
#[must_use]
pub fn calendar_date_from_julian_day(julian_day: f64, tz: &TimeZone) -> Option<ZonedDateTime> {
    if !julian_day.is_finite() {
        return None;
    }
    let jd_plus_half = julian_day + 0.5_f64;
    let day = jd_plus_half.floor();
    let seconds = ((jd_plus_half - day) * SECONDS_PER_DAY).round();
    let naive = calendar_datetime(day, seconds * NANOS_PER_SECOND)?;
    project_calendar_datetime(naive, tz)
}

#[expect(
    clippy::many_single_char_names,
    clippy::cast_possible_truncation,
    clippy::as_conversions,
    reason = "The SPA equations round or truncate floating-point calendar components before validation."
)]
pub(crate) fn calendar_datetime(day_number: f64, nanos_since_midnight: f64) -> Option<DateTime> {
    // Advance the astronomical day before decoding its calendar label.
    // Jiff's next Gregorian date can skip a Julian leap day or enter the reform gap.
    let z = day_number + (nanos_since_midnight / NANOS_PER_DAY).floor();
    let nanos_into_day = nanos_since_midnight.rem_euclid(NANOS_PER_DAY) as i64;

    let a = if z < GREGORIAN_REFORM_Z {
        z
    } else {
        let b = int((z - 1_867_216.25) / 36_524.25);
        z + 1.0_f64 + b - int(b / 4.0)
    };

    let c = a + 1_524.0_f64;
    let d = ((c - 122.1) / 365.25).floor();
    let g = (365.25 * d).floor();
    let i = int((c - g) / 30.6001);
    let day_decimal = c - g - int(30.6001 * i);

    let month = if i < 14.0_f64 {
        i - 1.0_f64
    } else {
        i - 13.0_f64
    };
    let year = if month > 2.0_f64 {
        d - 4_716.0_f64
    } else {
        d - 4_715.0_f64
    };
    let date = Date::new(year as i16, month as i8, day_decimal as i8).ok()?;
    date.to_datetime(Time::MIN)
        .checked_add(SignedDuration::from_nanos(nanos_into_day))
        .ok()
}

pub(crate) fn project_calendar_datetime(naive: DateTime, tz: &TimeZone) -> Option<ZonedDateTime> {
    let local = Offset::UTC
        .to_timestamp(naive)
        .ok()?
        .to_zoned_datetime(tz.clone());
    if is_fully_gregorian_year(naive.year()) {
        return Some(local);
    }
    // A zone shift can cross a missing mixed-calendar day. Compare the
    // labels' Julian days, allowing subsecond rounding but no whole-day mismatch.
    let utc_jd = julian_day_utc(naive, 0.0);
    let local_jd = julian_day_utc(local.datetime(), 0.0);
    let expected_shift = f64::from(local.offset().seconds()) / SECONDS_PER_DAY;
    if ((local_jd - utc_jd) - expected_shift).abs() < 0.5_f64 {
        Some(local)
    } else {
        None
    }
}

/// `JDE = JD + ΔT / 86_400`. Equation 5.
#[must_use]
pub const fn julian_ephemeris_day(julian_day: f64, delta_t: f64) -> f64 {
    julian_day + delta_t / SECONDS_PER_DAY
}

/// `JC = (JD − 2_451_545) / 36_525`. Equation 6.
#[must_use]
pub const fn julian_century(julian_day: f64) -> f64 {
    (julian_day - J2000) / DAYS_PER_CENTURY
}

/// `JCE = (JDE − 2_451_545) / 36_525`. Equation 7.
#[must_use]
pub const fn julian_ephemeris_century(julian_ephemeris_day: f64) -> f64 {
    julian_century(julian_ephemeris_day)
}

/// `JME = JCE / 10`. Equation 8.
#[must_use]
pub const fn julian_ephemeris_millennium(julian_ephemeris_century: f64) -> f64 {
    julian_ephemeris_century / 10.0
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::*;
    use crate::test_fixtures::utc;
    use jiff::{Timestamp, civil::date};

    #[test]
    fn calendar_date_rejects_unrepresentable_dates_and_rounded_times() {
        for jd in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::MAX,
            f64::MIN,
        ] {
            assert!(calendar_date_from_julian_day(jd, &TimeZone::UTC).is_none());
        }
        let last_instant = SpaDateTime::new(
            (Timestamp::MAX - SignedDuration::from_millis(250)).to_zoned_datetime(TimeZone::UTC),
        );
        let jd = julian_day(&last_instant);
        assert!(calendar_date_from_julian_day(jd, &TimeZone::UTC).is_none());
    }

    /// Table A4.1: `(year, month, day, hour, minute, second, expected_jd)`.
    const TABLE_A4_1: [(i16, i8, i8, i8, i8, i8, f64); 15] = [
        (2000, 1, 1, 12, 0, 0, 2_451_545.0),
        (1999, 1, 1, 0, 0, 0, 2_451_179.5),
        (1987, 1, 27, 0, 0, 0, 2_446_822.5),
        (1987, 6, 19, 12, 0, 0, 2_446_966.0),
        (1988, 1, 27, 0, 0, 0, 2_447_187.5),
        (1988, 6, 19, 12, 0, 0, 2_447_332.0),
        (1900, 1, 1, 0, 0, 0, 2_415_020.5),
        (1600, 1, 1, 0, 0, 0, 2_305_447.5),
        (1600, 12, 31, 0, 0, 0, 2_305_812.5),
        (837, 4, 10, 7, 12, 0, 2_026_871.8),
        (-123, 12, 31, 0, 0, 0, 1_676_496.5),
        (-122, 1, 1, 0, 0, 0, 1_676_497.5),
        (-1000, 7, 12, 12, 0, 0, 1_356_001.0),
        // -1000-02-29 (JD 1_355_866.5) is exercised separately: Jiff's
        // proleptic Gregorian does not recognise it as a leap day.
        (-1001, 8, 17, 21, 36, 0, 1_355_671.4),
        (-4712, 1, 1, 12, 0, 0, 0.0),
    ];

    const LOCAL_TIME_CASES: [(i16, i8, i8, i8, i8, i8); 2] =
        [(2026, 3, 15, 23, 41, 0), (2026, 3, 30, 23, 41, 0)];

    #[test]
    fn julian_day_matches_table_a4_1() {
        for &(y, m, d, h, min, s, expected) in &TABLE_A4_1 {
            let dt = utc(y, m, d, h, min, s);
            let jd = julian_day(&SpaDateTime::new(dt.clone()));
            assert!(
                (jd - expected).abs() < f64::EPSILON,
                "JD for {dt}: got {jd}"
            );
        }
    }

    #[test]
    fn calendar_date_round_trip_matches_table_a4_1() {
        for &(y, m, d, h, min, s, expected_jd) in &TABLE_A4_1 {
            let dt = utc(y, m, d, h, min, s);
            let recovered = calendar_date_from_julian_day(expected_jd, &TimeZone::UTC).unwrap();
            assert_eq!(recovered, dt, "JD {expected_jd}");
        }
    }

    #[test]
    fn julian_day_is_timezone_invariant() {
        let local_dts = LOCAL_TIME_CASES.map(|(y, m, d, h, min, s)| {
            date(y, m, d)
                .at(h, min, s, 0)
                .in_tz("Europe/Madrid")
                .unwrap()
        });
        let [before, after] = &local_dts;
        assert_ne!(before.offset(), after.offset());
        for local in local_dts {
            let utc = local.with_time_zone(TimeZone::UTC);
            let local_jd = julian_day(&SpaDateTime::new(local));
            let utc_jd = julian_day(&SpaDateTime::new(utc));
            assert!((local_jd - utc_jd).abs() < f64::EPSILON);
        }
    }

    #[test]
    fn calendar_date_preserves_local_time_across_offsets() {
        for &(y, m, d, h, min, s) in &LOCAL_TIME_CASES {
            let local = date(y, m, d)
                .at(h, min, s, 0)
                .in_tz("Europe/Madrid")
                .unwrap();
            let jd = julian_day(&SpaDateTime::new(local.clone()));
            let recovered =
                calendar_date_from_julian_day(jd, &TimeZone::get("Europe/Madrid").unwrap())
                    .unwrap();
            assert_eq!(recovered, local);
        }
    }

    #[test]
    fn calendar_date_picks_julian_or_gregorian_branch_at_2299161() {
        let last_julian = calendar_date_from_julian_day(2_299_159.5, &TimeZone::UTC).unwrap();
        assert_eq!(last_julian, utc(1582, 10, 4, 0, 0, 0));
        let first_gregorian = calendar_date_from_julian_day(2_299_160.5, &TimeZone::UTC).unwrap();
        assert_eq!(first_gregorian, utc(1582, 10, 15, 0, 0, 0));
    }

    #[test]
    fn calendar_date_handles_full_day_rounding_with_year_boundary_carry() {
        let recovered = calendar_date_from_julian_day(2_451_179.499_995, &TimeZone::UTC).unwrap();
        assert_eq!(recovered, utc(1999, 1, 1, 0, 0, 0));
    }

    #[test]
    fn calendar_date_returns_none_for_julian_leap_day() {
        assert!(calendar_date_from_julian_day(1_355_866.5, &TimeZone::UTC).is_none());
    }

    #[test]
    fn julian_day_includes_dut1_correction() {
        let dt = utc(2003, 10, 17, 19, 30, 30);
        let jd_zero = julian_day(&SpaDateTime::new(dt.clone()));
        for &dut1 in &[-0.5_f64, 0.5_f64] {
            let with_dut1 = SpaDateTime::new(dt.clone()).try_with_dut1(dut1).unwrap();
            let shift = julian_day(&with_dut1) - jd_zero;
            assert!((shift - dut1 / 86_400.0).abs() < 1e-9_f64);
        }
    }

    #[test]
    fn julian_day_preserves_subsecond_precision() {
        let base = utc(2003, 10, 17, 19, 30, 30);
        let with_nanos = &base + SignedDuration::from_millis(250);
        let shift = julian_day(&SpaDateTime::new(with_nanos)) - julian_day(&SpaDateTime::new(base));
        assert!((shift - 0.25 / 86_400.0).abs() < 1e-9_f64);
    }

    #[test]
    fn julian_derived_quantities_pin_spa_constants() {
        assert!(julian_century(2_451_545.0).abs() < f64::EPSILON);
        assert!((julian_century(2_451_545.0 + 36_525.0) - 1.0).abs() < f64::EPSILON);

        let jd = 2_452_930.312_847_f64;
        assert!((julian_ephemeris_day(jd, 86_400.0) - jd - 1.0).abs() < f64::EPSILON);

        let jde = julian_ephemeris_day(jd, 0.0);
        let jc = julian_century(jd);
        let jce = julian_ephemeris_century(jde);
        assert!((jc - jce).abs() < f64::EPSILON);

        let jme = julian_ephemeris_millennium(jce);
        assert!((jme * 10.0 - jce).abs() < f64::EPSILON);
    }

    #[test]
    fn last_julian_day_does_not_change_calendar_at_noon() {
        for hour in [0, 12, 13, 23] {
            let datetime = utc(1582, 10, 4, hour, 0, 0);
            let jd = julian_day(&SpaDateTime::new(datetime.clone()));
            assert!((jd - (2_299_159.5 + f64::from(hour) / 24.0)).abs() < 1e-9_f64);
            assert_eq!(
                calendar_date_from_julian_day(jd, &TimeZone::UTC)
                    .unwrap()
                    .datetime(),
                datetime.datetime()
            );
        }
    }

    #[test]
    fn rounding_carries_in_the_mixed_calendar_before_civil_conversion() {
        let date = calendar_date_from_julian_day(2_299_160.499_999, &TimeZone::UTC).unwrap();
        assert_eq!(date.datetime(), utc(1582, 10, 15, 0, 0, 0).datetime());
        assert!(calendar_date_from_julian_day(1_355_866.499_999, &TimeZone::UTC).is_none());
    }

    #[test]
    fn inverse_rejects_dates_beyond_jiff_timestamps() {
        let jd = julian_day_utc(DateTime::MAX, 0.0);
        assert!(calendar_date_from_julian_day(jd, &TimeZone::UTC).is_none());
    }

    #[test]
    fn skipped_reform_dates_are_rejected_by_both_solar_pipelines() {
        use crate::{Observer, SolarDay, SolarPosition, SpaTimeError};

        let observer = Observer::try_at_sea_level_isa(0.0, 0.0).unwrap();
        for day in 5..=14 {
            let date = SpaDateTime::new(utc(1582, 10, day, 12, 0, 0));
            assert!(julian_day(&date).is_nan());
            assert_eq!(
                SolarPosition::compute(&date, observer),
                Err(SpaTimeError::GregorianReformGap)
            );
            assert_eq!(
                SolarDay::compute(&date, observer),
                Err(SpaTimeError::GregorianReformGap)
            );
        }
        for (month, day) in [(10, 4), (10, 15), (11, 1)] {
            let date = SpaDateTime::new(utc(1582, month, day, 12, 0, 0));
            assert!(SolarPosition::compute(&date, observer).is_ok());
        }
        assert!(
            SpaTimeError::GregorianReformGap
                .to_string()
                .contains("1582")
        );
    }

    #[test]
    fn negative_julian_days_preserve_dates_and_nonnegative_time_fractions() {
        for year in [-9998_i16, -8000_i16, -5000_i16] {
            let date = utc(year, 3, 1, 12, 34, 56);
            let jd = julian_day(&SpaDateTime::new(date.clone()));
            assert_eq!(
                calendar_date_from_julian_day(jd, &TimeZone::UTC)
                    .unwrap()
                    .datetime(),
                date.datetime()
            );
        }
    }

    #[test]
    fn calendar_projection_rejects_missing_local_calendar_labels() {
        for date in [utc(1582, 10, 4, 20, 0, 0), utc(-1000, 2, 28, 20, 0, 0)] {
            let jd = julian_day(&SpaDateTime::new(date.clone()));
            assert!(
                calendar_date_from_julian_day(jd, &TimeZone::get("Asia/Tokyo").unwrap()).is_none()
            );
        }
    }
}
