// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Truncation and angle normalization.

pub(crate) const ARCSECONDS_PER_DEGREE: f64 = 3600.0;
pub(crate) const FULL_REVOLUTION_DEGREES: f64 = 360.0;

/// `INT` of the NREL SPA paper: truncate towards zero.
///
/// ```
/// use helioxide::helper::int;
/// assert_eq!(int(8.7), 8.0);
/// assert_eq!(int(-8.7), -8.0);
/// ```
#[inline]
#[must_use]
pub const fn int(x: f64) -> f64 {
    x.trunc()
}

/// Wrap a degree value into `[0°, 360°)`, per step 3.2.6.
#[inline]
#[must_use]
pub const fn limit_degrees(degrees: f64) -> f64 {
    // The integer multiple of 360 is exact in this range. Use the
    // general remainder for large arguments outside the SPA calendar.
    const EXACT_INTEGER_LIMIT: f64 = 1.0 / f64::EPSILON;
    let remainder = if degrees.abs() <= EXACT_INTEGER_LIMIT {
        let turns = (degrees * FULL_REVOLUTION_DEGREES.recip()).floor();
        degrees - turns * FULL_REVOLUTION_DEGREES
    } else {
        degrees % FULL_REVOLUTION_DEGREES
    };
    // Subtracting the previous turn can round a tiny negative input to 360°.
    if remainder >= FULL_REVOLUTION_DEGREES {
        0.0
    } else {
        positive_remainder(remainder, FULL_REVOLUTION_DEGREES)
    }
}

/// Wrap into `[0, period)` for a positive finite period, preserving non-finite inputs as NaN.
#[inline]
pub(crate) const fn wrap_positive_period(value: f64, period: f64) -> f64 {
    positive_remainder(value % period, period)
}

const fn positive_remainder(remainder: f64, period: f64) -> f64 {
    if remainder < 0.0 {
        let wrapped = remainder + period;
        // A tiny negative remainder can round up to the excluded endpoint.
        if wrapped >= period { 0.0 } else { wrapped }
    } else {
        remainder
    }
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::*;

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "These cases require exact preservation of stored values or exact boundary results."
    )]
    fn int_truncates_towards_zero() {
        assert_eq!(int(8.7), 8.0_f64);
        assert_eq!(int(8.2), 8.0_f64);
        assert_eq!(int(-8.7), -8.0_f64);
        assert_eq!(int(-8.2), -8.0_f64);
        assert_eq!(int(0.0), 0.0_f64);
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "These cases require exact preservation of stored values or exact boundary results."
    )]
    fn limit_degrees_inside_range_is_identity() {
        assert_eq!(limit_degrees(0.0), 0.0_f64);
        assert_eq!(limit_degrees(45.0), 45.0_f64);
        assert_eq!(limit_degrees(360.0), 0.0_f64);
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "These cases require exact preservation of stored values or exact boundary results."
    )]
    fn limit_degrees_wraps() {
        assert_eq!(limit_degrees(370.0), 10.0_f64);
        assert_eq!(limit_degrees(720.0), 0.0_f64);
        assert_eq!(limit_degrees(-30.0), 330.0_f64);
        assert_eq!(limit_degrees(-720.0), 0.0_f64);
        assert_eq!(limit_degrees(-721.0), 359.0_f64);
    }

    #[test]
    fn reducing_angles_preserves_both_sides_of_complete_turns() {
        for turns in [1.0_f64, 2.0_f64, 1_024.0_f64, 1e6_f64, 1e12_f64, 1e14_f64] {
            let full = turns * FULL_REVOLUTION_DEGREES;
            for x in [full.next_down(), full, full.next_up()] {
                for angle in [x, -x] {
                    let expected = wrap_positive_period(angle, FULL_REVOLUTION_DEGREES);
                    assert!((limit_degrees(angle) - expected).abs() < f64::EPSILON);
                }
            }
        }
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "Rounding at the excluded upper endpoint must produce exact zero."
    )]
    fn negative_roundoff_cannot_reach_the_excluded_full_revolution() {
        for angle in [-1e-16_f64, -f64::MIN_POSITIVE, -f64::from_bits(1)] {
            assert_eq!(limit_degrees(angle), 0.0_f64);
        }
        let below_full_revolution = 360.0_f64.next_down();
        assert_eq!(limit_degrees(below_full_revolution), below_full_revolution);
        for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(limit_degrees(invalid).is_nan());
        }
    }
}
