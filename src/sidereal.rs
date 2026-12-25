// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Mean (`ν₀`) and apparent (`ν`) sidereal time at Greenwich. Section 3.8.

use crate::helper::{FULL_REVOLUTION_DEGREES, limit_degrees};
use crate::julian::{DAYS_PER_CENTURY, J2000};

use crate::wide::Wide;

const SIDEREAL_ORIGIN: f64 = 280.460_618_37;
const SIDEREAL_DRIFT: f64 = 0.985_647_366_29;
const SIDEREAL_QUADRATIC: f64 = 0.000_387_933;
const SIDEREAL_CUBIC_DIVISOR: f64 = 38_710_000.0;
const SIDEREAL_CUBIC: f64 = -1.0 / SIDEREAL_CUBIC_DIVISOR;

/// `ν₀` (degrees), wrapped into `[0°, 360°)`. Equation 28.
#[must_use]
pub fn mean_sidereal_time(julian_day: f64) -> f64 {
    sidereal_rotation(julian_day - J2000, julian_day.fract())
}

pub(crate) fn sidereal_rotation(days_since_j2000: f64, phase: f64) -> f64 {
    let jc = days_since_j2000 / DAYS_PER_CENTURY;

    // `JC² · (C - D · JC)` fuses the two coupled JC corrections.
    let jc_polynomial = (jc * jc).mul_add(
        SIDEREAL_CUBIC.mul_add(jc, SIDEREAL_QUADRATIC),
        SIDEREAL_ORIGIN,
    );
    // Drop whole turns modulo 360. The fast rotation keeps the UT1 precision
    // that would be lost in a Julian day of several million days.
    let rotation = FULL_REVOLUTION_DEGREES.mul_add(phase, jc_polynomial);
    let nu0 = SIDEREAL_DRIFT.mul_add(days_since_j2000, rotation);

    limit_degrees(nu0)
}

// Keep equation 28 at the sample instant, including the curvature that
// ordinary event searches approximate by the midnight derivative.
pub(crate) fn precise_rotation(days: f64, phase: Wide) -> Wide {
    const SCALE: f64 = 1.0e11;
    let date = Wide::of(days).plus(phase);
    let century = date.over(DAYS_PER_CENTURY);
    let correction =
        Wide::decimal(SIDEREAL_QUADRATIC, SCALE).plus(century.over(-SIDEREAL_CUBIC_DIVISOR));
    Wide::decimal(SIDEREAL_ORIGIN, SCALE)
        .plus(Wide::decimal(SIDEREAL_DRIFT, SCALE).times(date))
        .plus(phase.scale(FULL_REVOLUTION_DEGREES))
        .plus(century.times(century).times(correction))
}

/// Differentiate equation 28 at the day boundary. The rounded rate in
/// equation A7 can move a transit into the next millisecond.
pub(crate) fn sidereal_rate(jc: f64) -> f64 {
    let slope = (3.0_f64 * SIDEREAL_CUBIC).mul_add(jc, 2.0_f64 * SIDEREAL_QUADRATIC);
    (jc / DAYS_PER_CENTURY).mul_add(slope, FULL_REVOLUTION_DEGREES + SIDEREAL_DRIFT)
}

/// `ν = ν₀ + Δψ · cos(ε)` (degrees, signed, not wrapped). Equation 29.
#[inline]
#[must_use]
pub fn apparent_sidereal_time(mean_sidereal_time: f64, delta_psi: f64, epsilon: f64) -> f64 {
    delta_psi.mul_add(epsilon.to_radians().cos(), mean_sidereal_time)
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::{apparent_sidereal_time, mean_sidereal_time};
    use crate::helper::limit_degrees;
    use crate::nutation::nutation_in_longitude_and_obliquity;
    use crate::obliquity::true_obliquity_of_ecliptic;
    use crate::test_fixtures::{reference_jce, reference_jd, reference_jme};

    // ν₀ and ν are not printed in Table A5.1; the expected values below are
    // the NREL reference implementation's output for the same instant
    // (ν is also derivable from the table as H − σ + α).
    #[test]
    fn mean_sidereal_time_matches_reference_implementation() {
        let nu0 = mean_sidereal_time(reference_jd());
        assert!((nu0 - 318.515_578).abs() < 1e-4_f64);
    }

    #[test]
    fn apparent_sidereal_time_matches_reference_implementation() {
        let (delta_psi, delta_epsilon) = nutation_in_longitude_and_obliquity(reference_jce());
        let epsilon = true_obliquity_of_ecliptic(reference_jme(), delta_epsilon);
        let nu = apparent_sidereal_time(mean_sidereal_time(reference_jd()), delta_psi, epsilon);
        assert!((nu - 318.511_910).abs() < 1e-4_f64);
    }

    #[test]
    fn mean_sidereal_time_at_j2000_collapses_to_constant() {
        let nu0 = mean_sidereal_time(2_451_545.0);
        assert!((nu0 - 280.460_618_37).abs() < 1e-12_f64);
    }

    #[test]
    fn mean_sidereal_time_diurnal_rate() {
        let shift = mean_sidereal_time(2_451_546.0) - mean_sidereal_time(2_451_545.0);
        assert!((shift - 0.985_647_366_29).abs() < 1e-9_f64);
    }

    #[test]
    fn mean_sidereal_time_higher_order_terms_at_jc_100() {
        let jc = 100.0_f64;
        let jd = jc.mul_add(36_525.0, 2_451_545.0);
        let full = mean_sidereal_time(jd);
        let linear_only =
            limit_degrees(360.985_647_366_29_f64.mul_add(jd - 2_451_545.0, 280.460_618_37));
        let higher_order = limit_degrees(full - linear_only);
        assert!((higher_order - 3.853_496_881_94).abs() < 5e-6_f64);
    }

    #[test]
    fn mean_sidereal_time_wraps_into_zero_360() {
        for &jd in &[
            -1_000_000.0_f64,
            0.0_f64,
            2_451_545.0_f64,
            2_452_930.312_847_f64,
            5_000_000.0_f64,
        ] {
            let nu0 = mean_sidereal_time(jd);
            assert!((0.0_f64..360.0_f64).contains(&nu0));
        }
    }

    #[test]
    fn apparent_sidereal_time_shifts_linearly_with_delta_psi() {
        let nu0 = 100.0_f64;
        let epsilon = 23.440_465_f64;
        let cos_eps = epsilon.to_radians().cos();
        let baseline = apparent_sidereal_time(nu0, 0.0, epsilon);
        for &dp in &[-1e-2_f64, -1e-4_f64, 1e-6_f64, 5e-3_f64] {
            let shifted = apparent_sidereal_time(nu0, dp, epsilon);
            assert!(dp.mul_add(-cos_eps, shifted - baseline).abs() < 1e-13_f64);
        }
    }

    #[test]
    fn apparent_sidereal_time_correction_vanishes_at_quarter_turn_obliquity() {
        for &dp in &[-1.0_f64, 0.0_f64, 1.0_f64] {
            let nu = apparent_sidereal_time(217.5, dp, 90.0);
            assert!((nu - 217.5).abs() < 1e-13_f64);
        }
    }
}
