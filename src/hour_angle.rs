// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Observer (`H`) and topocentric (`H'`) local hour angles. Sections 3.11 and 3.13.

use crate::helper::limit_degrees;

/// `H = ν + σ − α` (degrees, wrapped into `[0°, 360°)`), measured westward
/// from south. Equation 32. `σ` is positive east of Greenwich.
#[inline]
#[must_use]
pub const fn observer_local_hour_angle(
    apparent_sidereal_time: f64,
    observer_longitude: f64,
    geocentric_right_ascension: f64,
) -> f64 {
    limit_degrees(apparent_sidereal_time + observer_longitude - geocentric_right_ascension)
}

/// `H' = H − Δα` (degrees, signed, not wrapped). Equation 40.
///
/// Downstream uses (equations 41 and 45) read only `sin H'` and `cos H'`,
/// so excursions outside `[0°, 360°)` are absorbed by trig periodicity.
/// `|Δα| ≤ ξ` is arc-second order, so `H'` stays within a few arc seconds
/// of the wrapped `H`.
#[inline]
#[must_use]
pub const fn topocentric_local_hour_angle(
    observer_local_hour_angle: f64,
    parallax_in_right_ascension: f64,
) -> f64 {
    observer_local_hour_angle - parallax_in_right_ascension
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::{observer_local_hour_angle, topocentric_local_hour_angle};
    use crate::test_fixtures::{
        GEOCENTRIC_RIGHT_ASCENSION, LOCAL_HOUR_ANGLE, REFERENCE_LONGITUDE_DEGREES,
        TOPOCENTRIC_HOUR_ANGLE,
    };

    #[test]
    fn observer_local_hour_angle_matches_table_a5_1() {
        let h = observer_local_hour_angle(
            318.511_910,
            REFERENCE_LONGITUDE_DEGREES,
            GEOCENTRIC_RIGHT_ASCENSION,
        );
        assert!((h - LOCAL_HOUR_ANGLE).abs() < 1e-4_f64);
    }

    #[test]
    fn observer_local_hour_angle_treats_longitude_as_positive_east() {
        let (nu, alpha) = (100.0_f64, 50.0_f64);
        for &sigma in &[10.0_f64, 45.0_f64, 105.178_6_f64, 179.0_f64] {
            let east = observer_local_hour_angle(nu, sigma, alpha);
            let west = observer_local_hour_angle(nu, -sigma, alpha);
            let actual = (east - west).rem_euclid(360.0);
            let expected = (2.0 * sigma).rem_euclid(360.0);
            assert!((actual - expected).abs() < 1e-12_f64);
        }
    }

    #[test]
    fn observer_local_hour_angle_wraps_into_zero_360() {
        for &(nu, sigma, alpha) in &[
            (0.0_f64, -180.0_f64, 0.0_f64),
            (10.0_f64, -180.0_f64, 50.0_f64),
            (350.0_f64, 180.0_f64, 0.0_f64),
            (720.0_f64, 0.0_f64, -100.0_f64),
            (-100.0_f64, 0.0_f64, 0.0_f64),
        ] {
            let h = observer_local_hour_angle(nu, sigma, alpha);
            assert!((0.0_f64..360.0_f64).contains(&h));
        }
    }

    #[test]
    fn observer_local_hour_angle_is_linear_in_each_input() {
        let baseline = observer_local_hour_angle(200.0, 50.0, 100.0);
        for &d in &[-1.0_f64, -1e-3_f64, 1e-6_f64, 0.5_f64] {
            assert!(
                (observer_local_hour_angle(200.0 + d, 50.0, 100.0) - baseline - d).abs()
                    < 1e-13_f64
            );
            assert!(
                (observer_local_hour_angle(200.0, 50.0 + d, 100.0) - baseline - d).abs()
                    < 1e-13_f64
            );
            assert!(
                (observer_local_hour_angle(200.0, 50.0, 100.0 + d) - baseline + d).abs()
                    < 1e-13_f64
            );
        }
    }

    #[test]
    fn topocentric_local_hour_angle_matches_table_a5_1() {
        let delta_alpha = 202.227_04_f64 - GEOCENTRIC_RIGHT_ASCENSION;
        let h_prime = topocentric_local_hour_angle(LOCAL_HOUR_ANGLE, delta_alpha);
        assert!((h_prime - TOPOCENTRIC_HOUR_ANGLE).abs() < 1e-4_f64);
    }

    #[test]
    fn topocentric_local_hour_angle_is_linear() {
        let baseline = topocentric_local_hour_angle(100.0, 1e-3);
        for &d in &[-1.0_f64, -1e-4_f64, 1e-6_f64, 0.5_f64] {
            assert!(
                (topocentric_local_hour_angle(100.0 + d, 1e-3) - baseline - d).abs() < 1e-13_f64
            );
            assert!(
                (topocentric_local_hour_angle(100.0, 1e-3 + d) - baseline + d).abs() < 1e-13_f64
            );
        }
    }

    #[test]
    fn topocentric_local_hour_angle_does_not_wrap() {
        for &(h, da, expected) in &[
            (1e-4_f64, 1.0_f64, 1e-4_f64 - 1.0_f64),
            (359.9_f64, -1.0_f64, 360.9_f64),
        ] {
            assert!((topocentric_local_hour_angle(h, da) - expected).abs() < 1e-13_f64);
        }
    }
}
