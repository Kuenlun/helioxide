// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Equatorial horizontal parallax (`ξ`) and topocentric equatorial
//! coordinates (`α'`, `δ'`). Section 3.12.

/// `1 − f` of equation 34 (Earth flattening factor).
const EARTH_POLAR_RADIUS_FACTOR: f64 = 0.996_647_19;

/// Earth equatorial radius (metres) of equations 35 and 36.
const EARTH_EQUATORIAL_RADIUS_METRES: f64 = 6_378_140.0;

/// `8.794"`, the equatorial horizontal parallax at one AU. Equation 33.
const SOLAR_HORIZONTAL_PARALLAX_AT_UNIT_DISTANCE_ARCSECONDS: f64 = 8.794;

/// `ξ = 8.794" / (3600 · R)` (degrees). Equation 33.
#[inline]
#[must_use]
pub const fn equatorial_horizontal_parallax(earth_radius_vector: f64) -> f64 {
    SOLAR_HORIZONTAL_PARALLAX_AT_UNIT_DISTANCE_ARCSECONDS / (3600.0 * earth_radius_vector)
}

/// Topocentric `α'`, `δ'` and the shared `Δα`. Equations 34 to 39 share the
/// `(u, x, y)` reduction and the `cos δ − x·sin ξ·cos H` denominator, so a
/// single call evaluates the whole bundle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TopocentricEquatorialCoordinates {
    /// `α'` (degrees), equation 38.
    pub right_ascension: f64,
    /// `δ'` (degrees, in `[-90°, 90°]`), equation 39.
    pub declination: f64,
    /// `Δα` (degrees, signed), equation 37. Required by step 3.13.
    pub parallax_in_right_ascension: f64,
}

/// Run equations 34 to 39 together.
#[inline]
#[must_use]
pub fn topocentric_equatorial_coordinates(
    geocentric_right_ascension: f64,
    geocentric_declination: f64,
    observer_local_hour_angle: f64,
    equatorial_horizontal_parallax: f64,
    observer_latitude: f64,
    observer_elevation: f64,
) -> TopocentricEquatorialCoordinates {
    let phi_rad = observer_latitude.to_radians();
    let (sin_phi, cos_phi) = phi_rad.sin_cos();
    // Normalizing (cos φ, k sin φ) gives (cos u, sin u) directly
    // because tan u = k tan φ in equation 34.
    let polar = EARTH_POLAR_RADIUS_FACTOR * sin_phi;
    let norm = polar.mul_add(polar, cos_phi * cos_phi).sqrt();
    let (sin_u, cos_u) = (polar / norm, cos_phi / norm);
    let elevation_normalised = observer_elevation / EARTH_EQUATORIAL_RADIUS_METRES;
    let x = elevation_normalised.mul_add(cos_phi, cos_u);
    let y = elevation_normalised.mul_add(sin_phi, EARTH_POLAR_RADIUS_FACTOR * sin_u);

    let (sin_h, cos_h) = observer_local_hour_angle.to_radians().sin_cos();
    let (sin_delta, cos_delta) = geocentric_declination.to_radians().sin_cos();
    let sin_xi = equatorial_horizontal_parallax.to_radians().sin();
    let x_sin_xi = x * sin_xi;
    let radial = (-x_sin_xi).mul_add(cos_h, cos_delta);
    let east = -x_sin_xi * sin_h;
    let delta_alpha = east.atan2(radial).to_degrees();

    // The projected length keeps equation 39 in the declination quadrant
    // even when the radial component vanishes or changes sign.
    let north = (-y).mul_add(sin_xi, sin_delta);
    let delta_prime = north.atan2(radial.hypot(east)).to_degrees();

    TopocentricEquatorialCoordinates {
        right_ascension: geocentric_right_ascension + delta_alpha,
        declination: delta_prime,
        parallax_in_right_ascension: delta_alpha,
    }
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::{
        EARTH_EQUATORIAL_RADIUS_METRES, SOLAR_HORIZONTAL_PARALLAX_AT_UNIT_DISTANCE_ARCSECONDS,
        equatorial_horizontal_parallax, topocentric_equatorial_coordinates,
    };
    use crate::test_fixtures::{
        GEOCENTRIC_RIGHT_ASCENSION, LOCAL_HOUR_ANGLE, REFERENCE_ELEVATION_METRES,
        REFERENCE_LATITUDE_DEGREES,
    };

    #[test]
    fn topocentric_coordinates_match_table_a5_1() {
        let coords = topocentric_equatorial_coordinates(
            GEOCENTRIC_RIGHT_ASCENSION,
            -9.314_34,
            LOCAL_HOUR_ANGLE,
            equatorial_horizontal_parallax(0.996_542_297_4),
            REFERENCE_LATITUDE_DEGREES,
            REFERENCE_ELEVATION_METRES,
        );
        assert!((coords.right_ascension - 202.227_04).abs() < 1e-4_f64);
        assert!((coords.declination - -9.316_179).abs() < 1e-4_f64);
    }

    #[test]
    fn declination_uses_the_length_of_the_equatorial_projection() {
        let parallax = equatorial_horizontal_parallax(1.0);
        for height in [2.0e11_f64, f64::MAX] {
            let angle = 20.0_f64;
            let hour = 5.0_f64;
            let result =
                topocentric_equatorial_coordinates(0.0, angle, hour, parallax, 0.0, height);
            // In the observer's meridian frame, parallax shifts only the radial component.
            let (vertical, horizontal) = angle.to_radians().sin_cos();
            let (sin_hour, cos_hour) = hour.to_radians().sin_cos();
            let shift =
                (1.0_f64 + height / EARTH_EQUATORIAL_RADIUS_METRES) * parallax.to_radians().sin();
            let radial = horizontal.mul_add(cos_hour, -shift);
            let expected = vertical
                .atan2(radial.hypot(horizontal * sin_hour))
                .to_degrees();
            assert!((result.declination - expected).abs() < 1e-12_f64);
        }
    }

    #[test]
    fn equatorial_horizontal_parallax_at_unit_distance() {
        let xi = equatorial_horizontal_parallax(1.0);
        let expected = SOLAR_HORIZONTAL_PARALLAX_AT_UNIT_DISTANCE_ARCSECONDS / 3_600.0_f64;
        assert!((xi - expected).abs() < f64::EPSILON);
    }

    #[test]
    fn equatorial_horizontal_parallax_inverse_in_r() {
        let xi_unit = equatorial_horizontal_parallax(1.0);
        for &r in &[0.5_f64, 0.95_f64, 1.05_f64, 2.0_f64, 10.0_f64] {
            let xi = equatorial_horizontal_parallax(r);
            assert!(xi.mul_add(r, -xi_unit).abs() < 1e-15_f64);
        }
    }

    #[test]
    fn corrections_vanish_at_zero_parallax() {
        for &(alpha, delta, h, phi, elevation) in &[
            (10.0_f64, -30.0_f64, 0.0_f64, 0.0_f64, 0.0_f64),
            (200.0_f64, 5.5_f64, 90.0_f64, 39.742_476_f64, 1_830.14_f64),
            (350.0_f64, -85.0_f64, -45.0_f64, -60.0_f64, 5_000.0_f64),
        ] {
            let coords = topocentric_equatorial_coordinates(alpha, delta, h, 0.0, phi, elevation);
            assert!(coords.parallax_in_right_ascension.abs() < 1e-15_f64);
            assert!((coords.right_ascension - alpha).abs() < 1e-13_f64);
            assert!((coords.declination - delta).abs() < 1e-13_f64);
        }
    }

    #[test]
    fn parallax_in_right_ascension_vanishes_at_meridian_transit() {
        let xi = equatorial_horizontal_parallax(1.0);
        for &(delta, phi, elevation) in &[
            (0.0_f64, 0.0_f64, 0.0_f64),
            (-9.314_34_f64, 39.742_476_f64, 1_830.14_f64),
            (45.0_f64, -45.0_f64, 0.0_f64),
            (-89.0_f64, 89.0_f64, 5_000.0_f64),
        ] {
            let c = topocentric_equatorial_coordinates(123.456, delta, 0.0, xi, phi, elevation);
            assert!(c.parallax_in_right_ascension.abs() < 1e-15_f64);
        }
    }

    #[test]
    fn parallax_in_right_ascension_is_odd_in_h() {
        let xi = equatorial_horizontal_parallax(0.996_542_297_4);
        for &(delta, h, phi, elevation) in &[
            (0.0_f64, 30.0_f64, 0.0_f64, 0.0_f64),
            (-9.314_34_f64, 11.105_900_f64, 39.742_476_f64, 1_830.14_f64),
            (45.0_f64, 60.0_f64, -45.0_f64, 500.0_f64),
            (-30.0_f64, 89.999_f64, 60.0_f64, 1_500.0_f64),
        ] {
            let plus = topocentric_equatorial_coordinates(100.0, delta, h, xi, phi, elevation);
            let minus = topocentric_equatorial_coordinates(100.0, delta, -h, xi, phi, elevation);
            let sum = plus.parallax_in_right_ascension + minus.parallax_in_right_ascension;
            assert!(sum.abs() < 1e-13_f64);
        }
    }

    #[test]
    fn topocentric_right_ascension_shifts_with_alpha() {
        let xi = equatorial_horizontal_parallax(1.0);
        let baseline =
            topocentric_equatorial_coordinates(100.0, 10.0, 30.0, xi, 39.742_476, 1830.14);
        for &kappa in &[-30.0_f64, -1e-3_f64, 1e-6_f64, 0.5_f64, 50.0_f64] {
            let shifted = topocentric_equatorial_coordinates(
                100.0 + kappa,
                10.0,
                30.0,
                xi,
                39.742_476,
                1830.14,
            );
            assert!((shifted.right_ascension - baseline.right_ascension - kappa).abs() < 1e-13_f64);
            assert!(
                (shifted.parallax_in_right_ascension - baseline.parallax_in_right_ascension).abs()
                    < 1e-15_f64,
            );
            assert!((shifted.declination - baseline.declination).abs() < 1e-15_f64);
        }
    }

    #[test]
    fn parallax_doubles_when_elevation_equals_earth_radius_at_equator() {
        let xi = equatorial_horizontal_parallax(1.0);
        let sea_level = topocentric_equatorial_coordinates(100.0, 0.0, 90.0, xi, 0.0, 0.0);
        let one_radius_up = topocentric_equatorial_coordinates(
            100.0,
            0.0,
            90.0,
            xi,
            0.0,
            EARTH_EQUATORIAL_RADIUS_METRES,
        );
        let ratio =
            one_radius_up.parallax_in_right_ascension / sea_level.parallax_in_right_ascension;
        assert!((ratio - 2.0).abs() < 1e-7_f64);
    }
}
