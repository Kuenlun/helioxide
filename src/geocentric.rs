// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Sun geocentric longitude (`Θ`) and latitude (`β`). Section 3.3.

use crate::helper::limit_degrees;
use crate::{apparent, equatorial, heliocentric, julian, nutation, obliquity};

// Sections 3.2 to 3.10 depend only on ephemeris time. The daily solver
// needs just the last two fields of the position calculation.
pub(crate) struct Ephemeris {
    pub(crate) longitude: f64,
    pub(crate) latitude: f64,
    pub(crate) radius: f64,
    pub(crate) nutation_longitude: f64,
    pub(crate) nutation_obliquity: f64,
    pub(crate) mean_obliquity: f64,
    pub(crate) true_obliquity: f64,
    pub(crate) aberration: f64,
    pub(crate) apparent_longitude: f64,
    pub(crate) right_ascension: f64,
    pub(crate) declination: f64,
}

impl Ephemeris {
    #[inline]
    pub(crate) fn at(century: f64) -> Self {
        let millennium = julian::julian_ephemeris_millennium(century);
        let longitude = heliocentric::earth_heliocentric_longitude(millennium);
        let latitude = heliocentric::earth_heliocentric_latitude(millennium);
        let radius = heliocentric::earth_radius_vector(millennium);
        let (nutation_longitude, nutation_obliquity) =
            nutation::nutation_in_longitude_and_obliquity(century);
        let mean_obliquity = obliquity::mean_obliquity_of_ecliptic_arcseconds(millennium);
        let true_obliquity = obliquity::corrected_obliquity(mean_obliquity, nutation_obliquity);
        let aberration = apparent::aberration_correction(radius);
        let apparent_longitude = apparent::apparent_sun_longitude(
            geocentric_longitude(longitude),
            nutation_longitude,
            aberration,
        );
        let beta = geocentric_latitude(latitude);
        let right_ascension =
            equatorial::geocentric_right_ascension(apparent_longitude, beta, true_obliquity);
        let declination =
            equatorial::geocentric_declination(apparent_longitude, beta, true_obliquity);
        Self {
            longitude,
            latitude,
            radius,
            nutation_longitude,
            nutation_obliquity,
            mean_obliquity,
            true_obliquity,
            aberration,
            apparent_longitude,
            right_ascension,
            declination,
        }
    }
}

/// `Θ = L + 180°`, wrapped into `[0°, 360°)`. Equation 13.
#[inline]
#[must_use]
pub const fn geocentric_longitude(heliocentric_longitude: f64) -> f64 {
    limit_degrees(heliocentric_longitude + 180.0)
}

/// `β = -B`. Equation 14.
#[inline]
#[must_use]
pub const fn geocentric_latitude(heliocentric_latitude: f64) -> f64 {
    -heliocentric_latitude
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::{geocentric_latitude, geocentric_longitude};
    use crate::heliocentric::{earth_heliocentric_latitude, earth_heliocentric_longitude};
    use crate::test_fixtures::reference_jme;

    #[test]
    fn geocentric_longitude_matches_table_a5_1() {
        let l = earth_heliocentric_longitude(reference_jme());
        let theta = geocentric_longitude(l);
        assert!((theta - 204.018_261_691_7).abs() < 1e-6_f64);
    }

    #[test]
    fn geocentric_latitude_matches_table_a5_1() {
        let b = earth_heliocentric_latitude(reference_jme());
        let beta = geocentric_latitude(b);
        assert!((beta - 0.000_101_121_9).abs() < 1e-9_f64);
        assert!(beta > 0.0_f64);
    }

    #[test]
    fn geocentric_longitude_wraps_into_zero_360() {
        for &l in &[
            0.0_f64,
            90.0_f64,
            179.999_f64,
            180.0_f64,
            181.0_f64,
            359.999_f64,
            -45.0_f64,
            720.5_f64,
        ] {
            let theta = geocentric_longitude(l);
            assert!((0.0_f64..360.0_f64).contains(&theta));
        }
    }

    #[test]
    fn geocentric_longitude_offsets_input_by_180_modulo_360() {
        for &l in &[
            0.0_f64,
            30.0_f64,
            179.999_f64,
            180.0_f64,
            200.0_f64,
            350.0_f64,
        ] {
            let theta = geocentric_longitude(l);
            let residue = (theta - l - 180.0).rem_euclid(360.0);
            let distance_to_zero = residue.min(360.0 - residue);
            assert!(distance_to_zero < 1e-12_f64);
        }
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "These cases require exact preservation of stored values or exact boundary results."
    )]
    fn geocentric_latitude_negates_input() {
        for &b in &[-1.0_f64, -1e-6_f64, -0.0_f64, 0.0_f64, 1e-6_f64, 1.0_f64] {
            assert_eq!(geocentric_latitude(b), -b);
        }
    }
}
