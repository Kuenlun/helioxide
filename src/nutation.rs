// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Nutation in longitude (`Δψ`) and obliquity (`Δε`). Section 3.4.
//!
//! Use Julian ephemeris centuries (`jce`) within the SPA calendar (years
//! −2000 to 6000). The periodic reduction assumes this range.

use crate::periodic::{LANES, Lanes, cosine_degrees, mul_add, multiply_add};
use crate::wide::Wide;
use tables::{TABLE_A4_3, X_POLYNOMIALS};

const UNITS_PER_DEGREE: f64 = 36_000_000.0;

/// One Table A4.3 row: `(Y, [a, b, c, d])` with the coefficients in
/// `0.0001`-arc-second units. `(a, b)` apply to `Δψ` (equation 20),
/// `(c, d)` to `Δε` (equation 21).
type NutationTerm = ([i8; 5], [f64; 4]);

/// `(Δψ, Δε)` in degrees. Equations 15 to 23.
#[must_use]
pub fn nutation_in_longitude_and_obliquity(jce: f64) -> (f64, f64) {
    (evaluate(&LONGITUDE, jce), evaluate(&OBLIQUITY, jce))
}

// Equations 15 to 19 specify the last coefficient as a reciprocal.
pub(crate) fn precise_nutation(time: Wide) -> (Wide, Wide) {
    const ANGLE_SCALE: f64 = 1.0e7;
    const WEIGHT_SCALE: f64 = 10.0;
    let angles = X_POLYNOMIALS.map(|[base, linear, quadratic, cubic]| {
        let divisor = (1.0_f64 / cubic).round();
        time.over(divisor)
            .plus(Wide::decimal(quadratic, ANGLE_SCALE))
            .times(time)
            .plus(Wide::decimal(linear, ANGLE_SCALE))
            .times(time)
            .plus(Wide::decimal(base, ANGLE_SCALE))
    });
    let mut longitude = Wide::of(0.0);
    let mut tilt = Wide::of(0.0);
    for &(weights, [a, b, c, d]) in TABLE_A4_3 {
        let argument = weights
            .into_iter()
            .zip(angles)
            .fold(Wide::of(0.0), |total, (weight, angle)| {
                total.plus(angle.scale(f64::from(weight)))
            });
        let (sine, cosine) = argument.radians().sin_cos();
        let amplitude = |base, rate| {
            Wide::decimal(rate, WEIGHT_SCALE)
                .times(time)
                .plus(Wide::of(base))
        };
        longitude = longitude.plus(amplitude(a, b).times(sine));
        tilt = tilt.plus(amplitude(c, d).times(cosine));
    }
    (
        longitude.over(UNITS_PER_DEGREE),
        tilt.over(UNITS_PER_DEGREE),
    )
}

#[derive(Clone, Copy)]
struct Block {
    angle: [Lanes; 4],
    amplitude: [Lanes; 2],
}

fn evaluate(terms: &[Block], jce: f64) -> f64 {
    let mut sums = [0.0_f64; LANES];
    let time = [jce; LANES];
    for block in terms {
        let [c0, c1, c2, c3] = block.angle;
        let [a, b] = block.amplitude;
        let angles = mul_add(mul_add(mul_add(c3, time, c2), time, c1), time, c0);
        sums = mul_add(mul_add(b, time, a), angles.map(cosine_degrees), sums);
    }
    sums.into_iter().sum::<f64>() / UNITS_PER_DEGREE
}

const LONGITUDE: [Block; block_count(true)] = terms(true);
const OBLIQUITY: [Block; block_count(false)] = terms(false);

const fn weights([a, b, c, d]: [f64; 4], longitude: bool) -> Option<[f64; 2]> {
    let pair = if longitude { [a, b] } else { [c, d] };
    let [base, rate] = pair;
    if base.abs() + rate.abs() > 0.0_f64 {
        Some(pair)
    } else {
        None
    }
}

#[expect(
    clippy::arithmetic_side_effects,
    reason = "The count is bounded by the table length at compile time."
)]
const fn block_count(longitude: bool) -> usize {
    let mut count = 0_usize;
    let mut rows = TABLE_A4_3;
    while let Some(((_, coefficients), tail)) = rows.split_first() {
        if weights(*coefficients, longitude).is_some() {
            count += 1;
        }
        rows = tail;
    }
    count.div_ceil(LANES)
}

// Each argument is a linear combination of five cubics in JCE. Combine
// their coefficients once, and use sin(x) = cos(x − 90°) for longitude.
// Zero weights pad the final block without changing either sum.
#[expect(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::as_conversions,
    reason = "Const evaluation checks the table indices and counters. Each i8 multiplier converts exactly to f64."
)]
const fn terms<const N: usize>(longitude: bool) -> [Block; N] {
    let mut result = [Block {
        angle: [[0.0_f64; LANES]; 4],
        amplitude: [[0.0_f64; LANES]; 2],
    }; N];
    let mut row = 0;
    let mut target = 0;
    while row < TABLE_A4_3.len() {
        let (multipliers, coefficients) = TABLE_A4_3[row];
        if let Some([base, rate]) = weights(coefficients, longitude) {
            let block = &mut result[target / LANES];
            let lane = target % LANES;
            let mut power = 0;
            while power < block.angle.len() {
                let mut argument = 0;
                while argument < multipliers.len() {
                    block.angle[power][lane] +=
                        (multipliers[argument] as f64) * X_POLYNOMIALS[argument][power];
                    argument += 1;
                }
                power += 1;
            }
            if longitude {
                block.angle[0][lane] -= 90.0_f64;
            }
            block.amplitude[0][lane] = base;
            block.amplitude[1][lane] = rate;
            target += 1;
        }
        row += 1;
    }
    result
}

/// Fundamental angles `[X₀, X₁, X₂, X₃, X₄]` (degrees, not wrapped to
/// `[0°, 360°)`). Equations 15 to 19. Downstream uses take `sin`/`cos` of
/// integer linear combinations, so the wrap is unnecessary.
#[inline]
#[must_use]
pub fn fundamental_arguments(jce: f64) -> [f64; 5] {
    X_POLYNOMIALS.map(|[c0, c1, c2, c3]| {
        multiply_add(multiply_add(multiply_add(c3, jce, c2), jce, c1), jce, c0)
    })
}

#[expect(
    clippy::unreadable_literal,
    reason = "Preserve the published SPA table coefficients and their printed precision."
)]
mod tables {
    use super::NutationTerm;

    /// `Xₖ = c₀ + c₁·JCE + c₂·JCE² + c₃·JCE³`. Equations 15 to 19.
    pub(super) const X_POLYNOMIALS: [[f64; 4]; 5] = [
        [297.85036, 445267.111480, -0.0019142, 1.0 / 189474.0],
        [357.52772, 35999.050340, -0.0001603, -1.0 / 300000.0],
        [134.96298, 477198.867398, 0.0086972, 1.0 / 56250.0],
        [93.27191, 483202.017538, -0.0036825, 1.0 / 327270.0],
        [125.04452, -1934.136261, 0.0020708, 1.0 / 450000.0],
    ];

    pub(super) const TABLE_A4_3: &[NutationTerm] = &[
        ([0, 0, 0, 0, 1], [-171996.0, -174.2, 92025.0, 8.9]),
        ([-2, 0, 0, 2, 2], [-13187.0, -1.6, 5736.0, -3.1]),
        ([0, 0, 0, 2, 2], [-2274.0, -0.2, 977.0, -0.5]),
        ([0, 0, 0, 0, 2], [2062.0, 0.2, -895.0, 0.5]),
        ([0, 1, 0, 0, 0], [1426.0, -3.4, 54.0, -0.1]),
        ([0, 0, 1, 0, 0], [712.0, 0.1, -7.0, 0.0]),
        ([-2, 1, 0, 2, 2], [-517.0, 1.2, 224.0, -0.6]),
        ([0, 0, 0, 2, 1], [-386.0, -0.4, 200.0, 0.0]),
        ([0, 0, 1, 2, 2], [-301.0, 0.0, 129.0, -0.1]),
        ([-2, -1, 0, 2, 2], [217.0, -0.5, -95.0, 0.3]),
        ([-2, 0, 1, 0, 0], [-158.0, 0.0, 0.0, 0.0]),
        ([-2, 0, 0, 2, 1], [129.0, 0.1, -70.0, 0.0]),
        ([0, 0, -1, 2, 2], [123.0, 0.0, -53.0, 0.0]),
        ([2, 0, 0, 0, 0], [63.0, 0.0, 0.0, 0.0]),
        ([0, 0, 1, 0, 1], [63.0, 0.1, -33.0, 0.0]),
        ([2, 0, -1, 2, 2], [-59.0, 0.0, 26.0, 0.0]),
        ([0, 0, -1, 0, 1], [-58.0, -0.1, 32.0, 0.0]),
        ([0, 0, 1, 2, 1], [-51.0, 0.0, 27.0, 0.0]),
        ([-2, 0, 2, 0, 0], [48.0, 0.0, 0.0, 0.0]),
        ([0, 0, -2, 2, 1], [46.0, 0.0, -24.0, 0.0]),
        ([2, 0, 0, 2, 2], [-38.0, 0.0, 16.0, 0.0]),
        ([0, 0, 2, 2, 2], [-31.0, 0.0, 13.0, 0.0]),
        ([0, 0, 2, 0, 0], [29.0, 0.0, 0.0, 0.0]),
        ([-2, 0, 1, 2, 2], [29.0, 0.0, -12.0, 0.0]),
        ([0, 0, 0, 2, 0], [26.0, 0.0, 0.0, 0.0]),
        ([-2, 0, 0, 2, 0], [-22.0, 0.0, 0.0, 0.0]),
        ([0, 0, -1, 2, 1], [21.0, 0.0, -10.0, 0.0]),
        ([0, 2, 0, 0, 0], [17.0, -0.1, 0.0, 0.0]),
        ([2, 0, -1, 0, 1], [16.0, 0.0, -8.0, 0.0]),
        ([-2, 2, 0, 2, 2], [-16.0, 0.1, 7.0, 0.0]),
        ([0, 1, 0, 0, 1], [-15.0, 0.0, 9.0, 0.0]),
        ([-2, 0, 1, 0, 1], [-13.0, 0.0, 7.0, 0.0]),
        ([0, -1, 0, 0, 1], [-12.0, 0.0, 6.0, 0.0]),
        ([0, 0, 2, -2, 0], [11.0, 0.0, 0.0, 0.0]),
        ([2, 0, -1, 2, 1], [-10.0, 0.0, 5.0, 0.0]),
        ([2, 0, 1, 2, 2], [-8.0, 0.0, 3.0, 0.0]),
        ([0, 1, 0, 2, 2], [7.0, 0.0, -3.0, 0.0]),
        ([-2, 1, 1, 0, 0], [-7.0, 0.0, 0.0, 0.0]),
        ([0, -1, 0, 2, 2], [-7.0, 0.0, 3.0, 0.0]),
        ([2, 0, 0, 2, 1], [-7.0, 0.0, 3.0, 0.0]),
        ([2, 0, 1, 0, 0], [6.0, 0.0, 0.0, 0.0]),
        ([-2, 0, 2, 2, 2], [6.0, 0.0, -3.0, 0.0]),
        ([-2, 0, 1, 2, 1], [6.0, 0.0, -3.0, 0.0]),
        ([2, 0, -2, 0, 1], [-6.0, 0.0, 3.0, 0.0]),
        ([2, 0, 0, 0, 1], [-6.0, 0.0, 3.0, 0.0]),
        ([0, -1, 1, 0, 0], [5.0, 0.0, 0.0, 0.0]),
        ([-2, -1, 0, 2, 1], [-5.0, 0.0, 3.0, 0.0]),
        ([-2, 0, 0, 0, 1], [-5.0, 0.0, 3.0, 0.0]),
        ([0, 0, 2, 2, 1], [-5.0, 0.0, 3.0, 0.0]),
        ([-2, 0, 2, 0, 1], [4.0, 0.0, 0.0, 0.0]),
        ([-2, 1, 0, 2, 1], [4.0, 0.0, 0.0, 0.0]),
        ([0, 0, 1, -2, 0], [4.0, 0.0, 0.0, 0.0]),
        ([-1, 0, 1, 0, 0], [-4.0, 0.0, 0.0, 0.0]),
        ([-2, 1, 0, 0, 0], [-4.0, 0.0, 0.0, 0.0]),
        ([1, 0, 0, 0, 0], [-4.0, 0.0, 0.0, 0.0]),
        ([0, 0, 1, 2, 0], [3.0, 0.0, 0.0, 0.0]),
        ([0, 0, -2, 2, 2], [-3.0, 0.0, 0.0, 0.0]),
        ([-1, -1, 1, 0, 0], [-3.0, 0.0, 0.0, 0.0]),
        ([0, 1, 1, 0, 0], [-3.0, 0.0, 0.0, 0.0]),
        ([0, -1, 1, 2, 2], [-3.0, 0.0, 0.0, 0.0]),
        ([2, -1, -1, 2, 2], [-3.0, 0.0, 0.0, 0.0]),
        ([0, 0, 3, 2, 2], [-3.0, 0.0, 0.0, 0.0]),
        ([2, -1, 0, 2, 2], [-3.0, 0.0, 0.0, 0.0]),
    ];
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::{fundamental_arguments, nutation_in_longitude_and_obliquity};
    use crate::test_fixtures::reference_jce;

    #[test]
    fn delta_psi_matches_table_a5_1() {
        let (delta_psi, _) = nutation_in_longitude_and_obliquity(reference_jce());
        assert!((delta_psi - -0.003_998_40).abs() < 1e-8_f64);
    }

    #[test]
    fn delta_epsilon_matches_table_a5_1() {
        let (_, delta_epsilon) = nutation_in_longitude_and_obliquity(reference_jce());
        assert!((delta_epsilon - 0.001_666_57).abs() < 1e-8_f64);
    }

    #[test]
    #[expect(
        clippy::float_cmp,
        reason = "These cases require exact preservation of stored values or exact boundary results."
    )]
    fn fundamental_arguments_at_j2000_collapse_to_constant_terms() {
        let [x0, x1, x2, x3, x4] = fundamental_arguments(0.0);
        assert_eq!(x0, 297.850_36_f64);
        assert_eq!(x1, 357.527_72_f64);
        assert_eq!(x2, 134.962_98_f64);
        assert_eq!(x3, 93.271_91_f64);
        assert_eq!(x4, 125.044_52_f64);
    }

    #[test]
    fn packed_weights_follow_the_nonzero_rows_in_table_a4_3() {
        for longitude in [true, false] {
            let blocks = super::terms::<{ super::LONGITUDE.len() }>(longitude);
            let mut active = 0_usize;
            let mut weights = blocks.iter().flat_map(|block| {
                let [base, rate] = block.amplitude;
                base.into_iter().zip(rate)
            });
            for &(_, [a, b, c, d]) in super::TABLE_A4_3 {
                let pair = if longitude { (a, b) } else { (c, d) };
                if pair.0 != 0.0_f64 || pair.1 != 0.0_f64 {
                    assert_eq!(weights.next(), Some(pair));
                    active += 1;
                }
            }
            assert_eq!(super::block_count(longitude), active.div_ceil(super::LANES));
            assert!(weights.all(|(base, rate)| base == 0.0_f64 && rate == 0.0_f64));
        }
    }

    #[test]
    fn nutation_matches_direct_sums_over_the_spa_calendar() {
        for step in -4_001_i32..=4_001_i32 {
            let jce = f64::from(step) / 100.0_f64;
            let x = fundamental_arguments(jce);
            let (mut psi, mut epsilon) = (0.0_f64, 0.0_f64);
            for &(multipliers, [a, b, c, d]) in super::TABLE_A4_3 {
                let angle: f64 = x
                    .iter()
                    .zip(multipliers)
                    .map(|(angle, weight)| angle * f64::from(weight))
                    .sum();
                let (sin, cos) = angle.to_radians().sin_cos();
                psi = b.mul_add(jce, a).mul_add(sin, psi);
                epsilon = d.mul_add(jce, c).mul_add(cos, epsilon);
            }
            let (longitude, obliquity) = nutation_in_longitude_and_obliquity(jce);
            assert!(
                (longitude - psi / 36_000_000.0).abs() < 1e-12_f64,
                "JCE {jce}"
            );
            assert!(
                (obliquity - epsilon / 36_000_000.0).abs() < 1e-12_f64,
                "JCE {jce}"
            );
        }
    }
}
