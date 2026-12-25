// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Earth heliocentric longitude (`L`), latitude (`B`) and radius vector (`R`).
//! Section 3.2, equations 9 to 11, Table A4.2.
//!
//! Use Julian ephemeris millennia (`jme`) within the SPA calendar (years
//! −2000 to 6000). The periodic reduction assumes this range.

use crate::helper::limit_degrees;
use crate::periodic::{LANES, Lanes, cosine, mul_add, multiply_add};
use crate::wide::Wide;
use tables::{B_TERMS, L_TERMS, R_TERMS};

const SCALE: f64 = 1.0e8;

/// Earth heliocentric longitude `L` (degrees), wrapped into `[0°, 360°)`.
#[must_use]
pub fn earth_heliocentric_longitude(jme: f64) -> f64 {
    limit_degrees(evaluate_periodic_series(&L_TERMS, jme).to_degrees())
}

/// Earth heliocentric latitude `B` (degrees, signed, not range-limited).
#[must_use]
pub fn earth_heliocentric_latitude(jme: f64) -> f64 {
    evaluate_periodic_series(&B_TERMS, jme).to_degrees()
}

/// Earth radius vector `R` (astronomical units).
#[must_use]
pub fn earth_radius_vector(jme: f64) -> f64 {
    evaluate_periodic_series(&R_TERMS, jme)
}

#[derive(Clone, Copy)]
struct Block {
    amplitude: Lanes,
    phase: Lanes,
    frequency: Lanes,
}

struct Subseries {
    constant: f64,
    blocks: &'static [Block],
    #[cfg(test)]
    rows: &'static [[f64; 3]],
}

// Keep the published table in row order, but load four amplitudes, phases
// and frequencies at a time. Zero amplitudes pad the final block.
#[expect(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "Const evaluation checks the table length, block indices and counters."
)]
const fn pack<const N: usize>(rows: &[[f64; 3]]) -> [Block; N] {
    let mut blocks = [Block {
        amplitude: [0.0_f64; LANES],
        phase: [0.0_f64; LANES],
        frequency: [0.0_f64; LANES],
    }; N];
    let mut i = 0;
    while i < rows.len() {
        let [a, b, c] = rows[i];
        let block = &mut blocks[i / LANES];
        let lane = i % LANES;
        block.amplitude[lane] = a;
        block.phase[lane] = b;
        block.frequency[lane] = c;
        i += 1;
    }
    blocks
}

macro_rules! packed {
    ($rows:ident) => {
        Subseries {
            blocks: &pack::<{ $rows.len().div_ceil(LANES) }>($rows),
            constant: 0.0_f64,
            #[cfg(test)]
            rows: $rows,
        }
    };
}

/// `Σ Aᵢ · cos(Bᵢ + Cᵢ · JME)` over one A4.2 sub-block.
#[inline]
fn periodic_subseries_sum(terms: &Subseries, jme: f64) -> f64 {
    let time = [jme; LANES];
    let mut sums = [0.0_f64; LANES];
    for block in terms.blocks {
        let angles = mul_add(block.frequency, time, block.phase);
        sums = mul_add(block.amplitude, angles.map(cosine), sums);
    }
    // Round at the scale of the dominant L1 constant only once.
    sums.into_iter().sum::<f64>() + terms.constant
}

/// `(S₀ + S₁·JME + … + Sₙ·JMEⁿ) / 10⁸` via Horner, equations 10 and 11.
#[inline]
#[must_use]
fn evaluate_periodic_series<const N: usize>(subseries: &[Subseries; N], jme: f64) -> f64 {
    subseries.iter().rev().fold(0.0_f64, |acc, rows| {
        multiply_add(acc, jme, periodic_subseries_sum(rows, jme))
    }) / SCALE
}

// Use the original decimal coefficients for the local horizon curve.
// The packed rows and extracted constants are shared with the fast path.
fn precise_series(series: &[Subseries], time: Wide, leading: Wide) -> Wide {
    series
        .iter()
        .rev()
        .fold(leading, |value, row| {
            let mut sum = Wide::of(row.constant);
            for block in row.blocks {
                for ((amplitude, phase), frequency) in block
                    .amplitude
                    .into_iter()
                    .zip(block.phase)
                    .zip(block.frequency)
                {
                    let origin = Wide::of((phase * SCALE).round());
                    let angle = time
                        .scale((frequency * SCALE).round())
                        .plus(origin)
                        .over(SCALE);
                    sum = sum.plus(angle.cosine().scale(amplitude));
                }
            }
            value.times(time).plus(sum)
        })
        .over(SCALE)
}

pub(crate) fn precise_orbit(time: Wide) -> (Wide, Wide, Wide) {
    let [lower @ .., _] = &L_TERMS;
    let leading = Wide::decimal(tables::L5_PHASE, SCALE).cosine();
    (
        precise_series(lower, time, leading),
        precise_series(&B_TERMS, time, Wide::of(0.0)),
        precise_series(&R_TERMS, time, Wide::of(0.0)),
    )
}

// Table A4.2, verbatim. Clippy's literal-style lints would alter the digits.
#[expect(
    clippy::unreadable_literal,
    clippy::approx_constant,
    reason = "Preserve the published SPA table coefficients and their printed precision."
)]
mod tables {
    use super::{LANES, Subseries, pack};
    const L0: &[[f64; 3]] = &[
        [175347046.0, 0.0, 0.0],
        [3341656.0, 4.6692568, 6283.07585],
        [34894.0, 4.6261, 12566.1517],
        [3497.0, 2.7441, 5753.3849],
        [3418.0, 2.8289, 3.5231],
        [3136.0, 3.6277, 77713.7715],
        [2676.0, 4.4181, 7860.4194],
        [2343.0, 6.1352, 3930.2097],
        [1324.0, 0.7425, 11506.7698],
        [1273.0, 2.0371, 529.691],
        [1199.0, 1.1096, 1577.3435],
        [990.0, 5.233, 5884.927],
        [902.0, 2.045, 26.298],
        [857.0, 3.508, 398.149],
        [780.0, 1.179, 5223.694],
        [753.0, 2.533, 5507.553],
        [505.0, 4.583, 18849.228],
        [492.0, 4.205, 775.523],
        [357.0, 2.92, 0.067],
        [317.0, 5.849, 11790.629],
        [284.0, 1.899, 796.298],
        [271.0, 0.315, 10977.079],
        [243.0, 0.345, 5486.778],
        [206.0, 4.806, 2544.314],
        [205.0, 1.869, 5573.143],
        [202.0, 2.458, 6069.777],
        [156.0, 0.833, 213.299],
        [132.0, 3.411, 2942.463],
        [126.0, 1.083, 20.775],
        [115.0, 0.645, 0.98],
        [103.0, 0.636, 4694.003],
        [102.0, 0.976, 15720.839],
        [102.0, 4.267, 7.114],
        [99.0, 6.21, 2146.17],
        [98.0, 0.68, 155.42],
        [86.0, 5.98, 161000.69],
        [85.0, 1.3, 6275.96],
        [85.0, 3.67, 71430.7],
        [80.0, 1.81, 17260.15],
        [79.0, 3.04, 12036.46],
        [75.0, 1.76, 5088.63],
        [74.0, 3.5, 3154.69],
        [74.0, 4.68, 801.82],
        [70.0, 0.83, 9437.76],
        [62.0, 3.98, 8827.39],
        [61.0, 1.82, 7084.9],
        [57.0, 2.78, 6286.6],
        [56.0, 4.39, 14143.5],
        [56.0, 3.47, 6279.55],
        [52.0, 0.19, 12139.55],
        [52.0, 1.33, 1748.02],
        [51.0, 0.28, 5856.48],
        [49.0, 0.49, 1194.45],
        [41.0, 5.37, 8429.24],
        [41.0, 2.4, 19651.05],
        [39.0, 6.17, 10447.39],
        [37.0, 6.04, 10213.29],
        [37.0, 2.57, 1059.38],
        [36.0, 1.71, 2352.87],
        [36.0, 1.78, 6812.77],
        [33.0, 0.59, 17789.85],
        [30.0, 0.44, 83996.85],
        [30.0, 2.74, 1349.87],
        [25.0, 3.16, 4690.48],
    ];

    const L1_BASE: f64 = 628331966747.0;
    const L1: &[[f64; 3]] = &[
        [206059.0, 2.678235, 6283.07585],
        [4303.0, 2.6351, 12566.1517],
        [425.0, 1.59, 3.523],
        [119.0, 5.796, 26.298],
        [109.0, 2.966, 1577.344],
        [93.0, 2.59, 18849.23],
        [72.0, 1.14, 529.69],
        [68.0, 1.87, 398.15],
        [67.0, 4.41, 5507.55],
        [59.0, 2.89, 5223.69],
        [56.0, 2.17, 155.42],
        [45.0, 0.4, 796.3],
        [36.0, 0.47, 775.52],
        [29.0, 2.65, 7.11],
        [21.0, 5.34, 0.98],
        [19.0, 1.85, 5486.78],
        [19.0, 4.97, 213.3],
        [17.0, 2.99, 6275.96],
        [16.0, 0.03, 2544.31],
        [16.0, 1.43, 2146.17],
        [15.0, 1.21, 10977.08],
        [12.0, 2.83, 1748.02],
        [12.0, 3.26, 5088.63],
        [12.0, 5.27, 1194.45],
        [12.0, 2.08, 4694.0],
        [11.0, 0.77, 553.57],
        [10.0, 1.3, 6286.6],
        [10.0, 4.24, 1349.87],
        [9.0, 2.7, 242.73],
        [9.0, 5.64, 951.72],
        [8.0, 5.3, 2352.87],
        [6.0, 2.65, 9437.76],
        [6.0, 4.67, 4690.48],
    ];

    const L2: &[[f64; 3]] = &[
        [52919.0, 0.0, 0.0],
        [8720.0, 1.0721, 6283.0758],
        [309.0, 0.867, 12566.152],
        [27.0, 0.05, 3.52],
        [16.0, 5.19, 26.3],
        [16.0, 3.68, 155.42],
        [10.0, 0.76, 18849.23],
        [9.0, 2.06, 77713.77],
        [7.0, 0.83, 775.52],
        [5.0, 4.66, 1577.34],
        [4.0, 1.03, 7.11],
        [4.0, 3.44, 5573.14],
        [3.0, 5.14, 796.3],
        [3.0, 6.05, 5507.55],
        [3.0, 1.19, 242.73],
        [3.0, 6.12, 529.69],
        [3.0, 0.31, 398.15],
        [3.0, 2.28, 553.57],
        [2.0, 4.38, 5223.69],
        [2.0, 3.75, 0.98],
    ];

    const L3: &[[f64; 3]] = &[
        [289.0, 5.844, 6283.076],
        [35.0, 0.0, 0.0],
        [17.0, 5.49, 12566.15],
        [3.0, 5.2, 155.42],
        [1.0, 4.72, 3.52],
        [1.0, 5.3, 18849.23],
        [1.0, 5.97, 242.73],
    ];

    const L4: &[[f64; 3]] = &[
        [114.0, 3.142, 0.0],
        [8.0, 4.13, 6283.08],
        [1.0, 3.84, 12566.15],
    ];

    // L5 is cos(3.14) at every epoch. The published phase differs from π.
    pub(super) const L5_PHASE: f64 = 3.14;
    const L5: Subseries = Subseries {
        constant: -0.999_998_731_727_539_5,
        blocks: &[],
        #[cfg(test)]
        rows: &[[1.0_f64, L5_PHASE, 0.0_f64]],
    };

    pub(super) const L_TERMS: [Subseries; 6] = [
        packed!(L0),
        Subseries {
            constant: L1_BASE,
            ..packed!(L1)
        },
        packed!(L2),
        packed!(L3),
        packed!(L4),
        L5,
    ];

    const B0: &[[f64; 3]] = &[
        [280.0, 3.199, 84334.662],
        [102.0, 5.422, 5507.553],
        [80.0, 3.88, 5223.69],
        [44.0, 3.7, 2352.87],
        [32.0, 4.0, 1577.34],
    ];

    const B1: &[[f64; 3]] = &[[9.0, 3.9, 5507.55], [6.0, 1.73, 5223.69]];

    pub(super) const B_TERMS: [Subseries; 2] = [packed!(B0), packed!(B1)];

    const R0: &[[f64; 3]] = &[
        [100013989.0, 0.0, 0.0],
        [1670700.0, 3.0984635, 6283.07585],
        [13956.0, 3.05525, 12566.1517],
        [3084.0, 5.1985, 77713.7715],
        [1628.0, 1.1739, 5753.3849],
        [1576.0, 2.8469, 7860.4194],
        [925.0, 5.453, 11506.77],
        [542.0, 4.564, 3930.21],
        [472.0, 3.661, 5884.927],
        [346.0, 0.964, 5507.553],
        [329.0, 5.9, 5223.694],
        [307.0, 0.299, 5573.143],
        [243.0, 4.273, 11790.629],
        [212.0, 5.847, 1577.344],
        [186.0, 5.022, 10977.079],
        [175.0, 3.012, 18849.228],
        [110.0, 5.055, 5486.778],
        [98.0, 0.89, 6069.78],
        [86.0, 5.69, 15720.84],
        [86.0, 1.27, 161000.69],
        [65.0, 0.27, 17260.15],
        [63.0, 0.92, 529.69],
        [57.0, 2.01, 83996.85],
        [56.0, 5.24, 71430.7],
        [49.0, 3.25, 2544.31],
        [47.0, 2.58, 775.52],
        [45.0, 5.54, 9437.76],
        [43.0, 6.01, 6275.96],
        [39.0, 5.36, 4694.0],
        [38.0, 2.39, 8827.39],
        [37.0, 0.83, 19651.05],
        [37.0, 4.9, 12139.55],
        [36.0, 1.67, 12036.46],
        [35.0, 1.84, 2942.46],
        [33.0, 0.24, 7084.9],
        [32.0, 0.18, 5088.63],
        [32.0, 1.78, 398.15],
        [28.0, 1.21, 6286.6],
        [28.0, 1.9, 6279.55],
        [26.0, 4.59, 10447.39],
    ];

    const R1: &[[f64; 3]] = &[
        [103019.0, 1.10749, 6283.07585],
        [1721.0, 1.0644, 12566.1517],
        [702.0, 3.142, 0.0],
        [32.0, 1.02, 18849.23],
        [31.0, 2.84, 5507.55],
        [25.0, 1.32, 5223.69],
        [18.0, 1.42, 1577.34],
        [10.0, 5.91, 10977.08],
        [9.0, 1.42, 6275.96],
        [9.0, 0.27, 5486.78],
    ];

    const R2: &[[f64; 3]] = &[
        [4359.0, 5.7846, 6283.0758],
        [124.0, 5.579, 12566.152],
        [12.0, 3.14, 0.0],
        [9.0, 3.63, 77713.77],
        [6.0, 1.87, 5573.14],
        [3.0, 5.47, 18849.23],
    ];

    const R3: &[[f64; 3]] = &[[145.0, 4.273, 6283.076], [7.0, 3.92, 12566.15]];

    const R4: &[[f64; 3]] = &[[4.0, 2.56, 6283.08]];

    pub(super) const R_TERMS: [Subseries; 5] = [
        packed!(R0),
        packed!(R1),
        packed!(R2),
        packed!(R3),
        packed!(R4),
    ];
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::tables::{B_TERMS, L_TERMS, R_TERMS};
    use super::{
        LANES, Subseries, earth_heliocentric_latitude, earth_heliocentric_longitude,
        earth_radius_vector, evaluate_periodic_series, pack, periodic_subseries_sum,
    };
    use crate::test_fixtures::reference_jme;

    #[expect(
        clippy::excessive_precision,
        reason = "Preserve the published SPA table coefficients and their printed precision."
    )]
    const A5_1_L_SUBSERIES: [f64; 6] = [
        172_067_561.526_586,
        628_332_010_650.051_147,
        61_368.682_493,
        -26.902_819,
        -121.279_536,
        -0.999_999,
    ];
    const A5_1_B_SUBSERIES: [f64; 2] = [-176.502_688, 3.067_582];
    const A5_1_R_SUBSERIES: [f64; 5] = [
        99_653_849.037_796,
        100_378.567_146,
        -1_140.953_507,
        -141.115_419,
        1.232_361,
    ];

    /// Allow the printed six-decimal rounding and one binary64 ULP at L1.
    fn assert_close(actual: f64, expected: f64, label: &str) {
        let tolerance = (expected.next_up() - expected).max(1e-6_f64);
        assert!(
            (actual - expected).abs() <= tolerance,
            "{label}: expected {expected}, got {actual}",
        );
    }

    #[test]
    fn l1_preserves_the_small_periodic_correction() {
        // At the A5.1 instant the A4.2 sum at 70 decimal digits starts
        // 628332010650.051540828431. Require the nearest binary64 value.
        const NEAREST_L1: f64 = 628_332_010_650.051_5;
        let actual = periodic_subseries_sum(&L_TERMS[1], reference_jme());
        assert_eq!(actual.to_bits(), NEAREST_L1.to_bits());
    }

    #[test]
    fn l_subseries_match_table_a5_1() {
        let jme = reference_jme();
        for (k, (terms, expected)) in L_TERMS.iter().zip(A5_1_L_SUBSERIES).enumerate() {
            // A5.1 reports the accumulation in table order. Reproduce its
            // rounding for L1 and test the more accurate result separately.
            let actual = if k == 1 {
                terms
                    .rows
                    .iter()
                    .map(|&[a, b, c]| a * c.mul_add(jme, b).cos())
                    .fold(terms.constant, |sum, term| sum + term)
            } else {
                periodic_subseries_sum(terms, jme)
            };
            assert_close(actual, expected, &format!("L{k}"));
        }
    }

    #[test]
    fn b_subseries_match_table_a5_1() {
        let jme = reference_jme();
        for (k, (terms, expected)) in B_TERMS.iter().zip(A5_1_B_SUBSERIES).enumerate() {
            assert_close(
                periodic_subseries_sum(terms, jme),
                expected,
                &format!("B{k}"),
            );
        }
    }

    #[test]
    fn r_subseries_match_table_a5_1() {
        let jme = reference_jme();
        for (k, (terms, expected)) in R_TERMS.iter().zip(A5_1_R_SUBSERIES).enumerate() {
            assert_close(
                periodic_subseries_sum(terms, jme),
                expected,
                &format!("R{k}"),
            );
        }
    }

    #[test]
    fn packing_transposes_rows_and_zeroes_unused_lanes() {
        let rows = L_TERMS[0].rows.first_chunk::<{ LANES + 1 }>().unwrap();
        let blocks = pack::<2>(rows);
        let mut packed = blocks.iter().flat_map(|block| {
            block
                .amplitude
                .into_iter()
                .zip(block.phase)
                .zip(block.frequency)
                .map(|((a, b), c)| [a, b, c].map(f64::to_bits))
        });
        for row in rows {
            assert_eq!(packed.next(), Some(row.map(f64::to_bits)));
        }
        assert!(packed.all(|row| row == [0; 3]));
    }

    #[test]
    fn periodic_sums_match_direct_cosines_over_the_spa_calendar() {
        for terms in L_TERMS.iter().chain(&B_TERMS).chain(&R_TERMS) {
            let rows = terms.rows;
            let scale: f64 = rows.iter().map(|row| row[0]).sum();
            for step in -4_001_i32..=4_001_i32 {
                let jme = f64::from(step) / 1000.0_f64;
                let direct: f64 = rows
                    .iter()
                    .map(|&[a, b, c]| a * c.mul_add(jme, b).cos())
                    .sum();
                let expected = if terms.blocks.is_empty() {
                    direct
                } else {
                    direct + terms.constant
                };
                let actual = periodic_subseries_sum(terms, jme);
                let rounding = expected.next_up() - expected;
                assert!(
                    (actual - expected).abs() <= (scale * 2e-10_f64).max(rounding),
                    "JME {jme}: {actual} vs {expected}"
                );
            }
        }
    }

    #[test]
    fn earth_heliocentric_longitude_matches_table_a5_1() {
        let l = earth_heliocentric_longitude(reference_jme());
        assert!((l - 24.018_261_691_7).abs() < 1e-6_f64);
    }

    #[test]
    fn earth_heliocentric_latitude_matches_table_a5_1() {
        let b = earth_heliocentric_latitude(reference_jme());
        assert!((b - -0.000_101_121_9).abs() < 1e-9_f64);
    }

    #[test]
    fn earth_radius_vector_matches_table_a5_1() {
        let r = earth_radius_vector(reference_jme());
        assert!((r - 0.996_542_297_4).abs() < 1e-9_f64);
    }

    #[test]
    fn earth_heliocentric_longitude_is_wrapped_into_zero_360() {
        for &jme in &[
            -2.0_f64,
            -0.5_f64,
            0.0_f64,
            0.5_f64,
            1.5_f64,
            reference_jme(),
        ] {
            let l = earth_heliocentric_longitude(jme);
            assert!(
                (0.0_f64..360.0_f64).contains(&l),
                "L escaped [0, 360) at JME={jme}: {l}"
            );
        }
    }

    #[test]
    fn earth_heliocentric_latitude_is_signed() {
        assert!(earth_heliocentric_latitude(reference_jme()) < 0.0_f64);
    }

    #[test]
    fn earth_radius_vector_is_positive_across_validity_window() {
        for &jme in &[-4.0_f64, -1.0_f64, 0.0_f64, 1.0_f64, 4.0_f64] {
            let r = earth_radius_vector(jme);
            assert!(r.is_finite() && r > 0.0_f64);
        }
    }

    #[test]
    fn evaluate_periodic_series_scales_by_one_over_10e8() {
        // A single row with B=C=0 makes the sum equal to A.
        const SINGLE: &[[f64; 3]] = &[[1.0e8, 0.0, 0.0]];
        const TERMS: [Subseries; 1] = [packed!(SINGLE)];
        let value = evaluate_periodic_series(&TERMS, 0.123_456);
        assert!((value - 1.0).abs() < f64::EPSILON);
    }
}
