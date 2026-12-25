// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Trigonometry for the bounded arguments of SPA tables A4.2 and A4.3.

use std::f64::consts::{FRAC_PI_2, TAU};

pub(crate) const LANES: usize = 4;
pub(crate) type Lanes = [f64; LANES];

// A software FMA per coefficient costs more than the trigonometry it replaces.
#[inline]
pub(crate) fn multiply_add(x: f64, y: f64, addend: f64) -> f64 {
    #[cfg(any(target_feature = "fma", target_arch = "aarch64"))]
    {
        x.mul_add(y, addend)
    }
    #[cfg(not(any(target_feature = "fma", target_arch = "aarch64")))]
    #[expect(
        clippy::suboptimal_flops,
        reason = "Keep the periodic series vectorizable without hardware FMA."
    )]
    {
        x * y + addend
    }
}

#[inline]
pub(crate) fn mul_add(a: Lanes, b: Lanes, mut c: Lanes) -> Lanes {
    for ((value, x), y) in c.iter_mut().zip(a).zip(b) {
        *value = multiply_add(x, y, *value);
    }
    c
}

#[inline]
const fn nearest_turn(turns: f64) -> f64 {
    // For |turns| <= 2^51, adjacent binary64 numbers at this bias are
    // one turn apart. A packed addition thus rounds all lanes to even.
    const SHIFT: f64 = 6_755_399_441_055_744.0;
    (turns + SHIFT) - SHIFT
}

#[inline]
pub(crate) fn cosine_degrees(angle: f64) -> f64 {
    let turns = nearest_turn(angle * (1.0 / 360.0));
    let reduced = multiply_add(-turns, 360.0, angle);
    sine((90.0_f64 - reduced.abs()).to_radians())
}

// Chebyshev interpolation of sin(sqrt(z))/sqrt(z) at the eight roots of T₈
// mapped to [0, (π/2)²]. Pin the constant at one to keep cos(0) exact.
// Evaluating independent rows together lets LLVM use SIMD.
#[inline]
fn sine(x: f64) -> f64 {
    const COEFFICIENTS: [f64; 8] = [
        -7.374_387_503_862_757e-13,
        1.604_816_831_816_564_3e-10,
        -2.505_188_194_671_259e-8,
        2.755_731_660_907_367_3e-6,
        -0.000_198_412_698_248_618_97,
        0.008_333_333_333_282_756,
        -0.166_666_666_666_660_72,
        1.0,
    ];
    let z = x * x;
    let [first, rest @ ..] = COEFFICIENTS;
    x * rest
        .into_iter()
        .fold(first, |acc, c| multiply_add(acc, z, c))
}

#[inline]
pub(crate) fn cosine(angle: f64) -> f64 {
    // The high part has 31 significant bits. Multiplying it by the SPA
    // turn count (under 103,000) is exact even without a fused operation.
    const TAU_HIGH: f64 = 6.283_185_306_936_502_5;
    const TAU_LOW: f64 = 2.430_840_202_602_477e-10;
    let turns = nearest_turn(angle * TAU.recip());
    let reduced = multiply_add(-turns, TAU_LOW, multiply_add(-turns, TAU_HIGH, angle));
    sine(FRAC_PI_2 - reduced.abs())
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::*;

    #[test]
    fn constant_terms_and_half_turn_ties_are_exact() {
        assert_eq!(cosine(0.0).to_bits(), 1.0_f64.to_bits());
        assert_eq!(cosine_degrees(0.0).to_bits(), 1.0_f64.to_bits());
        for half in [-103_000.5_f64, -1.5_f64, 0.5_f64, 1.5_f64, 103_000.5_f64] {
            for value in [half.next_down(), half, half.next_up()] {
                assert_eq!(
                    nearest_turn(value).to_bits(),
                    value.round_ties_even().to_bits()
                );
            }
        }
    }

    #[test]
    fn reduction_keeps_quadrant_boundaries_and_large_turn_counts() {
        for turns in [-103_000.0_f64, -1.0_f64, 0.0_f64, 1.0_f64, 103_000.0_f64] {
            for step in -2_048_i32..=2_048_i32 {
                let angle = (f64::from(step) / 4096.0_f64 + turns) * TAU;
                for x in [angle.next_down(), angle, angle.next_up()] {
                    assert!((cosine(x) - x.cos()).abs() < 1.0e-15_f64, "{x}");
                }
            }
        }
    }
}
