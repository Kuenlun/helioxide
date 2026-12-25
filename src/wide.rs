// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Two-component arithmetic for resolving almost tangent horizon crossings.

#[derive(Clone, Copy)]
pub(crate) struct Wide {
    pub(crate) high: f64,
    low: f64,
}

impl Wide {
    pub(crate) const PI: Self = Self {
        high: std::f64::consts::PI,
        low: 1.224_646_799_147_353_2e-16,
    };

    pub(crate) const fn of(high: f64) -> Self {
        Self { high, low: 0.0 }
    }

    // Recover the printed decimal before a large time multiplier amplifies
    // the initial rounding. The scaled integer must fit in 53 bits.
    pub(crate) fn decimal(value: f64, scale: f64) -> Self {
        Self::of((value * scale).round()).over(scale)
    }

    // TwoSum also recovers the rounding error when the operands cancel.
    const fn sum(x: f64, y: f64) -> Self {
        let high = x + y;
        let part = high - x;
        Self {
            high,
            low: (x - (high - part)) + (y - part),
        }
    }

    // Products and quotients already have the larger component first.
    const fn normalize(value: f64, error: f64) -> Self {
        let high = value + error;
        Self {
            high,
            low: error - (high - value),
        }
    }

    pub(crate) const fn plus(self, other: Self) -> Self {
        let total = Self::sum(self.high, other.high);
        Self::sum(total.high, total.low + (self.low + other.low))
    }

    pub(crate) fn times(self, other: Self) -> Self {
        let product = self.high * other.high;
        let residual = self.high.mul_add(other.high, -product);
        Self::normalize(
            product,
            residual + self.low.mul_add(other.high, self.high * other.low),
        )
    }

    pub(crate) fn scale(self, factor: f64) -> Self {
        self.times(Self::of(factor))
    }

    pub(crate) fn over(self, divisor: f64) -> Self {
        let quotient = self.high / divisor;
        let residual = (-quotient).mul_add(divisor, self.high) + self.low;
        Self::normalize(quotient, residual / divisor)
    }

    pub(crate) fn ratio(self, divisor: Self) -> Self {
        let quotient = self.high / divisor.high;
        let residual = self.plus(divisor.scale(-quotient));
        Self::normalize(quotient, residual.high / divisor.high)
    }

    pub(crate) fn radians(self) -> Self {
        self.times(Self::PI.over(180.0))
    }

    // Scale the degree-16 Taylor series by 16! so all coefficients are
    // exact integers. Recover the angle with 2 cos(2x) = (2 cos x)² - 2.
    pub(crate) fn cosine(self) -> Self {
        const TERMS: i32 = 8;
        const HALVINGS: u32 = 4;
        let turn = Self::PI.scale(2.0);
        let reduced = self.plus(turn.scale(-(self.high / turn.high).round()));
        let small = reduced.scale(1.0 / f64::from(1_u32 << HALVINGS));
        let negative_square = small.times(small.scale(-1.0));
        let mut coefficient = 1.0_f64;
        let mut polynomial = Self::of(coefficient);
        for i in (1_i32..=TERMS).rev() {
            let degree = 2.0_f64 * f64::from(i);
            coefficient *= degree * (degree - 1.0_f64);
            polynomial = polynomial
                .times(negative_square)
                .plus(Self::of(coefficient));
        }
        let mut twice = polynomial.over(0.5 * coefficient);
        for _ in 0..HALVINGS {
            twice = twice.times(twice).plus(Self::of(-2.0));
        }
        twice.scale(0.5)
    }

    pub(crate) fn sin_cos(self) -> (Self, Self) {
        (self.plus(Self::PI.scale(-0.5)).cosine(), self.cosine())
    }
}
