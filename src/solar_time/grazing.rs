// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Local altitude curves when an extremum is indistinguishable from the horizon.

use super::{EventModel, HorizonPoint, Method, SECONDS_PER_DAY};
use crate::Horizon;
use crate::apparent::ABERRATION_CONSTANT_ARCSECONDS;
use crate::heliocentric::precise_orbit;
use crate::helper::ARCSECONDS_PER_DEGREE;
use crate::julian::{DAYS_PER_CENTURY, J2000, JulianDate};
use crate::nutation::precise_nutation;
use crate::obliquity::precise_obliquity;
use crate::sidereal::precise_rotation;
use crate::wide::Wide;

const STEP_SECONDS: f64 = 30.0;
const STEP_DAYS: f64 = STEP_SECONDS / SECONDS_PER_DAY;
const RADIUS: f64 = 4.0;

pub(super) struct Day {
    pub(super) ut: JulianDate,
    pub(super) delta_t: f64,
    pub(super) latitude: f64,
    pub(super) longitude: f64,
    pub(super) horizon: Horizon,
}

impl Day {
    // Project the ecliptic vector onto the vertical. Round only after
    // subtracting the horizon, where almost all leading bits can cancel.
    fn clearance(&self, fraction: Wide, horizon: Wide) -> f64 {
        const ABERRATION_SCALE: f64 = 1.0e4;
        let days = self.ut.noon - J2000;
        let phase = Wide::of(self.ut.phase).plus(fraction);
        let tt = Wide::of(days)
            .plus(phase)
            .plus(Wide::of(self.delta_t).over(SECONDS_PER_DAY));
        let century = tt.over(DAYS_PER_CENTURY);
        let millennium = century.over(10.0);
        let (longitude, latitude, radius) = precise_orbit(millennium);
        let (nutation, tilt) = precise_nutation(century);
        let obliquity = precise_obliquity(millennium, tilt);
        let aberration = Wide::decimal(-ABERRATION_CONSTANT_ARCSECONDS, ABERRATION_SCALE)
            .over(ARCSECONDS_PER_DEGREE)
            .ratio(radius);
        let angle = longitude
            .plus(Wide::PI)
            .plus(nutation.plus(aberration).radians());
        let (sin_lon, cos_lon) = angle.sin_cos();
        let (sin_lat, cos_lat) = latitude.scale(-1.0).sin_cos();
        let (sin_tilt, cos_tilt) = obliquity.radians().sin_cos();
        let local = precise_rotation(days, phase)
            .plus(Wide::of(self.longitude))
            .plus(nutation.times(cos_tilt));
        let (sin_sky, cos_sky) = local.radians().sin_cos();
        let x = cos_lon.times(cos_lat);
        let equator = sin_lon.times(cos_lat);
        let y = equator
            .times(cos_tilt)
            .plus(sin_lat.times(sin_tilt).scale(-1.0));
        let z = equator.times(sin_tilt).plus(sin_lat.times(cos_tilt));
        let (sin_phi, cos_phi) = Wide::of(self.latitude).radians().sin_cos();
        let horizontal = x.times(cos_sky).plus(y.times(sin_sky));
        cos_phi
            .times(horizontal)
            .plus(sin_phi.times(z))
            .plus(horizon)
            .high
    }

    pub(super) fn curve(&self, center: f64) -> Curve {
        const HORIZON_SCALE: f64 = 1.0e5;
        // The standard is an exact printed decimal. Custom cutoffs retain
        // every bit of the elevation used by the ordinary solver.
        let depression = -self.horizon.elevation();
        let horizon = if self.horizon == Horizon::STANDARD {
            Wide::decimal(depression, HORIZON_SCALE)
        } else {
            Wide::of(depression)
        }
        .radians()
        .sin_cos()
        .0;

        // For each pair at ±x, the mean and the divided difference are
        // cubics in x². Eight expensive samples serve every subsequent probe.
        let pair = |x: f64| {
            let at = |step: f64| {
                let offset = Wide::of(step * STEP_SECONDS).over(SECONDS_PER_DAY);
                self.clearance(Wide::of(center).plus(offset), horizon)
            };
            let before = at(-x);
            let after = at(x);
            (after.midpoint(before), 0.5_f64 * (after - before) / x)
        };
        let (even1, odd1) = pair(1.0_f64);
        let (even2, odd2) = pair(2.0_f64);
        let (even3, odd3) = pair(3.0_f64);
        let (even4, odd4) = pair(RADIUS);
        let [c0, c2, c4, c6] = cubic(even1, even2, even3, even4);
        let [c1, c3, c5, c7] = cubic(odd1, odd2, odd3, odd4);
        Curve {
            center,
            coefficients: [c0, c1, c2, c3, c4, c5, c6, c7],
        }
    }
}

// Newton divided differences at 1, 4, 9 and 16, expanded in ascending powers.
fn cubic(a: f64, b: f64, c: f64, d: f64) -> [f64; 4] {
    let ab = (b - a) / 3.0_f64;
    let bc = (c - b) / 5.0_f64;
    let cd = (d - c) / 7.0_f64;
    let abc = (bc - ab) / 8.0_f64;
    let bcd = (cd - bc) / 12.0_f64;
    let last = (bcd - abc) / 15.0_f64;
    let inner = last.mul_add(-9.0, abc);
    let constant = inner.mul_add(-4.0, ab);
    let linear = last.mul_add(-4.0, inner);
    [a - constant, constant - linear, linear - last, last]
}

#[derive(Clone, Copy)]
pub(super) struct Curve {
    center: f64,
    coefficients: [f64; 8],
}

impl Curve {
    fn value(&self, x: f64) -> f64 {
        self.coefficients
            .iter()
            .rev()
            .fold(0.0, |acc, &c| acc.mul_add(x, c))
    }

    fn slope(&self, x: f64) -> f64 {
        let [_, c1, c2, c3, c4, c5, c6, c7] = self.coefficients;
        (7.0_f64 * c7)
            .mul_add(x, 6.0 * c6)
            .mul_add(x, 5.0 * c5)
            .mul_add(x, 4.0 * c4)
            .mul_add(x, 3.0 * c3)
            .mul_add(x, 2.0 * c2)
            .mul_add(x, c1)
    }

    pub(super) fn at_center(&self) -> f64 {
        self.value(0.0)
    }

    pub(super) fn below(&self, fraction: f64) -> Option<bool> {
        let x = (fraction - self.center) / STEP_DAYS;
        (x.abs() <= RADIUS).then(|| self.value(x) < 0.0_f64)
    }

    fn point(&self, x: f64) -> HorizonPoint {
        HorizonPoint {
            fraction: x.mul_add(STEP_DAYS, self.center),
            above: self.value(x) > 0.0_f64,
            method: Method::Local(*self),
        }
    }

    fn extremum(&self, lower: f64, upper: f64, maximum: bool) -> HorizonPoint {
        let x = EventModel::bisect(lower, upper, !maximum, |t, _| Some(self.slope(t) < 0.0_f64));
        self.point(x)
    }

    pub(super) fn turning_point(&self, maximum: bool) -> HorizonPoint {
        self.extremum(-RADIUS, RADIUS, maximum)
    }

    // The inflection of the local cubic separates closely spaced extrema.
    pub(super) fn close_turns(&self, maximum_first: bool) -> Option<(HorizonPoint, HorizonPoint)> {
        let [_, _, quadratic, cubic, ..] = self.coefficients;
        let divisor = 3.0_f64 * cubic;
        if quadratic.abs() >= RADIUS * divisor.abs()
            || (self.slope(-RADIUS) < 0.0_f64) == maximum_first
            || (self.slope(RADIUS) < 0.0_f64) == maximum_first
        {
            return None;
        }
        let split = -quadratic / divisor;
        let slope = self.slope(split);
        let reversed = if maximum_first {
            slope < 0.0_f64
        } else {
            slope > 0.0_f64
        };
        if !reversed {
            // Separate bisections can leave a crossing between their last midpoints.
            let point = self.point(split);
            return Some((point, point));
        }
        Some((
            self.extremum(-RADIUS, split, maximum_first),
            self.extremum(split, RADIUS, !maximum_first),
        ))
    }
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::Curve;
    use crate::test_fixtures::assert_same_bits;

    #[test]
    fn monotone_curves_share_the_point_at_the_split() {
        // Both x³ and x³ + x cross zero without turning, as do their negatives.
        for (maximum_first, sign) in [(true, 1.0_f64), (false, -1.0_f64)] {
            for slope in [0.0_f64, sign] {
                let curve = Curve {
                    center: 0.0,
                    coefficients: [
                        0.0_f64, slope, 0.0_f64, sign, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64,
                    ],
                };
                let (left, right) = curve.close_turns(maximum_first).unwrap();
                assert_same_bits(left.fraction, right.fraction);
                assert_eq!(left.above, right.above);
            }
        }
    }

    #[test]
    fn a_single_turn_in_the_window_does_not_create_a_pair() {
        // The parabola turns at zero. The cubic turns at -1 and 5,
        // beyond the last sample on the right.
        let parabola = Curve {
            center: 0.0,
            coefficients: [
                -1.0_f64, 0.0_f64, 1.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64,
            ],
        };
        let cubic = Curve {
            center: 0.0,
            coefficients: [
                1.0_f64, -15.0_f64, -6.0_f64, 1.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64,
            ],
        };
        assert!(parabola.close_turns(false).is_none());
        assert!(cubic.close_turns(true).is_none());
        assert!(!parabola.turning_point(false).above);
        assert!(cubic.turning_point(true).above);
    }
}
