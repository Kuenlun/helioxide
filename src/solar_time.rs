// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Sun transit, sunrise and sunset for a given civil day. Appendix A.2.
//!
//! [`SolarDay::compute`] selects a transit from the input's local civil date.
//! Horizon crossings use their actual dates and can lie on an adjacent civil
//! day. Each crossing is optional independently at polar transitions.

mod grazing;

use core::fmt;

use crate::helper::{FULL_REVOLUTION_DEGREES, wrap_positive_period};
use crate::time::{SECONDS_PER_DAY, SpaTimeError, validate_spa_time};
use jiff::{SignedDuration, Timestamp, ZonedDateTime, tz::TimeZone};

use crate::geocentric::Ephemeris;
use crate::julian::{JulianDate, NANOS_PER_DAY, julian_parts};
use crate::sidereal::{sidereal_rate, sidereal_rotation};
use crate::spa::Observer;
use crate::{Horizon, SpaDateTime};

/// Solar disk radius `0.26667°` plus horizon refraction `0.5667°`, negated.
///
/// Appendix A.2 prints the rounded value `-0.8333°`; retain the full sum
/// `-0.83337°` consistently for events and atmospheric refraction.
pub const SUN_ELEVATION_AT_HORIZON_DEGREES: f64 = Horizon::STANDARD.elevation();

/// Earth's sidereal rotation rate `360.985647°/day` of equation A7.
const EARTH_SIDEREAL_DAILY_ROTATION_DEGREES: f64 = 360.985_647;

const HALF_REVOLUTION_DEGREES: f64 = 180.0;

/// Threshold above which interpolation differences are treated as a `360°`
/// wrap (step A.2.10). `2°` comfortably exceeds the diurnal motion of `α`
/// (`≤ ~1°/day`) and `δ` (`≤ ~0.4°/day`).
const INTERPOLATION_WRAP_THRESHOLD_DEGREES: f64 = 2.0;

/// `m₀ = (α₀ − σ − ν) / 360`, wrapped into `[0, 1)`. Equation A3.
#[inline]
#[must_use]
pub fn approximate_sun_transit_time(
    geocentric_right_ascension_at_0tt: f64,
    observer_longitude: f64,
    apparent_sidereal_time_at_0ut: f64,
) -> f64 {
    let raw =
        (geocentric_right_ascension_at_0tt - observer_longitude - apparent_sidereal_time_at_0ut)
            / FULL_REVOLUTION_DEGREES;
    wrap_positive_period(raw, 1.0)
}

/// Local hour angle `H₀` at sun centre `h'₀`, or `None` for polar day/night.
/// Equation A4.
#[inline]
#[must_use]
pub fn sunrise_sunset_local_hour_angle(
    observer_latitude: f64,
    geocentric_declination_at_0tt: f64,
    sun_horizon_elevation: f64,
) -> Option<f64> {
    let argument = horizon_angle_cosine(
        observer_latitude.to_radians().sin_cos(),
        geocentric_declination_at_0tt.to_radians().sin_cos(),
        sun_horizon_elevation.to_radians().sin(),
    );
    if !(-1.0_f64..=1.0_f64).contains(&argument) {
        return None;
    }
    Some(argument.acos().to_degrees())
}

fn horizon_angle_cosine(
    (sin_phi, cos_phi): (f64, f64),
    (sin_delta, cos_delta): (f64, f64),
    horizon_sine: f64,
) -> f64 {
    (-sin_phi).mul_add(sin_delta, horizon_sine) / (cos_phi * cos_delta)
}

/// `m₁ = m₀ − H₀ / 360`, wrapped into `[0, 1)`. Equation A5.
#[inline]
#[must_use]
pub fn approximate_sunrise_time(
    approximate_sun_transit_time: f64,
    sunrise_sunset_local_hour_angle: f64,
) -> f64 {
    wrap_positive_period(
        approximate_sun_transit_time - sunrise_sunset_local_hour_angle / FULL_REVOLUTION_DEGREES,
        1.0,
    )
}

/// `m₂ = m₀ + H₀ / 360`, wrapped into `[0, 1)`. Equation A6.
#[inline]
#[must_use]
pub fn approximate_sunset_time(
    approximate_sun_transit_time: f64,
    sunrise_sunset_local_hour_angle: f64,
) -> f64 {
    wrap_positive_period(
        approximate_sun_transit_time + sunrise_sunset_local_hour_angle / FULL_REVOLUTION_DEGREES,
        1.0,
    )
}

/// `νᵢ = ν + 360.985647 · mᵢ` (degrees, signed, not wrapped). Equation A7.
#[inline]
#[must_use]
pub const fn sidereal_time_at_event(
    apparent_sidereal_time_at_0ut: f64,
    approximate_event_time: f64,
) -> f64 {
    apparent_sidereal_time_at_0ut + EARTH_SIDEREAL_DAILY_ROTATION_DEGREES * approximate_event_time
}

/// `nᵢ = mᵢ + ΔT / 86_400`. Equation A8.
#[inline]
#[must_use]
pub const fn delta_t_corrected_event_time(
    approximate_event_time: f64,
    delta_t_seconds: f64,
) -> f64 {
    approximate_event_time + delta_t_seconds / SECONDS_PER_DAY
}

/// Three-point Stirling interpolation of an angular quantity at `nᵢ`,
/// folding `360°` wraps in the first differences (step A.2.10). Equations A9
/// and A10.
#[inline]
#[must_use]
pub fn interpolate_three_day_value(
    value_minus_one_day: f64,
    value_zero_day: f64,
    value_plus_one_day: f64,
    delta_t_corrected_event_time: f64,
) -> f64 {
    Interpolation::new(value_minus_one_day, value_zero_day, value_plus_one_day, 1.0)
        .value(delta_t_corrected_event_time)
}

// The value and the rate used in Newton's method share the differences
// from equations A9 and A10. Only polar declination needs a cubic term.
struct Interpolation {
    center: f64,
    slope: f64,
    curvature: f64,
    cubic: f64,
}

impl Interpolation {
    fn new(previous: f64, center: f64, next: f64, spacing: f64) -> Self {
        let before = wrap_interpolation_difference(center - previous);
        let after = wrap_interpolation_difference(next - center);
        let inverse = spacing.recip();
        Self {
            center,
            slope: (before + after) * (0.5_f64 * inverse),
            curvature: (after - before) * inverse.powi(2),
            cubic: 0.0,
        }
    }

    fn correct_polar_declination(&mut self, alpha_rate: f64) {
        // Uniform great-circle motion at the equator gives δ''' = -δ' α'².
        // Add c x (x² - h²) so all three samples stay fixed.
        self.cubic = -self.slope * alpha_rate.to_radians().powi(2) / 6.0_f64;
        self.slope = (-QUARTER_DAY * QUARTER_DAY).mul_add(self.cubic, self.slope);
    }

    fn value(&self, x: f64) -> f64 {
        self.cubic
            .mul_add(2.0_f64 * x, self.curvature)
            .mul_add(x * 0.5, self.slope)
            .mul_add(x, self.center)
    }

    fn rate(&self, x: f64) -> f64 {
        self.cubic
            .mul_add(3.0_f64 * x, self.curvature)
            .mul_add(x, self.slope)
    }

    fn drift(&self, offset: f64, radius: f64) -> f64 {
        let quadratic = self.cubic.abs().mul_add(
            3.0_f64.mul_add(offset.abs(), radius),
            0.5_f64 * self.curvature.abs(),
        );
        quadratic.mul_add(radius * radius, self.rate(offset).abs() * radius)
    }
}

fn wrap_interpolation_difference(diff: f64) -> f64 {
    if diff.abs() > INTERPOLATION_WRAP_THRESHOLD_DEGREES {
        FULL_REVOLUTION_DEGREES.mul_add(-(diff / FULL_REVOLUTION_DEGREES).round(), diff)
    } else {
        diff
    }
}

/// `H'ᵢ = νᵢ + σ − α'ᵢ`, wrapped into `(-180°, 180°]`. Equation A11.
#[inline]
#[must_use]
pub fn event_local_hour_angle(
    sidereal_time_at_event: f64,
    observer_longitude: f64,
    interpolated_right_ascension: f64,
) -> f64 {
    let raw = sidereal_time_at_event + observer_longitude - interpolated_right_ascension;
    signed_hour_angle(raw)
}

fn signed_hour_angle(raw: f64) -> f64 {
    let wrapped = crate::helper::limit_degrees(raw);
    if wrapped > HALF_REVOLUTION_DEGREES {
        wrapped - FULL_REVOLUTION_DEGREES
    } else {
        wrapped
    }
}

/// Event altitude in degrees, using the interpolated declination and hour angle (A12).
#[doc(inline)]
pub use crate::horizontal::topocentric_elevation_without_refraction as sun_altitude_at_event;

/// `T = m₀ − H'₀ / 360`. Equation A13.
#[inline]
#[must_use]
pub fn sun_transit_time(
    approximate_sun_transit_time: f64,
    event_local_hour_angle_at_transit: f64,
) -> f64 {
    approximate_sun_transit_time - event_local_hour_angle_at_transit / FULL_REVOLUTION_DEGREES
}

/// `R or S = mᵢ + (hᵢ − h'₀) / (360 · cos δ'ᵢ · cos φ · sin H'ᵢ)`.
/// Equation A14 (Newton step of `h(t) = h'₀`), applied with `i = 1` for
/// sunrise and `i = 2` for sunset per step A.2.15.
#[inline]
#[must_use]
pub fn sunrise_or_sunset_time(
    approximate_event_time: f64,
    sun_altitude_at_event: f64,
    sun_horizon_elevation: f64,
    interpolated_declination: f64,
    observer_latitude: f64,
    event_local_hour_angle: f64,
) -> f64 {
    let cos_delta = interpolated_declination.to_radians().cos();
    let cos_phi = observer_latitude.to_radians().cos();
    let sin_h = event_local_hour_angle.to_radians().sin();
    let denominator = FULL_REVOLUTION_DEGREES * cos_delta * cos_phi * sin_h;
    approximate_event_time + (sun_altitude_at_event - sun_horizon_elevation) / denominator
}

/// Sun transit and its associated rising and setting horizon crossings.
///
/// Each horizon crossing is optional independently, including polar transitions
/// with only one event. Events belong to the solar rotation around the selected
/// transit and can cross a civil date boundary. If the Sun crosses twice in
/// the same direction, the crossing adjacent to the daily maximum takes precedence.
#[derive(Debug, Clone, PartialEq)]
pub struct SolarDay {
    /// Solar noon in the input timezone.
    pub transit: ZonedDateTime,
    /// Sunrise in the input timezone, absent when no corresponding horizon crossing occurs.
    pub sunrise: Option<ZonedDateTime>,
    /// Sunset in the input timezone, absent when no corresponding horizon crossing occurs.
    pub sunset: Option<ZonedDateTime>,
    /// Sun altitude at transit (degrees, in `[-90°, 90°]`). Equation A12.
    pub sun_transit_altitude: f64,
    /// `H'₁` at sunrise (degrees). Equation A11. `None` for polar day/night.
    pub sunrise_hour_angle: Option<f64>,
    /// `H'₂` at sunset (degrees). Equation A11. `None` for polar day/night.
    pub sunset_hour_angle: Option<f64>,
}

impl SolarDay {
    /// Find solar noon on the input's local date and the adjacent horizon crossings.
    ///
    /// The solver refines the three-day interpolation in appendix A.2 on the
    /// actual event dates. It uses the standard horizon refraction and resolves
    /// ΔT from [observations or polynomials](crate::delta_t).
    ///
    /// # Errors
    /// Returns [`SpaTimeError`] for unsupported UTC years, invalid delta T,
    /// unrepresentable event times or a local date with no solar transit.
    pub fn compute(datetime: &SpaDateTime, observer: Observer) -> Result<Self, SpaTimeError> {
        Self::compute_with_horizon(datetime, observer, Horizon::STANDARD)
    }

    /// Compute the same sunrise, transit and sunset readout as [`Self::compute`]
    /// with an explicit `ΔT = TT − UT1` (seconds).
    ///
    /// # Errors
    /// Returns [`SpaTimeError`] for unsupported UTC years, invalid delta T,
    /// unrepresentable event times or a local date with no solar transit.
    pub fn compute_with_delta_t(
        datetime: &SpaDateTime,
        delta_t_seconds: f64,
        observer: Observer,
    ) -> Result<Self, SpaTimeError> {
        Self::compute_with_delta_t_and_horizon(
            datetime,
            delta_t_seconds,
            observer,
            Horizon::STANDARD,
        )
    }

    /// Find solar noon and the crossings of the selected horizon
    /// using [observed or estimated ΔT](crate::delta_t).
    ///
    /// # Errors
    /// Returns [`SpaTimeError`] for unsupported UTC years, invalid delta T,
    /// unrepresentable event times or a local date with no solar transit.
    pub fn compute_with_horizon(
        datetime: &SpaDateTime,
        observer: Observer,
        horizon: Horizon,
    ) -> Result<Self, SpaTimeError> {
        let delta_t = crate::delta_t::spa_delta_t(datetime.utc());
        Self::compute_with_delta_t_and_horizon(datetime, delta_t, observer, horizon)
    }

    /// Like [`Self::compute_with_horizon`] with explicit ΔT in seconds.
    ///
    /// # Errors
    /// Returns [`SpaTimeError`] for unsupported UTC years, invalid delta T,
    /// unrepresentable event times or a local date with no solar transit.
    pub fn compute_with_delta_t_and_horizon(
        datetime: &SpaDateTime,
        delta_t_seconds: f64,
        observer: Observer,
        horizon: Horizon,
    ) -> Result<Self, SpaTimeError> {
        validate_spa_time(datetime.utc(), delta_t_seconds)?;
        let tz = datetime.datetime().time_zone();
        let (utc_anchor, start) =
            local_civil_day_anchor(datetime.datetime()).ok_or(SpaTimeError::EventOutOfRange)?;
        let ut = start.add_seconds(datetime.dut1());
        let model = EventModel::new(ut, delta_t_seconds, observer, horizon);
        let transit_event = model.transit();
        let (sunrise_event, sunset_event) =
            model.horizon_events(transit_event, observer.latitude(), ut, delta_t_seconds);

        let day = Self::from_events(
            utc_anchor,
            tz,
            observer.latitude(),
            transit_event,
            sunrise_event,
            sunset_event,
        )?;
        if day.transit.date() != datetime.datetime().date() {
            return Err(SpaTimeError::EventOutOfRange);
        }
        Ok(day)
    }

    fn from_events(
        utc_anchor: DayStart,
        timezone: &TimeZone,
        latitude: f64,
        transit_event: RefinedEvent,
        sunrise_event: Option<RefinedEvent>,
        sunset_event: Option<RefinedEvent>,
    ) -> Result<Self, SpaTimeError> {
        let to_datetime = |fraction| event_datetime(utc_anchor, timezone, fraction);

        let sun_transit_altitude = sun_altitude_at_event(
            latitude,
            transit_event.declination,
            transit_event.local_hour_angle,
        );

        Ok(Self {
            transit: to_datetime(transit_event.fraction_of_day)?,
            sunrise: sunrise_event
                .map(|r| to_datetime(r.fraction_of_day))
                .transpose()?,
            sunset: sunset_event
                .map(|s| to_datetime(s.fraction_of_day))
                .transpose()?,
            sun_transit_altitude,
            sunrise_hour_angle: sunrise_event.map(|r| r.local_hour_angle),
            sunset_hour_angle: sunset_event.map(|s| s.local_hour_angle),
        })
    }
}

fn event_datetime(
    utc_anchor: DayStart,
    timezone: &TimeZone,
    fraction_of_day: f64,
) -> Result<ZonedDateTime, SpaTimeError> {
    if !(-1.0_f64..=2.0_f64).contains(&fraction_of_day) {
        return Err(SpaTimeError::EventOutOfRange);
    }
    let nanos = (fraction_of_day * NANOS_PER_DAY).round();
    match utc_anchor {
        DayStart::Gregorian(timestamp) => {
            #[expect(
                clippy::cast_possible_truncation,
                clippy::as_conversions,
                reason = "The rounded interval [-1, 2] days fits in i64 nanoseconds."
            )]
            let elapsed = SignedDuration::from_nanos(nanos as i64);
            timestamp
                .checked_add(elapsed)
                .ok()
                .map(|instant| instant.to_zoned_datetime(timezone.clone()))
        }
        DayStart::Historical(start) => {
            let clock = ((start.phase + 0.5_f64) * NANOS_PER_DAY).round();
            crate::julian::calendar_datetime(start.noon, clock + nanos)
                .and_then(|utc| crate::julian::project_calendar_datetime(utc, timezone))
        }
    }
    .ok_or(SpaTimeError::EventOutOfRange)
}

impl fmt::Display for SolarDay {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.sunrise {
            Some(sunrise) => writeln!(f, "Sunrise:                {sunrise}")?,
            None => writeln!(f, "Sunrise:                none (no horizon crossing)")?,
        }
        writeln!(f, "Sun transit:            {}", self.transit)?;
        match &self.sunset {
            Some(sunset) => writeln!(f, "Sunset:                 {sunset}")?,
            None => writeln!(f, "Sunset:                 none (no horizon crossing)")?,
        }
        match self.sunrise_hour_angle {
            Some(hour_angle) => writeln!(f, "Sunrise hour angle:     {hour_angle}°")?,
            None => writeln!(f, "Sunrise hour angle:     none (no horizon crossing)")?,
        }
        match self.sunset_hour_angle {
            Some(hour_angle) => writeln!(f, "Sunset hour angle:      {hour_angle}°")?,
            None => writeln!(f, "Sunset hour angle:      none (no horizon crossing)")?,
        }
        write!(f, "Sun transit altitude:   {}°", self.sun_transit_altitude)
    }
}

/// Forty iterations suffice for the direct and daily ephemerides.
const EVENT_REFINEMENT_STEPS: usize = 40;
/// Reusing local samples resolves a 1.5-day bracket below a nanosecond.
const LOCAL_REFINEMENT_STEPS: usize = 50;
/// Ordinary crossings converge quickly; bisection remains the bounded fallback.
const NEWTON_REFINEMENT_STEPS: usize = 6;
const EVENT_TIME_TOLERANCE_DAYS: f64 = 0.000_000_125 / SECONDS_PER_DAY;
/// Four A13 corrections resolve the transit to within the interpolation error.
const TRANSIT_REFINEMENT_STEPS: usize = 4;
/// Bound the difference from mean noon, including up to one day of TT offset.
const NOON_MARGIN_DAYS: f64 = 8.0 / FULL_REVOLUTION_DEGREES;
const SEARCH_RADIUS: f64 = 0.75;
const QUARTER_DAY: f64 = 0.25;
const MAX_DAILY_DECLINATION_CHANGE_DEGREES: f64 = 0.5;
const SPA_UNCERTAINTY_DEGREES: f64 = 0.0003;
/// Direct sine residual below which a grazing crossing needs extra precision.
const GRAZING_RESIDUAL_SINE: f64 = 1.0e-9;

#[derive(Debug, Clone, Copy)]
struct RefinedEvent {
    fraction_of_day: f64,
    local_hour_angle: f64,
    declination: f64,
}

#[derive(Clone, Copy)]
struct HorizonPoint {
    fraction: f64,
    above: bool,
    method: Method,
}

#[derive(Clone, Copy)]
enum Method {
    Interpolated,
    Direct,
    Local(grazing::Curve),
}

struct EventModel {
    sidereal: f64,
    rotation: f64,
    center: f64,
    mean_alpha: Interpolation,
    delta: Interpolation,
    latitude_sin_cos: (f64, f64),
    horizon: Horizon,
    arc: f64,
    longitude: f64,
}

impl EventModel {
    fn new(ut: JulianDate, delta_t: f64, observer: Observer, horizon: Horizon) -> Self {
        let start = ut.add_seconds(delta_t);
        let sidereal = sidereal_rotation(ut.days_since_j2000(0.0), ut.phase);
        let longitude = observer.longitude();
        // Near midnight, the true transit can belong to a different rotation
        // than mean noon. Anchor it at the start of the civil day.
        let mean_noon = wrap_positive_period(-ut.phase - longitude / FULL_REVOLUTION_DEGREES, 1.0);
        let margin = NOON_MARGIN_DAYS;
        let center = if (margin..=1.0_f64 - margin).contains(&mean_noon) {
            mean_noon
        } else {
            approximate_sun_transit_time(event_coordinates(start, 0.0).0, longitude, sidereal)
        };
        let (alpha, delta) = event_coordinates(start, center);
        let latitude_sin_cos = observer.latitude().to_radians().sin_cos();
        // Fix the interpolation nodes so changing the horizon preserves solar noon.
        // Seed Newton at the requested horizon to avoid extra iterations.
        let declination_sin_cos = delta.to_radians().sin_cos();
        let crossing_arc = |target: Horizon| {
            let cosine = horizon_angle_cosine(latitude_sin_cos, declination_sin_cos, target.sine);
            cosine.clamp(-1.0, 1.0).acos() / std::f64::consts::TAU
        };
        let standard_arc = crossing_arc(Horizon::STANDARD);
        let arc = if horizon == Horizon::STANDARD {
            standard_arc
        } else {
            crossing_arc(horizon)
        };
        // Near a pole the seasonal motion can exceed the daily amplitude.
        // Sample near the turns in the altitude rate instead of using a fixed declination.
        let seasonal = observer.latitude().abs() >= 90.0_f64 - MAX_DAILY_DECLINATION_CHANGE_DEGREES;
        let spacing = if seasonal {
            QUARTER_DAY
        } else if standard_arc > margin {
            standard_arc
        } else {
            0.5_f64
        };
        let (previous_alpha, previous_delta) = event_coordinates(start, center - spacing);
        let (next_alpha, next_delta) = event_coordinates(start, center + spacing);
        let mean_alpha = Interpolation::new(previous_alpha, alpha, next_alpha, spacing);
        let mut declination = Interpolation::new(previous_delta, delta, next_delta, spacing);
        if seasonal {
            declination.correct_polar_declination(mean_alpha.slope);
        }
        Self {
            sidereal,
            rotation: sidereal_rate(ut.century_at(0.0)),
            center,
            mean_alpha,
            delta: declination,
            latitude_sin_cos,
            horizon,
            arc,
            longitude,
        }
    }

    fn local_sidereal(&self, fraction: f64) -> f64 {
        self.rotation.mul_add(fraction, self.sidereal) + self.longitude
    }

    fn hour_angle(&self, fraction: f64) -> f64 {
        self.local_sidereal(fraction) - self.mean_alpha.value(fraction - self.center)
    }

    fn coordinates_at(&self, fraction: f64) -> RefinedEvent {
        RefinedEvent {
            fraction_of_day: fraction,
            local_hour_angle: signed_hour_angle(self.hour_angle(fraction)),
            declination: self.delta.value(fraction - self.center),
        }
    }

    fn altitude_sine_at(&self, fraction: f64) -> f64 {
        self.altitude_sine_and_rate_at(fraction).0
    }

    fn altitude_rate_at(&self, fraction: f64) -> f64 {
        self.altitude_sine_and_rate_at(fraction).1
    }

    // The derivative of sin(altitude) has the same sign as the altitude rate.
    #[inline]
    fn altitude_sine_and_rate_at(&self, fraction: f64) -> (f64, f64) {
        let offset = fraction - self.center;
        let (sin_phi, cos_phi) = self.latitude_sin_cos;
        let (sin_delta, cos_delta) = self.delta.value(offset).to_radians().sin_cos();
        let (sin_hour, cos_hour) = self.hour_angle(fraction).to_radians().sin_cos();
        let declination_rate = self.delta.rate(offset).to_radians();
        let hour_rate = (self.rotation - self.mean_alpha.rate(offset)).to_radians();
        let altitude_sine = self.projected_sine((sin_delta, cos_delta), cos_hour);
        let rate = (cos_phi * cos_delta * sin_hour).mul_add(
            -hour_rate,
            declination_rate * (cos_phi * sin_delta).mul_add(-cos_hour, sin_phi * cos_delta),
        );
        (altitude_sine, rate)
    }

    fn meridian(&self, mut fraction: f64, target: f64) -> f64 {
        for _ in 0..TRANSIT_REFINEMENT_STEPS {
            let error = signed_hour_angle(self.hour_angle(fraction) - target);
            fraction = sun_transit_time(fraction, error);
        }
        fraction
    }

    fn transit(&self) -> RefinedEvent {
        self.coordinates_at(self.meridian(self.center, 0.0))
    }

    fn direct_coordinates(&self, start: JulianDate, fraction: f64) -> RefinedEvent {
        let (alpha, declination) = event_coordinates(start, fraction);
        RefinedEvent {
            fraction_of_day: fraction,
            local_hour_angle: signed_hour_angle(self.local_sidereal(fraction) - alpha),
            declination,
        }
    }

    fn direct_altitude_sine(&self, start: JulianDate, fraction: f64) -> f64 {
        let event = self.direct_coordinates(start, fraction);
        self.projected_sine(
            event.declination.to_radians().sin_cos(),
            event.local_hour_angle.to_radians().cos(),
        )
    }

    fn projected_sine(&self, (sin_delta, cos_delta): (f64, f64), cos_hour: f64) -> f64 {
        let (sin_phi, cos_phi) = self.latitude_sin_cos;
        (cos_phi * cos_delta).mul_add(cos_hour, sin_phi * sin_delta)
    }

    fn point(&self, day: &grazing::Day, fraction: f64, maximum: bool) -> HorizonPoint {
        let mut height = self.altitude_sine_at(fraction);
        // Sine changes by at most the angular displacement in radians.
        let method = if (height - self.horizon.sine).abs() <= SPA_UNCERTAINTY_DEGREES.to_radians() {
            height = self.direct_altitude_sine(day.ut.add_seconds(day.delta_t), fraction);
            if (height - self.horizon.sine).abs() <= GRAZING_RESIDUAL_SINE {
                return day.curve(fraction).turning_point(maximum);
            }
            Method::Direct
        } else {
            Method::Interpolated
        };
        HorizonPoint {
            fraction,
            above: height > self.horizon.sine,
            method,
        }
    }

    fn lower_transit(
        &self,
        ut: JulianDate,
        delta_t: f64,
        latitude: f64,
        estimate: f64,
    ) -> HorizonPoint {
        let fraction = self.meridian(estimate, HALF_REVOLUTION_DEGREES);
        let delta = self.delta.value(fraction - self.center);
        let height = (latitude + delta).abs() - 90.0_f64;
        if (height - self.horizon.elevation()).abs() > SPA_UNCERTAINTY_DEGREES {
            return HorizonPoint {
                fraction,
                above: height > self.horizon.elevation(),
                method: Method::Interpolated,
            };
        }

        // Adjacent days fit different polynomials. Resolve a close call from
        // the same mean solar midnight so both see the same horizon side.
        let phase = 0.5_f64 - self.longitude / FULL_REVOLUTION_DEGREES;
        let shift = (ut.phase + estimate - phase).round();
        let midnight = JulianDate {
            noon: ut.noon + shift,
            phase,
        };
        let start = midnight.add_seconds(delta_t);
        let sidereal = sidereal_rotation(midnight.days_since_j2000(0.0), phase);
        let rotation = sidereal_rate(midnight.century_at(0.0));
        let mut offset = 0.0_f64;
        for _ in 0..TRANSIT_REFINEMENT_STEPS {
            let (alpha, _) = event_coordinates(start, offset);
            let hour = rotation.mul_add(offset, sidereal) + self.longitude - alpha;
            offset = sun_transit_time(offset, signed_hour_angle(hour - HALF_REVOLUTION_DEGREES));
        }
        let (_, delta) = event_coordinates(start, offset);
        HorizonPoint {
            fraction: shift + (phase - ut.phase) + offset,
            above: (latitude + delta).abs() - 90.0_f64 > self.horizon.elevation(),
            method: Method::Direct,
        }
    }

    fn horizon_events(
        &self,
        noon: RefinedEvent,
        latitude: f64,
        ut: JulianDate,
        delta_t: f64,
    ) -> (Option<RefinedEvent>, Option<RefinedEvent>) {
        let transit = noon.fraction_of_day;
        // A polar day or night needs no extrema search.
        let offset = transit - self.center;
        let drift = self.delta.drift(offset, SEARCH_RADIUS);
        let meridian = 90.0_f64 - (latitude - noon.declination).abs();
        let opposite = (latitude + noon.declination).abs() - 90.0_f64;
        let horizon = self.horizon.elevation();
        if meridian + drift < horizon - SPA_UNCERTAINTY_DEGREES
            || opposite - drift > horizon + SPA_UNCERTAINTY_DEGREES
        {
            return (None, None);
        }

        let lower = transit - 0.5_f64;
        let upper = transit + 0.5_f64;
        // Bound the departure from the opposite meridian after half a day.
        let residual = noon.local_hour_angle.abs() + SPA_UNCERTAINTY_DEGREES;
        let rate = self.rotation - FULL_REVOLUTION_DEGREES - self.mean_alpha.rate(offset);
        let phase = self
            .mean_alpha
            .curvature
            .abs()
            .mul_add(0.125, rate.abs().mul_add(0.5, residual));
        let separated = meridian - residual > horizon && opposite + drift + phase < horizon;
        if separated {
            // A4 to A6 give a close initial estimate. Keep the date offset
            // when either crossing falls outside this civil day.
            let offset = self.arc;
            return (
                Some(self.refine_crossing(lower, transit, transit - offset, true)),
                Some(self.refine_crossing(transit, upper, transit + offset, false)),
            );
        }

        let lower = self.lower_transit(ut, delta_t, latitude, lower);
        let upper = self.lower_transit(ut, delta_t, latitude, upper);

        // Close to a pole the seasonal motion can dominate the daily rotation.
        let morning = transit - QUARTER_DAY;
        let evening = transit + QUARTER_DAY;
        let early = self.altitude_sine_and_rate_at(morning);
        let late = self.altitude_sine_and_rate_at(evening);
        let day = grazing::Day {
            ut,
            delta_t,
            latitude,
            longitude: self.longitude,
            horizon: self.horizon,
        };
        let (before, center, after) =
            if let Some((minimum, maximum)) = self.close_turns(&day, morning, early, false) {
                (minimum, maximum, upper)
            } else if let Some((maximum, minimum)) = self.close_turns(&day, evening, late, true) {
                (lower, maximum, minimum)
            } else if early.1 * late.1 > 0.0_f64 {
                return if early.1 > 0.0_f64 {
                    (self.crossing(&day, lower, upper, true), None)
                } else {
                    (None, self.crossing(&day, lower, upper, false))
                };
            } else {
                (
                    self.minimum(&day, lower, morning),
                    self.bracket(&day, morning, evening, true),
                    self.minimum(&day, upper, evening),
                )
            };

        // Seasonal drift can put two crossings on the same side of transit.
        // Prefer those adjacent to the maximum, including on three-event days.
        (
            self.crossing(&day, before, center, true)
                .or_else(|| self.crossing(&day, after, upper, true)),
            self.crossing(&day, center, after, false)
                .or_else(|| self.crossing(&day, lower, before, false)),
        )
    }

    fn minimum(&self, day: &grazing::Day, boundary: HorizonPoint, quarter: f64) -> HorizonPoint {
        // Search inward only while the altitude is decreasing.
        let edge = boundary.fraction;
        if !boundary.above || self.altitude_rate_at(edge) * (quarter - edge) >= 0.0_f64 {
            boundary
        } else {
            self.bracket(day, edge.min(quarter), edge.max(quarter), false)
        }
    }

    // When the seasonal and rotational rates cancel, the maximum and minimum
    // can be separated by a fraction of a second.
    fn close_turns(
        &self,
        day: &grazing::Day,
        quarter: f64,
        (height, rate): (f64, f64),
        maximum_first: bool,
    ) -> Option<(HorizonPoint, HorizonPoint)> {
        let margin = SPA_UNCERTAINTY_DEGREES.to_radians();
        if (height - self.horizon.sine).abs() > margin || rate.abs() > margin {
            return None;
        }
        day.curve(quarter).close_turns(maximum_first)
    }

    fn crossing(
        &self,
        day: &grazing::Day,
        lower: HorizonPoint,
        upper: HorizonPoint,
        rising: bool,
    ) -> Option<RefinedEvent> {
        if lower.above == rising || upper.above != rising {
            return None;
        }
        // Keep the search on the ephemeris that established the sign.
        let mut curve = match (&lower.method, &upper.method) {
            (Method::Interpolated, Method::Interpolated) => {
                let middle = f64::midpoint(lower.fraction, upper.fraction);
                return Some(self.refine_crossing(lower.fraction, upper.fraction, middle, rising));
            }
            (Method::Local(value), _) | (_, Method::Local(value)) => Some(*value),
            _ => None,
        };
        let start = day.ut.add_seconds(day.delta_t);
        let time = Self::bisect(lower.fraction, upper.fraction, rising, |t, step| {
            if let Some(below) = curve.as_ref().and_then(|local| local.below(t)) {
                return Some(below);
            }
            if step >= EVENT_REFINEMENT_STEPS {
                return None;
            }
            let residual = self.direct_altitude_sine(start, t) - self.horizon.sine;
            // A shallow crossing can lie beyond the extremum's sample window.
            // Recenter when the daily rotation cannot distinguish the slope
            // from a stationary horizon within the angular uncertainty.
            if residual.abs() <= GRAZING_RESIDUAL_SINE
                && self.altitude_rate_at(t).abs()
                    <= std::f64::consts::TAU * SPA_UNCERTAINTY_DEGREES.to_radians()
            {
                let local = day.curve(t);
                curve = Some(local);
                return Some(local.at_center() < 0.0_f64);
            }
            Some(residual < 0.0_f64)
        });
        Some(self.direct_coordinates(start, time))
    }

    fn refine_crossing(
        &self,
        mut lower: f64,
        mut upper: f64,
        mut estimate: f64,
        rising: bool,
    ) -> RefinedEvent {
        for _ in 0..NEWTON_REFINEMENT_STEPS {
            let (height, rate) = self.altitude_sine_and_rate_at(estimate);
            let residual = height - self.horizon.sine;
            if residual == 0.0_f64 {
                return self.coordinates_at(estimate);
            }
            let candidate = estimate - residual / rate;
            if (candidate - estimate).abs() <= EVENT_TIME_TOLERANCE_DAYS {
                return self.coordinates_at(candidate.clamp(lower, upper));
            }
            if (height < self.horizon.sine) == rising {
                lower = estimate;
            } else {
                upper = estimate;
            }
            // Bisect when a near-zero slope would repeat an endpoint or
            // send Newton outside the updated bracket.
            estimate = if candidate > lower && candidate < upper {
                candidate
            } else {
                f64::midpoint(lower, upper)
            };
        }
        self.coordinates_at(Self::bisect(lower, upper, rising, |t, step| {
            (step < EVENT_REFINEMENT_STEPS).then(|| self.altitude_sine_at(t) < self.horizon.sine)
        }))
    }

    fn bisect(
        mut lower: f64,
        mut upper: f64,
        rising: bool,
        mut below: impl FnMut(f64, usize) -> Option<bool>,
    ) -> f64 {
        for step in 0..LOCAL_REFINEMENT_STEPS {
            let middle = f64::midpoint(lower, upper);
            let Some(side) = below(middle, step) else {
                return middle;
            };
            if side == rising {
                lower = middle;
            } else {
                upper = middle;
            }
        }
        f64::midpoint(lower, upper)
    }

    // Bisect the change of slope. Once a point safely brackets a crossing,
    // the precise location of the extremum no longer matters.
    fn bracket(
        &self,
        day: &grazing::Day,
        mut lower: f64,
        mut upper: f64,
        maximum: bool,
    ) -> HorizonPoint {
        let margin = SPA_UNCERTAINTY_DEGREES.to_radians();
        for _ in 0..EVENT_REFINEMENT_STEPS {
            let fraction = f64::midpoint(lower, upper);
            let (height, rate) = self.altitude_sine_and_rate_at(fraction);
            let clearance = if maximum {
                height - self.horizon.sine
            } else {
                self.horizon.sine - height
            };
            if clearance > margin {
                return HorizonPoint {
                    fraction,
                    above: maximum,
                    method: Method::Interpolated,
                };
            }
            if (rate > 0.0_f64) == maximum {
                lower = fraction;
            } else {
                upper = fraction;
            }
        }
        self.point(day, f64::midpoint(lower, upper), maximum)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum DayStart {
    Gregorian(Timestamp),
    Historical(JulianDate),
}

fn local_civil_day_anchor(datetime: &ZonedDateTime) -> Option<(DayStart, JulianDate)> {
    let start = datetime.start_of_day().ok()?;
    // Apply the offset on the mixed calendar. The preceding UTC evening can
    // fall on a Julian leap day or on October 4 just before the reform.
    let utc = julian_parts(start.datetime(), -f64::from(start.offset().seconds()));
    if !utc.noon.is_finite() {
        return None;
    }
    let anchor = if crate::julian::is_fully_gregorian_year(start.year()) {
        DayStart::Gregorian(start.timestamp())
    } else {
        DayStart::Historical(utc)
    };
    Some((anchor, utc))
}

// Interpolate α - Δψ cos ε against mean sidereal time. Each sample
// supplies its own equation of the equinoxes, including across midnight.
fn event_coordinates(start: JulianDate, offset_days: f64) -> (f64, f64) {
    let sun = Ephemeris::at(start.century_at(offset_days));
    let mean_alpha = (-sun.nutation_longitude)
        .mul_add(sun.true_obliquity.to_radians().cos(), sun.right_ascension);
    (mean_alpha, sun.declination)
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::{
        DayStart, EARTH_SIDEREAL_DAILY_ROTATION_DEGREES, SPA_UNCERTAINTY_DEGREES,
        SUN_ELEVATION_AT_HORIZON_DEGREES, SolarDay, approximate_sun_transit_time,
        approximate_sunrise_time, approximate_sunset_time, delta_t_corrected_event_time,
        event_local_hour_angle, interpolate_three_day_value, sidereal_time_at_event,
        sun_altitude_at_event, sun_transit_time, sunrise_or_sunset_time,
        sunrise_sunset_local_hour_angle, wrap_interpolation_difference,
    };
    use crate::spa::Observer;
    use crate::test_fixtures::{
        REFERENCE_DELTA_T_SECONDS, assert_display_errors, assert_same_bits, reference_datetime,
        reference_observer, utc,
    };
    use crate::{SpaDateTime, julian};
    use jiff::{
        SignedDuration, Timestamp, ZonedDateTime,
        civil::date,
        tz::{Offset, TimeZone},
    };

    fn right_ascension_and_declination(day: f64) -> (f64, f64) {
        let sun = super::Ephemeris::at(julian::julian_ephemeris_century(day));
        (sun.right_ascension, sun.declination)
    }

    fn reference_solar_day() -> SolarDay {
        SolarDay::compute_with_delta_t(
            &reference_datetime(),
            REFERENCE_DELTA_T_SECONDS,
            reference_observer(),
        )
        .unwrap()
    }

    #[test]
    fn appendix_a2_reproduces_the_wrapped_ut_times_in_table_a5_1() {
        let midnight = SpaDateTime::new(utc(2003, 10, 17, 0, 0, 0));
        let site = reference_observer();
        let sun =
            crate::SolarPosition::compute_with_delta_t(&midnight, REFERENCE_DELTA_T_SECONDS, site)
                .unwrap();
        let jd = sun.julian_day;
        let [(a0, d0), (a1, d1), (a2, d2)] =
            [jd - 1.0_f64, jd, jd + 1.0_f64].map(right_ascension_and_declination);
        let sidereal = sun.apparent_sidereal_time;
        let horizon = -0.8333_f64; // Rounded as in equation A4.
        let noon = approximate_sun_transit_time(a1, site.longitude(), sidereal);
        let arc = sunrise_sunset_local_hour_angle(site.latitude(), d1, horizon).unwrap();
        let coordinates = |fraction| {
            let time = delta_t_corrected_event_time(fraction, REFERENCE_DELTA_T_SECONDS);
            let alpha = interpolate_three_day_value(a0, a1, a2, time);
            let delta = interpolate_three_day_value(d0, d1, d2, time);
            let angle = event_local_hour_angle(
                sidereal_time_at_event(sidereal, fraction),
                site.longitude(),
                alpha,
            );
            (angle, delta)
        };
        let crossing = |fraction| {
            let (angle, delta) = coordinates(fraction);
            let altitude = sun_altitude_at_event(site.latitude(), delta, angle);
            sunrise_or_sunset_time(fraction, altitude, horizon, delta, site.latitude(), angle)
        };
        let transit = sun_transit_time(noon, coordinates(noon).0);
        let rise = crossing(approximate_sunrise_time(noon, arc));
        let set = crossing(approximate_sunset_time(noon, arc));
        // Compare seconds since midnight against both the printed table and
        // NREL's calculation with the same rounded horizon as equation A4.
        for (fraction, printed, reference) in [
            (transit, 67_564.97_f64, 67_564.962_106_f64),
            (rise, 47_563.46_f64, 47_563.462_091_f64),
            (set, 1_219.19_f64, 1_219.177_212_f64),
        ] {
            let actual = fraction * crate::time::SECONDS_PER_DAY;
            assert!((actual - reference).abs() < 1e-6_f64);
            assert!((actual - printed).abs() < 0.02_f64);
        }
    }

    #[test]
    fn reference_site_events_use_their_actual_horizon_crossing_dates() {
        let day = reference_solar_day();
        // The setting crossing falls on October 18 UTC, beyond the example's UTC date.
        for (event, instant, millis) in [
            (day.sunrise.unwrap(), utc(2003, 10, 17, 13, 12, 43), 460),
            (day.transit, utc(2003, 10, 17, 18, 46, 4), 970),
            (day.sunset.unwrap(), utc(2003, 10, 18, 0, 18, 51), 740),
        ] {
            let expected = instant + SignedDuration::from_millis(millis);
            assert!(event.duration_since(&expected).as_millis().abs() < 50);
        }
    }

    #[test]
    fn solar_day_orders_sunrise_before_transit_before_sunset() {
        let day = reference_solar_day();
        let sunrise = day.sunrise.unwrap();
        let sunset = day.sunset.unwrap();
        assert!(sunrise < day.transit);
        assert!(day.transit < sunset);
    }

    #[test]
    fn solar_day_preserves_input_timezone() {
        let madrid_dt = SpaDateTime::new(
            date(2003, 10, 17)
                .at(21, 30, 30, 0)
                .in_tz("Europe/Madrid")
                .unwrap(),
        );
        let day = SolarDay::compute_with_delta_t(
            &madrid_dt,
            REFERENCE_DELTA_T_SECONDS,
            reference_observer(),
        )
        .unwrap();

        for (event, expected) in [
            (
                day.sunrise.unwrap(),
                date(2003, 10, 17).at(15, 12, 43, 460_000_000),
            ),
            (day.transit, date(2003, 10, 17).at(20, 46, 4, 970_000_000)),
            (
                day.sunset.unwrap(),
                date(2003, 10, 18).at(2, 18, 51, 740_000_000),
            ),
        ] {
            assert_eq!(event.time_zone(), madrid_dt.datetime().time_zone());
            assert!(event.datetime().duration_since(expected).as_millis().abs() < 100);
        }
    }

    #[test]
    fn solar_day_anchors_on_input_local_civil_date() {
        let morning = SpaDateTime::new(
            date(2003, 10, 17)
                .at(9, 0, 0, 0)
                .in_tz("Europe/Madrid")
                .unwrap(),
        );
        let early = SpaDateTime::new(
            date(2003, 10, 17)
                .at(1, 0, 0, 0)
                .in_tz("Europe/Madrid")
                .unwrap(),
        );
        let day_morning = SolarDay::compute_with_delta_t(
            &morning,
            REFERENCE_DELTA_T_SECONDS,
            reference_observer(),
        )
        .unwrap();
        let day_early =
            SolarDay::compute_with_delta_t(&early, REFERENCE_DELTA_T_SECONDS, reference_observer())
                .unwrap();
        assert!(
            day_morning
                .transit
                .duration_since(&day_early.transit)
                .as_millis()
                .abs()
                < 1_000,
        );
        assert_eq!(day_morning.transit.date(), date(2003, 10, 17),);
    }

    #[test]
    fn solar_day_handles_ambiguous_local_midnight_on_dst_fall_back() {
        // Azores fall back at 01:00 LST on 2003-10-26: midnight is ambiguous.

        let dt = SpaDateTime::new(
            date(2003, 10, 26)
                .at(12, 0, 0, 0)
                .in_tz("Atlantic/Azores")
                .unwrap(),
        );
        let observer = Observer::try_new(37.741, -25.668, 50.0, 1015.0, 18.0).unwrap();
        let day = SolarDay::compute_with_delta_t(&dt, REFERENCE_DELTA_T_SECONDS, observer).unwrap();
        assert!(day.sunrise.unwrap() < day.transit);
        assert!(day.transit < day.sunset.unwrap());
    }

    #[test]
    fn solar_day_handles_skipped_local_midnight_on_dst_spring_forward() {
        // Sao_Paulo sprang forward at midnight 2017-10-15: no UT representation.

        let dt = SpaDateTime::new(
            date(2017, 10, 15)
                .at(12, 0, 0, 0)
                .in_tz("America/Sao_Paulo")
                .unwrap(),
        );
        assert_eq!(
            super::local_civil_day_anchor(dt.datetime()).unwrap().0,
            DayStart::Gregorian(utc(2017, 10, 15, 3, 0, 0).timestamp())
        );
        let observer = Observer::try_new(-23.533, -46.625, 760.0, 1010.0, 22.0).unwrap();
        let day = SolarDay::compute_with_delta_t(&dt, REFERENCE_DELTA_T_SECONDS, observer).unwrap();
        assert!(day.sunrise.unwrap() < day.transit);
        assert!(day.transit < day.sunset.unwrap());
    }

    #[test]
    fn transit_just_before_midnight_stays_on_the_selected_date() {
        // Direct evaluation at 55 decimal digits brackets these zeros of H
        // to within 1 µs. Rounding to milliseconds changes the date of the first one.
        for (year, date, longitude, micros) in [
            (2026, 1, 179.479_217_453_923_38_f64, 250),
            (2026, 1, 179.479_224_744_797_5_f64, 2_000),
            (5999, 5, -179.519_861_266_103_36_f64, 650),
        ] {
            let time = SpaDateTime::new(utc(year, 6, date, 12, 0, 0));
            let site = Observer::try_at_sea_level_isa(0.0, longitude).unwrap();
            let day = SolarDay::compute_with_delta_t(&time, 67.0, site).unwrap();
            let end = utc(year, 6, date + 1, 0, 0, 0);
            let elapsed = end.duration_since(&day.transit);
            assert!(
                (elapsed - SignedDuration::from_micros(micros)).abs()
                    < SignedDuration::from_micros(2)
            );
        }
    }

    #[test]
    fn transit_rotation_includes_the_ephemeris_time_offset() {
        // Mean noon is 20.2 minutes after midnight. With TT one day behind
        // UT1 the Sun has already passed the meridian at the start of the day.
        let time = SpaDateTime::new(utc(2026, 11, 3, 12, 0, 0));
        let site = Observer::try_at_sea_level_isa(0.0, 174.95).unwrap();
        let day = SolarDay::compute_with_delta_t(&time, -86_400.0, site).unwrap();
        let expected = utc(2026, 11, 3, 23, 59, 48) + SignedDuration::from_micros(474_090);
        assert!(day.transit.duration_since(&expected).abs() < SignedDuration::from_micros(2));
    }

    #[test]
    fn transit_two_milliseconds_after_midnight_belongs_to_the_next_date() {
        let time = SpaDateTime::new(utc(2026, 6, 21, 12, 0, 0));
        let site = Observer::try_at_sea_level_isa(0.0, -179.518_426_702_948_4).unwrap();
        assert_eq!(
            SolarDay::compute_with_delta_t(&time, 67.0, site),
            Err(crate::SpaTimeError::EventOutOfRange)
        );
    }

    #[test]
    fn a_civil_day_can_have_no_transit() {
        for (day, zone, longitude) in [
            (date(2026, 3, 29), "Europe/Madrid", -155.0_f64),
            (date(2017, 10, 15), "America/Sao_Paulo", 142.0_f64),
            (date(2026, 12, 25), "UTC", 180.0_f64),
        ] {
            let time = SpaDateTime::new(day.at(12, 0, 0, 0).in_tz(zone).unwrap());
            let site = Observer::try_at_sea_level_isa(0.0, longitude).unwrap();
            assert_eq!(
                SolarDay::compute_with_delta_t(&time, 69.1, site),
                Err(crate::SpaTimeError::EventOutOfRange)
            );
        }
    }

    #[test]
    fn solar_day_propagates_dut1_into_event_times() {
        let zero = SolarDay::compute_with_delta_t(
            &reference_datetime(),
            REFERENCE_DELTA_T_SECONDS,
            reference_observer(),
        )
        .unwrap();
        let with_dut1 = SolarDay::compute_with_delta_t(
            &reference_datetime().try_with_dut1(0.5).unwrap(),
            REFERENCE_DELTA_T_SECONDS,
            reference_observer(),
        )
        .unwrap();
        let shift_ms = with_dut1.transit.duration_since(&zero.transit).as_millis();
        // UT1 leads UTC by DUT1, so the UTC clock reads the event earlier.
        assert!((shift_ms - -500).abs() < 50);
    }

    #[test]
    fn solar_day_polar_night_returns_none() {
        let polar = Observer::try_new(80.0, 0.0, 0.0, 1010.0, -20.0).unwrap();
        let solstice = SpaDateTime::new(utc(2026, 12, 21, 12, 0, 0));
        let day = SolarDay::compute_with_delta_t(&solstice, 70.0, polar).unwrap();
        assert!(day.sunrise.is_none());
        assert!(day.sunset.is_none());
    }

    #[test]
    fn solar_day_polar_day_returns_none() {
        let polar = Observer::try_new(80.0, 0.0, 0.0, 1010.0, 0.0).unwrap();
        let solstice = SpaDateTime::new(utc(2026, 6, 21, 12, 0, 0));
        let day = SolarDay::compute_with_delta_t(&solstice, 70.0, polar).unwrap();
        assert!(day.sunrise.is_none());
        assert!(day.sunset.is_none());
    }

    #[test]
    fn approximate_sun_transit_time_is_linear_inside_range() {
        let baseline = approximate_sun_transit_time(200.0, -50.0, 50.0);
        for &d in &[-1.0_f64, -1e-3_f64, 1e-6_f64, 0.5_f64] {
            assert!(
                (approximate_sun_transit_time(200.0 + d, -50.0, 50.0) - baseline - d / 360.0).abs()
                    < 1e-13_f64,
            );
            assert!(
                (approximate_sun_transit_time(200.0, -50.0 + d, 50.0) - baseline + d / 360.0).abs()
                    < 1e-13_f64,
            );
            assert!(
                (approximate_sun_transit_time(200.0, -50.0, 50.0 + d) - baseline + d / 360.0).abs()
                    < 1e-13_f64,
            );
        }
    }

    #[test]
    fn approximate_sun_transit_time_wraps_into_unit_interval() {
        for &(alpha, sigma, nu) in &[
            (0.0_f64, 0.0_f64, 0.0_f64),
            (-720.0_f64, 0.0_f64, 0.0_f64),
            (720.0_f64, 0.0_f64, 0.0_f64),
            (0.0_f64, 360.0_f64, 0.0_f64),
        ] {
            let m_0 = approximate_sun_transit_time(alpha, sigma, nu);
            assert!((0.0_f64..1.0_f64).contains(&m_0));
        }
    }

    #[test]
    fn sunrise_sunset_local_hour_angle_returns_none_for_polar() {
        assert!(
            sunrise_sunset_local_hour_angle(80.0, -23.0, SUN_ELEVATION_AT_HORIZON_DEGREES)
                .is_none(),
        );
        assert!(
            sunrise_sunset_local_hour_angle(80.0, 23.0, SUN_ELEVATION_AT_HORIZON_DEGREES).is_none(),
        );
    }

    #[test]
    fn sunrise_sunset_local_hour_angle_at_equator_equinox() {
        let h0 =
            sunrise_sunset_local_hour_angle(0.0, 0.0, SUN_ELEVATION_AT_HORIZON_DEGREES).unwrap();
        let expected = SUN_ELEVATION_AT_HORIZON_DEGREES
            .to_radians()
            .sin()
            .acos()
            .to_degrees();
        assert!((h0 - expected).abs() < 1e-12_f64);
    }

    #[test]
    fn approximate_sunrise_and_sunset_are_symmetric_in_h0() {
        let baseline_sunrise = approximate_sunrise_time(0.5, 90.0);
        let baseline_sunset = approximate_sunset_time(0.5, 90.0);
        for &d in &[-1.0_f64, -1e-3_f64, 1e-6_f64, 1.0_f64] {
            assert!(
                (approximate_sunrise_time(0.5, 90.0 + d) - baseline_sunrise + d / 360.0).abs()
                    < 1e-13_f64,
            );
            assert!(
                (approximate_sunset_time(0.5, 90.0 + d) - baseline_sunset - d / 360.0).abs()
                    < 1e-13_f64,
            );
        }
    }

    #[test]
    fn approximate_sunrise_and_sunset_wrap_into_unit_interval() {
        for &(m_0, h_0) in &[
            (0.05_f64, 90.0_f64),
            (0.95_f64, 90.0_f64),
            (0.0_f64, 360.0_f64),
        ] {
            assert!((0.0_f64..1.0_f64).contains(&approximate_sunrise_time(m_0, h_0)));
            assert!((0.0_f64..1.0_f64).contains(&approximate_sunset_time(m_0, h_0)));
        }
    }

    #[test]
    fn sidereal_time_at_event_advances_by_diurnal_rate() {
        for &m in &[0.0_f64, 0.25_f64, 0.5_f64, 1.0_f64] {
            let actual = sidereal_time_at_event(100.0, m);
            let expected = EARTH_SIDEREAL_DAILY_ROTATION_DEGREES.mul_add(m, 100.0);
            assert!((actual - expected).abs() < 1e-12_f64);
        }
    }

    #[test]
    fn delta_t_corrected_event_time_adds_seconds_per_day_offset() {
        for &m in &[0.0_f64, 0.5_f64, 0.999_f64] {
            assert!(
                (delta_t_corrected_event_time(m, 67.0) - (m + 67.0 / 86_400.0)).abs() < 1e-15_f64
            );
        }
    }

    #[test]
    fn interpolate_three_day_value_passes_through_each_node() {
        for &(n, expected) in &[
            (-1.0_f64, 10.0_f64),
            (0.0_f64, 11.0_f64),
            (1.0_f64, 12.0_f64),
        ] {
            assert!(
                (interpolate_three_day_value(10.0, 11.0, 12.0, n) - expected).abs() < 1e-12_f64
            );
        }
    }

    #[test]
    fn interpolate_three_day_value_collapses_to_linear_for_constant_difference() {
        for &n in &[-0.7_f64, -0.1_f64, 0.3_f64, 0.99_f64] {
            let actual = interpolate_three_day_value(0.0, 1.0, 2.0, n);
            assert!((actual - n.mul_add(1.0, 1.0)).abs() < 1e-12_f64);
        }
    }

    #[test]
    fn interpolate_three_day_value_recovers_second_difference() {
        // (0, 1, 4): a=1, b=3, c=2. At n=0.5: 1 + 0.5·(1+3+2·0.5)/2 = 2.25.
        assert!((interpolate_three_day_value(0.0, 1.0, 4.0, 0.5) - 2.25).abs() < 1e-12_f64);
    }

    #[test]
    fn interpolate_three_day_value_wraps_360_degree_difference() {
        // (358, 1, 4) simulates the vernal-equinox α roll-over.
        assert!((interpolate_three_day_value(358.0, 1.0, 4.0, 0.0) - 1.0).abs() < 1e-12_f64);
        assert!((interpolate_three_day_value(358.0, 1.0, 4.0, 0.5) - 2.5).abs() < 1e-12_f64);
    }

    #[test]
    fn wrap_interpolation_difference_threshold() {
        for &diff in &[
            -2.0_f64, -1.5_f64, -1e-6_f64, 0.0_f64, 1e-6_f64, 1.5_f64, 2.0_f64,
        ] {
            assert_same_bits(wrap_interpolation_difference(diff), diff);
        }
        assert!((wrap_interpolation_difference(-359.0) - 1.0).abs() < 1e-12_f64);
        assert!((wrap_interpolation_difference(361.0) - 1.0).abs() < 1e-12_f64);
    }

    #[test]
    fn event_local_hour_angle_wraps_into_signed_180() {
        for &(nu, sigma, alpha) in &[
            (0.0_f64, 0.0_f64, 0.0_f64),
            (300.0_f64, 0.0_f64, 0.0_f64),
            (60.0_f64, 0.0_f64, 0.0_f64),
            (-300.0_f64, 0.0_f64, 0.0_f64),
            (1_080.0_f64, 0.0_f64, 0.0_f64),
        ] {
            let h_prime = event_local_hour_angle(nu, sigma, alpha);
            assert!(h_prime > -180.0_f64 && h_prime <= 180.0_f64);
        }
    }

    #[test]
    fn event_local_hour_angle_wraps_300_to_minus_60() {
        assert!((event_local_hour_angle(300.0, 0.0, 0.0) - -60.0).abs() < 1e-12_f64);
        assert!((event_local_hour_angle(-300.0, 0.0, 0.0) - 60.0).abs() < 1e-12_f64);
    }

    #[test]
    fn sun_altitude_at_event_reduces_at_meridian() {
        // At H' = 0: arcsin(cos(φ - δ)) = 90° - |φ - δ|.
        let altitude = sun_altitude_at_event(40.0, -10.0, 0.0);
        assert!((altitude - (90.0_f64 - 50.0_f64.abs())).abs() < 1e-12_f64);
    }

    #[test]
    fn sun_transit_time_corrects_m0() {
        let baseline = sun_transit_time(0.5, 0.0);
        for &d in &[-180.0_f64, -1.0_f64, 1e-3_f64, 90.0_f64] {
            assert!((sun_transit_time(0.5, d) - (baseline - d / 360.0)).abs() < 1e-13_f64);
        }
    }

    #[test]
    fn sunrise_or_sunset_time_collapses_when_residual_altitude_vanishes() {
        for &(delta, phi, h_prime) in &[
            (-10.0_f64, 40.0_f64, 80.0_f64),
            (5.0_f64, -30.0_f64, -90.0_f64),
            (0.0_f64, 0.0_f64, 90.0_f64),
        ] {
            let m = 0.25_f64;
            let result = sunrise_or_sunset_time(
                m,
                SUN_ELEVATION_AT_HORIZON_DEGREES,
                SUN_ELEVATION_AT_HORIZON_DEGREES,
                delta,
                phi,
                h_prime,
            );
            assert!((result - m).abs() < 1e-13_f64);
        }
    }

    #[test]
    fn sunrise_or_sunset_time_scales_residual_by_one_over_360() {
        // (δ=0, φ=0, H'=90°): denominator = 360. Residual +1° → +1/360 day.
        let m = 0.25_f64;
        let result = sunrise_or_sunset_time(m, 1.0, 0.0, 0.0, 0.0, 90.0);
        assert!((result - (m + 1.0 / 360.0)).abs() < 1e-13_f64);
    }

    #[test]
    fn right_ascension_and_declination_matches_table_a5_1() {
        let jd = julian::julian_day(&reference_datetime());
        let jde = julian::julian_ephemeris_day(jd, REFERENCE_DELTA_T_SECONDS);
        let (alpha, delta) = right_ascension_and_declination(jde);
        assert!((alpha - 202.227_41).abs() < 1e-4_f64);
        assert!((delta - -9.314_34).abs() < 1e-4_f64);
    }

    #[test]
    fn solar_day_places_sunrise_on_previous_utc_date_for_east_observer() {
        let observer = Observer::try_new(-33.8, 150.0, 0.0, 1010.0, 18.0).unwrap();
        let utc_noon = SpaDateTime::new(utc(2026, 3, 20, 12, 0, 0));
        let day = SolarDay::compute_with_delta_t(&utc_noon, 70.0, observer).unwrap();
        let sunrise = day.sunrise.unwrap();
        assert!(sunrise < day.transit);
        assert!(day.transit < day.sunset.unwrap());
        assert_eq!(sunrise.date(), date(2026, 3, 19),);
        assert_eq!(day.transit.date(), date(2026, 3, 20),);
    }

    #[test]
    fn solar_day_display_renders_populated_events() {
        let rendered = format!("{}", reference_solar_day());
        assert!(rendered.starts_with("Sunrise:"));
        assert!(rendered.contains("Sun transit:"));
        assert!(rendered.contains("Sunset:"));
        assert!(!rendered.contains("none (no horizon crossing)"));
    }

    #[test]
    fn solar_day_display_marks_polar_for_missing_events() {
        let transit = utc(2026, 12, 21, 12, 0, 0);
        let polar_day = SolarDay {
            transit,
            sunrise: None,
            sunset: None,
            sun_transit_altitude: -23.0,
            sunrise_hour_angle: None,
            sunset_hour_angle: None,
        };
        let rendered = format!("{polar_day}");
        assert_eq!(rendered.matches("none (no horizon crossing)").count(), 4);
        assert!(rendered.contains("Sun transit:"));
        assert!(rendered.contains("Sun transit altitude:"));
    }

    #[test]
    fn solar_day_display_propagates_writer_errors() {
        let day = reference_solar_day();
        for rise in [true, false] {
            for set in [true, false] {
                let mut sample = day.clone();
                if !rise {
                    sample.sunrise = None;
                    sample.sunrise_hour_angle = None;
                }
                if !set {
                    sample.sunset = None;
                    sample.sunset_hour_angle = None;
                }
                assert_display_errors(&sample);
            }
        }
    }

    #[test]
    fn event_altitude_preserves_zenith_and_nadir_under_roundoff() {
        assert!((sun_altitude_at_event(0.015, 0.015, 0.0) - 90.0).abs() < 1e-12_f64);
        assert!((sun_altitude_at_event(0.015, -0.015, 180.0) + 90.0).abs() < 1e-12_f64);
        let near_pole = 90.0_f64 - 1e-8_f64;
        assert!((sun_altitude_at_event(0.0, 1e-8, 0.0) - near_pole).abs() < 1e-12_f64);
        assert!((sun_altitude_at_event(0.0, 1e-8, 180.0) + near_pole).abs() < 1e-12_f64);
        assert!(sun_altitude_at_event(f64::NAN, 0.0, 0.0).is_nan());
    }

    #[test]
    fn midnight_before_the_first_timestamp_is_unrepresentable() {
        let first = Timestamp::MIN.to_zoned_datetime(TimeZone::UTC);
        assert!(super::local_civil_day_anchor(&first).is_none());
    }

    #[test]
    fn the_first_gregorian_midnight_follows_the_last_julian_evening() {
        let zone = TimeZone::fixed(Offset::from_hours(2).unwrap());
        let local = utc(1582, 10, 15, 12, 0, 0).with_time_zone(zone.clone());
        let observer = Observer::try_at_sea_level_isa(40.0, 30.0).unwrap();
        let day = SolarDay::compute_with_delta_t(&SpaDateTime::new(local), 69.1, observer).unwrap();
        for event in [day.sunrise.unwrap(), day.transit, day.sunset.unwrap()] {
            assert_eq!(event.date(), date(1582, 10, 15));
        }
        let gap = utc(1582, 10, 4, 23, 0, 0).with_time_zone(zone);
        assert_eq!(
            SolarDay::compute(&SpaDateTime::new(gap), observer),
            Err(crate::SpaTimeError::EventOutOfRange)
        );
    }

    #[test]
    fn local_march_first_can_start_on_a_julian_only_leap_day() {
        let zone = TimeZone::fixed(Offset::from_hours(2).unwrap());
        let observer = Observer::try_at_sea_level_isa(40.0, 30.0).unwrap();
        for year in [-1000, 1500] {
            let local = utc(year, 3, 1, 10, 0, 0).with_time_zone(zone.clone());
            let day =
                SolarDay::compute_with_delta_t(&SpaDateTime::new(local), 69.1, observer).unwrap();
            assert_eq!(day.transit.date(), date(year, 3, 1));
            for crossing in [day.sunrise.unwrap(), day.sunset.unwrap()] {
                assert_eq!(crossing.date(), day.transit.date());
                assert!(
                    (position_altitude(crossing, observer) - SUN_ELEVATION_AT_HORIZON_DEGREES)
                        .abs()
                        < SPA_UNCERTAINTY_DEGREES
                );
            }
        }
    }

    #[test]
    fn event_datetime_rejects_invalid_fractions_and_date_overflow() {
        use super::event_datetime;
        use crate::SpaTimeError;

        let anchor = DayStart::Gregorian(utc(2026, 5, 18, 0, 0, 0).timestamp());
        for fraction in [f64::NAN, f64::INFINITY, -1.001_f64, 2.001_f64] {
            assert_eq!(
                event_datetime(anchor, &TimeZone::UTC, fraction),
                Err(SpaTimeError::EventOutOfRange)
            );
        }
        assert_eq!(
            event_datetime(DayStart::Gregorian(Timestamp::MAX), &TimeZone::UTC, 1.0),
            Err(SpaTimeError::EventOutOfRange)
        );
        assert_eq!(
            event_datetime(DayStart::Gregorian(Timestamp::MIN), &TimeZone::UTC, -1.0),
            Err(SpaTimeError::EventOutOfRange)
        );
    }

    #[test]
    fn invalid_solver_results_cannot_become_midnight_events() {
        use super::RefinedEvent;
        use crate::SpaTimeError;

        let anchor = DayStart::Gregorian(utc(2026, 5, 18, 0, 0, 0).timestamp());
        let event = RefinedEvent {
            fraction_of_day: 0.5,
            local_hour_angle: 0.0,
            declination: 0.0,
        };
        let invalid = RefinedEvent {
            fraction_of_day: f64::NAN,
            ..event
        };
        for (transit, sunrise, sunset) in [
            (invalid, Some(event), Some(event)),
            (event, Some(invalid), Some(event)),
            (event, Some(event), Some(invalid)),
        ] {
            assert_eq!(
                SolarDay::from_events(anchor, &TimeZone::UTC, 0.0, transit, sunrise, sunset),
                Err(SpaTimeError::EventOutOfRange)
            );
        }
    }

    #[test]
    fn newton_can_start_at_either_extremum_with_zero_slope() {
        let drift = EARTH_SIDEREAL_DAILY_ROTATION_DEGREES - super::FULL_REVOLUTION_DEGREES;
        let model = super::EventModel {
            sidereal: -0.5_f64 * EARTH_SIDEREAL_DAILY_ROTATION_DEGREES,
            rotation: EARTH_SIDEREAL_DAILY_ROTATION_DEGREES,
            center: 0.5,
            mean_alpha: super::Interpolation::new(-drift, 0.0, drift, 1.0),
            delta: super::Interpolation::new(0.0, 0.0, 0.0, 1.0),
            latitude_sin_cos: (0.0_f64, 1.0_f64),
            horizon: crate::Horizon::from_refraction(-0.266_67).unwrap(),
            arc: 0.25,
            longitude: 0.0,
        };
        for start in [0.0_f64, 0.5_f64] {
            let crossing = model.refine_crossing(0.0, 0.5, start, true);
            assert!((crossing.fraction_of_day - 0.25).abs() < 1e-9_f64);
        }
    }

    #[test]
    fn polar_transition_returns_only_the_crossing_that_exists() {
        let date = SpaDateTime::new(utc(2026, 5, 18, 12, 0, 0));
        let observer = Observer::try_at_sea_level_isa(69.6492, 18.9553).unwrap();
        let day = SolarDay::compute_with_delta_t(&date, 69.1, observer).unwrap();
        let sunrise = day.sunrise.unwrap();
        let expected = utc(2026, 5, 17, 22, 51, 31) + SignedDuration::from_millis(923);
        assert!(sunrise.duration_since(&expected).as_millis().abs() < 500);
        assert!(day.sunset.is_none());
    }

    #[test]
    fn seasonal_crossings_belong_to_only_one_solar_rotation() {
        // At 120° E these sunrises straddle the lower transit but all
        // fall inside overlapping twelve-hour windows around adjacent noons.
        for (year, day, adjacent, latitude, longitude, rising) in [
            (2026, 18, 19, 89.935_f64, 90.0_f64, true),
            (2024, 22, 21, -89.935_f64, 0.0_f64, false),
            (2026, 18, 19, 89.935_1_f64, 120.0_f64, true),
            (2026, 19, 18, 89.935_05_f64, 120.0_f64, true),
            // The event is particularly close to the lower transit at this latitude.
            (2026, 19, 18, 89.935_071_414_237_97_f64, 120.0_f64, true),
        ] {
            let time = SpaDateTime::new(utc(year, 3, day, 12, 0, 0));
            let site = Observer::try_at_sea_level_isa(latitude, longitude).unwrap();
            let events = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
            assert_eq!(events.sunrise.is_some(), rising);
            assert_eq!(events.sunset.is_some(), !rising);
            let event = events.sunrise.or(events.sunset).unwrap();
            let before = position_altitude(&event - SignedDuration::from_mins(1), site);
            let after = position_altitude(&event + SignedDuration::from_mins(1), site);
            assert_eq!(before < SUN_ELEVATION_AT_HORIZON_DEGREES, rising);
            assert_eq!(after > SUN_ELEVATION_AT_HORIZON_DEGREES, rising);
            let neighbor = SpaDateTime::new(utc(year, 3, adjacent, 12, 0, 0));
            let other = SolarDay::compute_with_delta_t(&neighbor, 69.1, site).unwrap();
            assert!(other.sunrise.is_none() && other.sunset.is_none());
        }
    }

    #[test]
    fn slow_polar_crossings_follow_the_ephemeris() {
        // Reference roots in milliseconds past UTC midnight, evaluated at 224 bits.
        for (year, day, latitude, longitude, rising, millis) in [
            (2026, 18, 89.93_f64, 90.0_f64, true, 34_020_936_i64),
            (2026, 18, 89.93_f64, 90.0_f64, false, 41_657_128_i64),
            (2026, 18, 89.935_f64, 90.0_f64, true, 51_820_812_i64),
            (2024, 22, -89.935_f64, 0.0_f64, false, 9_469_840_i64),
        ] {
            let time = SpaDateTime::new(utc(year, 3, day, 12, 0, 0));
            let site = Observer::try_at_sea_level_isa(latitude, longitude).unwrap();
            let events = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
            let event = if rising {
                events.sunrise
            } else {
                events.sunset
            }
            .unwrap();
            let expected = utc(year, 3, day, 0, 0, 0) + SignedDuration::from_millis(millis);
            assert!(event.duration_since(&expected).abs() < SignedDuration::from_millis(50));
        }
    }

    #[test]
    fn crossings_next_to_the_lower_transit_use_the_direct_ephemeris() {
        // The 224-bit reference places both roots about 22 µs inside the rotation.
        for (month, day, latitude, delta_t, rising, micros) in [
            (
                3,
                18,
                89.802_450_824_763_24_f64,
                86_400.0_f64,
                true,
                708_760_228_i64,
            ),
            (
                9,
                25,
                89.939_989_392_937_f64,
                -86_400.0_f64,
                false,
                85_674_272_936_i64,
            ),
        ] {
            let time = SpaDateTime::new(utc(2026, month, day, 12, 0, 0));
            let site = Observer::try_at_sea_level_isa(latitude, 0.0).unwrap();
            let events = SolarDay::compute_with_delta_t(&time, delta_t, site).unwrap();
            assert_eq!(events.sunrise.is_some(), rising);
            assert_eq!(events.sunset.is_some(), !rising);
            let event = events.sunrise.or(events.sunset).unwrap();
            let expected = utc(2026, month, day, 0, 0, 0) + SignedDuration::from_micros(micros);
            assert!(event.duration_since(&expected).abs() < SignedDuration::from_micros(2));
        }
    }

    #[test]
    fn crossings_follow_the_horizon_while_transit_stays_fixed() {
        use crate::Horizon;

        let time = reference_datetime();
        let site = reference_observer();
        let standard = SolarDay::compute(&time, site).unwrap();
        let configured = |degrees| {
            SolarDay::compute_with_horizon(&time, site, Horizon::from_refraction(degrees).unwrap())
                .unwrap()
        };
        assert_eq!(configured(0.566_7_f64), standard);
        let low = configured(-1.0_f64);
        let high = configured(1.0_f64);
        let rise = standard.sunrise.unwrap();
        let set = standard.sunset.unwrap();
        assert!(low.sunrise.unwrap() > rise && high.sunrise.unwrap() < rise);
        assert!(low.sunset.unwrap() < set && high.sunset.unwrap() > set);
        let noon = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
        for degrees in [-1.0_f64, 0.0_f64, 0.75_f64, 1.0_f64] {
            let horizon = Horizon::from_refraction(degrees).unwrap();
            let day =
                SolarDay::compute_with_delta_t_and_horizon(&time, 69.1, site, horizon).unwrap();
            assert_eq!(day.transit, noon.transit);
            assert_same_bits(day.sun_transit_altitude, noon.sun_transit_altitude);
            for event in [day.sunrise.unwrap(), day.sunset.unwrap()] {
                assert!(
                    (position_altitude(event, site) - horizon.elevation()).abs()
                        < SPA_UNCERTAINTY_DEGREES
                );
            }
        }
    }

    #[test]
    fn grazing_crossings_retain_sub_microdegree_horizon_changes() {
        let time = SpaDateTime::new(utc(2026, 12, 1, 12, 0, 0));
        let site = Observer::try_at_sea_level_isa(68.952_926_906_844_16, -90.0).unwrap();
        let compute = |degrees| {
            let horizon = crate::Horizon::from_refraction(degrees).unwrap();
            SolarDay::compute_with_delta_t_and_horizon(&time, 69.1, site, horizon).unwrap()
        };
        let standard = compute(0.566_7_f64);
        let short = compute(0.566_699_995_f64);
        assert!(short.sunrise.unwrap() > standard.sunrise.unwrap());
        assert!(short.sunset.unwrap() < standard.sunset.unwrap());
        let night = compute(0.566_699_98_f64);
        assert!(night.sunrise.is_none() && night.sunset.is_none());
    }

    #[test]
    fn a_grazing_maximum_preserves_subsecond_daylight() {
        // Reference roots in milliseconds past UTC midnight, evaluated at 224 bits.
        for (month, day, latitude, longitude, rise, set) in [
            (
                3,
                18,
                89.884_821_957_520_88_f64,
                120.0_f64,
                22_819_751_i64,
                22_855_985_i64,
            ),
            (
                12,
                1,
                68.952_926_906_844_16_f64,
                -90.0_f64,
                64_128_058_i64,
                64_128_948_i64,
            ),
        ] {
            let time = SpaDateTime::new(utc(2026, month, day, 12, 0, 0));
            let compute = |latitude| {
                let site = Observer::try_at_sea_level_isa(latitude, longitude).unwrap();
                SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap()
            };
            let events = compute(latitude);
            for (event, millis) in [
                (events.sunrise.unwrap(), rise),
                (events.sunset.unwrap(), set),
            ] {
                let expected = utc(2026, month, day, 0, 0, 0) + SignedDuration::from_millis(millis);
                assert!(event.duration_since(&expected).abs() < SignedDuration::from_millis(1));
            }
            let night = compute(latitude + 1e-6_f64);
            assert!(night.sunrise.is_none() && night.sunset.is_none());
        }
    }

    #[test]
    fn clustered_crossings_select_the_pair_around_the_peak() {
        // The first two cases have three roots in just over a minute. The
        // other turning points lie outside the close sample window.
        // Reference roots are rounded to the nearest second from 224 bits.
        for (month, day, latitude, longitude, rise, set) in [
            (
                3,
                18,
                89.937_042_461_343_f64,
                89.090_189_738_404_58_f64,
                43_866_i64,
                43_900_i64,
            ),
            (
                9,
                25,
                89.938_064_851_953_36_f64,
                35.758_398_316_833_635_f64,
                12_526_i64,
                12_558_i64,
            ),
            (
                3,
                18,
                89.937_004_106_952_09_f64,
                89.090_189_626_009_77_f64,
                43_068_i64,
                43_900_i64,
            ),
            (
                3,
                18,
                89.936_95_f64,
                89.090_189_738_404_58_f64,
                42_609_i64,
                43_900_i64,
            ),
        ] {
            let time = SpaDateTime::new(utc(2026, month, day, 12, 0, 0));
            let site = Observer::try_at_sea_level_isa(latitude, longitude).unwrap();
            let events = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
            for (event, seconds) in [
                (events.sunrise.unwrap(), rise),
                (events.sunset.unwrap(), set),
            ] {
                let expected = utc(2026, month, day, 0, 0, 0) + SignedDuration::from_secs(seconds);
                assert!(event.duration_since(&expected).abs() < SignedDuration::from_secs(1));
            }
            // Farther east, only the seasonal crossing remains.
            let east = Observer::try_at_sea_level_isa(latitude, longitude + 0.01_f64).unwrap();
            let single = SolarDay::compute_with_delta_t(&time, 69.1, east).unwrap();
            assert_eq!(single.sunrise.is_some(), month == 3);
            assert_eq!(single.sunset.is_some(), month == 9);
        }
    }

    #[test]
    fn a_shallow_crossing_can_lie_outside_the_window_around_the_peak() {
        // Nanoseconds past UTC midnight from a 224-bit evaluation of the series.
        for (year, day, event_day, latitude, longitude, rise, set) in [
            (
                1602,
                23,
                22,
                -89.937_318_631_207_84_f64,
                105.698_741_098_682_46_f64,
                83_055_783_664_438_i64,
                83_467_534_720_479_i64,
            ),
            (
                5678,
                17,
                18,
                89.936_923_109_011_77_f64,
                -114.301_507_162_045_08_f64,
                5_795_734_691_781_i64,
                5_977_209_154_385_i64,
            ),
        ] {
            let time = SpaDateTime::new(utc(year, 3, day, 12, 0, 0));
            let site = Observer::try_at_sea_level_isa(latitude, longitude).unwrap();
            let events = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
            for (event, nanos) in [
                (events.sunrise.unwrap(), rise),
                (events.sunset.unwrap(), set),
            ] {
                let expected = utc(year, 3, event_day, 0, 0, 0) + SignedDuration::from_nanos(nanos);
                assert!(event.duration_since(&expected).abs() < SignedDuration::from_nanos(2));
            }
        }
    }

    #[test]
    fn neighboring_latitudes_distinguish_a_submillisecond_day_from_polar_night() {
        let time = SpaDateTime::new(utc(2026, 12, 21, 12, 0, 0));
        let compute = |latitude| {
            let site = Observer::try_at_sea_level_isa(latitude, 0.0).unwrap();
            SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap()
        };
        // At the maximum a 224-bit evaluation gives clearances of
        // +1.1256e-14° and -2.9545e-15° at consecutive binary64 latitudes.
        let latitude = 67.396_448_078_780_37_f64;
        let short = compute(latitude);
        let midnight = utc(2026, 12, 21, 0, 0, 0);
        for (event, micros) in [
            (short.sunrise.unwrap(), 43_083_521_011_i64),
            (short.sunset.unwrap(), 43_083_521_929_i64),
        ] {
            let expected = midnight.clone() + SignedDuration::from_micros(micros);
            assert!(event.duration_since(&expected).abs() < SignedDuration::from_micros(1));
        }
        let dark = compute(latitude.next_up());
        assert!(dark.sunrise.is_none() && dark.sunset.is_none());
    }

    #[test]
    fn three_crossings_in_one_second_select_the_daylight_interval() {
        let time = SpaDateTime::new(utc(4312, 3, 23, 12, 0, 0));
        let site =
            Observer::try_at_sea_level_isa(-89.936_827_594_526_52, 93.179_225_933_228_54).unwrap();
        let day = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
        // An earlier sunset at 23:50:54.518148 precedes this pair.
        for (event, micros) in [
            (day.sunrise.unwrap(), 573_221_i64),
            (day.sunset.unwrap(), 688_611_i64),
        ] {
            let expected = utc(4312, 3, 22, 23, 50, 54) + SignedDuration::from_micros(micros);
            assert!(event.duration_since(&expected).abs() < SignedDuration::from_micros(1));
        }
    }

    #[test]
    fn almost_stationary_crossings_preserve_orbital_phase() {
        // The 224-bit series gives three crossings. Only the two next
        // to the maximum belong in the report. Times are UTC milliseconds.
        for (year, latitude, longitude, rise, set) in [
            (
                2026,
                89.937_042_523_929_82_f64,
                89.090_189_738_607_15_f64,
                43_897_094_i64,
                43_899_113_i64,
            ),
            (
                4312,
                89.936_748_631_578_9_f64,
                -16.700_523_414_113_09_f64,
                69_059_757_i64,
                69_079_794_i64,
            ),
        ] {
            let time = SpaDateTime::new(utc(year, 3, 18, 12, 0, 0));
            let site = Observer::try_at_sea_level_isa(latitude, longitude).unwrap();
            let events = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
            for (event, millis) in [
                (events.sunrise.unwrap(), rise),
                (events.sunset.unwrap(), set),
            ] {
                let expected = utc(year, 3, 18, 0, 0, 0) + SignedDuration::from_millis(millis);
                assert!(event.duration_since(&expected).abs() < SignedDuration::from_millis(100));
            }
        }
        // A small longitude change moves both turns above the horizon.
        // The remaining sunset is on the previous UTC date.
        let time = SpaDateTime::new(utc(5936, 3, 23, 12, 0, 0));
        let site =
            Observer::try_at_sea_level_isa(-89.936_999_923_310_32, 148.585_152_126_900_6).unwrap();
        let events = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
        assert!(events.sunrise.is_none());
        assert_eq!(events.sunset.unwrap().day(), 22);
    }

    #[test]
    fn close_turns_across_millennia_distinguish_a_single_sunset() {
        // Both extrema stay above the horizon at the second longitude.
        let time = SpaDateTime::new(utc(5936, 9, 22, 12, 0, 0));
        let compute = |longitude| {
            let site = Observer::try_at_sea_level_isa(89.940_621_414_849_79, longitude).unwrap();
            SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap()
        };
        let pair = compute(50.780_855_485_142_16_f64);
        for (event, millis) in [
            (pair.sunrise.unwrap(), 9_258_623_i64),
            (pair.sunset.unwrap(), 9_260_224_i64),
        ] {
            let expected = utc(5936, 9, 22, 0, 0, 0) + SignedDuration::from_millis(millis);
            assert!(event.duration_since(&expected).abs() < SignedDuration::from_millis(100));
        }
        let single = compute(50.780_855_485_153_8_f64);
        assert!(single.sunrise.is_none() && single.sunset.is_some());
    }

    #[test]
    fn a_single_crossing_at_the_polar_split_is_retained() {
        // The 224-bit series changes sign within a microsecond of each UTC time.
        for (month, day, latitude, longitude, delta_t, micros) in [
            (
                3,
                18,
                89.937_08_f64,
                89.090_189_738_594_06_f64,
                69.099_973_599_401_1_f64,
                43_899_704_887_i64,
            ),
            (
                9,
                25,
                89.938_1_f64,
                35.758_398_316_789_7_f64,
                69.100_006_915_034_74_f64,
                12_525_553_300_i64,
            ),
        ] {
            let time = SpaDateTime::new(utc(2026, month, day, 12, 0, 0));
            let site = Observer::try_at_sea_level_isa(latitude, longitude).unwrap();
            let events = SolarDay::compute_with_delta_t(&time, delta_t, site).unwrap();
            assert_eq!(events.sunrise.is_some(), month == 3);
            assert_eq!(events.sunset.is_some(), month == 9);
            let event = events.sunrise.or(events.sunset).unwrap();
            let expected = utc(2026, month, day, 0, 0, 0) + SignedDuration::from_micros(micros);
            assert!(event.duration_since(&expected).abs() < SignedDuration::from_micros(1));
        }
    }

    #[test]
    fn three_polar_crossings_prefer_the_pair_around_the_maximum() {
        let site = Observer::try_at_sea_level_isa(89.903, 90.0).unwrap();
        let time = SpaDateTime::new(utc(2026, 3, 18, 12, 0, 0));
        let events = SolarDay::compute_with_delta_t(&time, 69.1, site).unwrap();
        assert_eq!(events.sunrise.unwrap().hour(), 6);
        assert_eq!(events.sunset.unwrap().hour(), 12);
        // The second sunrise is just before the lower transit at 18:07 UTC.
        let height = |minute| position_altitude(utc(2026, 3, 18, 18, minute, 0), site);
        assert!(height(3) < SUN_ELEVATION_AT_HORIZON_DEGREES);
        assert!(height(6) > SUN_ELEVATION_AT_HORIZON_DEGREES);
        let next = SpaDateTime::new(utc(2026, 3, 19, 12, 0, 0));
        assert!(
            SolarDay::compute_with_delta_t(&next, 69.1, site)
                .unwrap()
                .sunrise
                .is_none()
        );
    }

    #[test]
    fn an_event_crossing_utc_midnight_uses_its_actual_solar_coordinates() {
        use crate::SolarPosition;

        let date = SpaDateTime::new(utc(2026, 3, 20, 12, 0, 0));
        let observer = Observer::try_at_sea_level_isa(-33.8, 150.0).unwrap();
        let day = SolarDay::compute_with_delta_t(&date, 70.0, observer).unwrap();
        let sunrise = day.sunrise.unwrap();
        let expected = utc(2026, 3, 19, 20, 2, 47) + SignedDuration::from_millis(659);
        assert!(sunrise.duration_since(&expected).as_millis().abs() < 50);
        let position =
            SolarPosition::compute_with_delta_t(&SpaDateTime::new(sunrise), 70.0, observer)
                .unwrap();
        let altitude = sun_altitude_at_event(
            observer.latitude(),
            position.geocentric_declination,
            position.observer_local_hour_angle,
        );
        assert!((altitude - SUN_ELEVATION_AT_HORIZON_DEGREES).abs() < SPA_UNCERTAINTY_DEGREES);
    }

    fn position_altitude(datetime: ZonedDateTime, observer: Observer) -> f64 {
        let position =
            crate::SolarPosition::compute_with_delta_t(&SpaDateTime::new(datetime), 69.1, observer)
                .unwrap();
        sun_altitude_at_event(
            observer.latitude(),
            position.geocentric_declination,
            position.observer_local_hour_angle,
        )
    }

    #[test]
    fn reported_crossings_match_solar_positions_throughout_the_year() {
        let start = utc(2026, 1, 1, 12, 0, 0);
        for day in 0..365 {
            let datetime = SpaDateTime::new(&start + SignedDuration::from_hours(day * 24));
            for latitude in [
                -90.0_f64,
                -89.9_f64,
                -80.0_f64,
                -69.6492_f64,
                -66.5_f64,
                -40.0_f64,
                0.0_f64,
                40.0_f64,
                66.5_f64,
                69.6492_f64,
                80.0_f64,
                89.9_f64,
                90.0_f64,
            ] {
                let observer = Observer::try_at_sea_level_isa(latitude, 18.9553).unwrap();
                let events = SolarDay::compute_with_delta_t(&datetime, 69.1, observer).unwrap();
                for (instant, rising) in [(events.sunrise, true), (events.sunset, false)] {
                    if let Some(instant) = instant {
                        let altitude = position_altitude(instant.clone(), observer);
                        assert!(
                            (altitude - SUN_ELEVATION_AT_HORIZON_DEGREES).abs()
                                < SPA_UNCERTAINTY_DEGREES,
                            "{instant} at {latitude}: {altitude}"
                        );
                        let before =
                            position_altitude(&instant - SignedDuration::from_mins(1), observer);
                        let after =
                            position_altitude(&instant + SignedDuration::from_mins(1), observer);
                        assert_eq!(after > before, rising, "{instant} at {latitude}");
                    }
                }
            }
        }
    }

    #[test]
    fn event_dates_respect_calendar_carries_and_unrepresentable_labels() {
        use super::event_datetime;
        use crate::SpaTimeError;

        let (last_julian, _) = super::local_civil_day_anchor(&utc(1582, 10, 4, 0, 0, 0)).unwrap();
        let last_tick = 1.0_f64 - 1.0_f64 / super::NANOS_PER_DAY;
        assert_eq!(
            event_datetime(last_julian, &TimeZone::UTC, last_tick).unwrap(),
            utc(1582, 10, 4, 23, 59, 59) + SignedDuration::from_nanos(999_999_999)
        );
        assert_eq!(
            event_datetime(last_julian, &TimeZone::UTC, 1.0).unwrap(),
            utc(1582, 10, 15, 0, 0, 0)
        );
        let leap_eve = SpaDateTime::new(utc(-1000, 2, 28, 0, 0, 0));
        let (julian_leap_eve, _) = super::local_civil_day_anchor(leap_eve.datetime()).unwrap();
        assert_eq!(
            event_datetime(julian_leap_eve, &TimeZone::UTC, 1.0),
            Err(SpaTimeError::EventOutOfRange)
        );
        // The sunset at 150° west falls on February 29 in the Julian calendar.
        let western_site = Observer::try_at_sea_level_isa(0.0, -150.0).unwrap();
        assert_eq!(
            SolarDay::compute_with_delta_t(&leap_eve, REFERENCE_DELTA_T_SECONDS, western_site),
            Err(SpaTimeError::EventOutOfRange)
        );
        let offset = TimeZone::fixed(Offset::from_hours(14).unwrap());
        assert_eq!(
            event_datetime(last_julian, &offset, 0.5),
            Err(SpaTimeError::EventOutOfRange)
        );
    }

    #[test]
    fn approximate_events_exclude_one_under_negative_roundoff() {
        for fraction in [
            approximate_sun_transit_time(0.0, 1e-16, 0.0),
            approximate_sunrise_time(0.0, 1e-16),
            approximate_sunset_time(-1e-16, 0.0),
        ] {
            assert!((0.0_f64..1.0_f64).contains(&fraction));
        }
    }
}
