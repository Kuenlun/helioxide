// SPDX-License-Identifier: MIT OR Apache-2.0
// helioxide - Rust implementation of NREL Solar Position Algorithm (SPA)
// Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

//! Observer, receiving surface and solar position.

use core::{error::Error, fmt};

use crate::time::{SpaTimeError, validate_spa_time};
use crate::{
    Horizon, SpaDateTime, equation_of_time, geocentric, horizontal, hour_angle, incidence, julian,
    nutation, parallax, sidereal,
};

/// Geographic and atmospheric description of the observation site.
///
/// Latitude positive north (section 3.12.2), longitude positive east
/// (section 3.11), elevation in metres (section 3.12.3), pressure in
/// millibars and temperature in degrees Celsius (equation 42).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Observer {
    longitude: f64,
    latitude: f64,
    elevation: f64,
    pressure: f64,
    temperature: f64,
}

impl Observer {
    /// `1010 mbar`. Collapses equation 42's pressure ratio to one.
    pub const REFERENCE_PRESSURE_MILLIBARS: f64 = horizontal::STANDARD_PRESSURE_MILLIBARS;

    /// `10 °C` (`283 K`). Collapses equation 42's temperature ratio to one.
    pub const REFERENCE_TEMPERATURE_CELSIUS: f64 =
        horizontal::REFERENCE_TEMPERATURE_KELVIN - horizontal::KELVIN_OFFSET_FROM_CELSIUS;

    /// ICAO/ISA sea-level pressure (ISO 2533:1975): `1013.25 mbar`.
    pub const ISA_PRESSURE_MILLIBARS: f64 = 1013.25;

    /// ICAO/ISA sea-level temperature (ISO 2533:1975): `15 °C`.
    pub const ISA_TEMPERATURE_CELSIUS: f64 = 15.0;

    /// Open lower bound on temperature: equation 42's `273 + T` vanishes at
    /// `T = -273 °C` exactly (the paper uses `273`, not `273.15`).
    pub const TEMPERATURE_FLOOR_CELSIUS_EXCLUSIVE: f64 = -horizontal::KELVIN_OFFSET_FROM_CELSIUS;

    /// Maximum atmospheric pressure accepted by SPA, in millibars.
    pub const MAX_PRESSURE_MILLIBARS: f64 = 5000.0;
    /// Upper temperature bound accepted by SPA, in Celsius.
    pub const MAX_TEMPERATURE_CELSIUS: f64 = 6000.0;

    /// Build with explicit atmosphere.
    ///
    /// # Errors
    /// * `latitude` finite, in `[-90°, 90°]`.
    /// * `longitude` finite, in `[-180°, 180°]`.
    /// * `elevation` finite (no range).
    /// * `pressure` finite, in `[0, 5000]` mbar. Zero disables refraction.
    /// * `temperature` finite, in `(-273, 6000]` Celsius.
    #[inline]
    pub fn try_new(
        latitude: f64,
        longitude: f64,
        elevation: f64,
        pressure: f64,
        temperature: f64,
    ) -> Result<Self, ObserverError> {
        if !(-90.0_f64..=90.0_f64).contains(&latitude) {
            return Err(ObserverError::InvalidLatitude(latitude));
        }
        if !(-180.0_f64..=180.0_f64).contains(&longitude) {
            return Err(ObserverError::InvalidLongitude(longitude));
        }
        if !elevation.is_finite() {
            return Err(ObserverError::InvalidElevation(elevation));
        }
        if !(0.0_f64..=Self::MAX_PRESSURE_MILLIBARS).contains(&pressure) {
            return Err(ObserverError::InvalidPressure(pressure));
        }
        if !(temperature > Self::TEMPERATURE_FLOOR_CELSIUS_EXCLUSIVE
            && temperature <= Self::MAX_TEMPERATURE_CELSIUS)
        {
            return Err(ObserverError::InvalidTemperature(temperature));
        }
        Ok(Self {
            longitude,
            latitude,
            elevation,
            pressure,
            temperature,
        })
    }

    /// Build with the SPA paper's reference atmosphere (`1010 mbar`, `10 °C`).
    ///
    /// # Errors
    /// Same variants as [`Self::try_new`] for the three geographic arguments.
    #[inline]
    pub fn try_with_reference_atmosphere(
        latitude: f64,
        longitude: f64,
        elevation: f64,
    ) -> Result<Self, ObserverError> {
        Self::try_new(
            latitude,
            longitude,
            elevation,
            Self::REFERENCE_PRESSURE_MILLIBARS,
            Self::REFERENCE_TEMPERATURE_CELSIUS,
        )
    }

    /// Build a sea-level observer using the ICAO/ISA atmosphere.
    ///
    /// # Errors
    /// [`ObserverError::InvalidLatitude`] or [`ObserverError::InvalidLongitude`]
    /// when out of range.
    #[inline]
    pub fn try_at_sea_level_isa(latitude: f64, longitude: f64) -> Result<Self, ObserverError> {
        Self::try_new(
            latitude,
            longitude,
            0.0,
            Self::ISA_PRESSURE_MILLIBARS,
            Self::ISA_TEMPERATURE_CELSIUS,
        )
    }

    /// Latitude in degrees, positive north.
    #[inline]
    #[must_use]
    pub const fn latitude(&self) -> f64 {
        self.latitude
    }

    /// Longitude in degrees, positive east.
    #[inline]
    #[must_use]
    pub const fn longitude(&self) -> f64 {
        self.longitude
    }

    /// Elevation above sea level in metres.
    #[inline]
    #[must_use]
    pub const fn elevation(&self) -> f64 {
        self.elevation
    }

    /// Atmospheric pressure in millibars.
    #[inline]
    #[must_use]
    pub const fn pressure(&self) -> f64 {
        self.pressure
    }

    /// Air temperature in degrees Celsius.
    #[inline]
    #[must_use]
    pub const fn temperature(&self) -> f64 {
        self.temperature
    }
}

/// Invalid geographic or atmospheric observer input.
#[derive(Debug, Clone, PartialEq)]
pub enum ObserverError {
    /// Latitude is non-finite or outside [-90, 90] degrees.
    InvalidLatitude(f64),
    /// Longitude is non-finite or outside [-180, 180] degrees.
    InvalidLongitude(f64),
    /// Elevation is non-finite.
    InvalidElevation(f64),
    /// Pressure is non-finite or outside [0, 5000] millibars.
    InvalidPressure(f64),
    /// Temperature is non-finite or outside (-273, 6000] degrees Celsius.
    InvalidTemperature(f64),
}

impl fmt::Display for ObserverError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLatitude(value) => {
                write!(f, "latitude {value}° must lie in [-90°, 90°] and be finite")
            }
            Self::InvalidLongitude(value) => write!(
                f,
                "longitude {value}° must lie in [-180°, 180°] and be finite"
            ),
            Self::InvalidElevation(value) => write!(f, "elevation {value} m must be finite"),
            Self::InvalidPressure(value) => write!(
                f,
                "pressure {value} mbar must lie in [0, {}] mbar and be finite",
                Observer::MAX_PRESSURE_MILLIBARS
            ),
            Self::InvalidTemperature(value) => write!(
                f,
                "temperature {value} °C must lie in ({floor}, {}] °C and be finite \
                 (equation 42's denominator {} + T vanishes at {floor} °C)",
                Observer::MAX_TEMPERATURE_CELSIUS,
                horizontal::KELVIN_OFFSET_FROM_CELSIUS,
                floor = Observer::TEMPERATURE_FLOOR_CELSIUS_EXCLUSIVE
            ),
        }
    }
}

impl Error for ObserverError {}

/// Tilted surface for the angle-of-incidence calculation (section 3.16).
///
/// `slope ∈ [0°, 180°]`, `azimuth_rotation ∈ [-180°, 180°]` measured
/// westward from south (same convention as `Γ`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Surface {
    slope: f64,
    azimuth_rotation: f64,
}

impl Surface {
    /// # Errors
    /// `slope` in `[0°, 180°]` and finite, `azimuth_rotation` in `[-180°, 180°]`
    /// and finite.
    #[inline]
    pub fn try_new(slope: f64, azimuth_rotation: f64) -> Result<Self, SurfaceError> {
        if !(0.0_f64..=180.0_f64).contains(&slope) {
            return Err(SurfaceError::InvalidSlope(slope));
        }
        if !(-180.0_f64..=180.0_f64).contains(&azimuth_rotation) {
            return Err(SurfaceError::InvalidAzimuthRotation(azimuth_rotation));
        }
        Ok(Self {
            slope,
            azimuth_rotation,
        })
    }

    /// Horizontal collector facing up.
    #[inline]
    #[must_use]
    pub const fn horizontal() -> Self {
        Self {
            slope: 0.0,
            azimuth_rotation: 0.0,
        }
    }

    /// Surface tilt in degrees from the horizontal plane.
    #[inline]
    #[must_use]
    pub const fn slope(&self) -> f64 {
        self.slope
    }

    /// Surface orientation in degrees westward from south.
    #[inline]
    #[must_use]
    pub const fn azimuth_rotation(&self) -> f64 {
        self.azimuth_rotation
    }
}

impl Default for Surface {
    #[inline]
    fn default() -> Self {
        Self::horizontal()
    }
}

/// Invalid collector orientation.
#[derive(Debug, Clone, PartialEq)]
pub enum SurfaceError {
    /// Slope is non-finite or outside [0, 180] degrees.
    InvalidSlope(f64),
    /// Azimuth rotation is non-finite or outside [-180, 180] degrees.
    InvalidAzimuthRotation(f64),
}

impl fmt::Display for SurfaceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidSlope(value) => {
                write!(f, "slope {value}° must lie in [0°, 180°] and be finite")
            }
            Self::InvalidAzimuthRotation(value) => write!(
                f,
                "azimuth rotation {value}° must lie in [-180°, 180°] and be finite"
            ),
        }
    }
}

impl Error for SurfaceError {}

/// Solar coordinates and intermediate quantities in report order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolarPosition {
    /// Julian day in UT1.
    pub julian_day: f64,
    /// Julian ephemeris day in terrestrial time.
    pub julian_ephemeris_day: f64,
    /// Julian centuries in UT1 since J2000.
    pub julian_century: f64,
    /// Julian centuries in terrestrial time since J2000.
    pub julian_ephemeris_century: f64,
    /// Julian millennia in terrestrial time since J2000.
    pub julian_ephemeris_millennium: f64,

    /// Earth heliocentric longitude in degrees, wrapped to [0, 360).
    pub earth_heliocentric_longitude: f64,
    /// Earth heliocentric latitude in degrees.
    pub earth_heliocentric_latitude: f64,
    /// Earth-Sun distance in astronomical units.
    pub earth_radius_vector: f64,

    /// Sun geocentric longitude in degrees, wrapped to [0, 360).
    pub geocentric_longitude: f64,
    /// Sun geocentric latitude in degrees.
    pub geocentric_latitude: f64,

    /// `X₀..X₄` (degrees, raw). Equations 15 to 19.
    pub mean_elongation_moon_sun: f64,
    /// Sun mean anomaly in degrees (X1, equation 16).
    pub mean_anomaly_sun: f64,
    /// Moon mean anomaly in degrees (X2, equation 17).
    pub mean_anomaly_moon: f64,
    /// Moon argument of latitude in degrees (X3, equation 18).
    pub argument_latitude_moon: f64,
    /// Moon ascending node longitude in degrees (X4, equation 19).
    pub ascending_longitude_moon: f64,

    /// Nutation correction to longitude in degrees.
    pub nutation_in_longitude: f64,
    /// Nutation correction to obliquity in degrees.
    pub nutation_in_obliquity: f64,

    /// `ε₀` (arc seconds). Equation 24.
    pub mean_obliquity_arcseconds: f64,
    /// True obliquity of the ecliptic in degrees.
    pub true_obliquity: f64,

    /// Aberration correction in degrees.
    pub aberration_correction: f64,
    /// Apparent Sun longitude in degrees.
    pub apparent_sun_longitude: f64,

    /// Mean Greenwich sidereal time in degrees.
    pub mean_sidereal_time: f64,
    /// Apparent Greenwich sidereal time in degrees.
    pub apparent_sidereal_time: f64,

    /// Geocentric right ascension in degrees, wrapped to [0, 360).
    pub geocentric_right_ascension: f64,
    /// Geocentric declination in degrees.
    pub geocentric_declination: f64,

    /// Observer local hour angle in degrees, wrapped to [0, 360).
    pub observer_local_hour_angle: f64,

    /// Equatorial horizontal parallax in degrees.
    pub equatorial_horizontal_parallax: f64,
    /// Parallax correction to right ascension in degrees.
    pub parallax_in_right_ascension: f64,
    /// Topocentric right ascension in degrees.
    pub topocentric_right_ascension: f64,
    /// Topocentric declination in degrees.
    pub topocentric_declination: f64,

    /// Topocentric local hour angle in degrees.
    pub topocentric_local_hour_angle: f64,

    /// Topocentric elevation before atmospheric refraction, in degrees.
    pub topocentric_elevation_unrefracted: f64,
    /// Atmospheric refraction correction in degrees.
    pub atmospheric_refraction: f64,
    /// Topocentric elevation after atmospheric refraction, in degrees.
    pub topocentric_elevation_corrected: f64,
    /// Topocentric zenith angle in degrees.
    pub topocentric_zenith: f64,

    /// Astronomical azimuth in degrees westward from south, in [0, 360).
    pub astronomers_azimuth: f64,
    /// Astronomical azimuth in degrees westward from south, in (-180, 180].
    pub astronomers_azimuth_signed: f64,
    /// Navigational azimuth in degrees eastward from north, in [0, 360).
    pub topocentric_azimuth: f64,

    /// Equation of time in minutes.
    pub equation_of_time: f64,
}

impl SolarPosition {
    /// Compute the solar position with [observed or estimated ΔT](crate::delta_t).
    ///
    /// # Errors
    /// Returns [`SpaTimeError`] for a UTC date outside the SPA calendar.
    pub fn compute(datetime: &SpaDateTime, observer: Observer) -> Result<Self, SpaTimeError> {
        Self::compute_with_horizon(datetime, observer, Horizon::STANDARD)
    }

    /// Compute the solar position with an explicit `ΔT = TT − UT1` in seconds.
    ///
    /// # Errors
    /// Returns [`SpaTimeError`] for an unsupported UTC date or invalid ΔT.
    pub fn compute_with_delta_t(
        datetime: &SpaDateTime,
        delta_t: f64,
        observer: Observer,
    ) -> Result<Self, SpaTimeError> {
        Self::compute_with_delta_t_and_horizon(datetime, delta_t, observer, Horizon::STANDARD)
    }

    /// Compute the solar position with the selected refraction cutoff
    /// using [observed or estimated ΔT](crate::delta_t).
    ///
    /// # Errors
    /// Returns [`SpaTimeError`] for an unsupported UTC date or invalid ΔT.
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
    /// Returns [`SpaTimeError`] for an unsupported UTC date or invalid ΔT.
    pub fn compute_with_delta_t_and_horizon(
        datetime: &SpaDateTime,
        delta_t: f64,
        observer: Observer,
        horizon: Horizon,
    ) -> Result<Self, SpaTimeError> {
        let utc = datetime.utc();
        validate_spa_time(utc, delta_t)?;
        let ut = julian::julian_parts(utc, datetime.dut1());
        let tt = ut.add_seconds(delta_t);
        let jc = ut.century_at(0.0);
        let jce = tt.century_at(0.0);
        let jme = julian::julian_ephemeris_millennium(jce);

        let sun = geocentric::Ephemeris::at(jce);
        let [x0, x1, x2, x3, x4] = nutation::fundamental_arguments(jce);
        let nu0 = sidereal::sidereal_rotation(ut.days_since_j2000(0.0), ut.phase);
        let nu = sidereal::apparent_sidereal_time(nu0, sun.nutation_longitude, sun.true_obliquity);
        let alpha = sun.right_ascension;
        let delta = sun.declination;
        let h = hour_angle::observer_local_hour_angle(nu, observer.longitude(), alpha);

        let xi = parallax::equatorial_horizontal_parallax(sun.radius);
        let topocentric = parallax::topocentric_equatorial_coordinates(
            alpha,
            delta,
            h,
            xi,
            observer.latitude(),
            observer.elevation(),
        );

        let h_prime =
            hour_angle::topocentric_local_hour_angle(h, topocentric.parallax_in_right_ascension);

        let projection = horizontal::Projection::horizontal(
            observer.latitude(),
            topocentric.declination,
            h_prime,
        );
        let e0 = projection.elevation();
        let delta_e =
            horizon.atmospheric_refraction(e0, observer.pressure(), observer.temperature());
        let e_corrected = horizontal::topocentric_elevation_corrected(e0, delta_e);
        let zenith = horizontal::topocentric_zenith_angle(e0, delta_e);

        let gamma = projection.azimuth();
        let gamma_signed = horizontal::astronomers_azimuth_signed(gamma);
        let azimuth = horizontal::topocentric_azimuth_angle(gamma);

        let m = equation_of_time::sun_mean_longitude(jme);
        let eot = equation_of_time::equation_of_time(
            m,
            alpha,
            sun.nutation_longitude,
            sun.true_obliquity,
        );

        Ok(Self {
            julian_day: ut.day(),
            julian_ephemeris_day: tt.day(),
            julian_century: jc,
            julian_ephemeris_century: jce,
            julian_ephemeris_millennium: jme,
            earth_heliocentric_longitude: sun.longitude,
            earth_heliocentric_latitude: sun.latitude,
            earth_radius_vector: sun.radius,
            geocentric_longitude: geocentric::geocentric_longitude(sun.longitude),
            geocentric_latitude: geocentric::geocentric_latitude(sun.latitude),
            mean_elongation_moon_sun: x0,
            mean_anomaly_sun: x1,
            mean_anomaly_moon: x2,
            argument_latitude_moon: x3,
            ascending_longitude_moon: x4,
            nutation_in_longitude: sun.nutation_longitude,
            nutation_in_obliquity: sun.nutation_obliquity,
            mean_obliquity_arcseconds: sun.mean_obliquity,
            true_obliquity: sun.true_obliquity,
            aberration_correction: sun.aberration,
            apparent_sun_longitude: sun.apparent_longitude,
            mean_sidereal_time: nu0,
            apparent_sidereal_time: nu,
            geocentric_right_ascension: alpha,
            geocentric_declination: delta,
            observer_local_hour_angle: h,
            equatorial_horizontal_parallax: xi,
            parallax_in_right_ascension: topocentric.parallax_in_right_ascension,
            topocentric_right_ascension: topocentric.right_ascension,
            topocentric_declination: topocentric.declination,
            topocentric_local_hour_angle: h_prime,
            topocentric_elevation_unrefracted: e0,
            atmospheric_refraction: delta_e,
            topocentric_elevation_corrected: e_corrected,
            topocentric_zenith: zenith,
            astronomers_azimuth: gamma,
            astronomers_azimuth_signed: gamma_signed,
            topocentric_azimuth: azimuth,
            equation_of_time: eot,
        })
    }

    /// Angle of incidence `I` (degrees) of the sun on `surface`.
    /// Section 3.16, equation 47.
    ///
    /// A pure readout of the already-computed `(θ, Γ)`, so one position can
    /// serve any number of surface orientations.
    #[inline]
    #[must_use]
    pub fn surface_incidence(&self, surface: Surface) -> f64 {
        incidence::surface_incidence_angle(
            self.topocentric_zenith,
            self.astronomers_azimuth,
            surface.slope(),
            surface.azimuth_rotation(),
        )
    }
}

impl fmt::Display for SolarPosition {
    #[expect(
        clippy::too_many_lines,
        reason = "Keep the SPA fields in paper order within one report formatter."
    )]
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Julian Day: {}", self.julian_day)?;
        writeln!(f, "Julian Ephemeris Day: {}", self.julian_ephemeris_day)?;
        writeln!(f, "Julian Century: {}", self.julian_century)?;
        writeln!(
            f,
            "Julian Ephemeris Century: {}",
            self.julian_ephemeris_century
        )?;
        writeln!(
            f,
            "Julian Ephemeris Millennium: {}",
            self.julian_ephemeris_millennium
        )?;
        writeln!(
            f,
            "Earth heliocentric longitude L: {}°",
            self.earth_heliocentric_longitude
        )?;
        writeln!(
            f,
            "Earth heliocentric latitude B: {}°",
            self.earth_heliocentric_latitude
        )?;
        writeln!(f, "Earth radius vector R: {} AU", self.earth_radius_vector)?;
        writeln!(
            f,
            "Sun geocentric longitude Θ: {}°",
            self.geocentric_longitude
        )?;
        writeln!(
            f,
            "Sun geocentric latitude β: {}°",
            self.geocentric_latitude
        )?;
        writeln!(
            f,
            "Mean elongation (moon-sun) X₀: {}°",
            self.mean_elongation_moon_sun
        )?;
        writeln!(f, "Mean anomaly (sun) X₁: {}°", self.mean_anomaly_sun)?;
        writeln!(f, "Mean anomaly (moon) X₂: {}°", self.mean_anomaly_moon)?;
        writeln!(
            f,
            "Argument latitude (moon) X₃: {}°",
            self.argument_latitude_moon
        )?;
        writeln!(
            f,
            "Ascending longitude (moon) X₄: {}°",
            self.ascending_longitude_moon
        )?;
        writeln!(
            f,
            "Nutation in longitude Δψ: {}°",
            self.nutation_in_longitude
        )?;
        writeln!(
            f,
            "Nutation in obliquity Δε: {}°",
            self.nutation_in_obliquity
        )?;
        writeln!(
            f,
            "Ecliptic mean obliquity ε₀: {}\"",
            self.mean_obliquity_arcseconds
        )?;
        writeln!(
            f,
            "True obliquity of the ecliptic ε: {}°",
            self.true_obliquity
        )?;
        writeln!(
            f,
            "Aberration correction Δτ: {}°",
            self.aberration_correction
        )?;
        writeln!(
            f,
            "Apparent sun longitude λ: {}°",
            self.apparent_sun_longitude
        )?;
        writeln!(
            f,
            "Mean sidereal time at Greenwich ν₀: {}°",
            self.mean_sidereal_time
        )?;
        writeln!(
            f,
            "Apparent sidereal time at Greenwich ν: {}°",
            self.apparent_sidereal_time
        )?;
        writeln!(
            f,
            "Sun geocentric right ascension α: {}°",
            self.geocentric_right_ascension
        )?;
        writeln!(
            f,
            "Sun geocentric declination δ: {}°",
            self.geocentric_declination
        )?;
        writeln!(
            f,
            "Observer local hour angle H: {}°",
            self.observer_local_hour_angle
        )?;
        writeln!(
            f,
            "Sun equatorial horizontal parallax ξ: {}°",
            self.equatorial_horizontal_parallax
        )?;
        writeln!(
            f,
            "Sun right ascension parallax Δα: {}°",
            self.parallax_in_right_ascension
        )?;
        writeln!(
            f,
            "Topocentric sun right ascension α': {}°",
            self.topocentric_right_ascension
        )?;
        writeln!(
            f,
            "Topocentric sun declination δ': {}°",
            self.topocentric_declination
        )?;
        writeln!(
            f,
            "Topocentric local hour angle H': {}°",
            self.topocentric_local_hour_angle
        )?;
        writeln!(
            f,
            "Topocentric elevation without refraction e₀: {}°",
            self.topocentric_elevation_unrefracted
        )?;
        writeln!(
            f,
            "Atmospheric refraction Δe: {}°",
            self.atmospheric_refraction
        )?;
        writeln!(
            f,
            "Topocentric elevation (corrected) e: {}°",
            self.topocentric_elevation_corrected
        )?;
        writeln!(
            f,
            "Topocentric zenith angle θ: {}°",
            self.topocentric_zenith
        )?;
        writeln!(
            f,
            "Topocentric astronomers' azimuth Γ: {}°",
            self.astronomers_azimuth
        )?;
        writeln!(
            f,
            "Topocentric azimuth (westward from south, signed) Γ′: {}°",
            self.astronomers_azimuth_signed
        )?;
        writeln!(f, "Topocentric azimuth Φ: {}°", self.topocentric_azimuth)?;
        write!(f, "Equation of time E: {} min", self.equation_of_time)
    }
}

#[cfg(test)]
#[cfg_attr(coverage_nightly, coverage(off))]
mod tests {
    use super::{Observer, ObserverError, SolarPosition, Surface, SurfaceError};
    use crate::SpaDateTime;
    use crate::test_fixtures::{
        AZIMUTH, GEOCENTRIC_RIGHT_ASCENSION, LOCAL_HOUR_ANGLE, REFERENCE_DELTA_T_SECONDS,
        REFERENCE_SURFACE_AZIMUTH_ROTATION_DEGREES, REFERENCE_SURFACE_SLOPE_DEGREES,
        TOPOCENTRIC_DECLINATION, TOPOCENTRIC_HOUR_ANGLE, TRUE_OBLIQUITY, ZENITH,
        assert_display_errors, assert_same_bits, reference_datetime, reference_observer, utc,
    };

    #[test]
    fn sub_day_precision_selects_the_correct_side_of_the_refraction_cutoff() {
        // Both instants round to JD 2461120.0. Direct evaluation at 55 decimal digits
        // puts them ten microseconds to either side of the upper-limb crossing.
        let observer = Observer::try_new(0.0, 92.690_012_599_991_23, 0.0, 1010.0, 10.0).unwrap();
        for (dut1, zenith) in [
            (-1e-5_f64, 90.215_121_978_945_16_f64),
            (1e-5_f64, 90.833_370_041_675_12_f64),
        ] {
            let time = SpaDateTime::new(utc(2026, 3, 20, 12, 0, 0))
                .try_with_dut1(dut1)
                .unwrap();
            let sun = SolarPosition::compute_with_delta_t(&time, 67.0, observer).unwrap();
            assert!((sun.topocentric_zenith - zenith).abs() < 1e-9_f64);
        }
    }

    #[test]
    fn horizon_changes_the_correction_only_near_the_limb() {
        let time = SpaDateTime::new(utc(2026, 3, 20, 12, 0, 0));
        let site = Observer::try_with_reference_atmosphere(0.0, 92.69, 0.0).unwrap();
        let zero = crate::Horizon::from_refraction(0.0).unwrap();
        let standard = SolarPosition::compute(&time, site).unwrap();
        let custom = SolarPosition::compute_with_horizon(&time, site, zero).unwrap();
        assert!(standard.atmospheric_refraction > 0.0_f64);
        assert_same_bits(custom.atmospheric_refraction, 0.0);
        assert_same_bits(
            custom.topocentric_elevation_corrected,
            standard.topocentric_elevation_unrefracted,
        );
        assert_same_bits(custom.topocentric_azimuth, standard.topocentric_azimuth);
        let explicit =
            SolarPosition::compute_with_delta_t_and_horizon(&time, 67.0, site, zero).unwrap();
        assert_same_bits(explicit.atmospheric_refraction, 0.0);
    }

    #[test]
    fn ephemeris_keeps_refraction_on_the_correct_side_of_the_horizon() {
        let time = SpaDateTime::new(utc(2000, 3, 19, 2, 50, 10));
        // Direct evaluation at 224 bits puts these elevations on opposite
        // sides of the cutoff. Rounding the day first puts both below it.
        for (longitude, elevation, refraction) in [
            (
                -129.150_336_581_173_58_f64,
                -0.833_369_999_948_247_9_f64,
                0.618_247_986_52_f64,
            ),
            (
                -129.150_336_580_773_57_f64,
                -0.833_370_000_051_751_8_f64,
                0.0_f64,
            ),
        ] {
            let site = Observer::try_new(75.0, longitude, 0.0, 1010.0, 10.0).unwrap();
            let sun = SolarPosition::compute_with_delta_t(&time, 67.0, site).unwrap();
            assert!((sun.topocentric_elevation_unrefracted - elevation).abs() < 1e-12_f64);
            assert!((sun.atmospheric_refraction - refraction).abs() < 1e-11_f64);
        }
    }

    fn reference_surface() -> Surface {
        Surface::try_new(
            REFERENCE_SURFACE_SLOPE_DEGREES,
            REFERENCE_SURFACE_AZIMUTH_ROTATION_DEGREES,
        )
        .unwrap()
    }

    fn reference_position() -> SolarPosition {
        SolarPosition::compute_with_delta_t(
            &reference_datetime(),
            REFERENCE_DELTA_T_SECONDS,
            reference_observer(),
        )
        .unwrap()
    }

    #[test]
    fn compute_matches_table_a5_1() {
        let p = reference_position();

        assert!((p.julian_day - 2_452_930.312_847).abs() < 1e-6_f64);

        assert!((p.earth_heliocentric_longitude - 24.018_261_691_7).abs() < 1e-6_f64);
        assert!((p.earth_heliocentric_latitude - -0.000_101_121_9).abs() < 1e-9_f64);
        assert!((p.earth_radius_vector - 0.996_542_297_4).abs() < 1e-9_f64);

        assert!((p.geocentric_longitude - 204.018_261_691_7).abs() < 1e-6_f64);
        assert!((p.geocentric_latitude - 0.000_101_121_9).abs() < 1e-9_f64);

        assert!((p.nutation_in_longitude - -0.003_998_40).abs() < 1e-8_f64);
        assert!((p.nutation_in_obliquity - 0.001_666_57).abs() < 1e-8_f64);

        let epsilon0_round_trip = (TRUE_OBLIQUITY - 0.001_666_57_f64) * 3_600.0_f64;
        assert!((p.mean_obliquity_arcseconds - epsilon0_round_trip).abs() < 0.1_f64);
        assert!((p.true_obliquity - TRUE_OBLIQUITY).abs() < 1e-6_f64);

        assert!((p.apparent_sun_longitude - 204.008_551_928_1).abs() < 1e-6_f64);

        // ν₀ and ν are not printed in Table A5.1; expected values are the
        // NREL reference implementation's output (ν also equals H − σ + α).
        assert!((p.mean_sidereal_time - 318.515_578).abs() < 1e-4_f64);
        assert!((p.apparent_sidereal_time - 318.511_910).abs() < 1e-4_f64);

        assert!((p.geocentric_right_ascension - GEOCENTRIC_RIGHT_ASCENSION).abs() < 1e-4_f64);
        assert!((p.geocentric_declination - -9.314_34).abs() < 1e-4_f64);

        assert!((p.observer_local_hour_angle - LOCAL_HOUR_ANGLE).abs() < 1e-4_f64);

        assert!((p.topocentric_right_ascension - 202.227_04).abs() < 1e-4_f64);
        assert!((p.topocentric_declination - TOPOCENTRIC_DECLINATION).abs() < 1e-4_f64);

        assert!((p.topocentric_local_hour_angle - TOPOCENTRIC_HOUR_ANGLE).abs() < 1e-4_f64);

        assert!((p.topocentric_zenith - ZENITH).abs() < 1e-4_f64);
        assert!((p.topocentric_elevation_corrected - (90.0_f64 - ZENITH)).abs() < 1e-4_f64);
        assert!((p.astronomers_azimuth - 14.340_24).abs() < 1e-4_f64);
        assert!((p.astronomers_azimuth_signed - 14.340_24).abs() < 1e-4_f64);
        assert!((p.topocentric_azimuth - AZIMUTH).abs() < 1e-4_f64);

        assert!((p.surface_incidence(reference_surface()) - 25.187_00).abs() < 1e-4_f64);

        assert!((p.equation_of_time - 14.641_503).abs() < 1e-4_f64);
    }

    #[test]
    fn compute_wires_intermediates_to_section_functions() {
        use crate::{
            apparent, equation_of_time, horizontal, incidence, julian, nutation, obliquity,
            parallax,
        };

        let dt = reference_datetime();
        let observer = reference_observer();
        let p =
            SolarPosition::compute_with_delta_t(&dt, REFERENCE_DELTA_T_SECONDS, observer).unwrap();

        // The Appendix A.5 instant is 1,385 days and 27,030 seconds after J2000.
        let seconds = 27_030.0_f64;
        let tt = seconds + REFERENCE_DELTA_T_SECONDS;
        let ut_days = 1_385.0_f64 + seconds / crate::time::SECONDS_PER_DAY;
        let tt_days = 1_385.0_f64 + tt / crate::time::SECONDS_PER_DAY;
        let jc = ut_days / julian::DAYS_PER_CENTURY;
        let jce = tt_days / julian::DAYS_PER_CENTURY;
        let jme = julian::julian_ephemeris_millennium(jce);
        assert_same_bits(p.julian_day, julian::julian_day(&dt));
        assert_same_bits(p.julian_ephemeris_day, julian::J2000 + tt_days);
        assert_same_bits(p.julian_century, jc);
        assert_same_bits(p.julian_ephemeris_century, jce);
        assert_same_bits(p.julian_ephemeris_millennium, jme);

        let [x0, x1, x2, x3, x4] = nutation::fundamental_arguments(jce);
        assert_same_bits(p.mean_elongation_moon_sun, x0);
        assert_same_bits(p.mean_anomaly_sun, x1);
        assert_same_bits(p.mean_anomaly_moon, x2);
        assert_same_bits(p.argument_latitude_moon, x3);
        assert_same_bits(p.ascending_longitude_moon, x4);

        assert_same_bits(
            p.mean_obliquity_arcseconds,
            obliquity::mean_obliquity_of_ecliptic_arcseconds(jme),
        );

        let r = p.earth_radius_vector;
        assert_same_bits(p.aberration_correction, apparent::aberration_correction(r));
        assert_same_bits(
            p.equatorial_horizontal_parallax,
            parallax::equatorial_horizontal_parallax(r),
        );

        let xi = parallax::equatorial_horizontal_parallax(r);
        let topocentric = parallax::topocentric_equatorial_coordinates(
            p.geocentric_right_ascension,
            p.geocentric_declination,
            p.observer_local_hour_angle,
            xi,
            observer.latitude(),
            observer.elevation(),
        );
        assert_same_bits(
            p.parallax_in_right_ascension,
            topocentric.parallax_in_right_ascension,
        );

        let e0 = horizontal::topocentric_elevation_without_refraction(
            observer.latitude(),
            p.topocentric_declination,
            p.topocentric_local_hour_angle,
        );
        let delta_e =
            horizontal::atmospheric_refraction(e0, observer.pressure(), observer.temperature());
        assert_same_bits(p.topocentric_elevation_unrefracted, e0);
        assert_same_bits(p.atmospheric_refraction, delta_e);
        assert_same_bits(
            p.topocentric_elevation_corrected,
            horizontal::topocentric_elevation_corrected(e0, delta_e),
        );

        assert_same_bits(
            p.astronomers_azimuth_signed,
            horizontal::astronomers_azimuth_signed(p.astronomers_azimuth),
        );

        let surface = reference_surface();
        assert_same_bits(
            p.surface_incidence(surface),
            incidence::surface_incidence_angle(
                p.topocentric_zenith,
                p.astronomers_azimuth,
                surface.slope(),
                surface.azimuth_rotation(),
            ),
        );

        let m = equation_of_time::sun_mean_longitude(jme);
        assert_same_bits(
            p.equation_of_time,
            equation_of_time::equation_of_time(
                m,
                p.geocentric_right_ascension,
                p.nutation_in_longitude,
                p.true_obliquity,
            ),
        );
    }

    #[test]
    fn display_propagates_writer_errors() {
        assert_display_errors(&reference_position());
    }

    #[test]
    fn observer_constants_match_published_references() {
        assert_same_bits(
            Observer::REFERENCE_PRESSURE_MILLIBARS,
            crate::horizontal::STANDARD_PRESSURE_MILLIBARS,
        );
        assert_same_bits(Observer::REFERENCE_PRESSURE_MILLIBARS, 1_010.0_f64);
        assert_same_bits(
            Observer::REFERENCE_TEMPERATURE_CELSIUS,
            crate::horizontal::REFERENCE_TEMPERATURE_KELVIN
                - crate::horizontal::KELVIN_OFFSET_FROM_CELSIUS,
        );
        assert_same_bits(Observer::REFERENCE_TEMPERATURE_CELSIUS, 10.0_f64);
        assert_same_bits(Observer::ISA_PRESSURE_MILLIBARS, 1_013.25_f64);
        assert_same_bits(Observer::ISA_TEMPERATURE_CELSIUS, 15.0_f64);
    }

    #[test]
    fn observer_try_with_reference_atmosphere_uses_paper_constants() {
        let obs = Observer::try_with_reference_atmosphere(38.346_02, -0.490_68, 3.0).unwrap();
        assert_same_bits(obs.latitude(), 38.346_02_f64);
        assert_same_bits(obs.longitude(), -0.490_68_f64);
        assert_same_bits(obs.elevation(), 3.0_f64);
        assert_same_bits(obs.pressure(), Observer::REFERENCE_PRESSURE_MILLIBARS);
        assert_same_bits(obs.temperature(), Observer::REFERENCE_TEMPERATURE_CELSIUS);
    }

    #[test]
    fn observer_try_at_sea_level_isa_uses_isa_constants() {
        let obs = Observer::try_at_sea_level_isa(40.0, -3.0).unwrap();
        assert_same_bits(obs.latitude(), 40.0_f64);
        assert_same_bits(obs.longitude(), -3.0_f64);
        assert_same_bits(obs.elevation(), 0.0_f64);
        assert_same_bits(obs.pressure(), Observer::ISA_PRESSURE_MILLIBARS);
        assert_same_bits(obs.temperature(), Observer::ISA_TEMPERATURE_CELSIUS);
    }

    #[test]
    fn reference_atmosphere_collapses_equation_42_to_saemundsson() {
        let obs = Observer::try_with_reference_atmosphere(0.0, 0.0, 0.0).unwrap();
        for &e0 in &[0.0_f64, 10.0_f64, 45.0_f64, 89.0_f64] {
            let actual =
                crate::horizontal::atmospheric_refraction(e0, obs.pressure(), obs.temperature());
            let aux = e0 + 10.3_f64 / (e0 + 5.11_f64);
            let expected = 1.02_f64 / (60.0_f64 * aux.to_radians().tan());
            assert!((actual - expected).abs() < 1e-15_f64);
        }
    }

    #[test]
    fn observer_temperature_floor_matches_equation_42_offset() {
        assert_same_bits(
            Observer::TEMPERATURE_FLOOR_CELSIUS_EXCLUSIVE,
            -crate::horizontal::KELVIN_OFFSET_FROM_CELSIUS,
        );
        assert_same_bits(Observer::TEMPERATURE_FLOOR_CELSIUS_EXCLUSIVE, -273.0_f64);
    }

    #[test]
    fn observer_try_new_round_trips_through_accessors() {
        let obs = Observer::try_new(39.742_476, -105.1786, 1830.14, 820.0, 11.0).unwrap();
        assert_same_bits(obs.latitude(), 39.742_476_f64);
        assert_same_bits(obs.longitude(), -105.178_6_f64);
        assert_same_bits(obs.elevation(), 1_830.14_f64);
        assert_same_bits(obs.pressure(), 820.0_f64);
        assert_same_bits(obs.temperature(), 11.0_f64);
    }

    #[test]
    fn observer_accepts_inclusive_bounds() {
        for &lat in &[-90.0_f64, 90.0_f64] {
            for &lon in &[-180.0_f64, 180.0_f64] {
                assert!(Observer::try_new(lat, lon, 0.0, 1013.25, 15.0).is_ok());
            }
        }
    }

    #[test]
    fn observer_rejects_invalid_latitude() {
        for bad in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            90.000_001_f64,
            -90.000_001_f64,
            180.0_f64,
        ] {
            assert!(matches!(
                Observer::try_new(bad, 0.0, 0.0, 1013.25, 15.0),
                Err(ObserverError::InvalidLatitude(_)),
            ));
        }
    }

    #[test]
    fn observer_rejects_invalid_longitude() {
        for bad in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            180.000_001_f64,
            -180.000_001_f64,
            360.0_f64,
        ] {
            assert!(matches!(
                Observer::try_new(0.0, bad, 0.0, 1013.25, 15.0),
                Err(ObserverError::InvalidLongitude(_)),
            ));
        }
    }

    #[test]
    fn observer_rejects_non_finite_elevation() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                Observer::try_new(0.0, 0.0, bad, 1013.25, 15.0),
                Err(ObserverError::InvalidElevation(_)),
            ));
        }
    }

    #[test]
    fn observer_rejects_invalid_pressure() {
        for bad in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            5_000.000_001_f64,
            f64::MAX,
            -1.0_f64,
            -1_013.25_f64,
        ] {
            assert!(matches!(
                Observer::try_new(0.0, 0.0, 0.0, bad, 15.0),
                Err(ObserverError::InvalidPressure(_)),
            ));
        }
    }

    #[test]
    fn observer_rejects_invalid_temperature() {
        for bad in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -273.0_f64,
            -273.000_001_f64,
            -1e6_f64,
            6_000.000_001_f64,
            f64::MAX,
        ] {
            assert!(matches!(
                Observer::try_new(0.0, 0.0, 0.0, 1013.25, bad),
                Err(ObserverError::InvalidTemperature(_)),
            ));
        }
    }

    #[test]
    fn observer_try_with_reference_atmosphere_rejects_invalid_geographics() {
        assert!(matches!(
            Observer::try_with_reference_atmosphere(f64::NAN, 0.0, 0.0),
            Err(ObserverError::InvalidLatitude(_)),
        ));
        assert!(matches!(
            Observer::try_with_reference_atmosphere(0.0, f64::NAN, 0.0),
            Err(ObserverError::InvalidLongitude(_)),
        ));
        assert!(matches!(
            Observer::try_with_reference_atmosphere(0.0, 0.0, f64::NAN),
            Err(ObserverError::InvalidElevation(_)),
        ));
    }

    #[test]
    fn observer_try_at_sea_level_isa_rejects_invalid_geographics() {
        assert!(matches!(
            Observer::try_at_sea_level_isa(f64::NAN, 0.0),
            Err(ObserverError::InvalidLatitude(_)),
        ));
        assert!(matches!(
            Observer::try_at_sea_level_isa(0.0, f64::NAN),
            Err(ObserverError::InvalidLongitude(_)),
        ));
    }

    #[test]
    fn observer_error_display_mentions_field_and_value() {
        for (err, field) in [
            (ObserverError::InvalidLatitude(91.0), "latitude"),
            (ObserverError::InvalidLongitude(181.0), "longitude"),
            (ObserverError::InvalidElevation(f64::NAN), "elevation"),
            (ObserverError::InvalidPressure(-1.0), "pressure"),
            (ObserverError::InvalidTemperature(-300.0), "temperature"),
        ] {
            assert!(format!("{err}").contains(field));
        }
    }

    #[test]
    fn surface_try_new_round_trips_through_accessors() {
        let surface = Surface::try_new(30.0, -10.0).unwrap();
        assert_same_bits(surface.slope(), 30.0_f64);
        assert_same_bits(surface.azimuth_rotation(), -10.0_f64);
    }

    #[test]
    fn surface_accepts_inclusive_bounds() {
        for &slope in &[0.0_f64, 180.0_f64] {
            for &azimuth in &[-180.0_f64, 180.0_f64] {
                assert!(Surface::try_new(slope, azimuth).is_ok());
            }
        }
    }

    #[test]
    fn surface_rejects_invalid_slope() {
        for bad in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -0.000_001_f64,
            180.000_001_f64,
            360.0_f64,
        ] {
            assert!(matches!(
                Surface::try_new(bad, 0.0),
                Err(SurfaceError::InvalidSlope(_)),
            ));
        }
    }

    #[test]
    fn surface_rejects_invalid_azimuth_rotation() {
        for bad in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            180.000_001_f64,
            -180.000_001_f64,
            360.0_f64,
        ] {
            assert!(matches!(
                Surface::try_new(0.0, bad),
                Err(SurfaceError::InvalidAzimuthRotation(_)),
            ));
        }
    }

    #[test]
    fn surface_horizontal_and_default_are_equivalent() {
        let h = Surface::horizontal();
        assert_same_bits(h.slope(), 0.0_f64);
        assert_same_bits(h.azimuth_rotation(), 0.0_f64);
        assert_eq!(Surface::default(), h);
    }

    #[test]
    fn surface_error_display_mentions_field_and_value() {
        for (err, field) in [
            (SurfaceError::InvalidSlope(-1.0), "slope"),
            (SurfaceError::InvalidAzimuthRotation(200.0), "azimuth"),
        ] {
            assert!(format!("{err}").contains(field));
        }
    }

    #[test]
    fn observer_accepts_zero_pressure_and_rejects_overflowing_atmospheres() {
        let vacuum = Observer::try_new(0.0, 0.0, 0.0, 0.0, 10.0).unwrap();
        let position =
            SolarPosition::compute_with_delta_t(&reference_datetime(), 67.0, vacuum).unwrap();
        assert!(position.atmospheric_refraction.abs() < f64::EPSILON);
        assert!(Observer::try_new(0.0, 0.0, 0.0, 5000.0, 6000.0).is_ok());
        assert!(Observer::try_new(0.0, 0.0, 0.0, f64::MAX, -272.999).is_err());
    }
}
