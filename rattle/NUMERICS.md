# Numerical guarantees

Run `python3 -I certify.py` here or `./rattle/helioxide check` at the repository root. The [checker](certify.py) uses exact fractions from the Python standard library. Its reference is real arithmetic on the SPA formulas, with the same UTC date, clock, binary64 inputs and chosen ΔT. Table entries denote exact decimals, except for the five rational cubic coefficients from equations 15 to 19. The checker verifies their binary64 encodings.

Horizon refraction ranges from −1° to +1°. The solar centre cutoff is the negative sum of the 0.26667° solar radius and the requested refraction. The standard 0.5667° selects the exact decimal −0.83337° before rounding, including when requested explicitly. For other values the checker includes the rounding of the solar radius and the addition. The local solver for nearly tangent crossings uses the exact decimal standard or the full binary64 custom cutoff.

For equation 42 the real-valued reference uses `cos(x) / sin(x)`, where x is the adjusted elevation in radians. This continuous extension of reciprocal tangent gives zero correction at exactly π/2. The checker separately bounds the floating-point tangent used by the program.

The [Rattle contracts](README.md#what-verification-covers) apply to the compiled programs. This additional calculation models the order of operations by hand. It checks digests of the reviewed source and reads its tables and constants. When a digest changes, check the formulas, evaluation order and data layout against the model before updating it.

## Scope of the bounds

Each limit in the table includes the conversion from UTC and is an absolute error. The checker also reports the separate series errors at a fixed century or millennium, treating the supplied binary64 argument as exact. Circular errors use the shortest distance modulo a turn or, for the equation of time, modulo 1,440 minutes. The bounds apply to numerical evaluation. Accuracy of the astronomical model, observation data, estimates of ΔT and physical refraction are separate sources of uncertainty. For events the reference uses the day's chosen ΔT and DUT1 at the returned UTC instant. The angular residuals measure the distance to the geocentric meridian or horizon condition from appendix A.2.

| Quantity | Upper bound | Conditions in addition to validated inputs |
| --- | ---: | --- |
| Geocentric right ascension | 3.2e-9° | Circular |
| Geocentric declination | 6.6e-10° | All |
| Local hour angle | 3.8e-9° | Circular |
| Equation of time | 2e-8 min | Circular |
| Unrefracted elevation | 6.1e-9° | Terrestrial |
| Zenith after refraction | 1.4e-8° | Terrestrial, atmosphere |
| Azimuth | 6.1e-7° | Terrestrial, projection, circular |
| Surface incidence | 6.2e-7° | Terrestrial, atmosphere, projection |
| Transit hour angle | 3.5e-6° | Returned transit |
| Sunrise and sunset altitude relative to the selected horizon | 2.9e-4° | Returned crossing |
| Time to the nearest model transit | 0.00085 s | Returned transit |
| Time to the nearest model horizon crossing | 0.10 s | Returned crossing, absolute latitude at most 60° |

- **Terrestrial** means an absolute observer height at most 6,378,140 m. Beyond the Sun the parallax vector can reverse direction. Close to a zero vector, a small position error can produce a large angular error.
- **Atmosphere** requires `(P / 1010) * (283 / (273 + T)) ≤ 2` for pressure P in millibars and temperature T in °C. The exact unrefracted elevation must be more than 6.1e-9° from the selected cutoff. Crossing that threshold switches the correction on or off.
- **Projection** requires a horizontal component of the ideal unit direction of at least 0.01, equal to the cosine of the unrefracted elevation. At the zenith or nadir azimuth is undefined.

## Time and ephemeris

The [calendar contracts](calendar/specs/Lib.antt) count the year from one January 1 to the next. Bounding the clock fraction and rounding the elapsed days, division and final sum limits the error in the decimal year to 5e-13 years. For observed ΔT the checker bounds the two samples and the interpolation fraction. For the estimate it bounds each Horner polynomial on its own closed interval and the long-term parabola on the full date range. Both paths give a magnitude below one day, so the automatic value fits the same input limit as an explicit ΔT. At a piecewise boundary either branch is included in this range check.

The calculation retains a fractional day relative to noon. In equation 28 the integer part of one rotation per day vanishes modulo 360°. Keeping the fraction separate preserves the diurnal rotation even when distinct instants round to one Julian day. Ephemeris centuries use the integer day difference from J2000 before adding the fraction and ΔT. The bound also includes rounding the offsets of the event samples.

From J2000, 4,001 years of 366 days cover the supported years -2000 through 6000. Ten extra days cover conversion to local time and back (each offset under 26 hours), the clock within the date, DUT1 (under one second), ΔT (at most one day), the furthest event sample (1.5 days) and rounding. The resulting epoch fits within 40.1 centuries or 4.01 millennia in absolute value.

The model assumes IEEE 754 binary64, gradual underflow and rounding to nearest with ties to even for floating-point arithmetic. The final conversion to integer nanoseconds rounds ties away from zero. The multiplication by nanoseconds per day and that conversion together contribute at most 0.515625 ns. For each intermediate it tracks an upper bound on the magnitude of the real value and another on its absolute error. It charges half the largest applicable grid spacing per rounding. Charging both product and sum roundings covers fused and separate multiply-adds. For nutation this includes grouping the five cubics by power and subtracting a quarter turn from the longitude phase at compile time. The obliquity sum skips terms whose two amplitudes are zero. The checker follows each sum in its own lane order and allows any final addition tree over four lanes. Consecutive Taylor sums enclose the cosine of the constant L5 phase and the sine of the horizon angle tightly enough to verify both stored values bit for bit.

Machin's identity and alternating arctangent series enclose π. The large bias rounds a scaled angle to an integer because the grid spacing there is exactly one. The integer times the high part of a turn fits in the binary64 significand. The checker bounds the remaining reduction error even when the chosen integer differs from the nearest exact turn. Sine and cosine change by at most the change in their argument in radians.

On `|x| ≤ 1.571`, subtract the degree-25 Taylor polynomial of sine from the real evaluation polynomial, divide out the common factor `x` and set `z = (x / 1.571)^2`. The resulting polynomial on `[0, 1]` lies between its extreme Bernstein coefficients. Five rounds of midpoint subdivision tighten this enclosure. The checker adds the Taylor remainder, evaluation roundings and argument errors, then propagates them through each lane, reduction, Horner step and final unit conversion. It checks the value at π/2 rounded to binary64 under all 128 combinations of fused and separate multiply-adds to establish the exact cosine of zero.

## Rotations and finite ranges

Subtracting the absolute amplitudes of all variable terms and the rounding error from the positive constant in the radius series keeps the distance strictly between 0.978 and 1.023 astronomical units. This bounds the divisors in aberration and parallax. At latitude φ the squared ellipsoid radius is k² sin² φ + cos² φ, where k is the polar radius factor. This lies in [k², 1]. The checker bounds the rounded sum away from zero and divides the error in the squared radius by a lower bound on the sum of the two radii to bound the change after taking the square root. The ideal ecliptic rotation preserves unit length. Its maximum north component bounds the derivatives of both inverse sine and right ascension.

In the local and panel frames, the solar vector has one axial and two transverse components. Elevation and incidence use `atan2` of the axial component and the transverse length, in the appropriate order. Their ideal pair has unit length even when the directions coincide. The derivative of the angular coordinate has norm `1 / r` at radius r. The checker subtracts the full displacement bound from the lower bound on r before applying this derivative. A change to a rotation angle moves a unit direction by at most that angle in radians.

The [elementary function contracts](https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle/library/core/specs/Numbers/Elementary.antt) allow a relative perturbation of at most `2^-56` before rounding and an extra rounding at the smallest sizes. Even that perturbation at π/2 and π leaves the results below the next rounding midpoint. The corresponding degree values stay within 90° and 180°.

The checker also bounds the parallax vector at the largest finite binary64 height and the refraction term over the full pressure and temperature ranges. The smallest allowed temperature gap above -273 °C is one binary64 step. Above the lowest cutoff, the derivative of the adjusted elevation in equation 42 is between zero and one. The checker bounds arithmetic at the rounded elevation and adds the elevation error once. The sine of the adjusted angle stays away from zero. The enclosure of π places the tangent pole strictly between two adjacent binary64 arguments. Expressing the correction through cotangent bounds the error across that pole. These range checks establish numerical headroom even where the tighter angular bounds have additional conditions.

## Civil-day events

The standard horizon fixes the interpolation nodes for every calculation. Changing refraction therefore preserves transit and its altitude. The crossing solver compares its candidates and final residuals with the selected horizon.

Near the poles the seasonal change in declination can carry the Sun through the horizon after a daily minimum. Fixed twelve-hour intervals around consecutive noons can overlap or leave gaps. The solver bounds this search by the lower transits, where the hour angle is 180°. If a rotation contains three crossings, `SolarDay` reports the pair around the daily maximum.

The checker follows each correction from half a day before or after noon to the lower transit. It bounds the remaining hour angle, converts it to a time error and includes the resulting change in declination in the altitude error. This error is below the solver's 0.0003° margin. Within that margin the solver evaluates the ephemeris directly from mean solar midnight. Adjacent rotations at the same site with the same time corrections then use the same reference for this decision.

The solver bisects changes in the slope of the sine of the altitude. It can stop as soon as the height is on the desired side of the horizon by more than the angular margin in radians. The checker bounds the error in the difference of the two sines by that margin. Inside the margin the solver evaluates the series directly. The resulting sign determines the bracket and the choice of ephemeris for bisection.

A maximum or minimum within the sine tolerance of the horizon needs finer resolution. A second difficult case occurs near a quarter turn from transit, when seasonal motion almost cancels daily rotation. The [local solver](src/solar_time/grazing.rt) projects the ecliptic vector onto the vertical and subtracts the horizon before rounding the difference to binary64. It takes samples at ±30, ±60, ±90 and ±120 seconds from the candidate. A shallow crossing outside that window can start a new window. Outside the local curves the search uses the direct series.

The symmetric samples determine a polynomial of degree seven. With x measured in units of 30 seconds from the center, the even part and the odd part divided by x are cubics in x² at 1, 4, 9 and 16. The inflection of the leading cubic separates two nearby turns. If the slope at the split reverses sign relative to the endpoints, the solver bisects the slope on each side. Otherwise both intervals share the point at the split, including when its slope is zero. The contracts on `turn_pair` prove that the two copies are identical. A monotone crossing then belongs to one of the adjoining intervals even when two independently rounded midpoints would straddle it.

When the root search can reuse a local curve, it continues past the 40 iterations used for direct evaluation to complete 50 bisections. With endpoints in the interval from -1 to 2 days, the checker bounds the remaining interval by one nanosecond, including midpoint rounding. The interval width measures the resolution of the search on that curve. The approximation of the curve itself contributes a separate error.

### Error of the local curve

The reference for each sample uses the supplied binary64 UT1 day anchor, center, observer coordinates and ΔT, an exact offset in seconds and the printed SPA coefficients. [Wide](series/src/wide.rt) keeps a leading component and a correction. For each scaled decimal the checker verifies that rounding its product with the scale recovers the exact integer. It also checks the five reciprocal coefficients, the two components of π and the lower bound on the Earth to Sun distance.

Let u = 2⁻⁵³. In a normalized pair representing x, the correction has magnitude at most u |x| plus one subnormal unit. The implementation uses TwoSum for additions and Fast2Sum for normalizing products and quotients. The [error-free transformations and product algorithm](https://guillaume.melquiond.fr/doc/23-actanum.pdf#page=68) assume rounding to nearest and fused multiply-add. The following absolute budgets use the sum of input magnitudes for addition, the product of magnitudes for multiplication and the magnitude of the quotient for division.

- Adding the two corrections and then the residual of the leading sum rounds quantities bounded by 3u times the addition scale. The total error is below 8u² times that scale.
- For a product, the omitted product of the low parts costs at most u² times the product scale. The fused residual and the two cross products have combined magnitude below 5u times that scale. Including their roundings costs less than 32u² times the scale. For a scalar quotient, the fused subtraction of the leading quotient times the divisor leaves a residual below 3u times the dividend. Adding the low part and dividing this residual costs less than 32u² times the quotient scale.
- For a pair divisor the first quotient times the divisor differs from the dividend by at most 5u times the dividend magnitude. Forming that residual with a pair product and sum costs at most (2 × 32 + 3 × 8)u² times the dividend magnitude. Rounding the residual to its leading word and dividing by the leading divisor adds less than 32u² times the quotient scale. The correction stays smaller than the leading quotient.

The checker budgets 2⁻⁹⁶ = 1,024u² times the larger of one and the operation scale. Pair intermediates are bounded by 2⁶⁴. Subnormal rounding terms, even after multiplication by these magnitudes, fit within the absolute allowance. If both inputs to Fast2Sum are tiny enough for their order to reverse, the absolute allowance also covers rounding both additions. The bounds themselves round outward on a grid of 2⁻¹⁶⁰.

After whole turns cancel, four halvings put the cosine argument near zero. Scaling the degree-16 Taylor polynomial by 16! gives exact integer coefficients. The checker propagates the first omitted term and rounding through the four double-angle steps. It then uses the unit Lipschitz bound for sine and cosine to include the angle and reduction errors. Propagating through both tables and the final projection bounds each sample's absolute error in sine units before rounding to binary64 by 2e-22.

Differentiating the solar and observer rotations eight times bounds the interpolation remainder by 3e-23 in sine units. The checker multiplies the derivative bound by the eighth power of the step in days and the maximum product of the eight node distances, then divides by 8!. Including the final sample roundings, divided differences and polynomial evaluation gives a uniform bound of 3e-12 at each binary64 x in [-4, 4]. This bound covers the curve value. Near tangency, even a small height uncertainty can change the number of roots.

### Returned instants

The final residual uses the signed hour angle and declination of the returned event. The checker includes the rounding of the angle reduction and verifies that the interpolation bounds also cover direct evaluation.

The event model samples right ascension minus the equation of the equinoxes and declination. This lets it use mean sidereal rotation from equation 28. The rate is its derivative at the first instant of the local day. The checker adds the Taylor remainder of this cubic for displacements of up to two days.

The margin around midnight is 8°. To obtain it, separate the constant and linear terms of the heliocentric longitude from the periodic terms. Compare the linear rate to the sidereal drift over the full epoch range and allow up to a day of TT offset. Bound the other terms by their absolute amplitudes. Rotation to the equator changes the longitude by an angle whose sine is at most `(e²/4 + b e) / r`, where e bounds the obliquity in radians, b bounds absolute ecliptic latitude in radians and r bounds the equatorial projection from below. The dot product stays positive, selecting the acute angle. Near midnight the code uses the hour angle at the day boundary to choose the rotation.

The checker bounds the first three derivatives per day of each sampled coordinate. It uses the product and chain rules on the exact series, then bounds equatorial motion by the norms of the rotation matrices and their derivatives. For the unwrapped right ascension it differentiates the imaginary part of `log(x + i y)` locally, where x and y are the equatorial components. For declination it differentiates the inverse sine of the north component. The horizontal radius bound keeps both derivatives finite.

For a coordinate with third derivative bounded by M, the quadratic interpolation error is at most `M |x (x² - h²)| / 6`. Here x is the time in days from the center and h is the sample spacing. The checker propagates binary64 errors through the sampled values, angle unwrapping, divided differences and polynomial evaluation. The [solver](src/solar_time.rt) checks both the distance from the center and the residual of each candidate before returning it. The timestamp bound includes the multiplication by nanoseconds per day and the final rounding. The [AnTT contract](specs/Lib.antt) relates these operations to the integer UTC instant, including events on adjacent dates.

Within 0.5° of a pole, the daily altitude amplitude can be smaller than the bound on the daily change in declination. Here the solver samples six hours either side of the center, near the largest daily rates of change of altitude. It adds `c x (x² - h²)` to the declination quadratic, with `c = -δ′ α′² / 6`. The slopes δ′ and α′ come from the centered samples, with α′ in radians per day. For uniform great-circle motion at the equator the third derivative of declination equals `-δ′ α′²`. This approximation preserves all three sample values in real arithmetic. The checker allows the full magnitude of the correction in addition to the quadratic error, including the rounding of the slopes and the cubic evaluation. The time bound up to 60° uses the unmodified quadratic.

On the unit sphere, changing hour angle by a and declination by b moves a direction by at most `sqrt(a² + b²)` in the same angular units. This bounds the change in altitude. Near the target altitude the inverse sine has a bounded derivative, converting the solver's sine residual to degrees. The bound covers each reported instant regardless of the path taken by the root search. At tangency the altitude rate can vanish. A small angular residual alone cannot guarantee the existence, direction or precise time of a physical crossing, or establish that a search found every crossing. The [date sweep](bench/src/sweep.rt) independently recomputes positions at each returned event.

### From angle to time

The unwrapped hour angle H increases strictly. The checker subtracts upper bounds on sidereal drift and right ascension rate from 360° per day. Dividing the transit residual by this lower rate brackets a unique meridian passage within 0.85 ms of the timestamp.

At absolute latitudes up to 60°, the checker bounds the declination, its drift and the departure from half a turn in twelve hours. The separation from the horizon exceeds both margins in the solver, so it always uses the ordinary half-day brackets. The altitude at transit is above the horizon and the altitudes twelve hours to either side are below it. The sign checks include interpolation and rounding errors in the sine of the altitude. The solver uses the earlier half-day interval for sunrise and the later one for sunset. Its initial estimate lies in that interval, each Newton step must stay inside the current bracket and bisection preserves the bracket. This shorter interval bounds the angular residual by 9.1e-5°.

The checker encloses the ideal altitude throughout the 0.10 seconds on either side of the reported crossing. For latitude φ, declination δ and altitude a, the squared coefficient of the hour rate in the derivative of sine altitude is `(cos φ cos δ)² - (sin a - sin φ sin δ)²`, with angles measured in radians. A positive lower bound keeps the coefficient's sign fixed. Even after subtracting the largest possible contribution from changing declination, the altitude changes by more than the residual in 0.10 seconds. Continuity and monotonicity give a unique model crossing in this interval. In either half-day interval, a reversed sign of sine H would place the event close to a meridian. The same lower bound rules that out and keeps rounding from changing the sign. Negative hour angles identify sunrise and positive angles identify sunset.

These intervals locate roots of the real-valued equations with the same time corrections, including when a root is very close to a civil-date boundary. A change to the assumed ΔT, refraction or horizon can shift the physical event.
