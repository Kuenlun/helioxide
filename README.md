# helioxide

[![CI](https://github.com/Kuenlun/helioxide/actions/workflows/rust.yml/badge.svg?branch=master)](https://github.com/Kuenlun/helioxide/actions/workflows/rust.yml)
[![codecov](https://codecov.io/gh/Kuenlun/helioxide/branch/master/graph/badge.svg)](https://codecov.io/gh/Kuenlun/helioxide)
[![Crates.io](https://img.shields.io/crates/v/helioxide.svg)](https://crates.io/crates/helioxide)
[![Docs.rs](https://docs.rs/helioxide/badge.svg)](https://docs.rs/helioxide)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue.svg)](#license)

Helioxide computes solar position, surface incidence, sunrise, solar noon and sunset in safe Rust. The [Rattle edition](https://github.com/Kuenlun/helioxide/tree/58-rattle/rattle) provides a standalone x86-64-v3 Linux executable and [machine-checked numerical bounds](https://github.com/Kuenlun/helioxide/blob/58-rattle/rattle/NUMERICS.md).

Both implement the [Solar Position Algorithm](https://midcdmz.nlr.gov/spa/) by Reda and Andreas. The authors report an angular uncertainty of ±0.0003° for years −2000 to 6000.

## Performance and accuracy

| Implementation | Time per full calculation | Speed vs. C |
| --- | ---: | ---: |
| Original SPA (C) | 17.444 µs | 1× |
| Helioxide Rust 0.8.1 | 1.945 µs | **9.0×** |
| [Helioxide Rattle 0.1.0-alpha.2](https://github.com/Kuenlun/helioxide/releases/tag/rattle-v0.1.0-alpha.2) | 1.840 µs | **9.5×** |

Each call computes position, surface incidence and all three daily events. The C program wraps event times to 24 hours. Helioxide also resolves the date of each crossing, even when it falls on an adjacent day.

The [benchmark](https://github.com/Kuenlun/helioxide/pull/113) used 4,096 prebuilt UTC inputs on one Intel Core i7-12700H performance core running Linux. Times are medians over 24 interleaved rounds.

We checked daily events on **more than 2.9 million dates** in each implementation of Helioxide. On the 4,096 shared inputs, Rust and Rattle agreed on sunrise, solar noon and sunset to within **2 nanoseconds**. Actual sunrise and sunset also depend on local atmospheric conditions.

## Quick start

Add `helioxide` and `jiff` to your dependencies. The example uses the site and instant from appendix A.5 in Golden, Colorado.

```rust
use helioxide::{Horizon, Observer, SolarDay, SolarPosition, SpaDateTime, Surface};
use jiff::{civil::date, tz::TimeZone};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let utc = date(2003, 10, 17).at(19, 30, 30, 0).to_zoned_datetime(TimeZone::UTC)?;
    let time = SpaDateTime::new(utc);
    let site = Observer::try_new(39.742476, -105.1786, 1830.14, 820.0, 11.0)?;

    // The report uses ΔT = 67 seconds.
    let sun = SolarPosition::compute_with_delta_t(&time, 67.0, site)?;
    assert!((sun.topocentric_zenith - 50.11162).abs() < 1e-4);
    assert!((sun.topocentric_azimuth - 194.34024).abs() < 1e-4);

    // Reuse the same position for each collector.
    let surface = Surface::try_new(30.0, -10.0)?;
    assert!((sun.surface_incidence(surface) - 25.18700).abs() < 1e-4);

    let day = SolarDay::compute_with_delta_t(&time, 67.0, site)?;
    assert!(day.sunrise.unwrap() < day.transit);
    assert!(day.transit < day.sunset.unwrap());

    // A different horizon changes sunrise and sunset while preserving solar noon.
    let horizon = Horizon::from_refraction(0.7).ok_or("invalid refraction")?;
    let adjusted = SolarDay::compute_with_delta_t_and_horizon(&time, 67.0, site, horizon)?;
    assert_eq!(adjusted.transit, day.transit);
    Ok(())
}
```

## Coordinates and time

`Observer::try_new` takes latitude (north positive), longitude (east positive), elevation in metres, pressure in millibars and temperature in °C. Solar azimuth runs clockwise from north. A surface's rotation runs westward from south. All angles are in degrees.

`SolarPosition::compute` and `SolarDay::compute` interpolate observed ΔT (TT minus UT1) and use the Espenak-Meeus polynomials outside the observation window. For these calculations the decimal year counts actual days in the SPA calendar, including Julian leap days and the 355 days of 1582. The standalone `delta_t` functions use Jiff’s Gregorian dates. Use `compute_with_delta_t` for an explicit value. `SpaDateTime::try_new` accepts a DUT1 correction (UT1 minus UTC) in seconds. It defaults to zero in `SpaDateTime::new`.

`SolarDay` selects the transit for the input's local date. When the local date contains no transit it returns `SpaTimeError::EventOutOfRange`. It refines the horizon crossings from appendix A.2 on their actual dates, which can fall on adjacent days. For the example above, the wrapped time in table A5.1 is 00:20:19 UTC. The sunset after the selected transit occurs on October 18 at 00:18:52 UTC. Sunrise and sunset can each be absent near the poles. The calendar switches from Julian on October 4, 1582 to Gregorian on October 15, 1582.

### Horizon refraction

The standard setting is 0.5667°. Prepare a `Horizon` once and pass it to both `SolarPosition::compute_with_horizon(&time, site, horizon)` and `SolarDay::compute_with_horizon(&time, site, horizon)`. Both types also accept explicit ΔT through `compute_with_delta_t_and_horizon`. The Alicante example accepts `cargo run --release -- --horizon-refraction 0.7`.

The supported range is −1° to +1°. Sunrise and sunset occur when the solar centre reaches −(0.26667° + refraction). Increasing refraction brings sunrise forward and delays sunset. Solar noon stays fixed. The same threshold determines when equation 42 applies. Zero refraction at the horizon retains the Sun’s radius. Set pressure to zero to disable the instantaneous correction.

## Migrating from 0.7

Replace Chrono dates with Jiff 1.1 `ZonedDateTime` values. `SpaDateTime` and `SolarDay` now carry their time zone at runtime. Pass a borrowed `jiff::tz::TimeZone` to `calendar_date_from_julian_day`. The solar calculations accept the same UTC years as before.

## Development

Run the local quality gate with the pinned toolchain.

```sh
cargo install --git https://github.com/Kuenlun/lockpick --rev d611414b8676d5bf2b3b97ee4484a082b8749634 --locked lockpick
lockpick
```

Run `cargo bench --locked --bench spa` to measure position (`SPA_ZA`) and the full calculation (`SPA_ALL`). Each result is the median of nine samples over 4,096 prebuilt UTC inputs with ΔT fixed at 67 seconds. The [Rattle instructions](https://github.com/Kuenlun/helioxide/tree/58-rattle/rattle#reproduce-the-measurements) show how to compare both implementations.

## License

Licensed under [Apache 2.0](https://github.com/Kuenlun/helioxide/blob/master/LICENSE-APACHE) or [MIT](https://github.com/Kuenlun/helioxide/blob/master/LICENSE-MIT) at your option.

Unless you explicitly state otherwise, any contribution intentionally submitted for inclusion in the work by you, as defined in the Apache 2.0 license, shall be dual licensed as above, without any additional terms or conditions.
