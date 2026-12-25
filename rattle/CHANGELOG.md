# Changelog

All notable changes to Helioxide Rattle will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/2.0.0/), and this edition follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0-alpha.3] - 2026-12-25

This experimental release runs on x86-64-v3 Linux with `tzdata`. Verify the archive with `sha256sum -c SHA256SUMS`, then extract it and run `./helioxide-rattle` for the solar position and daily events in Alicante.

### Added

- Set horizon refraction from −1° to +1° with `Horizon::from_refraction`. Pass the same horizon to `SolarPosition` and `SolarDay` using `compute_with_horizon` or `compute_with_delta_t_and_horizon`. The setting controls sunrise, sunset and the elevation at which atmospheric correction starts. Solar noon stays fixed. ([#122](https://github.com/Kuenlun/helioxide/pull/122))
- Use `Horizon::STANDARD` for the default refraction of 0.5667°. Read the solar centre elevation at the horizon with `Horizon::elevation` or apply the correction directly with `Horizon::atmospheric_refraction`. ([#122](https://github.com/Kuenlun/helioxide/pull/122))
- Try a different value in degrees with `./helioxide-rattle --horizon-refraction 0.7` or run `./rattle/helioxide run --horizon-refraction 0.7` from the repository root. ([#122](https://github.com/Kuenlun/helioxide/pull/122))

### Changed

- **Breaking:** The `helioxide-rattle` executable now exits with an error for unknown or extra arguments. Remove any arguments that the executable previously ignored. ([#122](https://github.com/Kuenlun/helioxide/pull/122))
- Extend `./rattle/helioxide check` to verify the accepted refraction range, the rounded horizon elevation and zero correction below the selected horizon. The numerical certificate accounts for rounding across the full range of custom horizons. ([#122](https://github.com/Kuenlun/helioxide/pull/122))
- Check sunrise and sunset at the default refraction and both limits. For each setting, the sweep tests one site per supported date at up to 60° absolute latitude. A second pass tests one site per interior date at 60° to 90° absolute latitude, alternating hemispheres. ([#122](https://github.com/Kuenlun/helioxide/pull/122))

## [0.1.0-alpha.2] - 2026-12-25

This experimental release runs on x86-64-v3 Linux. Install the system time zone database (`tzdata`), verify the archive with `sha256sum -c SHA256SUMS`, then extract it and run `./helioxide-rattle` for the current solar position and events in Alicante.

### Added

- Reuse a parsed time zone with `zone::parse`, `Table::offset` and `Table::day_start`. ([#72](https://github.com/Kuenlun/helioxide/pull/72))
- Compare all 55 fields of each of the 4,096 reference cases with Rust, including Julian dates and event times. Run `./rattle/helioxide csv | cargo bench --locked --bench spa -- --check-rattle`. ([#77](https://github.com/Kuenlun/helioxide/pull/77), [#82](https://github.com/Kuenlun/helioxide/pull/82))

### Changed

- Speed up solar position and event calculations by skipping zero-weight nutation terms and reusing trigonometric values. The numerical checker verifies the rounding of the precomputed constants. ([#74](https://github.com/Kuenlun/helioxide/pull/74))
- Verify that a returned transit belongs to the requested local date and check the direction of polar crossings across the supported calendar. ([#71](https://github.com/Kuenlun/helioxide/pull/71))

### Fixed

- Preserve short intervals of polar daylight and improve sunrise and sunset times when the Sun crosses the horizon slowly. ([#93](https://github.com/Kuenlun/helioxide/pull/93), [#96](https://github.com/Kuenlun/helioxide/pull/96), [#98](https://github.com/Kuenlun/helioxide/pull/98), [#107](https://github.com/Kuenlun/helioxide/pull/107))
- Assign each polar crossing to a single solar rotation, including days with only a sunrise or only a sunset. ([#71](https://github.com/Kuenlun/helioxide/pull/71), [#84](https://github.com/Kuenlun/helioxide/pull/84))
- Reject TZif files with unordered transitions, invalid time types, contradictory indicators or a malformed future rule. The rule must agree with the last transition. ([#72](https://github.com/Kuenlun/helioxide/pull/72), [#86](https://github.com/Kuenlun/helioxide/pull/86))
- **Breaking:** Preserve seconds in historical UTC offsets. Parsers of command-line output must accept `±HH:MM:SS` when the offset is not a whole number of minutes. ([#72](https://github.com/Kuenlun/helioxide/pull/72))
- Check the full x86-64-v3 instruction set before building, update managed compiler links and support Bazelisk installations on another filesystem. ([#78](https://github.com/Kuenlun/helioxide/pull/78))
- Resolve a relative `HELIOXIDE_PREFIX` from the directory where you run the installer. ([#88](https://github.com/Kuenlun/helioxide/pull/88))

## [0.1.0-alpha.1] - 2026-12-25

This first experimental release runs on x86-64-v3 Linux. Install the system time zone database (`tzdata`), verify the archive with `sha256sum -c SHA256SUMS`, then extract it and run `./helioxide-rattle` from the extracted directory.

### Added

- Compute solar position, surface incidence, sunrise, transit and sunset with the native Rattle library. The standalone executable reports these values for Alicante at the current time. ([#62](https://github.com/Kuenlun/helioxide/pull/62))
- Convert UTC, fixed offsets and IANA time zone data across years -2000 through 6000. The calendar accounts for Julian leap years and the Gregorian reform. ([#61](https://github.com/Kuenlun/helioxide/pull/61))
- Check the compiled programs against their AnTT contracts, reproduce the numerical bounds and test solar events across the supported dates with `./rattle/helioxide check`. ([#63](https://github.com/Kuenlun/helioxide/pull/63))

[Unreleased]: https://github.com/Kuenlun/helioxide/compare/rattle-v0.1.0-alpha.3...58-rattle
[0.1.0-alpha.3]: https://github.com/Kuenlun/helioxide/compare/rattle-v0.1.0-alpha.2..rattle-v0.1.0-alpha.3
[0.1.0-alpha.2]: https://github.com/Kuenlun/helioxide/compare/rattle-v0.1.0-alpha.1...rattle-v0.1.0-alpha.2
[0.1.0-alpha.1]: https://github.com/Kuenlun/helioxide/releases/tag/rattle-v0.1.0-alpha.1
