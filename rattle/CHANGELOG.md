# Changelog

All notable changes to Helioxide Rattle will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/2.0.0/), and this edition follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed

- Report sunrise or sunset near the poles when seasonal motion carries the Sun across the horizon beyond a daily minimum.
- Reject TZif files with unordered transitions, invalid type references or contradictory transition indicators.

## [0.1.0-alpha.1] - 2026-12-25

This first experimental release runs on x86-64-v3 Linux. Install the system time zone database (`tzdata`), verify the archive with `sha256sum -c SHA256SUMS`, then extract it and run `./helioxide-rattle` from the extracted directory.

### Added

- Compute solar position, surface incidence, sunrise, transit and sunset with the native Rattle library. The standalone executable reports these values for Alicante at the current time. ([#62](https://github.com/Kuenlun/helioxide/pull/62))
- Convert UTC, fixed offsets and IANA time zone data across years -2000 through 6000. The calendar accounts for Julian leap years and the Gregorian reform. ([#61](https://github.com/Kuenlun/helioxide/pull/61))
- Check the compiled programs against their AnTT contracts, reproduce the numerical bounds and test solar events across the supported dates with `./rattle/helioxide check`. ([#63](https://github.com/Kuenlun/helioxide/pull/63))

[Unreleased]: https://github.com/Kuenlun/helioxide/compare/rattle-v0.1.0-alpha.1...58-rattle
[0.1.0-alpha.1]: https://github.com/Kuenlun/helioxide/releases/tag/rattle-v0.1.0-alpha.1
