# Helioxide in Rattle

This is a native [Rattle](https://github.com/anthropics/rattle/tree/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle) implementation of the [Solar Position Algorithm](https://midcdmz.nlr.gov/spa/). The library, example and benchmark use Rattle's native dialect and standard library. The executables are self-contained. AnTT files specify and prove contracts. Bash and Python drive the build and the numerical checks.

## Run a release

On x86-64-v3 Linux with `tzdata`, download the archive and `SHA256SUMS` from the same [Helioxide Rattle prerelease](https://github.com/Kuenlun/helioxide/releases?q=rattle-v). Run these commands in a directory containing just those downloads.

```sh
sha256sum -c SHA256SUMS &&
tar -xzf helioxide-rattle-*.tar.gz &&
./helioxide-rattle-*/helioxide-rattle
```

The executable prints the current position, surface incidence and civil-day events for Alicante in Europe/Madrid. To authenticate the checksum using a trusted signing key, compare `SHA256SUMS` with the signed message shown by `git tag -v rattle-v<version>` in a checkout containing the tag.

## Build and run

Use x86-64-v3 Linux, a systemd user session with cgroup v2, Bash, GCC, Python 3.12 or later, curl, GNU tar, zstd, util-linux and the system time zone database. The driver checks the required CPU flags on every processor listed in `/proc/cpuinfo`. Allow space for Bazel and its dependencies. Run these commands from the repository root.

```sh
./rattle/helioxide check
./rattle/helioxide run
./rattle/helioxide install
```

The first command prepares the compiler, checks the numerical bounds, proves the programs, runs the test suites and checks events on every supported calendar date. The first verification of the standard library takes most of the time. Later builds reuse Bazel's validated outputs. The driver serializes local builds, limits CPU use to three cores and disables swap for the build. Its memory limit is the smaller of 7,680 MiB and the available memory above a 4,096 MiB reserve. The driver also stops its own process group if available memory drops below the reserve during a build. Close memory-intensive applications before retrying.

`run` prints the Alicante example. `install` writes `helioxide-rattle` to `~/.local/bin`. Use `setup` to install only the toolchain or `build` to produce `rattle/bazel-bin/cli/sun`. Set `HELIOXIDE_PREFIX` to change the installation prefix. Relative paths resolve from the directory where you invoke the command.

The [installer](prepare) pins the upstream sources, Bazelisk and a [community compiler build](https://github.com/CS21B043/rattle-bench/releases/tag/rattle-3237c1496). Its SHA-256 matches [independent bootstraps](https://github.com/anthropics/rattle/issues/13#issuecomment-7861910747). Only proof scheduling changes in the distribution. Bazel builds the standard library proofs locally with `checked=off`, which disables the upstream precomputed proof cache.

## Library

The [Alicante example](cli/src/main.rt) uses the public `//:helioxide` target. The [reference test](src/tests.rt) uses the date and site from SPA appendix A.5. Angles, units and conventions follow the [Rust interface](../README.md#coordinates-and-time).

- Construct a UTC `DateTime` for a year from -2000 through 6000. `SpaDateTime::new` uses UTC and zero DUT1. `try_new` also takes a fixed eastward offset in seconds or ordinary Unix-time TZif bytes, and DUT1 in seconds. Use `from_unix` for an instant with nanoseconds.
- Create an `Observer` and a `Surface` with their checked constructors. Use `SolarPosition::compute`, `surface_incidence` and `SolarDay::compute`. Both `compute_with_delta_t` methods accept an explicit ΔT in seconds. Read numerical outputs with `Finite::get`.
- Check each `Result`. A civil date without a transit gives `EventOutOfRange`. At high latitudes either horizon crossing can be absent. If the Sun crosses twice in the same direction during one rotation, `SolarDay` reports the crossing adjacent to the daily maximum. A crossing and its hour angle are present together. A valid crossing can lie on the adjacent date. Event timestamps retain nanoseconds to preserve the date at midnight. Their physical accuracy depends on the solar model and the inputs.

The calendar includes Julian leap days and skips October 5 through 14, 1582. The decimal year for the ΔT approximation uses the actual length of that calendar year, including the 355 days of 1582.

Use `Horizon::from_refraction(0.7)` to prepare a horizon in degrees. It returns `None` outside −1° to +1°, including non-finite inputs. Pass the same horizon to `SolarPosition::compute_with_horizon(time, site, horizon)` and `SolarDay::compute_with_horizon(time, site, horizon)`. For explicit ΔT use `compute_with_delta_t_and_horizon(time, seconds, site, horizon)`. Try `./rattle/helioxide run --horizon-refraction 0.7` or pass the same flag to the release executable.

The default is 0.5667°. Sunrise and sunset use a solar centre elevation of −(0.26667° + refraction). Increasing refraction brings sunrise forward and delays sunset. Solar noon stays fixed. The same threshold determines when equation 42 applies. Zero refraction at the horizon retains the Sun’s radius. Set pressure to zero to disable the instantaneous correction.

The time zone reader accepts Unix-time TZif files. It checks the transition order, time types and recurring POSIX rule before the first lookup. The rule must agree with the final transition's offset, daylight saving flag and designation. A lookup returns no offset for a period marked `-00` or from the last transition onward when the file has no rule. See [RFC 9636 §§3.2 and 3.3](https://www.rfc-editor.org/rfc/rfc9636.html#section-3.2).

## What verification covers

The computation libraries are total. Their contracts cover termination and freedom from panics. The programs use fallible system calls and report errors. The driver compares each executable byte for byte with its verified verdict and rejects foreign axioms.

- The [calendar proofs](calendar/proofs/Lib.antt) establish the correspondence of civil dates with consecutive day numbers and of timestamps with integer seconds and nanoseconds. They cover the calendar reform, the Unix epoch, leap years, negative seconds and the exact binary64 operations used for the Julian day and its UT1 phase. The decimal year uses the number of days between consecutive starts of the year. The ΔT interpolation helper specifies which observations it needs, when a single endpoint suffices and how the subtraction and fused multiply-add round.
- [Input and result contracts](src/types.rt) check the observer and surface domains. The [horizon contract](src/horizontal.rt) checks the refraction range and verifies the once-rounded standard elevation and the binary64 addition and negation for a custom setting. Each position contract requires zero correction below the selected cutoff. The [binary64 proof](proofs/Encoding.antt) detects an all-ones exponent, covering infinities and all NaN payloads. Each accepted result retains its exact bits, including signed zero and subnormals. [Coordinate contracts](specs/Lib.antt) constrain directions, latitudes, incidence and the sign of the Earth-Sun distance.
- The [position proofs](proofs/Lib.antt) link the five reported Julian time fields to UTC, DUT1 and a ΔT within one day of zero. For `compute_with_delta_t`, that ΔT is exactly the caller’s argument. For `compute`, the numerical certificate and tests cover the choice of observations and fallback polynomial. They verify the sign of the geocentric latitude and the binary64 arithmetic connecting the reported operands to the corrected obliquity, aberration, apparent longitude, horizontal parallax, topocentric right ascension and hour angle, corrected elevation and zenith. The proofs check the rounded parallax and aberration coefficients against the exact decimal fractions in SPA.
- The [time contracts](src/time.rt) relate local seconds to UTC and the offset at the input instant. The inverse Julian conversion links a valid timestamp to the binary64 shift from noon to midnight, day selection and rounding to whole seconds. TZif contracts bound the offset and start of day. Tests check transition selection. The [event contracts](src/solar_time.rt) require the transit's date to match the selected local day and pair each crossing with its hour angle. They check the solver's acceptance limits and specify the conversion from fractional days to integer nanoseconds.
- The [numerical certificate](NUMERICS.md) uses exact rational arithmetic to check the automatic ΔT range and bound errors from UTC conversion through the periodic series, parallax, refraction, panel incidence and the angular residuals of returned events. It also bounds the time to a model transit and, up to 60° in absolute latitude, a model horizon crossing.

The contracts apply under Rattle's [trust assumptions](https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle/docs/THREAT_MODEL.md), including its model of x86-64 and Linux. The compiler front end, proof checker, input data, physical accuracy of the solar model and availability of system resources remain separate assumptions. The low-level formula helpers accept raw floating-point arguments. Use the checked interface for validated results.

## Reproduce the measurements

Run `./rattle/helioxide bench` and `cargo bench --locked --bench spa` on the same idle CPU. Both take the median of nine samples over 4,096 prebuilt UTC cases with ΔT fixed at 67 seconds. `SPA_ZA` calculates the full position. `SPA_ALL` adds surface incidence and the civil day's events. `./rattle/helioxide csv` exports the inputs and results. Event times are seconds relative to the input's UTC midnight and retain day offsets.

With the repository's Rust toolchain installed, run `./rattle/helioxide csv | cargo bench --locked --bench spa -- --check-rattle` to compare every exported field outside the timed loops. The [comparison](../benches/parity/mod.rs) requires identical inputs and checks the results with absolute tolerances for this data set. CI runs it after the standalone Rattle package has been built and verified.

Run `./rattle/helioxide sweep` to reevaluate the position at each returned event. The two latitude bands cover the standard horizon and both refraction limits. Every pass uses UTC and checks the local date, horizon altitude, transit hour angle and equation of time.

- Every supported date gets one latitude between -60° and 60° at longitude zero with automatic ΔT and zero DUT1. Both crossings must occur in order on opposite sides of the transit.
- Each interior date gets a second site between 60° and 90° in absolute latitude. The sweep alternates hemispheres, tests the two ΔT limits and reaches both poles. Longitude ranges from -150° to 150° and DUT1 alternates between -0.9 and 0.9 seconds. It checks the direction of each crossing using fresh positions one minute before and after the event. For a missing crossing it checks for a sign change beyond the SPA uncertainty at transit and 12 hours on either side. The two boundary dates are excluded because those observations can fall outside the supported years.

## Publish a prerelease

Add a dated `X.Y.Z-alpha.N`, `X.Y.Z-beta.N` or `X.Y.Z-rc.N` section to the [Rattle changelog](CHANGELOG.md). Check the extracted notes with `./rattle/helioxide notes`. The `./rattle/helioxide package` command runs the full checks, creates the archive and checksum in `rattle/dist/`, compares the unpacked executable against the verified image and runs it.

From a clean checkout of the signed release revision, use `./rattle/helioxide publish` with Git signing configured and GitHub CLI authenticated. It repeats the package checks, signs the archive checksum in the `rattle-v<version>` tag, pushes that tag to `origin` and publishes a GitHub prerelease. The local publisher verifies the commit and tag signatures with the trusted keys configured in Git.

The Rattle workflow rebuilds the package on code changes in pull requests and pushes to `58-rattle`. On release pushes it checks that the annotated tag identifies the checked-out revision and carries the rebuilt archive checksum. Signature verification uses the publisher's or recipient's own trust configuration. The Rust release channel keeps its own version and latest release.
