# Helioxide in Rattle

These [Rattle](https://github.com/anthropics/rattle/tree/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle) libraries convert Julian and Gregorian calendar labels, UTC timestamps and IANA time zone data.

## Build and run

Use x86-64-v3 Linux, a systemd user session with cgroup v2, Bash, GCC, Python 3, curl, GNU tar, zstd, util-linux and the system time zone database. Allow space for Bazel and its dependencies. Run these commands from the repository root.

```sh
./rattle/helioxide check
```

This prepares the compiler, proves the libraries and runs the test suites. The first verification of the standard library takes most of the time. Later builds reuse Bazel's validated outputs. The driver serializes local builds, limits CPU use to three cores and disables swap for the build. Its memory limit is the smaller of 7,680 MiB and the available memory above a 4,096 MiB reserve. The driver also stops its own process group if available memory drops below the reserve during a build. Close memory-intensive applications before retrying.

Use `setup` to install only the toolchain. Set `HELIOXIDE_PREFIX` to change the installation prefix.

The [installer](prepare) pins the upstream sources, Bazelisk and a [community compiler build](https://github.com/CS21B043/rattle-bench/releases/tag/rattle-3237c1496). Its SHA-256 matches [independent bootstraps](https://github.com/anthropics/rattle/issues/13#issuecomment-7861910747). Only proof scheduling changes in the distribution. Bazel builds the standard library proofs locally with `checked=off`, which disables the upstream precomputed proof cache.

## Time conversion

The calendar includes Julian leap days and skips October 5 through 14, 1582. The decimal year for the ΔT approximation uses the actual length of that calendar year, including the 355 days of 1582. The time zone reader supports historical transitions and recurring POSIX rules. It rejects leap-second timelines and unspecified offsets.

The [calendar proofs](calendar/proofs/Lib.antt) establish the correspondence of civil dates with consecutive day numbers and of timestamps with integer seconds and nanoseconds. They cover the calendar reform, the Unix epoch, leap years, negative seconds and the exact binary64 operations used for the Julian day and its UT1 phase.
