# SPDX-License-Identifier: MIT OR Apache-2.0
# Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

"""Keep the workstation responsive even if another application starts during a proof."""

import os
import subprocess
import sys

RESERVE_MIB = 4096
MAXIMUM_MIB = 7680
MINIMUM_MIB = 1024


def available_mib():
    with open("/proc/meminfo", encoding="ascii") as info:
        return next(int(line.split()[1]) // 1024 for line in info if line.startswith("MemAvailable:"))


def run(command):
    budget = min(MAXIMUM_MIB, available_mib() - RESERVE_MIB)
    if budget < MINIMUM_MIB:
        sys.exit(f"Insufficient memory to reserve {RESERVE_MIB} MiB for other applications.")

    unit = f"helioxide-{os.getpid()}.scope"
    scope = [
        "systemd-run",
        "--user",
        "--scope",
        "--quiet",
        f"--unit={unit}",
        "-p",
        f"MemoryMax={budget}M",
        "-p",
        "MemorySwapMax=0",
        "-p",
        "CPUQuota=300%",
        "-p",
        "CPUWeight=10",
        "-p",
        "IOWeight=10",
    ]
    with subprocess.Popen(scope + command) as job:
        while True:
            try:
                return job.wait(timeout=1)
            except subprocess.TimeoutExpired:
                if available_mib() < RESERVE_MIB:
                    subprocess.run(["systemctl", "--user", "kill", "--signal=KILL", unit], check=False)
                    sys.exit(
                        f"Stopped {unit} to keep {RESERVE_MIB} MiB available. Retry when memory is free."
                    )


if __name__ == "__main__":
    sys.exit(run(sys.argv[1:]))
