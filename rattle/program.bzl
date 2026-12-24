"""Common release settings for the verified x86-64 programs."""

load("@rattle//bazel:rules.bzl", "rattle_binary")

def solar_program(name):
    """Build a standalone program with room for its fixed set of generic types."""
    rattle_binary(
        name = name,
        o3 = True,
        whole_program = True,
        table_space = 256 * 1024,
        deps = [
            "//:helioxide",
            "@rattle//library/std",
        ],
    )
