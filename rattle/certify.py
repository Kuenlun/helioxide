# SPDX-License-Identifier: MIT OR Apache-2.0
# Copyright (c) 2026 Juan Luis Leal Contreras (Kuenlun)

"""Check native Rattle sources and bound SPA errors with exact rational arithmetic."""

import re
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise, product
from math import ceil, comb, factorial, prod
from operator import mul
from pathlib import Path

if not __debug__:
    raise SystemExit("The certificate requires Python assertions")

root = Path(__file__).resolve().parent
TOKEN = re.compile(
    r'''b?r(#+)".*?"\1|b?r".*?"|b?"(?:\\.|[^"\\])*"|b?'(?:\\.|[^'\\\n])'|//[^\n]*|/\*''',
    re.S,
)
BLOCK = re.compile(r"/\*|\*/")


def source(path):
    # Keep quoted text intact while removing line and nested block comments.
    code = (root / path).read_text(encoding="utf-8")
    parts, start = [], 0
    while token := TOKEN.search(code, start):
        parts.append(code[start:token.start()])
        start = token.end()
        if not token[0].startswith("/"):
            parts.append(token[0])
            continue
        parts.append(" ")
        depth = int(token[0] == "/*")
        while depth:
            marker = BLOCK.search(code, start)
            assert marker, f"Unterminated comment in {path}"
            depth += 1 if marker[0] == "/*" else -1
            start = marker.end()
    return "".join(parts) + code[start:]


# The compiler also accepts Rust crates, unsafe blocks and non-total functions.
# None of these are part of the native computational interface.
for file in root.rglob("*.rs"):
    raise SystemExit(f"Rust source in the Rattle module: {file}")
for file in root.rglob("*.rt"):
    code = source(file)
    forbidden = re.search(r"\b(?:unsafe|extern)\b|#!?\s*\[\s*(?:dialect|partial)\b", code)
    assert not forbidden, f"Unexpected {forbidden[0]} in {file}"
    if file.name == "lib.rt":
        assert "#![total]" in code, f"Missing totality contract in {file}"
    if file.name == "main.rt":
        assert "#![never_panics]" in code, f"Missing panic contract in {file}"


lib, earth, nutation = (source(f"series/src/{name}.rt") for name in ("lib", "earth", "nutation"))
wide = source("series/src/wide.rt")
grazing = source("src/solar_time/grazing.rt")
sky = source("src/ephemeris.rt")
site = source("src/horizontal.rt")
types = source("src/types.rt")
position = source("src/position.rt")
clock = source("src/time.rt")
events = source("src/solar_time.rt")
calendar = source("calendar/src/lib.rt")
delta_t = source("calendar/src/delta_t.rt")


def reviewed(contents, digest):
    """Recheck the operation order and table layout when the implementation changes."""
    code = re.sub(r"\s+", "", contents)
    assert sha256(code.encode()).hexdigest() == digest, "Review the model against the changed code"


reviewed(lib + earth + nutation + wide, "93b7c23459b30d30922980e9b6d59af9d3717d1be62ae6ece3e60083507cc7df")
reviewed(events + grazing, "2138b29bf9868291e01ead8a60a7482bae10a055783c0fa06ac1cf14f74bef0a")
reviewed(calendar, "4603148b50885628e4e13f3197d84dc62a48197fc18269b1851ccdaff731e69c")
reviewed(delta_t, "04f6e31d8ef4e1597a3337959c2e0c9776afe333d9dade87df111cd8e57566a4")
reviewed(sky, "da1b769212ef0c00ccc639613fbff1555cf2330c1b99f26894e0cb8e140da917")
reviewed(position, "3c43d9aee62de886b8a438335f722016d131dbf6ee36093276f3e77c639e4c02")
reviewed(clock, "f5b1094de669e790a5044b1461453a66885eae5f795f47560bd0a7506cb3cac2")
reviewed(site, "759c6bff28fa6f541bf0e1baadb0f73db112896107cde8f95d149f97b5cf9bb6")
reviewed(types, "0cd9adca9c469aaf20f63285e00b66ee15852e8766ed0070d258cb180dc80e55")


def integer(contents, name):
    return int(re.search(rf"const {name}: [iu](?:[0-9]+|size) = (-?[0-9_]+);", contents)[1])


def spacing(x):
    """The binary64 grid size below the next power of two, including subnormals."""
    assert 0 <= x < 2**1023
    if not x:
        return Q(2) ** -1074
    k = x.numerator.bit_length() - x.denominator.bit_length()
    return Q(2) ** (max(-1022, k - (x < Q(2) ** k)) - 52)


def binary(x):
    grid = spacing(abs(x))
    return round(x / grid) * grid


def rho(x):
    return spacing(x) / 2 if x else Q(0)


@dataclass(frozen=True)
class Bound:
    """Upper bounds for |ideal| and |computed - ideal|."""

    size: Q
    error: Q = Q(0)

    @property
    def peak(self):
        return self.size + self.error

    def rounded(self):
        return Bound(self.size, self.error + rho(self.peak))

    def __add__(self, other):
        if not self.peak or not other.peak:
            return self if self.peak else other
        return type(self)(self.size + other.size, self.error + other.error).rounded()

    # Counting a product rounding before every addition also covers a fused operation.
    def __mul__(self, other):
        size = self.size * other.size
        return type(self)(size, self.peak * other.peak - size).rounded()

    def divided(self, exact):
        assert exact > 0 and binary(exact) == exact
        return type(self)(Q(self.size) / exact, self.error / exact).rounded()

    def ratio(self, denominator, minimum):
        """Here minimum bounds the magnitude of the ideal denominator from below."""
        assert minimum > denominator.error
        size = self.size / minimum
        error = (self.error + size * denominator.error) / (minimum - denominator.error)
        return type(self)(size, error).rounded()


def literal(x):
    return Bound(abs(x), abs(binary(x) - x))


def decimal(contents, name):
    return Q(re.search(rf"const {name}: f64 = (.*?);", contents)[1])


def literals(contents, function):
    # After contract clauses the opening brace aligns with the declaration.
    signature = rf"^([ \t]*)(?:pub )?fn {function}\(.*?\) -> f64"
    body = re.search(signature + r"(?: |.*?^\1)\{\n(.*?)^\1\}", contents, re.M | re.S)[2]
    return list(map(Q, re.findall(r"-?\d+\.\d+", body)))


def constant(contents, name):
    value = decimal(contents, name)
    assert value > 0 and binary(value) == value
    return value


def check(name, value, limit):
    assert isinstance(value, Q) and value < Q(limit), f"{name} exceeds {limit}"
    print(f"{name} < {limit}")


def atan_bounds(n):
    # Alternating series at 1/n. Machin's identity combines the enclosures.
    pairs = 12
    low = sum(Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(2 * pairs))
    power = 4 * pairs + 1
    return low, low + Q(1, power * n**power)


a, b = atan_bounds(5)
c, d = atan_bounds(239)
PI = (16 * a - 4 * d, 16 * b - 4 * c)
X = Q("1.571")
RAD = Q(647000)
DEG = Q(113000000)
T = Q("40.1")
constants = [binary(Q(x)) for x in re.findall(r"all\(([-.0-9e+]+)\)", lib)]
bias, *coeff, inv_tau, neg_hi, neg_lo, half_pi, inv_rev, neg_rev, quarter, radians = constants
assert bias == 3 * 2**51 and len(coeff) == 8
# The extremal civil dates, offsets, UT1, ΔT and event samples fit inside this
# envelope. The epoch calculation below also checks the rounded time scales.
years = max(2000 - integer(clock, "MIN_SPA_YEAR"), integer(clock, "MAX_SPA_YEAR") - 2000) + 1
assert integer(clock, "MAX_OFFSET_SECONDS") < 26 * 3600
DAYS = Q(years * 366 + 10)
CENTURY = Q(integer(sky, "DAYS_PER_CENTURY"))
assert 0 < CENTURY < 2**53 and DAYS / CENTURY < T
assert neg_rev == -360 and quarter == 90 and binary(quarter * radians) == half_pi
assert all(binary(p / 2) == half_pi for p in PI)


def polynomial_error():
    # Bound (P(x) - Taylor_25(x))/x in z = (x/X)^2 by its Bernstein coefficients.
    n = 12
    power = list(reversed(coeff)) + [Q(0)] * (n + 1 - len(coeff))
    residual = [(v - Q((-1) ** k, factorial(2 * k + 1))) * X ** (2 * k) for k, v in enumerate(power)]
    hull = [sum(residual[k] * Q(comb(i, k), comb(n, k)) for k in range(i + 1)) for i in range(n + 1)]

    def bound(row, levels):
        if not levels:
            return max(map(abs, row))
        left, right = [row[0]], [row[-1]]
        while len(row) > 1:
            row = [(u + v) / 2 for u, v in pairwise(row)]
            left.append(row[0])
            right.append(row[-1])
        return max(bound(left, levels - 1), bound(right[::-1], levels - 1))

    order = 2 * n + 3
    return X * bound(hull, 5) + X**order / factorial(order)


def sine(x, coefficients, times, fma):
    z = times(x, x)
    value = coefficients[0]
    for coefficient in coefficients[1:]:
        value = fma(value, z, coefficient)
    return times(x, value)


def rounded_product(x, y):
    return binary(x * y)


def endpoint(choices):
    """Evaluate the endpoint with a specific mix of fused and separate multiply-adds."""
    split = iter(choices)

    def evaluate(x, y, z):
        return binary((rounded_product if next(split) else mul)(x, y) + z)

    return sine(half_pi, coeff, rounded_product, evaluate)


assert all(endpoint(choices) == 1 for choices in product((False, True), repeat=len(coeff) - 1))
approximation = polynomial_error()
check("sine polynomial", approximation, "4e-16")
evaluation = sine(Bound(X), list(map(literal, coeff)), mul, lambda x, y, z: x * y + z)
sine_error = approximation + evaluation.error
check("sine including rounding", sine_error, "1.28e-15")


def reduction(limit, periods, inverse, high, low, center, scale=None):
    # The bias rounds the scaled argument to an integer, even at a half turn.
    scaled = limit * inverse
    turns = ceil(scaled + rho(scaled) + Q(1, 2))
    assert 0 < turns < 2**51 and 0 < turns * high.numerator < 2**53
    quotient_error = limit * max(abs(inverse - 1 / p) for p in periods) + rho(scaled)
    assert quotient_error < Q(1, 4)
    residual = max(periods) * (Q(1, 2) + quotient_error)
    # turns * high is exact. Allow one extra rounding for turns * low.
    error = rho(residual + turns * max(abs(p - high) for p in periods))
    if low:
        error += turns * max(abs(p - high - low) for p in periods) + rho(turns * low)
        error += rho(residual + error)
    phase = max(max(periods) / 4, residual - min(periods) / 4)
    error += max(abs(p / 4 - center) for p in periods)
    error += rho(phase + error)
    if scale is not None:
        scale_error = max(abs(p / 180 - scale) for p in PI)
        error = phase * scale_error + error * scale + rho((phase + error) * scale)
        phase *= max(PI) / 180
    assert phase + error <= X
    return error


rad_error = sine_error + reduction(RAD, [2 * p for p in PI], inv_tau, -neg_hi, -neg_lo, half_pi)
deg_error = sine_error + reduction(DEG, [Q(360)], inv_rev, -neg_rev, Q(0), quarter, radians)
check("cosine in radians", rad_error, "1.90e-15")
check("cosine in degrees", deg_error, "1.79e-15")


def tables(contents, width):
    for name, body in re.findall(r"const (\w+): &\[Block\] = &\[(.*?)\n\];", contents, re.S):
        columns = [list(map(Q, line.split(","))) for line in re.findall(r"\[([^\[\]]+)\]", body)]
        assert len(columns) % width == 0 and all(len(column) == 4 for column in columns)
        blocks = (columns[i : i + width] for i in range(0, len(columns), width))
        yield name, [row for block in blocks for row in zip(*block, strict=True)]


def reduce_lanes(terms):
    lanes = [sum(terms[i::4], Bound(0)) for i in range(4)]
    total = Bound(sum(v.size for v in lanes), sum(v.error for v in lanes))
    for _ in range(3):  # Any addition tree for four lanes.
        total = total.rounded()
    return total


def horner(t, values):
    acc = values[-1]
    for v in values[-2::-1]:
        acc = acc * t + v
    return acc


def check_trig_constant(value, argument, *, sine=False):
    """Consecutive Taylor sums with a decreasing tail enclose the exact value."""
    powers = range(int(sine), 34, 2)
    assert argument**2 < (powers[-1] + 1) * (powers[-1] + 2)
    terms = [(-1)**i * argument**p / factorial(p) for i, p in enumerate(powers)]
    assert binary(sum(terms[:-1])) == binary(value) == binary(sum(terms))


earth_rows = dict(tables(earth, 3))
# The only L5 term is constant. Keep the SPA coefficient in the real model.
earth_rows["L5"] = [(Q(1), decimal(earth, "L5_PHASE"), Q(0))]
assert earth_rows["L5"][0][1] == Q("3.14")
check_trig_constant(decimal(earth, "L5"), earth_rows["L5"][0][1])
scale = constant(earth, "SCALE")
orders = {"L": 6, "B": 2, "R": 5}


def automatic_delta_t(fraction, seconds):
    # The calendar proves the year length as a difference of January day
    # numbers. A valid date precedes the next January and starts at ordinal 0.
    first, last = integer(clock, "MIN_SPA_YEAR"), integer(clock, "MAX_SPA_YEAR")
    elapsed = Bound(365) + fraction
    decimal_year = Bound(max(abs(first), abs(last))) + elapsed.divided(355)
    check("decimal year (yr)", decimal_year.error, "5e-13")
    low, high = first - decimal_year.error, last + 1 + decimal_year.error

    # A fused interpolation can use a daily fraction or a monthly fraction
    # with at most 30 elapsed whole days and at least 28 calendar days.
    data = delta_t.split("const MONTHLY:")[1]
    sample = Bound(max(abs(binary(Q(x))) for x in re.findall(r"\d[\d_]*\.[\d_]+", data)))
    monthly = (Bound(30) + fraction).divided(28)
    observed = sample + (sample + sample) * Bound(max(monthly.peak, fraction.peak))

    # Bound each polynomial on its own closed interval. At a join either
    # adjacent formula is safe, even if the decimal year rounded onto the join.
    centuries = Bound(max(abs(low - 1820), abs(high - 1820))).rounded().divided(100)
    secular = Bound(32) * (centuries * centuries) + Bound(20)
    transition = secular + literal(Q("0.5628")) * Bound(2150 - 2050)
    worst = max(observed.peak, transition.peak)
    pieces = re.findall(
        r"if y >=? (-?[\d.]+) \{\s*horner\(y(?:\.sub\(([\d.]+)\))?"
        r"(?:\.div\(([\d.]+)\))?, &\[([^\]]+)\]\)",
        delta_t,
    )
    assert len(pieces) == delta_t.count("horner(y")
    upper = Q(2050)
    for lower, origin, divisor, row in pieces:
        lower, center = Q(lower), Q(origin or 0)
        assert lower < upper
        x = Bound(max(abs(lower - center), abs(upper - center))).rounded().divided(Q(divisor or 1))
        worst = max(worst, horner(x, [literal(Q(v)) for v in reversed(row.split(","))]).peak)
        upper = lower
    check("automatic |ΔT| (s)", worst, seconds)


def time_scales():
    seconds = integer(calendar, "SECONDS_PER_DAY")
    nanos = integer(calendar, "NANOS_PER_SECOND")
    epoch = Q(integer(sky, "J2000"))
    assert max(nanos, seconds) < 2**53 and 2 * (epoch + DAYS) < 2**53
    # Subtracting the J2000 day number is exact. Only round after adding the
    # short UT1 or TT phase, measured from noon, to the integer day difference.
    utc = (Bound(seconds - 1) + Bound(nanos - 1).divided(nanos)).divided(seconds)
    automatic_delta_t(utc, seconds)
    phase = utc + Bound(Q(1, 2)) + Bound(1).divided(seconds)
    tt = phase + Bound(seconds).divided(seconds)
    jd = Bound(epoch + DAYS, phase.error).rounded()
    jde = Bound(epoch + DAYS, tt.error).rounded()
    days = Bound(DAYS, phase.error).rounded()
    # A daily sample can add the center plus or minus half a day.
    # Include the rounding of that offset and its addition to TT.
    sample = tt + Bound(Q(3, 2)).rounded()
    century = Bound(DAYS, sample.error).rounded().divided(CENTURY)
    time = century.divided(10)
    assert century.peak < T and time.peak < T / 10
    check("UT1 Julian day (s)", jd.error * seconds, "2.1e-5")
    check("ephemeris Julian day (s)", jde.error * seconds, "2.1e-5")
    return days, phase, century, time


days, phase, century, time = time_scales()


def heliocentric(time):
    sums = {}
    for name, rows in earth_rows.items():
        terms = []
        for amplitude, phase, frequency in rows:
            angle = literal(frequency) * time + literal(phase)
            assert angle.peak <= RAD
            a = literal(amplitude)
            terms.append(a * Bound(1, rad_error + angle.error) if angle.peak else a)
        sums[name] = reduce_lanes(terms)

    sums["L1"] += Bound(constant(earth, "L1_BASE"))
    coordinates = {}
    for prefix, count in orders.items():
        coordinates[prefix] = horner(time, [sums[f"{prefix}{i}"] for i in range(count)]).divided(scale)

    # R0 starts with A·cos(0). All other terms can oppose it at once.
    base, phase, frequency = earth_rows["R0"][0]
    assert base > 0 and phase == frequency == 0
    lower = 2 * base / scale - coordinates["R"].peak
    assert Q("0.978") < lower and coordinates["R"].peak < Q("1.023")
    return coordinates, lower


fixed, _ = heliocentric(Bound(T / 10))
check("L at fixed millennium (rad)", fixed["L"].error, "1.18e-11")
check("B at fixed millennium (rad)", fixed["B"].error, "2.14e-16")
check("R at fixed millennium (AU)", fixed["R"].error, "1.01e-13")
coordinates, lower = heliocentric(time)
check("L from UTC (rad)", coordinates["L"].error, "1.92e-11")
check("B from UTC (rad)", coordinates["B"].error, "5e-16")
check("R from UTC (AU)", coordinates["R"].error, "2.6e-13")
print("0.978 < R (AU) < 1.023")

cubics = re.findall(r"const X\d: Column = \[(.*?)\];", nutation)
polynomials = []
for line, divisor in zip(cubics, [189474, -300000, 56250, 327270, 450000], strict=True):
    polynomial = list(map(Q, line.split(",")))
    assert binary(polynomial[-1]) == binary(Q(1, divisor))
    polynomial[-1] = Q(1, divisor)
    coefficients = list(map(literal, polynomial))
    polynomials.append(coefficients)


def argument_error(epoch):
    return max(horner(epoch, coefficients).error for coefficients in polynomials)


check("fundamental arguments at fixed century (deg)", argument_error(Bound(T)), "6e-9")
check("fundamental arguments from UTC (deg)", argument_error(century), "9.2e-9")


nutation_terms = dict(tables(nutation, 9))["TERMS"]


def corrections(century):
    longitude, obliquity = [], []
    for row in nutation_terms:
        *weights, a, b, c, d = map(literal, row)
        combined = [
            sum((x * y for x, y in zip(power, weights, strict=True)), Bound(0))
            for power in zip(*polynomials, strict=True)
        ]
        shifted = horner(century, [combined[0] + Bound(quarter), *combined[1:]])
        assert shifted.peak <= DEG
        sine_term = Bound(1, deg_error + shifted.error * max(PI) / 180)
        longitude.append((b * century + a) * sine_term)
        if c.peak or d.peak:
            angle = horner(century, combined)
            assert angle.peak <= DEG
            cosine_term = Bound(1, deg_error + angle.error * max(PI) / 180)
            obliquity.append((d * century + c) * cosine_term)

    units = constant(nutation, "UNITS_PER_DEGREE")
    psi = reduce_lanes(longitude).divided(units)
    epsilon = reduce_lanes(obliquity).divided(units)
    return psi, epsilon


fixed_psi, fixed_epsilon = corrections(Bound(T))
check("nutation in longitude at fixed century (deg)", fixed_psi.error, "4.22e-13")
check("nutation in obliquity at fixed century (deg)", fixed_epsilon.error, "1.57e-13")
psi, epsilon = corrections(century)
check("nutation in longitude from UTC (deg)", psi.error, "4.7e-13")
check("nutation in obliquity from UTC (deg)", epsilon.error, "1.8e-13")


def near64(maximum):
    # Rattle core's Near64 contract. Allow the extra significand rounding of subnormals.
    relative = maximum / 2**56
    return relative + rho(maximum + relative) + Q(1, 2**1073)


def conversion(factors):
    rounded = binary(factors[0])
    assert rounded == binary(factors[1])
    return Bound(max(factors), max(abs(rounded - k) for k in factors))


TO_DEGREES = conversion([180 / p for p in PI])
TO_RADIANS = conversion([p / 180 for p in PI])
TURN = Q(4 * integer(types, "RIGHT_ANGLE"))
assert -neg_rev == TURN


def wrap(angle):
    """Bound circular error, lifting the ideal result to the nearest turn."""
    inverse = binary(1 / TURN)
    scaled = angle.peak * inverse
    error = angle.peak * abs(inverse - 1 / TURN) + rho(scaled)
    # floor may select a neighboring turn. The product with 360 is exact.
    assert angle.peak < 2**52 and (ceil(scaled) + 1) * TURN < 2**53 and error < Q(1, 2)
    overshoot = TURN * error
    r = rho(TURN + overshoot)
    total = angle.error + overshoot + r + rho(TURN + overshoot + r)
    return Bound(TURN + total, total)


def sin_cos(degrees):
    # Both functions are 1-Lipschitz in radians. Also |sin(x)| <= |x|.
    angle = degrees * TO_RADIANS
    error = angle.error + near64(Q(1))
    return Bound(min(Q(1), angle.size), error), Bound(Q(1), error)


RADIUS_FLOOR = Q("0.89")
ARCSECONDS = constant(sky, "ARCSECONDS_PER_DEGREE")


def tilt_coefficients():
    divisor, initial = literals(sky, "mean_obliquity_of_ecliptic_arcseconds")
    row = re.search(r"const MEAN_TILT: .*? = \[(.*?)\];", sky, re.S)[1]
    coefficients = [Q(v.strip()) for v in row.split(",") if v.strip()]
    assert divisor == 10 and initial == 0 and len(coefficients) == 11
    return list(reversed(coefficients))


def equatorial():
    mean = horner(time.divided(10), list(map(literal, tilt_coefficients())))
    tilt = mean.divided(ARCSECONDS) + epsilon
    distance = coordinates["R"] * Bound(ARCSECONDS)
    aberration = literal(decimal(sky, "ABERRATION_ARCSECONDS")).ratio(distance, lower * ARCSECONDS)
    solar = wrap(wrap(coordinates["L"] * TO_DEGREES) + Bound(TURN / 2)) + psi + aberration
    latitude = coordinates["B"] * TO_DEGREES
    assert latitude.peak < TURN / 4
    sin_lon, cos_lon = sin_cos(solar)
    sin_lat, cos_lat = sin_cos(latitude)
    sin_eps, cos_eps = sin_cos(tilt)
    x = cos_lon * cos_lat
    east = sin_lon * cos_lat * cos_eps + sin_lat * sin_eps
    north = cos_lat * sin_eps * sin_lon + sin_lat * cos_eps
    # The exact vector is a rotation of a unit vector. Along the line segment to
    # the computed (x, east), the atan2 gradient is bounded by the reciprocal radius.
    assert 1 - north.size**2 > (RADIUS_FLOOR + x.error + east.error) ** 2
    assert 1 - north.peak**2 > RADIUS_FLOOR**2  # asin's derivative, including both endpoints
    right_ascension = wrap(
        Bound(max(PI), (x.error + east.error) / RADIUS_FLOOR + near64(max(PI))) * TO_DEGREES
    )
    limit = Q("0.45")
    assert north.size < limit - limit**3 / 6  # Taylor lower bound on sin(limit)
    declination = Bound(limit, north.error / RADIUS_FLOOR + near64(max(PI) / 2)) * TO_DEGREES
    return right_ascension, declination, cos_eps, distance, lower * ARCSECONDS


ra, dec, cos_eps, distance, minimum_distance = equatorial()
check("right ascension from UTC (circular deg)", ra.error, "3.2e-9")
check("declination from UTC (deg)", dec.error, "6.6e-10")
jc = days.divided(CENTURY)
sidereal_divisor = constant(sky, "SIDEREAL_CUBIC_DIVISOR")
quadratic = literal(decimal(sky, "SIDEREAL_QUADRATIC"))
sidereal_drift = literal(decimal(sky, "SIDEREAL_DRIFT"))
sidereal_at_j2000 = decimal(sky, "SIDEREAL_ORIGIN")
numerator, = literals(sky, "sidereal_rotation")
assert numerator == -1
cubic = literal(numerator / sidereal_divisor) * jc + quadratic
polynomial = jc * jc * cubic + literal(sidereal_at_j2000)
rotation = Bound(TURN) * phase + polynomial
mean = wrap(sidereal_drift * days + rotation)
apparent = psi * cos_eps + mean
hour = wrap(apparent + Bound(TURN / 2) + ra)
check("local hour angle from UTC (circular deg)", hour.error, "3.8e-9")


class Pair(Bound):
    """Two-component arithmetic. See NUMERICS.md for the local error budget."""

    def rounded(self):
        # Round bounds outward on a fine dyadic grid to limit fraction sizes.
        assert self.peak < 2**64
        grid = 2**160
        error = self.error + max(1, self.peak) * Q(1, 2**96)
        return Pair(Q(ceil(self.size * grid), grid), Q(ceil(error * grid), grid))


def recovered(value, factor):
    """The rounded scaled table entry recovers its exact printed integer."""
    exact = factor * value
    assert exact.denominator == 1 and abs(exact) < 2**53
    assert abs(binary(binary(value) * factor) - exact) < Q(1, 2)
    return Pair(abs(exact))


def pair_pi():
    high = binary(decimal(wide, "PI_HIGH"))
    low = binary(decimal(wide, "PI_LOW"))
    assert all(binary(p) == high and binary(p - high) == low for p in PI)
    return Pair(max(PI), max(abs(p - high - low) for p in PI))


PAIR_PI = pair_pi()
PAIR_LIMIT = Q(2**22)
PAIR_TURN = PAIR_PI * Pair(2)


def compensated_cosine_error():
    """The reduced polynomial on the entire remainder interval."""
    high = binary(2 * min(PI))
    turns = ceil(PAIR_LIMIT / high) + 1
    # The nearest integer uses only the leading components.
    remainder = high / 2 + rho(PAIR_LIMIT) + high * rho(Q(turns))
    remainder += turns * max(abs(2 * p - high) for p in PI)
    reduction = Pair(PAIR_LIMIT) + PAIR_TURN * Pair(turns)
    small = Pair(remainder + reduction.error)
    halvings, terms = integer(wide, "HALVINGS"), integer(wide, "TERMS")
    for _ in range(halvings):
        small *= Pair(Q(1, 2))
    square = small * (small * Pair(1))
    value, coefficient = Pair(1), 1
    for degree in range(2 * terms, 0, -2):
        coefficient *= degree * (degree - 1)
        assert binary(Q(coefficient)) == coefficient
        value = value * square + Pair(coefficient)
    twice = value.divided(Q(coefficient, 2))
    order = 2 * terms + 2
    tail = small.size**order / factorial(order)
    twice = Pair(2, twice.error + 2 * tail)
    for _ in range(halvings):
        twice = Pair(2, (twice * twice + Pair(2)).error)
    return (twice * Pair(Q(1, 2))).error


PAIR_COSINE = compensated_cosine_error()


# The exact decimal standard and every binary64 refraction supplied by a caller.
STANDARD_CUT = decimal(site, "SUN_ELEVATION_AT_HORIZON_DEGREES")
SOLAR_RADIUS = decimal(site, "SOLAR_RADIUS_DEGREES")
STANDARD_REFRACTION = decimal(site, "STANDARD_REFRACTION_DEGREES")
MAX_REFRACTION = Q(integer(site, "MAX_ABS_REFRACTION"))
assert -STANDARD_CUT == SOLAR_RADIUS + STANDARD_REFRACTION
# The neighbors bracket the standard strictly. Only the explicit default
# can reach the printed-decimal branch of the local crossing solver.
standard = binary(STANDARD_REFRACTION)
step = spacing(standard)
assert Q(1, 2) < standard - step < standard + step < 1
assert binary(binary(SOLAR_RADIUS) + (standard - step)) < -binary(STANDARD_CUT)
assert binary(binary(SOLAR_RADIUS) + (standard + step)) > -binary(STANDARD_CUT)
CUTOFF = literal(SOLAR_RADIUS) + Bound(MAX_REFRACTION)
assert literal(STANDARD_CUT).size <= CUTOFF.size and literal(STANDARD_CUT).error <= CUTOFF.error


def grazing_samples():
    """Use exact binary64 day anchors, coordinates, center and supplied ΔT."""
    def trig(angle):
        # sin(x) is evaluated as cos(x - π/2). Also covers the cosine.
        shifted = angle + PAIR_PI * Pair(Q(1, 2))
        assert shifted.peak < PAIR_LIMIT
        # Account for the rounded remainder through the unit Lipschitz bound.
        turns = ceil(shifted.peak / binary(2 * min(PI))) + 1
        reduced = shifted + PAIR_TURN * Pair(turns)
        return Pair(1, reduced.error + PAIR_COSINE)

    def printed(x, factor):
        return recovered(x, factor).divided(factor)

    seconds = integer(calendar, "SECONDS_PER_DAY")
    step = constant(grazing, "STEP_SECONDS")
    radius = constant(grazing, "RADIUS")
    assert radius == 4 and all(binary(i * step) == i * step for i in range(1, 5))
    phase = Pair(2) + (Pair(2) + Pair(step * radius).divided(seconds))
    date = Pair(DAYS) + phase
    jc = date.divided(CENTURY)
    t = (date + Pair(seconds).divided(seconds)).divided(CENTURY)
    assert t.peak < T
    q = t.divided(10)
    rad = PAIR_PI.divided(180)

    sums = {}
    for name, rows in earth_rows.items():
        total = Pair(constant(earth, "L1_BASE") if name == "L1" else 0)
        for a, b, c in rows:
            assert binary(a) == a
            angle = (q * recovered(c, scale) + recovered(b, scale)).divided(scale)
            total += trig(angle) * Pair(abs(a))
        sums[name] = total
    orbit = {p: horner(q, [sums[f"{p}{i}"] for i in range(n)]).divided(scale) for p, n in orders.items()}
    distance = orbit["R"]
    minimum = 2 * earth_rows["R0"][0][0] / scale - distance.size
    assert minimum - distance.error > Q("0.978") and distance.peak < Q("1.023")

    fundamental = []
    units = constant(nutation, "ANGLE_SCALE")
    for line, polynomial in zip(cubics, polynomials, strict=True):
        base, linear, quadratic, cubic = map(Q, line.split(","))
        divisor = 1 / polynomial[-1].size
        assert divisor.denominator == 1
        assert abs(abs(binary(1 / binary(cubic))) - divisor) < Q(1, 2)
        value = t.divided(divisor) + printed(quadratic, units)
        fundamental.append((value * t + printed(linear, units)) * t + printed(base, units))
    longitude, tilt = Pair(0), Pair(0)
    weights_scale = constant(nutation, "WEIGHT_SCALE")
    for *weights, a, b, c, d in nutation_terms:
        assert all(binary(w) == w for w in (*weights, a, c))
        angle = sum((x * Pair(abs(w)) for x, w in zip(fundamental, weights, strict=True)), Pair(0))
        component = trig(angle * rad)
        longitude += component * (printed(b, weights_scale) * t + Pair(abs(a)))
        tilt += component * (printed(d, weights_scale) * t + Pair(abs(c)))
    unit = constant(nutation, "UNITS_PER_DEGREE")
    longitude = longitude.divided(unit)
    tilt = tilt.divided(unit)
    coefficients = [printed(k, constant(sky, "MILLIARCSECONDS")) for k in tilt_coefficients()]
    obliquity = horner(q.divided(10), coefficients).divided(ARCSECONDS) + tilt
    aberration = printed(decimal(sky, "ABERRATION_ARCSECONDS"), constant(grazing, "ABERRATION_SCALE"))
    aberration = aberration.divided(ARCSECONDS).ratio(distance, minimum)
    solar = trig(orbit["L"] + PAIR_PI + (longitude + aberration) * rad)
    latitude = trig(orbit["B"] * Pair(1))
    tilt = trig(obliquity * rad)

    spin_scale = constant(sky, "SIDEREAL_SCALE")
    rotation = printed(sidereal_at_j2000, spin_scale) + printed(sidereal_drift.size, spin_scale) * date
    correction = printed(decimal(sky, "SIDEREAL_QUADRATIC"), spin_scale) + jc.divided(sidereal_divisor)
    rotation = rotation + phase * Pair(TURN) + jc * jc * correction
    sky_angle = trig((rotation + Pair(180) + longitude * tilt) * rad)
    phi = trig(Pair(90) * rad)
    standard = printed(STANDARD_CUT, constant(grazing, "HORIZON_SCALE"))
    # The local solver targets the exact standard or the selected binary64 elevation.
    horizon = Pair(CUTOFF.peak, standard.error)
    x = solar * latitude
    y = x * tilt + latitude * tilt * Pair(1)
    z = x * tilt + latitude * tilt
    horizontal = x * sky_angle + y * sky_angle
    clearance = phi * horizontal + phi * z + trig(horizon * rad)
    return clearance.error


SAMPLE_ERROR = grazing_samples()
check("grazing sample before rounding to binary64 (sine)", SAMPLE_ERROR, "2e-22")


def equation_of_time():
    # Treat a day as a circle so the choice of a neighboring turn is immaterial.
    n5, d5, n4, d4, n3, d3, c2, c1, c0 = literals(sky, "sun_mean_longitude")
    assert all(binary(x) == x for x in (n5, d5, n4, d4, n3, d3))
    coefficients = list(map(literal, [c0, c1, c2, n3 / d3, n4 / d4, n5 / d5]))
    longitude = wrap(horner(time, coefficients))
    correction = psi * cos_eps + literal(decimal(sky, "MEAN_LONGITUDE_CORRECTION"))
    minutes = (longitude + ra + correction) * Bound(constant(sky, "MINUTES_PER_DEGREE"))
    period = constant(sky, "MINUTES_PER_TURN")
    assert period == TURN * constant(sky, "MINUTES_PER_DEGREE")
    return minutes + Bound(period)


check("equation of time (circular min)", equation_of_time().error, "2e-8")


def hypot(a, b):
    # The norm is 1-Lipschitz. Sum of magnitudes also bounds the Euclidean norm.
    return Bound(a.size + b.size, a.error + b.error + near64(a.peak + b.peak))


EARTH_RADIUS = constant(site, "EQUATORIAL_RADIUS_METRES")


def parallax_components(height_limit):
    phi = Bound(TURN / 4)
    sin_phi, cos_phi = sin_cos(phi)
    k = literal(decimal(site, "POLAR_RADIUS_FACTOR"))
    polar = k * sin_phi
    squared = polar * polar + cos_phi * cos_phi
    # k^2 <= k^2 sin^2 phi + cos^2 phi <= 1. Divide the perturbation
    # in the square by the sum of the ideal and perturbed roots.
    low, high = Q("0.99"), Q("1.01")
    assert 0 < k.size <= 1
    assert low**2 < k.size**2 - squared.error and 1 + squared.error < high**2
    norm = Bound(Q(1), squared.error / (k.size + low) + rho(high))
    height = Bound(height_limit).divided(EARTH_RADIUS)
    x = height * cos_phi + cos_phi.ratio(norm, k.size)
    y = height * sin_phi + k * polar.ratio(norm, k.size)
    xi = literal(decimal(site, "SOLAR_PARALLAX_ARCSECONDS")).ratio(distance, minimum_distance)
    sine, _ = sin_cos(xi)
    sin_h, cos_h = sin_cos(hour)
    sin_delta, cos_delta = sin_cos(dec)
    horizontal = x * sine
    radial = horizontal * cos_h + cos_delta
    east = horizontal * sin_h
    north = y * sine + sin_delta
    return phi, horizontal, radial, east, north


def terrestrial_observer():
    """Bound parallax for |height| no larger than Earth's equatorial radius."""
    phi, horizontal, radial, east, north = parallax_components(EARTH_RADIUS)
    # cos(delta) >= 1 - delta^2/2. Keep the whole atan2 path in a positive half-plane.
    floor = Q("0.87")
    assert 1 - (dec.size * TO_RADIANS.size) ** 2 / 2 - horizontal.size > floor + radial.error
    radius = hypot(radial, east)
    assert 1 - (dec.size * TO_RADIANS.size) ** 2 / 2 - horizontal.size > floor + radius.error
    offset = Bound(max(PI), (radial.error + east.error) / floor + near64(max(PI))) * TO_DEGREES
    # atan(r) <= r for r >= 0.
    delta = Bound(north.size / floor, (north.error + radius.error) / floor + near64(max(PI) / 2))
    return phi, hour + offset, delta * TO_DEGREES


def projection_error():
    # Fix the rounded radian arguments. The real rotation has unit norm.
    trig = Bound(Q(1), near64(Q(1)))
    forward = trig * trig
    along = forward * trig + trig * trig
    meridian = Bound(Q(1), along.error)
    west = trig * trig
    transverse = hypot(meridian, west)
    # The length of (along, transverse) is one even at exact alignment.
    amount = along.error + transverse.error
    assert amount < 1
    return amount / (1 - amount) + near64(max(PI)), meridian.error + west.error


phi, local_hour, local_delta = terrestrial_observer()
check("topocentric declination (deg)", local_delta.error, "1.6e-9")
check("topocentric hour angle (circular deg)", local_hour.error, "4.5e-9")
# Changing latitude, declination or hour angle rotates one of the unit vectors.
# Spherical distance changes by at most the sum of those rotations.
rotations = sum((x * TO_RADIANS).error for x in (phi, local_hour, local_delta))
polar_error, horizontal_error = projection_error()
elevation = Bound(max(PI) / 2, rotations + polar_error) * TO_DEGREES
check("unrefracted elevation (deg)", elevation.error, "6.1e-9")


def azimuth():
    # Require the ideal horizontal projection to be at least one percent.
    # A chord of a unit sphere is no longer than its arc.
    minimum = Q(1, 100)
    displacement = rotations + horizontal_error
    assert displacement < minimum
    angle = Bound(max(PI), displacement / (minimum - displacement) + near64(max(PI)))
    return wrap(angle * TO_DEGREES)


west = azimuth()
north_azimuth = wrap(west + Bound(TURN / 2))
check("azimuth (circular deg)", north_azimuth.error, "6.1e-7")


FLOOR = Q(integer(types, "TEMPERATURE_FLOOR"))
TEMPERATURE_GAIN = (constant(types, "REFERENCE_TEMPERATURE_CELSIUS") - FLOOR) / spacing(-FLOOR)


def horizon_sine():
    assert all(binary(p / 180) == radians for p in PI)
    check_trig_constant(decimal(site, "HORIZON_SINE"), binary(binary(STANDARD_CUT) * radians), sine=True)
    return sin_cos(CUTOFF)[0]


def refraction(altitude, gain_max):
    # The smallest temperature gap is one grid step above the excluded lower
    # endpoint. Charge absolute roundoff for subnormal pressure and gain.
    u = Q(1, 2**53)
    tiny = Q(1, 2**1075)
    product_error = (1 + u) ** 3 / (1 - u) - 1
    assert product_error >= 1 - (1 - u) ** 3 / (1 + u)
    gain = Bound(gain_max, gain_max * product_error + tiny * (2 * TEMPERATURE_GAIN + 1))

    # Above the cut, e + a/(e+b) increases with e. Use cotangent, which
    # remains continuous as the adjusted elevation crosses ninety degrees.
    cut = -CUTOFF.peak
    zero, a, b, amplitude, minutes = literals(site, "atmospheric_refraction")
    assert zero == 0 and minutes == 60 and a > 0
    assert cut + b > 0 and (cut + b) ** 2 > a
    # The derivative 1 - a/(e+b)^2 is in [0, 1] throughout this interval.
    # Bound arithmetic at the rounded elevation, then charge its error once.
    rounded = Bound(altitude.peak)
    evaluated = rounded + literal(a).ratio(rounded + literal(b), cut + b)
    adjusted = Bound(evaluated.size, evaluated.error + altitude.error)
    phase = adjusted * TO_RADIANS
    margin = Q("0.0246")
    assert (cut + a / (cut + b)) * min(PI) / 180 - phase.error > margin
    assert phase.peak < min(PI) - margin
    sine_floor = margin - margin**3 / 6

    # No binary64 argument in this interval is a pole. Bound |tan| away
    # from underflow and overflow before applying relative roundoff.
    pole = min(min(PI) / 2 - half_pi, half_pi + spacing(half_pi) - max(PI) / 2)
    assert pole > 0 and Q(2) ** -1022 < sine_floor and minutes * max(PI) / (2 * pole) < 2**1023
    relative = (1 + Q(1, 2**56)) * (1 + u) ** 2 - 1
    assert relative >= 1 - (1 - Q(1, 2**56)) * (1 - u) ** 2
    reciprocal_error = relative / (1 - relative) / (minutes * sine_floor)
    cot = Bound(1 / (minutes * sine_floor), reciprocal_error + phase.error / (minutes * sine_floor**2))
    return gain * literal(amplitude) * cot


# Below the cut the correction is exactly zero, also covered by these bounds.
check("refraction cut exclusion radius (deg)", elevation.error + CUTOFF.error, "6.1e-9")
corrected = elevation + refraction(elevation, Q(2))
zenith = Bound(TURN / 4) + corrected
check("corrected zenith (deg)", zenith.error, "1.4e-8")
inclination = Bound(TURN / 2)
rotations = sum((x * TO_RADIANS).error for x in (zenith, inclination, west + inclination))
incidence = Bound(max(PI), rotations + polar_error) * TO_DEGREES
check("incidence (deg)", incidence.error, "6.2e-7")


def full_input_range():
    # The parallax denominator can vanish for extreme heights. atan2 is still
    # defined on signed zeros. Its two arguments and hypot must stay finite.
    maximum = Q((2**53 - 1) * 2**971)
    _, _, radial, east, north = parallax_components(maximum)
    check("parallax vector norm for any finite height", hypot(hypot(radial, east), north).peak, "1e298")

    # Even the largest Near64 perturbation stays below the midpoint leading
    # to the next float above the nearest encodings of pi/2 and pi.
    for divisor in (2, 1):
        upper = max(PI) / divisor
        endpoint = binary(upper)
        assert upper * (1 + Q(1, 2**56)) < endpoint + rho(endpoint)
        assert binary(endpoint * binary(180 / min(PI))) == 180 // divisor

    # Bound the entire hot/cold and pressure range, even at the refraction
    # step. Here the input is the actual rounded elevation, in [-90, 90].
    gain = integer(types, "MAX_PRESSURE") * TEMPERATURE_GAIN / constant(types, "REFERENCE_PRESSURE_MILLIBARS")
    right_angle = Bound(TURN / 4)
    zenith = right_angle + (right_angle + refraction(right_angle, gain))
    check("zenith magnitude for all admitted atmospheres (deg)", zenith.peak, "2e16")
    assert (zenith * TO_RADIANS).peak < 2**50


full_input_range()


class Jet(tuple):
    """Bounds for a function and its derivatives per day, in increasing order."""

    def __new__(cls, value, first=0):
        return cls.bounds([Q(value), Q(first)] + [Q(0)] * 7)

    @classmethod
    def bounds(cls, values):
        return tuple.__new__(cls, values)

    @property
    def value(self):
        return self[0]

    @property
    def first(self):
        return self[1]

    @property
    def second(self):
        return self[2]

    @property
    def third(self):
        return self[3]

    def __add__(self, other):
        # A composition of order three retains just the common prefix.
        return Jet.bounds(a + b for a, b in zip(self, other))

    def __mul__(self, other):
        return Jet.bounds(
            sum(comb(n, k) * self[k] * other[n - k] for k in range(n + 1))
            for n in range(min(len(self), len(other)))
        )

    def compose(self, g):
        """Bounds through order three when only the quadratic interpolant needs them."""
        return Jet.bounds((
            g[0],
            g[1] * self.first,
            g[1] * self.second + g[2] * self.first**2,
            g[1] * self.third + 3 * g[2] * self.first * self.second + g[3] * self.first**3,
        ))

    def trig(self, *, sine=False):
        # Bound both sine and cosine using (sin f)' = f' cos f and its counterpart.
        result = [Q(1)]
        for n in range(1, len(self)):
            result.append(sum(comb(n - 1, k - 1) * self[k] * result[n - k] for k in range(1, n + 1)))
        if sine:
            result[0] = min(1, self.value)
        return Jet.bounds(result)

    def reciprocal(self, minimum):
        # Every derivative of positive order of f · (1/f) vanishes.
        result = [1 / minimum]
        for n in range(1, len(self)):
            tail = sum(comb(n, k) * self[k] * result[n - k] for k in range(1, n + 1))
            result.append(tail / minimum)
        return Jet.bounds(result)


def grazing_interpolation(derivative):
    """Error in the sine difference at a normalized binary64 offset in [-4, 4]."""
    step = constant(grazing, "STEP_SECONDS") / integer(calendar, "SECONDS_PER_DAY")
    # Bound ∏|x² - k²| on each unit interval in x².
    product_bound = max(
        prod(max(abs(i - k * k), abs(i + 1 - k * k)) for k in range(1, 5))
        for i in range(16)
    )
    remainder = derivative * step**8 * product_bound / factorial(8)

    # Reconstruct the coefficients of both cubics, retaining the roundoff
    # introduced by the sine samples, divided differences and expansion.
    sample = Bound(2, SAMPLE_ERROR).rounded()
    mean = (sample + sample).divided(2)

    def fit(a, b, c, d):
        ab, bc, cd = (b + a).divided(3), (c + b).divided(5), (d + c).divided(7)
        abc, bcd = (bc + ab).divided(8), (cd + bc).divided(12)
        last = (bcd + abc).divided(15)
        inner = last * Bound(9) + abc
        constant = inner * Bound(4) + ab
        linear = last * Bound(4) + inner
        return [a + constant, constant + linear, linear + last, last]

    even = fit(*([mean] * 4))
    odd = fit(*(mean.divided(i) for i in range(1, 5)))
    coefficients = [v for pair in zip(even, odd, strict=True) for v in pair]
    arithmetic = horner(Bound(4), coefficients).error
    check("grazing interpolation remainder (sine)", remainder, "3e-23")
    check("grazing curve including binary64 roundoff (sine)", remainder + arithmetic, "3e-12")


def daily_motion():
    # Short upper endpoints keep the exact fractions small throughout the series.
    rad, deg = Q("0.017454"), Q("57.296")
    assert rad > TO_RADIANS.peak and deg > TO_DEGREES.peak
    t = Jet(T, 1 / CENTURY)
    q = t * Jet(Q(1, 10))
    sums = {}
    for name, rows in earth_rows.items():
        terms = [Jet(abs(a)) * (q * Jet(abs(c))).trig() for a, _, c in rows]
        sums[name] = sum(terms, Jet(0))
    sums["L1"] += Jet(constant(earth, "L1_BASE"))
    orbit = {p: horner(q, [sums[f"{p}{i}"] for i in range(n)]) * Jet(1 / scale) for p, n in orders.items()}

    lon, ob = Jet(0), Jet(0)
    for *weights, a, b, c, d in nutation_terms:
        powers = [
            Jet(sum(abs(w) * v.size for v, w in zip(power, weights, strict=True)))
            for power in zip(*polynomials, strict=True)
        ]
        angle = horner(t, powers) * Jet(rad)
        lon += (Jet(abs(a)) + t * Jet(abs(b))) * angle.trig()
        ob += (Jet(abs(c)) + t * Jet(abs(d))) * angle.trig()
    unit = Jet(rad / constant(nutation, "UNITS_PER_DEGREE"))
    lon, ob = lon * unit, ob * unit
    arcsec = Jet(rad / ARCSECONDS)
    tilt = horner(q * Jet(Q(1, 10)), [Jet(abs(c)) for c in tilt_coefficients()]) * arcsec + ob

    inv = orbit["R"].reciprocal(lower)
    solar = orbit["L"] + lon + inv * Jet(decimal(sky, "ABERRATION_ARCSECONDS")) * arcsec
    latitude = orbit["B"]

    # Each rotation has operator norm one, as do the nonzero derivatives
    # with respect to its angle. Projecting can only decrease the norm.
    vector = solar.trig() * latitude.trig() * tilt.trig()
    # Rotate to the observer's meridian using equation 28. Only derivatives
    # enter the rotation, so the fixed longitude and offset disappear.
    ut = Jet(DAYS, 1)
    jc = ut * Jet(1 / CENTURY)
    spin = ut * Jet(TURN + sidereal_drift.size)
    spin += jc * jc * (Jet(quadratic.size) + jc * Jet(1 / sidereal_divisor))
    apparent = spin * Jet(rad) + lon * tilt.trig()
    grazing_interpolation((vector * apparent.trig())[8])

    north = tilt.trig(sine=True) * latitude.trig() * solar.trig()
    north += latitude.trig(sine=True) * tilt.trig()
    z, r = north.value, RADIUS_FLOOR
    assert 1 - z * z > r * r

    # Choose the local branch of Im(log(x + i*y)) in [-pi, pi] at the
    # point of differentiation. Every lift has the same derivatives.
    alpha = vector.compose((max(PI), 1 / r, 1 / r**2, 2 / r**3)) + lon * tilt.trig()
    delta = north.compose((1, 1 / r, z / r**3, (1 + 2 * z * z) / r**5))
    return alpha * Jet(deg), delta * Jet(deg), tilt.value, z


def meridian_bound(tilt):
    """Bound the separation of geocentric solar time from mean solar time."""
    base, phase0, freq0 = earth_rows["L0"][0]
    assert phase0 == freq0 == 0
    nominal_rate = constant(earth, "L1_BASE") / scale
    total = sum(sum(abs(row[0]) for row in earth_rows[f"L{i}"]) * (T / 10) ** i for i in range(orders["L"]))
    remainder = (total - base) / scale
    deg = 180 / min(PI)
    offset = max(abs(base / scale * 180 / p + 180 - sidereal_at_j2000) for p in PI)
    drift = max(abs(nominal_rate * 180 / p / (10 * CENTURY) - sidereal_drift.size) for p in PI)
    # The linear part of L uses TT, which can differ from UT1 by a full day.
    motion = nominal_rate * deg / (10 * CENTURY) + drift * DAYS + T * T * cubic.size
    angles = (
        offset
        + motion
        + remainder * deg
        + 2 * psi.size
        + decimal(sky, "ABERRATION_ARCSECONDS") / minimum_distance
    )

    # Compare the equatorial projection with the direction at apparent
    # longitude. The dot product stays positive. The cross product uses
    # |sin(lambda) cos(lambda)| <= 1/2 and 1 - cos(tilt) <= tilt^2 / 2.
    b = coordinates["B"].size
    assert (1 - b * b / 2) * (1 - tilt * tilt / 2) > b * tilt
    sine = (tilt * tilt / 4 + b * tilt) / RADIUS_FLOOR
    radius = Q("0.998")
    assert sine**2 + radius**2 < 1
    margin = constant(events, "NOON_MARGIN_DEGREES")
    check("hour angle at mean solar noon (deg)", angles + sine * deg / radius, margin)
    return binary(margin / TURN)


def interpolation_rates(sample, motion, minimum):
    """Bound the first and second divided differences of the centered samples."""
    # The unwrapped change is below two degrees. A raw change outside
    # this threshold can only need one full turn in either direction.
    step = motion.first / 2
    raw = 2 * sample.peak
    err = 2 * sample.error + rho(raw)
    assert step + err < 2 and TURN + 2 * (psi * cos_eps).peak + err < 3 * TURN / 2
    diff = Bound(step, err).rounded()
    inv = Bound(1 / minimum).rounded()
    slope = (diff + diff) * (inv * Bound(Q(1, 2)))
    curvature = (diff + diff) * (inv * inv)

    # The first and second divided differences use the true derivatives
    # at intermediate points. Bound their rounding errors separately.
    return Bound(motion.first, slope.error), Bound(motion.second, curvature.error)


def interpolated(sample, motion, offset, minimum, alpha_rate=None):
    """Enclose the centered polynomial, its interpolation error and any polar correction."""
    slope, curvature = interpolation_rates(sample, motion, minimum)
    x = Bound(offset).rounded()
    remainder = motion.third / 6
    if alpha_rate is not None:
        # Polar declination uses fixed spacing h = minimum. Charge the
        # entire c x (x² - h²) even if it increases the quadratic error.
        rate = alpha_rate * TO_RADIANS
        cubic = (slope * (rate * rate)).divided(6)
        slope = cubic * Bound(minimum**2) + slope
        curvature = cubic * (x * Bound(2)) + curvature
        remainder += cubic.size
    value = (curvature * (x * Bound(Q(1, 2))) + slope) * x + sample

    # The remainder contains |x (x^2-h^2)| for minimum <= h <= 1/2.
    # For |x| <= h bound this by |x|/4 and by 2 h^3 / (3 sqrt(3)).
    inner = Q("0.049")
    assert inner**2 > Q(1, 16 * 27)
    factor = max(min(offset / 4, inner), offset * (offset**2 - minimum**2))
    return Bound(value.size, value.error + factor * remainder)


def event_bounds():
    motion_ra, motion_dec, tilt, north = daily_motion()
    margin = meridian_bound(tilt)
    width = constant(events, "SEARCH_RADIUS")
    quarter = constant(events, "QUARTER_DAY")
    seasonal = constant(events, "MAX_DAILY_DECLINATION_CHANGE_DEGREES")
    assert 0 < margin < quarter == Q(1, 4)
    assert motion_ra.first < 2 and motion_dec.first < seasonal <= 1
    assert 60 < TURN / 4 - seasonal

    # Tangent to equation 28 over a displacement of at most two days.
    slope = literal(3 / sidereal_divisor) * jc + quadratic * Bound(2)
    velocity = jc.divided(CENTURY) * slope + (Bound(TURN) + sidereal_drift)
    tail = (2 / CENTURY) ** 2 * (quadratic.size + 3 * T / sidereal_divisor)
    sidereal = velocity * Bound(2) + mean
    alpha = ra + psi * cos_eps

    def angular_error(radius, polar=False):
        # Account for rounding of the tested radius and subtraction from the center.
        offset = radius + 2 * rho(Q(2))
        spacing = quarter if polar else margin
        rate = interpolation_rates(alpha, motion_ra, spacing)[0] if polar else None
        a = interpolated(alpha, motion_ra, offset, spacing)
        d = interpolated(dec, motion_dec, offset, spacing, rate)
        # A grazing bracket evaluates the sampled coordinates directly.
        assert alpha.peak <= a.peak and alpha.error <= a.error
        assert dec.peak <= d.peak and dec.error <= d.error
        hour = sidereal + Bound(TURN / 2) + a
        return Bound(hour.size, hour.error + tail), d

    ticks = integer(calendar, "SECONDS_PER_DAY") * integer(calendar, "NANOS_PER_SECOND")
    assert 2 * ticks < 2**53
    # For endpoints in [-1, 2], each rounded midpoint leaves at most
    # half the width plus rho(2). Sum the geometric tail of those errors.
    steps = integer(events, "LOCAL_REFINEMENT_STEPS")
    assert 0 < integer(events, "REFINEMENT_STEPS") < steps
    assert (Q(3, 2**steps) + 2 * rho(Q(2))) * ticks < 1
    dt = (rho(2 * ticks) + Q(1, 2)) / ticks
    tick_error = (velocity.peak + motion_ra.first + motion_dec.first) * dt
    transit, noon_delta = angular_error(margin)
    polar_transit, _ = angular_error(margin, polar=True)
    assert polar_transit.peak <= transit.peak and polar_transit.error <= transit.error
    noon = (
        wrap(transit).error + rho(TURN) + tick_error + binary(decimal(events, "MAX_TRANSIT_RESIDUAL_DEGREES"))
    )
    check("transit hour angle at the reported instant (deg)", noon, "3.5e-6")

    # Arc length along a straight segment in (H, delta) is bounded by the
    # Euclidean length. Use sqrt(a^2+b^2) <= a + b^2/(2a) for a > 0.
    def arc(horizontal, vertical):
        return horizontal.error + vertical.error**2 / (2 * horizontal.error)

    hour, delta = angular_error(width + margin)
    polar_hour, polar_delta = angular_error(width + margin, polar=True)
    assert polar_hour.peak <= hour.peak
    displacement = max(arc(hour, delta), arc(polar_hour, polar_delta))
    sp, cp = sin_cos(Bound(TURN / 4))
    sd, cd = sin_cos(Bound(max(delta.peak, polar_delta.peak)))
    _, ch = sin_cos(Bound(hour.peak))
    height = cp * cd * ch + sp * sd
    target = horizon_sine()
    comparison = rho(height.peak + target.peak)
    residual = binary(decimal(events, "MAX_HORIZON_RESIDUAL_SINE")) + comparison
    radius = Q("0.999")
    assert (target.peak + residual + height.error) ** 2 + radius**2 < 1
    # The final residual uses the event's signed hour angle. Enclose the
    # circular reduction separately from the error in the original angle.
    reduction = wrap(Bound(hour.peak)).error + rho(TURN)
    assert TURN / 2 + reduction <= hour.peak
    angle = (target.error + height.error + residual) * TO_DEGREES.peak / radius + reduction
    uncertainty = displacement + tick_error + angle
    check("horizon residual at the reported instant (deg)", uncertainty, "2.9e-4")

    day = integer(calendar, "SECONDS_PER_DAY")
    # The unwrapped hour angle always increases. Integrate its lower rate
    # to bracket the transit and its upper rate to control nearby altitudes.
    deviation = sidereal_drift.size + T * (2 * quadratic.size + 3 * T / sidereal_divisor) / CENTURY
    slow = TURN - deviation - motion_ra.first
    fast = TURN + deviation + motion_ra.first
    assert slow > 0
    check("transit time relative to the model (s)", noon * day / slow, "0.00085")

    # At a lower transit the altitude is |latitude + declination| - 90.
    # Start half a day from noon. Each correction cancels the 360°/day
    # component of the residual, leaving clock drift and rounding errors.
    half = Q(1, 2)
    span = half + rho(Q(2))
    phase = (deviation + motion_ra.first) * span + noon + TURN * rho(Q(2)) + tick_error
    elapsed, remaining = span, phase
    reading = wrap(hour + Bound(TURN / 2)).error + rho(TURN)
    for _ in range(integer(events, "TRANSIT_STEPS")):
        assert remaining + reading < TURN / 2
        step = Bound(remaining, reading).divided(TURN)
        elapsed += step.peak + rho(Q(2))
        assert elapsed < width and 1 + margin + elapsed < 2
        remaining = TURN * (step.error + rho(Q(2))) + (deviation + motion_ra.first) * (step.peak + rho(Q(2)))
    lower_error = max(delta.error, polar_delta.error) + motion_dec.first * remaining / slow + 4 * rho(TURN)
    guard = literal(decimal(events, "SPA_UNCERTAINTY_DEGREES"))
    assert lower_error + CUTOFF.error < guard.size - guard.error
    # Projection onto the vertical changes by at most the arc in radians.
    # At sampled extrema outside this band, interpolation preserves the sign.
    threshold = guard * TO_RADIANS
    sine_error = displacement * TO_RADIANS.peak + height.error + target.error + comparison
    assert sine_error < threshold.size - threshold.error

    # At |latitude| <= 60 degrees, the solar rotation stays on the ordinary
    # path. Enclose both uncertainty margins in the solver's separation test.
    sin_latitude = Q("0.867")
    assert sin_latitude**2 > Q(3, 4)
    gap = TURN / 4 - 60 - noon_delta.peak
    alpha_slope, alpha_curve = interpolation_rates(alpha, motion_ra, margin)
    delta_slope, delta_curve = interpolation_rates(dec, motion_dec, margin)
    drift = delta_curve * Bound(half * width * width) + (delta_curve * Bound(margin) + delta_slope) * Bound(width)
    guard = literal(decimal(events, "MAX_TRANSIT_RESIDUAL_DEGREES")) + guard
    rate = Bound(deviation, velocity.error).rounded() + (alpha_curve * Bound(margin) + alpha_slope)
    departure = alpha_curve * Bound(half**3) + (rate * Bound(half) + guard)
    # Include the subtractions in the meridian heights and the final additions.
    assert gap > CUTOFF.peak + drift.peak + departure.peak + 4 * rho(TURN)

    # The two samples twelve hours from transit bracket the crossings.
    nearby_hour, nearby_delta = angular_error(span + margin)
    assert nearby_hour.peak <= hour.peak and nearby_delta.peak <= delta.peak
    nearby = arc(nearby_hour, nearby_delta)
    shift = phase * TO_RADIANS.peak
    # At transit cos(H) >= 1 - shift^2 / 2. At both ends it is <= its negative.
    minimum = half * RADIUS_FLOOR * (1 - shift**2 / 2) - north * sin_latitude
    assert minimum > target.peak + height.error + nearby * TO_RADIANS.peak

    # Each refinement stays in its own half-day bracket. Enclose the altitude
    # throughout the window, then bound the derivative of its sine from below.
    uncertainty = nearby + tick_error + angle
    check("horizon residual for |latitude| <= 60 deg", uncertainty, "9.1e-5")
    window = Q("0.1") / day
    sine = (CUTOFF.size + uncertainty + window * (fast + motion_dec.first)) * TO_RADIANS.peak
    # cos(phi) cos(delta) cos(H) = sin(height) - sin(phi) sin(delta).
    # Subtract its square to bound the squared coefficient of the hour rate.
    projected = (RADIUS_FLOOR / 2) ** 2 - (sine + north * sin_latitude) ** 2
    assert projected * slow**2 > (uncertainty / window + motion_dec.first) ** 2
    # A crossing with the wrong sign would be within 'phase' of either
    # meridian. The projected sine excludes this and a sign change from rounding.
    assert (shift + tick_error * TO_RADIANS.peak) ** 2 < projected
    assert (wrap(hour).error + rho(TURN) + tick_error) ** 2 * TO_RADIANS.peak**2 < projected
    assert window * fast + noon < TURN / 2
    print(f"unique model horizon root within {float(window * day)} s for |latitude| <= 60 deg")


event_bounds()
