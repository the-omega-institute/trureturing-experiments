"""Recompute the bounded even-phase clipping obstructions for the CM form."""

import ast
from fractions import Fraction
import hashlib
import json
from math import factorial
from types import SimpleNamespace
from urllib.request import urlopen


SOURCE_URL = (
    "https://gist.githubusercontent.com/AlyciaBHZ/ec3539108f1a62efe950c8e4c3fbee19/"
    "raw/403436f14472491791af66009a6bed95dc40b3aa/"
)
SOURCE_HASHES = {
    "r85-complete-integrals.py": "e1c5649b07fa8089f032a3768749c87336fbc029fc242d0da8a89b31e1a6dcbe",
    "r83-tail-certificate.json": "6936b26b3cabbcca56e7e67428cd2cdec4192689621f7daf88938c1c15c2aff2",
    "r102-support-obstruction.py": "a0623a82b9e07efcb892037bbd21ea6350c8f127f84bf9c060d34cc0dc972cae",
}
TARGET = Fraction(17, 2)
WINDING_UPPER = Fraction(43, 10**8)
CARRIER = 370688
PREFIX_TERMS = 2048


def source_inputs():
    sources = {}
    for name, expected in SOURCE_HASHES.items():
        with urlopen(SOURCE_URL + name, timeout=20) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Unexpected source hash for {name}")
        sources[name] = data

    name = "r85-complete-integrals.py"
    scope = {"__name__": "published_interval_kernel", "__file__": name}
    exec(compile(sources[name], name, "exec"), scope)
    intervals = SimpleNamespace(**scope)
    pi = intervals.pi_box()

    name = "r102-support-obstruction.py"
    cosine = next(
        node for node in ast.parse(sources[name]).body
        if isinstance(node, ast.FunctionDef) and node.name == "cosbox"
    )
    scope = {"F": Fraction, "o": intervals, "pi": pi, "factorial": factorial}
    exec(compile(ast.Module(body=[cosine], type_ignores=[]), name, "exec"), scope)
    a0_upper = Fraction(json.loads(sources["r83-tail-certificate.json"])["a0"][1])
    return intervals, pi, scope["cosbox"], a0_upper


def gamma_upper(intervals, frequency):
    square = intervals.mul(frequency, frequency)
    prefix = intervals.ZERO
    for index in range(PREFIX_TERMS):
        alpha = Fraction(2 * index + 1, 2)
        denominator = intervals.add(intervals.box(alpha * alpha), square)
        term = intervals.scale(intervals.div(square, denominator), 2 / alpha)
        prefix = intervals.add(prefix, term)

    alpha = Fraction(2 * PREFIX_TERMS + 1, 2)
    tail = intervals.logbox(intervals.add(intervals.ONE, intervals.scale(square, 1 / alpha**2)))
    denominator = intervals.add(intervals.box(alpha * alpha), square)
    first = intervals.scale(intervals.div(square, denominator), 2 / alpha)
    return Fraction(prefix[1] + tail[1] + first[1], intervals.S)


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")

    intervals, pi, cosine, a0_upper = source_inputs()
    frequency = intervals.scale(pi, Fraction(CARRIER, 5))
    terms = [
        (intervals.logq(n), coefficient)
        for n, coefficient in intervals.signed_arithmetic()[0]
    ]
    assert len(terms) == 322
    assert CARRIER // PREFIX_TERMS == 181
    assert CARRIER % PREFIX_TERMS == 0
    assert Fraction(1, 8) / (2 * CARRIER - Fraction(1, 8)) < Fraction(1, 10**6)

    arithmetic, quadratic, fourth = intervals.ZERO, intervals.ZERO, intervals.ZERO
    for shift, coefficient in terms:
        shift_square = intervals.mul(shift, shift)
        value = intervals.mul(coefficient, cosine(intervals.mul(frequency, shift)))
        arithmetic = intervals.add(arithmetic, value)
        quadratic = intervals.sub(quadratic, intervals.mul(value, shift_square))
        fourth_power = intervals.mul(shift_square, shift_square)
        fourth = intervals.add(fourth, intervals.mul((0, max(map(abs, value))), fourth_power))

    exp5_lower = sum(Fraction(5**index, factorial(index)) for index in range(13))
    assert exp5_lower > 148
    exp_minus5_upper = Fraction(1, 148)
    exp_minus10_upper = exp_minus5_upper**2
    winding_bound = (
        Fraction(10, 256)**2 * exp_minus5_upper * (1 + exp_minus10_upper)
        / (24 * (1 - exp_minus10_upper)**3)
    )
    assert winding_bound < WINDING_UPPER

    paired_bounds = [
        (8, Fraction(10), Fraction(497, 1000), Fraction(139, 20)),
        (4, Fraction(9), Fraction(49, 100), Fraction(39, 5)),
    ]
    for angle_denominator, ceiling, mass, mean in paired_bounds:
        shift = intervals.scale(pi, Fraction(1, 20 * angle_denominator))
        shift_upper = Fraction(shift[1], intervals.S)
        mean_bound = (
            a0_upper + Fraction(arithmetic[1], intervals.S)
            + gamma_upper(intervals, intervals.add(frequency, shift))
            + max(0, Fraction(quadratic[1], intervals.S)) * shift_upper**2 / 2
            + Fraction(fourth[1], intervals.S) * shift_upper**4 / 24
        )
        assert mean_bound < mean
        angle_upper = Fraction(22, 7 * 4 * angle_denominator)
        assert mass < (1 - angle_upper**2 / 6 - Fraction(1, 10**6))**2 / 2
        deficit = mass * (ceiling - mean) - (ceiling - TARGET) - WINDING_UPPER
        assert deficit > 0
        print(f"|theta| <= pi/{angle_denominator}, d <= {ceiling}, deficit >= {deficit}")

    shift = intervals.scale(pi, Fraction(1, 40))
    lower_frequency = intervals.sub(frequency, shift)
    endpoint = sum(
        intervals.mul(coefficient, cosine(intervals.mul(lower_frequency, displacement)))[1]
        for displacement, coefficient in terms
    )
    multiplier = Fraction(169, 20)
    assert (
        a0_upper + gamma_upper(intervals, frequency)
        + Fraction(max(arithmetic[1], endpoint), intervals.S)
    ) < multiplier

    partitions = 16
    lower, upper = lower_frequency[0], frequency[1]
    width = upper - lower
    curvature_bounds = []
    for index in range(partitions):
        frequency_box = (
            lower + width * index // partitions,
            lower + (width * (index + 1) + partitions - 1) // partitions,
        )
        curvature = 0
        for displacement, coefficient in terms:
            displacement_square = intervals.mul(displacement, displacement)
            term = intervals.mul(coefficient, displacement_square)
            value = intervals.mul(term, cosine(intervals.mul(frequency_box, displacement)))
            curvature += intervals.neg(value)[0]
        curvature_bounds.append(curvature)
    assert min(curvature_bounds) > 420 * intervals.S

    mass = Fraction(47, 100)
    assert mass < (1 - Fraction(22, 7 * 8)**2 / 6 - Fraction(1, 10**6))**2 / 2
    ceiling = Fraction(1703, 200)
    deficit = mass * (ceiling - multiplier) / 2 - (ceiling - TARGET) - WINDING_UPPER
    assert deficit > 0
    print(f"|theta| <= pi/2, d <= {ceiling}, deficit >= {deficit}")


if __name__ == "__main__":
    main()
