"""Verify excluded 3+6 control families at inert prime powers."""

from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import fmpz


MODEL = run_path(str(Path(__file__).with_name("waist-three-six-joint-residue.py")))
EXACT = MODEL["EXACT"]
GEOMETRY = MODEL["GEOMETRY"]
DOT, CROSS = MODEL["DOT"], MODEL["CROSS"]
FAMILIES = {
    (Q(3, 14), -1, True): ((70607, 1, 0, 43929),),
    (Q(3, 14), -1, False): ((7, 1, 1, 2),),
    (Q(3, 14), 1, False): ((279093398283127, 1, 0, 92356015687305),),
    (Q(1, 3), -1, False): ((983, 1, 0, 280),),
    (Q(1, 3), 1, True): ((11, 2, 1, 5), (12351802747, 1, 0, 2887025737)),
}
PHASE_FAMILIES = {
    (Q(3, 14), -1, True): ((1571, 939, (262, 807, 819, 1105)),),
    (Q(3, 14), -1, False): ((4211, 2945, (1195, 1835, 2737, 2937)),),
    (Q(1, 3), 1, False): (
        (271, 187, (44, 166, 169, 173)),
        (78979, 75795, (14407, 28397, 34881, 40233)),
        (256771, 181802, (19036, 123271, 149998, 219743)),
    ),
}


def valuation(value, prime):
    assert value
    numerator, denominator = value.numerator, value.denominator
    exponent = 0
    while numerator % prime == 0:
        numerator //= prime
        exponent += 1
    while denominator % prime == 0:
        denominator //= prime
        exponent -= 1
    return exponent


def collision_data(start, end, incoming, direction, prime, power):
    assert prime % 4 == 3 and fmpz(prime).is_prime()
    assert all(value.denominator % prime for value in (*start, *end, *incoming, *direction))
    normal = CROSS(end, direction)
    collision_vertex = CROSS(incoming, normal)
    modulus = prime**power

    assert residue(DOT(incoming, normal), modulus) == 0
    first_cosine = DOT(normal, CROSS(start, incoming))
    first_sine = -DOT(normal, start)
    last_cosine = DOT(collision_vertex, end)
    last_sine = -DOT(collision_vertex, direction)
    raw = first_cosine, first_sine, last_cosine, last_sine
    controls = tuple(residue(value, modulus) for value in raw)
    a, b, c, d = controls
    assert (a*a+b*b-1) % modulus == (c*c+d*d-1) % modulus == 0
    return raw, controls


def residue(value, modulus):
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


def certify_reset(start, end, incoming, direction, reset, prime, power, order, unit):
    raw, controls = collision_data(start, end, incoming, direction, prime, power)
    a, _, b, _ = raw
    assert all(0 <= valuation(cosine, prime) < power for cosine in (a, b))
    normalized = reset / (a * b)
    assert valuation(normalized, prime) == order < 2 * power
    assert residue(normalized / Q(prime)**order, prime) == unit
    assert order % 2 or pow(unit, (prime-1)//2, prime) == prime-1
    return controls


def phase_product(left, right):
    a, b = left
    c, d = right
    return a*c-b*d, a*d+b*c


def certify_phase(start, end, incoming, direction, cosines, prime, expected_reset, expected_reals):
    raw, controls = collision_data(start, end, incoming, direction, prime, 1)
    a, sa, b, sb = raw
    reset = residue(prod(cosines) / (a*b), prime)
    assert reset == expected_reset and pow(reset, (prime-1)//2, prime) == 1

    target = (1, 0)
    for cosine in cosines:
        target = phase_product(target, (cosine, MODEL["sine"](cosine)))
    reals = set()
    for first_sign, last_sign in product((-1, 1), repeat=2):
        inverse = phase_product((a, first_sign*sa), (b, last_sign*sb))
        reals.add(residue(phase_product(target, inverse)[0], prime))
    assert tuple(sorted(reals)) == expected_reals
    assert reals.isdisjoint({1, (2*reset-1) % prime})
    return controls


if __name__ == "__main__":
    reset_seen = phase_seen = 0
    for order, mounting, angle, sign, end_cosine in MODEL["CASES"]:
        start, end, (three, one) = GEOMETRY(order, mounting, EXACT["core"])
        for original, outgoing, incoming, first, orientation, cosine in (
            (True, three, one, Q(35, 86), 1, Q(2784, 3145)),
            (False, one, three, angle, sign, end_cosine),
        ):
            path, cosines = EXACT["return_path"](start, end, outgoing, first,
                                                 orientation, cosine)
            direction = EXACT["transport"](path, incoming)
            label = order, mounting, original
            for prime, power, normalized_order, unit in FAMILIES.get(label, ()):
                controls = certify_reset(start, end, incoming, direction, prod(cosines),
                                         prime, power, normalized_order, unit)
                print(f"{order}, {mounting:+d}, original={original}: "
                      f"mod {prime}^{power}, base controls {controls}, "
                      f"valuation {normalized_order}, leading unit {unit}", flush=True)
                reset_seen += 1
            for prime, reset, reals in PHASE_FAMILIES.get(label, ()):
                controls = certify_phase(start, end, incoming, direction, cosines,
                                         prime, reset, reals)
                print(f"{order}, {mounting:+d}, original={original}: "
                      f"mod {prime}, base controls {controls}, "
                      f"phase real parts {reals}, forbidden by reset {reset}", flush=True)
                phase_seen += 1
    assert (reset_seen, phase_seen) == (6, 5)
