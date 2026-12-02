"""Bound the normalized curvature of shared Wilson-angle minima."""

import json
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from hashlib import sha256
from math import factorial, prod
from pathlib import Path


CERTIFICATE = "ch39-difference-clock-event-fft-certify.stdout.json"
CERTIFICATE_SHA256 = "4c9d37ea786af4d0f0aad98c7c3fd036176437546838c434a6924de8ed5e4803"
GAUGE_ORDINALS = (991831665, 1939980794)
TOP_ORDINALS = (1665780304, 2852211511)
TURN_SCALE = 10**18


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def pi_upper():
    def atan_partial_sum(denominator, terms):
        return sum(
            Fraction((-1)**j, (2*j + 1)*denominator**(2*j + 1))
            for j in range(terms)
        )

    # Machin's identity and the alternating-series bounds for arctan.
    machin_upper = 16*atan_partial_sum(5, 5) - 4*atan_partial_sum(239, 2)
    upper = Fraction(355, 113)
    require(machin_upper < upper, "rational upper bound for pi")
    return upper


def read_turn_boxes():
    data = Path(__file__).with_name(CERTIFICATE).read_bytes()
    require(sha256(data).hexdigest() == CERTIFICATE_SHA256, "arithmetic certificate digest")
    boxes = {}
    for row in json.loads(data)["certificate"]:
        ordinal = row["ordinal_n"]
        family = "top" if ordinal in TOP_ORDINALS else "gauge"
        require(row["family"] == family, f"flow family for {ordinal}")
        require(row["endpoint_counts"] == [ordinal - 1, ordinal], f"zero count for {ordinal}")
        require(row["stable_first_clock"] is True, f"clock stability for {ordinal}")
        lower, upper = row["d_scaled_1e18"]
        require(upper - lower == 1 and lower*upper > 0, f"difference-clock box for {ordinal}")
        require(ordinal not in boxes, f"duplicate ordinal {ordinal}")
        boxes[ordinal] = (Fraction(lower, TURN_SCALE), Fraction(upper, TURN_SCALE))
    require(set(boxes) == set(GAUGE_ORDINALS + TOP_ORDINALS), "expected four zero ordinals")
    return boxes


def curvature_caps(turn_boxes, ordinals, degree, radians_per_turn_upper):
    actual = [turn_boxes[ordinal] for ordinal in ordinals]
    reflected = [(-upper, -lower) for lower, upper in actual]
    nodes = actual + reflected
    ordered = sorted(nodes)
    require(all(left[1] < right[0] for left, right in zip(ordered, ordered[1:])),
            "pairwise distinct signed and reflected nodes")
    order = 2*len(nodes)
    prefactor = Fraction(2*degree**order, factorial(order))
    for i, (lower, upper) in enumerate(actual):
        distance_product = prod(
            (radians_per_turn_upper * max(abs(lower - other_upper), abs(upper - other_lower)))**2
            for j, (other_lower, other_upper) in enumerate(nodes)
            if i != j
        )
        yield ordinals[i], prefactor*distance_product


def round_up(value):
    with localcontext() as context:
        context.prec = 11
        context.rounding = ROUND_CEILING
        return Decimal(value.numerator) / Decimal(value.denominator)


def main():
    boxes = read_turn_boxes()
    radians_per_turn_upper = 2*pi_upper()
    all_ordinals = GAUGE_ORDINALS + TOP_ORDINALS
    top_magnitudes = sorted(sorted(abs(edge) for edge in boxes[n]) for n in TOP_ORDINALS)
    (lower_a, upper_a), (lower_b, upper_b) = top_magnitudes
    require(upper_a < lower_b, "distinct absolute angles for the top pair")
    print("top separation bounds in units of 1e-18 turns:",
          (lower_b - upper_a)*TURN_SCALE, (upper_b - lower_a)*TURN_SCALE)
    for ordinals, degree in ((TOP_ORDINALS, 4), (TOP_ORDINALS, 6), (all_ordinals, 8)):
        for ordinal, cap in curvature_caps(boxes, ordinals, degree, radians_per_turn_upper):
            print(f"curvature r={len(ordinals)} K={degree} n={ordinal}: < {round_up(cap)}")
    largest_angle = radians_per_turn_upper*max(abs(edge) for box in boxes.values() for edge in box)
    for degree in (2, 4, 6, 8):
        print(f"second moment K={degree}: < {round_up((degree*largest_angle)**2/6)}")


if __name__ == "__main__":
    main()
