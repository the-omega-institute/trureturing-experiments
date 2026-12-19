"""Derive the pruning tree using exact stationary projective jets."""
from fractions import Fraction as Q
from functools import cache
import runpy

from sources import PROJECTIVE_SOURCE

PROJECTIVE = runpy.run_path(str(PROJECTIVE_SOURCE))
DEPTH = 55
RADIUS = Q(1, 2**16)
CUTOFF = Q(1, 2**30 * (DEPTH-1)**2 * 124**(DEPTH-1))
REFLECT = str.maketrans("01", "10")


@cache
def critical(rows, degree):
    precision = degree // 2 + 1
    inlet, phase = PROJECTIVE["stationary"](rows, precision)
    loss = PROJECTIVE["propagate"](rows, inlet.resize(degree + 1))[1].values()
    return loss, phase


def separation(upper, lower):
    for degree, (a, b) in enumerate(zip(upper, lower, strict=True)):
        if a != b:
            return degree, a-b
    raise AssertionError("distinct branches should separate at the tested precision")


def common_tail(left, right):
    return next((i for i, (a, b) in enumerate(zip(reversed(left), reversed(right))) if a != b),
                min(len(left), len(right)))
