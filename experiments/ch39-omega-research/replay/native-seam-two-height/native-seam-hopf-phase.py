"""Certify that coincident actual Hopf circles have one overlap type."""

from collections import defaultdict
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path


spatial = run_path(str(Path(__file__).with_name("native-seam-spatial-phase.py")))
acute_chords, sample = spatial["acute_chords"], spatial["sample"]
multiply = spatial["orbit"]["multiply"]
I = (0, 1, 0, 0)


def conjugate(q):
    return (q[0], *(-value for value in q[1:]))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def circle_plane(left, right):
    start, end = sample(left), sample(right)
    normal = multiply(end, conjugate(start))[1:]
    hopf = multiply(multiply(start, I), conjugate(start))[1:]
    assert any(normal[i] * hopf[j] != normal[j] * hopf[i]
               for i, j in combinations(range(3), 2))
    coefficients = (*(dot(start, start) * value for value in normal), dot(normal, hopf))
    divisor = gcd(*coefficients)
    if next(value for value in coefficients if value) < 0:
        divisor = -divisor
    return tuple(value // divisor for value in coefficients)


def certify():
    classes = defaultdict(set)
    for chord, overlap in acute_chords().items():
        classes[circle_plane(*chord)].add(overlap)
    assert len(classes) == 480 and all(len(types) == 1 for types in classes.values())
    print("All 2304 arcs have nonconstant sampled Hopf projection.")
    print("Each of the 480 sampled circle classes carries one actual overlap type.")


if __name__ == "__main__":
    certify()
