"""Replay the exceptional cosine placement for the fixed six-edge targets."""

from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path


def reduce_vector(vector):
    return tuple(value.numerator * pow(value.denominator, -1, 2) % 2 for value in vector)


def main():
    replay = Path(__file__).with_name("waist-three-six-all-clock-sectors.py")
    geometry = run_path(str(replay))["target_geometry"]
    e1, e2, e3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    for target in (4, 6):
        _, path, cosines, incoming, _, _, _ = geometry(target)
        assert tuple(map(reduce_vector, (path[0], path[-1], incoming))) == (e1, e2, e3)
        reset = prod(cosines)
        assert reset == Fraction(80196518556, 105440311925)
        assert reset.numerator % 8 == 4 and reset.denominator % 2 == 1
    allowed = []
    for even_cosine in range(1, 7):
        vertex, tangent, normal = e1, e2, e3
        for edge in range(1, 7):
            if edge == even_cosine:
                vertex, tangent = tangent, vertex
            if edge < 6:
                tangent, normal = normal, tangent
        if vertex == e2:
            allowed.append(even_cosine)
    assert allowed == [1, 3, 5]
    print("Verified both targets and exceptional edge positions 1, 3, and 5.")


if __name__ == "__main__":
    main()
