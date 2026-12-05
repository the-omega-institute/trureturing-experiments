"""Certify the one-frame diameter bound for the copy experiment in §39.11."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def positive_cell_classes():
    blueprint = run_path(str(Path(__file__).with_name("blueprint-eight-state-recovery.py")))
    total_area = Fraction(0)
    classes = Counter()
    for gate in range(64):
        columns = blueprint["frame"](blueprint["ROOT"], gate)
        a, b, c = columns
        determinant = blueprint["dot"](a, blueprint["cross"](b, c))
        area = Fraction(abs(determinant), prod(sum(column) for column in columns))
        total_area += area
        if all(min(column) > 0 for column in columns):
            # Largest likelihood-ratio range for two normalized child vertices.
            ratio = max(Fraction(a[i] * b[j], a[j] * b[i])
                        for a, b in product(columns, repeat=2)
                        for i, j in product(range(3), repeat=2))
            classes[ratio, area] += 1
    assert total_area == 1
    return classes


def real(rational):
    return arb(rational.numerator) / rational.denominator


def main():
    ctx.prec = 128
    classes = positive_cell_classes()
    assert sum(classes.values()) == 25
    coefficient = arb(0)
    print("cross-ratio   relative area   number of gates")
    for (ratio, area), count in sorted(classes.items()):
        print(f"{str(ratio):>11}   {str(area):>13}   {count:>15}")
        root = real(ratio).sqrt()
        log_contraction = ((root + 1) / (root - 1)).log()
        # Stationary mass is at least 27/(4π²) times the relative plane area.
        coefficient += 2 * count * 27 * real(area) * log_contraction / (4 * arb.pi()**2)
    assert arb(57346) / 100000 < coefficient < arb(57347) / 100000
    print("Lower-bound coefficient:", coefficient)
    print("Upper-bound coefficient from the perimeter estimate:", 2 * arb(27).log())


if __name__ == "__main__":
    main()
