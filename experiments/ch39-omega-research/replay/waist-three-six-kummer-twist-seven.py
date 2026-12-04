"""Classify the local Kummer squareclass pairs at seven on the four outer factors."""

from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "waist-three-six-projective-fibre-bound.py"))
COVER = run_path(str(HERE / "waist-three-six-cover-hensel.py"))
X, Y = COVER["X"], COVER["Y"]
PRIME = 7
DIGITS = range(PRIME)
REPRESENTATIVES = (1, 3, 7, 21)


def exclusion_depth(polynomial):
    charts = product((False, True), repeat=2)
    active = [(COVER["reflected"](polynomial, *chart), chart) for chart in charts]
    for depth in range(3):
        retained = []
        for current, chart in active:
            ranges = [(0,) if flip and not depth else DIGITS for flip in chart]
            for x, y, dx, dy in COVER["roots"](current, PRIME, *ranges):
                assert not dx and not dy
                retained.append((current, (x, y)))
        if not retained:
            return depth
        active = [(COVER["primitive"](current.compose(PRIME*X+x, PRIME*Y+y)), (False, False))
                  for current, (x, y) in retained]
    raise AssertionError("A singular residue ball remains after the third reduction")


def main():
    soluble, excluded = 0, 0
    for target, middle, rows in SOURCE["select_components"]():
        expected = 2 if (target, middle) in {(4, -1), (6, 1)} else 1
        for first, second in product(REPRESENTATIVES, repeat=2):
            model = COVER["primitive"](COVER["model"](rows, -first, -second))
            if first % PRIME == 0 and second % PRIME == 0:
                depth = exclusion_depth(model)
                assert depth == expected
                excluded += 1
                print(target, middle, first, second, "excluded after rescalings", depth, flush=True)
            else:
                witness = COVER["local_certificate"](model, PRIME, 3)
                assert witness, (target, middle, first, second)
                soluble += 1
                print(target, middle, first, second, "smooth local point", witness, flush=True)
    assert (soluble, excluded) == (48, 16)


if __name__ == "__main__":
    main()
