"""Sieve all 4+4 phase representatives at bounded transport height."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path
from sys import argv


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    geometry = run_path(str(here / "waist-four-four-equal-first-elimination.py"))
    genus = run_path(str(here / "waist-four-four-component-genus.py"))
    finiteness = run_path(str(here / "waist-four-four-global-finiteness.py"))
    height_check = run_path(str(here / "waist-four-four-component-height.py"))
    bound = int(argv[1]) if len(argv) > 1 else 2048
    expected = {(Q(3, 14), -1): 2972, (Q(3, 14), 1): 3887,
                (Q(1, 3), -1): 4153, (Q(1, 3), 1): 4050}
    for order, mounting in product((Q(3, 14), Q(1, 3)), (-1, 1)):
        number_of_fibres = 0
        for ring, reset, signs, index, phase, excluded in finiteness["phase_systems"](geometry, order, mounting):
            projection, _ = finiteness["main_projection"](reset, phase, 1, ring, genus, excluded)
            table = height_check["coefficients"](genus["integer_primitive"](projection))
            total, surviving, candidates = height_check["scan"](
                bound, table, allow_reciprocal=True, excluded_transports=excluded, verbose=False)
            if bound == 2048:
                assert total == 5102343 and not candidates
            number_of_fibres += surviving
            print(order, mounting, signs, index, total, surviving, candidates, flush=True)
        if bound == 2048:
            assert number_of_fibres == expected[order, mounting]
