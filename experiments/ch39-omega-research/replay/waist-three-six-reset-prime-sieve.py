"""Exact inert-prime budgets for the two fixed long-first targets."""

from fractions import Fraction
from math import lcm, prod
from pathlib import Path
from runpy import run_path


def main():
    folder = Path(__file__).resolve().parent
    geometry = run_path(str(folder / "waist-three-six-all-clock-sectors.py"))["target_geometry"]
    reset_numerator = 2**2 * 3**4 * 7**3 * 11 * 17**2 * 227
    reset_denominator = 5**2 * 13 * 29**2 * 41 * 97**2
    frame_denominators = {
        4: 5**2 * 13 * 17**4 * 41,
        6: 5**2 * 13**2 * 17**4 * 41 * 197**2,
    }
    for target in (4, 6):
        _, path, cosines, incoming, tangent, normal, _ = geometry(target)
        frame = (path[0], path[-1], incoming, tangent, normal)
        assert lcm(*(value.denominator for v in frame for value in v)) == frame_denominators[target]
        assert prod(cosines) == Fraction(reset_numerator, reset_denominator)
    new_slice = Fraction(6455265006878513758372520491, 125000000000000000000000000000)
    assert new_slice.denominator % 23
    assert (new_slice.numerator-new_slice.denominator) % 23 == 0
    print("Verified both frame denominators, the exact shared reset and the extra slice modulo 23.")


if __name__ == "__main__":
    main()
