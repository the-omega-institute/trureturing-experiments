"""Verify a common quadratic-character obstruction for square transport norms."""

from fractions import Fraction
from itertools import chain, product
from pathlib import Path
from runpy import run_path

from sympy import isprime
from sympy.polys.domains import QQ_I


HERE = Path(__file__).resolve().parent
PRIME = 1961413
GAUSSIAN_ROOT = 618714


def residue(value, root):
    real = int(value.x.numerator) * pow(int(value.x.denominator), -1, PRIME)
    imaginary = int(value.y.numerator) * pow(int(value.y.denominator), -1, PRIME)
    return (real + imaginary * root) % PRIME


def main():
    assert isprime(PRIME) and PRIME % 4 == 1
    assert (GAUSSIAN_ROOT**2 + 1) % PRIME == 0
    shared = run_path(str(HERE / "waist-four-four-double-diagonal.py"))
    model = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
    projections = run_path(str(HERE / "waist-four-four-global-finiteness.py"))
    witnesses = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        systems = projections["phase_systems"](model, order, mounting)
        first = next(systems)
        boundary, jets = shared["reset_boundary"](first[1].to_dict(), order, mounting)
        for _, _, signs, index, phase, _ in chain((first,), systems):
            _, allowed = shared["transport_modulus"](phase, boundary, jets)
            for (axis, sign), (_, _, kappa) in sorted(allowed.items()):
                unit = QQ_I(0, 2) * kappa
                values = tuple(residue(unit, root) for root in (GAUSSIAN_ROOT, -GAUSSIAN_ROOT))
                if all(pow(value, (PRIME - 1) // 2, PRIME) == PRIME - 1 for value in values):
                    print(order, mounting, signs, index, (axis, sign), values, flush=True)
                    witnesses += 1
                    break
            else:
                raise AssertionError((order, mounting, signs, index))
    assert witnesses == 32
    print("One common split prime bars a label in all 32 components at both embeddings.")


if __name__ == "__main__":
    main()
