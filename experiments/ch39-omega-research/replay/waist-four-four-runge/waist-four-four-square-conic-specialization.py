"""Certify the full 64-cover group at an explicit square transport norm."""

from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_poly


ROOT = Path(__file__).resolve().parent
PARAMETER_DENOMINATOR = 10**12 + 1


def specialize(parameter_denominator):
    x, y = parameter_denominator + 1, parameter_denominator
    a, b = x*x - y*y, 2*x*y
    assert gcd(a, b) == 1
    assert a*a + b*b == (x*x + y*y)**2
    assert 0 < Fraction(a, b) < Fraction(5, 10**12)
    print(f"Square-norm transport {a}/{b}, square root of the norm {x*x + y*y}", flush=True)

    geometry = run_path(str(ROOT / "waist-four-four-equal-first-elimination.py"))
    models = run_path(str(ROOT / "waist-four-four-global-finiteness.py"))
    rows = []
    boundary_roots = set()
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for _, reset, signs, branch, phase, _ in models["phase_systems"](geometry, order, mounting):
            for inverse, transport in enumerate((fmpq(a, b), fmpq(-b, a))):
                left = reset.subs({2: transport})
                right = phase.subs({2: transport})
                assert left.degrees()[1] == reset.degrees()[1]
                assert right.degrees()[1] == phase.degrees()[1]
                coefficients = {}
                for (first, opposite, parameter), coefficient in left.resultant(right, "s").to_dict().items():
                    assert opposite == parameter == 0
                    coefficients[first] = coefficient
                polynomial = fmpq_poly([coefficients.get(k, 0) for k in range(max(coefficients) + 1)])
                unit, factors = polynomial.factor()
                rebuilt = fmpq_poly([unit])
                for factor, multiplicity in factors:
                    rebuilt *= factor**multiplicity
                assert rebuilt == polynomial
                for factor, _ in factors:
                    if factor.degree() == 1:
                        root = -factor[0] / factor[1]
                        assert root in (0, -1, 1), (order, mounting, signs, branch, inverse, root)
                        boundary_roots.add(Fraction(int(root.numerator), int(root.denominator)))
                (main_factor,) = (factor for factor, multiplicity in factors
                           if factor.degree() == 48 and multiplicity == 1)
                label = str(order), mounting, signs, branch, inverse
                rows.append((label, list(map(int, main_factor.numer())), None))
                print("Reconstructed", *label, flush=True)
    print("Only possible boundary roots", sorted(boundary_roots), flush=True)
    return rows


def main():
    model = run_path(str(ROOT / "waist-four-four-specialized-product.py"))
    witnesses = model["certify"](specialize(PARAMETER_DENOMINATOR))
    print(f"Full S48^64 verified using {len(witnesses)} distinct primes through {max(witnesses)}.", flush=True)


if __name__ == "__main__":
    main()
