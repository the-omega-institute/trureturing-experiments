"""Count distinct closed points above the complex transport boundary."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpz_poly


HERE = Path(__file__).resolve().parent
RECONSTRUCTION = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
PROJECTIONS = run_path(str(HERE / "waist-four-four-global-finiteness.py"))
GENUS = run_path(str(HERE / "waist-four-four-component-genus.py"))
HEIGHT = run_path(str(HERE / "waist-four-four-component-height.py"))
T = fmpz_poly([0, 1])
QUADRATIC = T*T+1


def specialization(table):
    real = []
    imaginary = []
    for row in table:
        real.append(sum((-1)**(power//2)*value for power, value in enumerate(row) if not power % 2))
        imaginary.append(sum((-1)**(power//2)*value for power, value in enumerate(row) if power % 2))
    return fmpz_poly(real), fmpz_poly(imaginary)


def verify_fibre(table):
    real, imaginary = specialization(table)
    assert max(real.degree(), imaginary.degree()) == 48
    common = real.gcd(imaginary)
    assert not common % QUADRATIC**2
    norm = real*real+imaginary*imaginary
    content, factors = norm.factor()
    product = fmpz_poly([content])
    lower_bound = 0
    patterns = []
    for factor, multiplicity in factors:
        product *= factor**multiplicity
        degree = factor.degree()
        # t-i and t+i both lie over the same rational quadratic. Each other
        # rational irreducible has at least one factor in R(t,i) over Q(i).
        lower_bound += 2 if factor == QUADRATIC else 1
        patterns.append((degree, multiplicity))
    assert product == norm
    assert lower_bound >= 10
    return lower_bound, sorted(patterns)


def main():
    checked = 0
    minimum = 48
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        systems = PROJECTIONS["phase_systems"](RECONSTRUCTION, order, mounting)
        for ring, reset, signs, index, phase, exceptional in systems:
            projection, _ = PROJECTIONS["main_projection"](reset, phase, 1, ring, GENUS, exceptional)
            table = HEIGHT["coefficients"](GENUS["integer_primitive"](projection))
            bound, pattern = verify_fibre(table)
            print(order, mounting, signs, index, bound, pattern, flush=True)
            minimum = min(minimum, bound)
            checked += 1
    assert checked == 32
    print("Number of projection fibres", checked, "minimum closed-point bound", minimum, flush=True)


if __name__ == "__main__":
    main()
