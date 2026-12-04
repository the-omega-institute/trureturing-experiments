"""Verify a transverse third-sine numerator divisor on each selected curve."""

from math import gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import fmpz, nmod_poly


ROOT = Path(__file__).resolve().parent
MIXED = run_path(str(ROOT / "waist-three-six-mixed-letter-ramification.py"))
MODEL = run_path(str(ROOT / "waist-three-six-outer-projection.py"))
WITNESSES = {
    (4, -1): (19, 7, 16, 7),
    (4, 1): (19, 2, 15, 12),
    (6, -1): (31, 6, 18, 22),
    (6, 1): (23, 12, 4, 9),
}


def third_sine_numerator(index):
    ring, _, _, (sine, _) = MODEL["equations"](index)
    _, _, c = ring.gens()
    divisor = 1+c*c
    assert sine % divisor == 0
    terms = (sine//divisor).to_dict()
    assert all(exponents[2] == 0 for exponents in terms)
    denominator = lcm(*(int(coeff.denominator) for coeff in terms.values()))
    integral = {key: int(value*denominator) for key, value in terms.items()}
    content = gcd(*integral.values())
    rows = [[0]*3 for _ in range(3)]
    for (a, b, _), coefficient in integral.items():
        rows[b][a] = coefficient//content
    return rows


def partials(rows, a, b, prime):
    outer = [nmod_poly(row, prime) for row in rows]
    fibre = nmod_poly([row(a) for row in outer], prime)
    assert fibre(b) == 0
    derivative = nmod_poly([row.derivative()(a) for row in outer], prime)
    return int(derivative(b)), int(fibre.derivative()(b))


def verify():
    for index, middle, rows in MIXED["COMPONENTS"]["select_components"]():
        prime, a, b, expected = WITNESSES[index,middle]
        assert fmpz(prime).is_prime() and prime % 4 == 3
        assert a not in (0,1,prime-1) and b not in (0,1,prime-1)
        assert all(MIXED["value"](graph,a,b) % prime for graph in MIXED["GRAPHS"])
        fa, fb = partials(rows,a,b,prime)
        ka, kb = partials(third_sine_numerator(index),a,b,prime)
        determinant = (fa*kb-fb*ka) % prime
        assert determinant == expected
        print(f"Target {index}, middle {middle:+d}: transverse third-sine numerator "
              f"at ({a}, {b}) mod {prime}, determinant {determinant}.", flush=True)


if __name__ == "__main__":
    verify()
