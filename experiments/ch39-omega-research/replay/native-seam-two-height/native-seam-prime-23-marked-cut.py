"""Verify the same marked projective cut detects the local bit on either phase."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

from sympy import Poly, QQ, Rational


ROOT = Path(__file__).resolve().parent
PRIME = 23


def lifted_root(polynomial, root):
    modulus = PRIME**2
    result, = (candidate for candidate in range(root, modulus, PRIME)
               if polynomial.eval(candidate) % modulus == 0)
    return result


def squared_overlap(cosine):
    return (5+cosine)**2/(26+10*cosine)


if __name__ == "__main__":
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    t = native["T"]
    polynomial_a, polynomial_b = (Poly.from_list(row, t, domain=QQ) for row in registry["PHASES"])
    a = (t**2-t+1)/2
    assert registry["reduce_rational"](polynomial_a.as_expr().subs(t, a), polynomial_b).is_zero
    assert polynomial_a.eval(Rational(47, 125)) < 0 < polynomial_a.eval(Rational(377, 1000))

    root_a = lifted_root(polynomial_a, 2)
    root_b = lifted_root(polynomial_b, 15)
    assert (root_a, root_b) == (301, 521)
    modulus = PRIME**2
    assert (root_b*root_b-root_b+1)*pow(2, -1, modulus) % modulus == root_a
    assert (26+10*root_a) % modulus == 391 == 17*PRIME
    assert (26+10*(pow(2, -1, modulus)-root_a)) % modulus == 195
    assert 195 % PRIME != 0

    # The only roots of the norm as a function of the marked cut are 4 and 20.
    allowed = [n for n in range(PRIME) if (1+2*n*(1-n)) % PRIME == 0]
    assert allowed == [4, 20]
    assert all(p*pow(q, -1, PRIME) % PRIME not in allowed
               for q in range(2, 6) for p in range(1, q))
    assert pow(6, -1, PRIME) in allowed

    low_a, high_b = F(47, 125), F(31, 250)
    ka, kb = squared_overlap(low_a), squared_overlap(high_b)
    # For x >= 1, log(x) >= (x-1)/x.
    assert (ka-kb)/(2*ka) > F(37, 10_000)
    print("Both phases: the marked cut 1/6 has prime-23 parity 1 on A and 0 on B.")
    print("Denominator 6 is minimal and the conditional normalized log-overlap gap exceeds .0037.")
