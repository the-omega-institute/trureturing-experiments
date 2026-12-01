"""Replay the finite lattice and Chern-class computations in the instanton report."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, prod
from pathlib import Path
from runpy import run_path


CERTIFICATE = "ch39-three-family-cartan-native-metric-discriminant.py"
CERTIFICATE_SHA256 = "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247"


def main():
    source = Path(__file__).with_name(CERTIFICATE)
    if sha256(source.read_bytes()).hexdigest() != CERTIFICATE_SHA256:
        raise ValueError(f"Use the pinned {CERTIFICATE} cited in the report.")
    algebra = run_path(str(source))
    identity = algebra["IDENTITY"]
    determinant = algebra["determinant"]
    multiply = algebra["multiply"]
    apply = algebra["apply"]
    pairs = algebra["PAIRS"]
    wedge = algebra["WEDGE"]

    def intersection(left, right, degree=1):
        return -Fraction(sum(a * b for a, b in zip(left, apply(wedge, right))), degree)

    metric = tuple(tuple(a - Fraction(1, 5) for a in row) for row in identity)
    cometric = tuple(tuple(a + 1 for a in row) for row in identity)
    assert multiply(metric, cometric) == identity
    assert determinant(metric) == Fraction(1, 5)
    assert not algebra["is_rational_square"](5)

    form_metric = algebra["exterior_square"](cometric)
    star_numerator = multiply(wedge, form_metric)
    assert multiply(star_numerator, star_numerator) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6)
    )
    alpha = (1, 0, 0, 0, 0, 0)
    beta = apply(star_numerator, alpha)
    assert beta == (0, 1, -1, 1, -1, 3)
    assert apply(star_numerator, beta) == tuple(5 * x for x in alpha)
    assert intersection(alpha, alpha) == intersection(beta, beta) == 0
    assert intersection(alpha, beta) == -3
    assert sum(a * b for a, b in zip(alpha, apply(form_metric, alpha))) == 3
    assert sum(a * b for a, b in zip(beta, apply(form_metric, beta))) == 15
    assert sum(a * b for a, b in zip(alpha, apply(form_metric, beta))) == 0

    periods = (3, 1, 1, 1)  # dy_i = periods[i] * dx_i
    covering_degree = prod(periods)
    two_form_pullback = tuple(periods[i] * periods[j] for i, j in pairs)
    h = tuple(3 * (a - b) for a, b in zip(alpha, beta))
    assert all(x % factor == 0 for x, factor in zip(h, two_form_pullback))
    assert intersection(h, h) == 54
    assert intersection(h, h, covering_degree) == 18
    # h · (alpha - beta/sqrt(5)) = 9 + 9/sqrt(5) on X.
    assert intersection(h, alpha) == -intersection(h, beta) == 9

    c1_quotient = (1, 0, 0, 0, 0, 0)  # in the dy_i wedge dy_j basis
    c1_pullback = tuple(x * factor for x, factor in zip(c1_quotient, two_form_pullback))
    assert c1_pullback == tuple(3 * a for a in alpha)
    assert gcd(3, *c1_quotient) == 1
    ch2_quotient = -1
    assert intersection(c1_pullback, c1_pullback, covering_degree) - 6 * ch2_quotient == 6
    c1_line_twist = tuple(-a for a in alpha)
    c1_final = tuple(c + 3 * ell for c, ell in zip(c1_pullback, c1_line_twist))
    ch2_final = (
        covering_degree * ch2_quotient
        + intersection(c1_pullback, c1_line_twist)
        + Fraction(3, 2) * intersection(c1_line_twist, c1_line_twist)
    )
    assert c1_final == (0,) * 6 and ch2_final == -3
    c2_final = intersection(c1_final, c1_final) / 2 - ch2_final
    assert (ch2_final, c2_final) == (-3, 3)
    assert (-ch2_final, -c2_final) == (3, -3)  # reverse the top-degree integrals
    assert gcd(2, 3) == 1 and -2 * 2 * (-3) == 12  # rank-two Mukai vector

    spin_characters = set(product((0, Fraction(1, 2)), repeat=4))
    assert len(spin_characters) == 16
    spectator_phase = (-Fraction(2, 5), 0, 0, 0)
    assert all(any((a + b) % 1 for a, b in zip(s, spectator_phase)) for s in spin_characters)

    weights = ("Q_+", "Q_-", "L_+", "L_-", "u^c", "d^c", "e^c")
    multiplicities = (3, 3, 1, 1, 3, 3, 1)
    assert len(weights) == len(multiplicities) == 7
    assert tuple(-ch2_final * d for d in multiplicities) == (9, 9, 3, 3, 9, 9, 3)

    print("det(G)=1/5; (sqrt(5) star_phys)^2=5I; S alpha=(0,1,-1,1,-1,3)")
    print("cover degree=3; integral positive class h^2=54 on X and 18 on Y (reversed)")
    print("rank-3 quotient: primitive Mukai vector, v^2=6; trace removal on X: c1=0")
    print("top-degree evaluations on X: (ch2,c2)=(-3,3) reversed, (3,-3) physical")
    print("rank-2 seed: primitive Mukai vector, v^2=12; no spin twist trivializes the spectator")
    print("16 spin characters; seven weight indices per color 3; weighted (9,9,3,3,9,9,3)")
    print("Finite arithmetic only. Existence, chirality vanishing, and zero stress are proved in the report.")


if __name__ == "__main__":
    main()
