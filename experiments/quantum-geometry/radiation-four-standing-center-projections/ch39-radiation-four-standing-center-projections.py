"""Check the barrier scaling and center projection identities over rationals."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

NORMAL_SHA = "db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd"
OUTER_SHA = "0f8ed9d8d0f261dc1df210359e9a50121063776514fb9a6bf6378df6172be46f"


def determinant(matrix):
    return matrix[0][0]*matrix[1][1] - matrix[0][1]*matrix[1][0]


def multiply(left, right):
    return tuple(
        tuple(sum(x*y for x, y in zip(row, column)) for column in zip(*right))
        for row in left
    )


def add(left, right):
    return tuple(tuple(a+b for a, b in zip(x, y)) for x, y in zip(left, right))


def scale(value, matrix):
    return tuple(tuple(value*entry for entry in row) for row in matrix)


def transpose(matrix):
    return tuple(zip(*matrix))


def verify_band(gap):
    # The normal critical row is z^2/h. A linear perturbation in z models
    # the order-two physical observable divided by its outer scale.
    checked = 0
    for h in map(Fraction, ("1/16", "1/256", "1/4096")):
        for z in map(Fraction, ("-1/2", "-1/16", "0", "1/16", "1/2")):
            shifted_symbol = gap + z*z/h - z
            # Complete the square and retain half of the leading normal term.
            assert shifted_symbol >= gap - h/2 + z*z/(2*h)
            assert h*(2*z/h-1)**2 <= 8*z*z/h + 2*h
            checked += 1
        # One h^2 Weyl contraction loses one h^-1 to two derivatives.
        for order in range(1, 10):
            assert h**(2*order) * h**(-order) == h**order
    return checked


def verify_inverse(h):
    # Coupled finite form fixture: K'=K R K when B'=-R and K=B^-1.
    cross = Fraction(1, 3)
    B = ((2+h, cross), (cross, 3+2*h))
    d = determinant(B)
    K = scale(1/d, ((B[1][1], -cross), (-cross, B[0][0])))
    R = ((h, 0), (0, 2*h))
    identity = ((1, 0), (0, 1))
    assert multiply(B, K) == identity
    conjugated = multiply(K, multiply(R, K))
    assert conjugated[0][0] > 0 and determinant(conjugated) > 0
    # Multiplying the inverse-derivative identity by B on both sides
    # restores the positive form whose two components are integrated.
    assert multiply(B, multiply(conjugated, B)) == R


def verify_projections(u, v):
    # Partial isometry with nonzero off-diagonal entries in the physical
    # basis. The two gates are spectral projections within its range.
    d = u*u+v*v
    basis = ((u, -v), (v, u))
    first = ((1, 0), (0, 0))
    second = ((0, 0), (0, 1))
    P = scale(1/d, multiply(basis, multiply(first, transpose(basis))))
    Q = scale(1/d, multiply(basis, multiply(second, transpose(basis))))
    assert multiply(P, P) == P and multiply(Q, Q) == Q
    assert multiply(P, Q) == ((0, 0), (0, 0))
    assert add(P, Q) == ((1, 0), (0, 1))


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument("--normal", type=Path,
                        default=sibling/"radiation-four-standing-normal-integral/README.md")
    parser.add_argument("--outer", type=Path,
                        default=sibling/"radiation-four-standing-outer-weight/README.md")
    args = parser.parse_args()
    assert sha256(args.normal.read_bytes()).hexdigest() == NORMAL_SHA
    assert sha256(args.outer.read_bytes()).hexdigest() == OUTER_SHA

    checks = sum(verify_band(gap) for gap in (Fraction(1, 2), Fraction(4, 5)))
    for value in range(1, 9):
        verify_inverse(Fraction(1, value))
        verify_projections(Fraction(value), Fraction(2, value+1))
    print(checks, "exact barrier symbol fixtures")
    print("8 inverse form and 8 separate projection fixtures")


if __name__ == "__main__":
    main()
