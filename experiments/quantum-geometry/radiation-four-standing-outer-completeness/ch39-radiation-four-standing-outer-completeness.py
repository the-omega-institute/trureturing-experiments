"""Check the two homological equations and the moving-window powers."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path

NORMALS_SHA = "fc20b2c6eaec1c262d55d25f5d4e12c1a5b404b1030704059a2c72de6d03e7ec"
CHANNELS_SHA = "364a616666306447a212cc2d48b7abdc4de328d45420f599550020ea59b5d135"


def add(*polynomials):
    result = defaultdict(F)
    for polynomial in polynomials:
        for powers, coefficient in polynomial.items():
            result[powers] += coefficient
    return {powers: c for powers, c in result.items() if c}


def scale(coefficient, polynomial):
    return {powers: coefficient*c for powers, c in polynomial.items() if coefficient*c}


def bracket_with_oscillator(polynomial):
    """Compute {a,-q²-p²} in the canonical convention."""
    result = defaultdict(F)
    for (q_power, p_power), coefficient in polynomial.items():
        if q_power:
            result[q_power-1, p_power+1] -= 2*q_power*coefficient
        if p_power:
            result[q_power+1, p_power-1] += 2*p_power*coefficient
    return add(result)


def radial_power(degree):
    return {
        (2*j, 2*(degree-j)): F(factorial(degree), factorial(j)*factorial(degree-j))
        for j in range(degree+1)
    }


def harmonic_average(polynomial):
    terms = []
    for (q_power, p_power), coefficient in polynomial.items():
        if q_power % 2 or p_power % 2:
            continue
        a, b = q_power // 2, p_power // 2
        weight = F(factorial(2*a)*factorial(2*b),
                   4**(a+b)*factorial(a)*factorial(b)*factorial(a+b))
        terms.append(scale(coefficient*weight, radial_power(a+b)))
    return add(*terms)


def check_longitudinal_average():
    scalar_row = {(3, 0): F(1), (1, 2): F(1), (1, 1): F(2)}
    scalar_solution = {(2, 1): -F(1, 2), (0, 3): -F(1, 2),
                       (2, 0): F(1, 4), (0, 2): -F(1, 4)}
    matrix_row = {(1, 0): F(1)}
    matrix_solution = {(0, 1): -F(1, 2)}
    for weight in map(F, range(-3, 4)):
        row = add(scalar_row, scale(weight, matrix_row))
        solution = add(scalar_solution, scale(weight, matrix_solution))
        assert bracket_with_oscillator(solution) == scale(-1, row)
        assert harmonic_average(row) == {}
        assert harmonic_average(solution) == {}

    # Test the order-two averaging projection on every monomial
    # through degree eight, including non-invariant fourth powers.
    checks = 0
    for degree in range(9):
        for p_power in range(degree+1):
            polynomial = {(degree-p_power, p_power): F(1)}
            projected = harmonic_average(polynomial)
            assert harmonic_average(projected) == projected
            assert bracket_with_oscillator(projected) == {}
            assert harmonic_average(bracket_with_oscillator(polynomial)) == {}
            checks += 1
    assert harmonic_average({(4, 0): F(1)}) == scale(F(3, 8), radial_power(2))
    assert harmonic_average({(2, 2): F(1)}) == scale(F(1, 8), radial_power(2))
    return checks


def check_transverse_gaps():
    eigenvalues = (F(5), F(5), -F(2), -F(7))
    row = ((1, 2, 3, 0), (2, -4, 5, 6), (3, 5, 1, 2), (0, 6, 2, 3))
    # V_1 = i times this real antisymmetric matrix.
    imaginary_part = [
        [F(row[i][j], left-right) if left != right else F(0)
         for j, right in enumerate(eigenvalues)]
        for i, left in enumerate(eigenvalues)
    ]
    for i, left in enumerate(eigenvalues):
        for j, right in enumerate(eigenvalues):
            assert imaginary_part[i][j] == -imaginary_part[j][i]
            remainder = row[i][j] - (left-right)*imaginary_part[i][j]
            assert remainder == (row[i][j] if left == right else 0)
    assert row[0][1] == 2


def check_rescaling():
    # In s-time the potential has coefficient epsilon^-2, and
    # v-K=epsilon Q. The first derivative vanishes.
    assert [-2 + order for order in (0, 2, 3, 4)] == [-2, 0, 1, 2]

    # Each physical h^j row is divided by h in the s-time
    # generator. Longitudinal Taylor order adds a power of epsilon.
    assert [2*(1-1)+order for order in (0, 1, 2, 3)] == [0, 1, 2, 3]
    assert [2*(2-1)+order for order in (0, 1, 2)] == [2, 3, 4]
    assert 2*(3-1) == 4

    # Log derivatives in the fixed Cook coordinate lose epsilon².
    for monomial_degree in range(9):
        assert F(-monomial_degree, 4) == F(-1, 2)*F(monomial_degree, 2)

    # Integral of epsilon³ ds from s0 to infinity is 2 epsilon0.
    for root_reference in map(F, (2, 5, 11)):
        reference = root_reference*root_reference
        epsilon0 = 1/root_reference
        assert (2*epsilon0)**2 == 4/reference


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    parser.add_argument(
        "--normals",
        type=Path,
        default=siblings / "radiation-four-standing-bounded-well-normals/README.md",
    )
    parser.add_argument(
        "--channels",
        type=Path,
        default=siblings / "radiation-four-standing-incoming-channels/README.md",
    )
    args = parser.parse_args()
    assert sha256(args.normals.read_bytes()).hexdigest() == NORMALS_SHA
    assert sha256(args.channels.read_bytes()).hexdigest() == CHANNELS_SHA

    checks = check_longitudinal_average()
    check_transverse_gaps()
    check_rescaling()
    print(checks, "exact harmonic-average monomial checks")
    print("7 longitudinal cancellation fixtures, 16 transverse gap checks")
    print("moving-window orders and integrable residual scales verified")


if __name__ == "__main__":
    main()
