"""Exact symplectic and covariance checks for opposite shears."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
DIGEST = "bb27accd5357799b85009bcf69bfe1b1c5ca148fe5e0998ce06766e6b3b9219d"


def determinant(matrix):
    (a, b), (c, d) = matrix
    return a * d - b * c


def sigma(left, right):
    return determinant((left, right))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def main(arguments):
    if len(arguments) > 1:
        raise SystemExit("Supply only the pinned constant-slot stress README.")
    source = Path(arguments[0]) if arguments else HERE / "pinned" / "stress.md"
    if sha256(source.read_bytes()).hexdigest() != DIGEST:
        raise SystemExit(f"{source} does not match the pinned source.")

    generator = (Q(3), Q(1))
    companion = (Q(1, 2), Q(-3, 2))
    epsilon = Q(2, 5)
    basis = ((Q(1), Q(0)), (Q(0), Q(1)))
    annihilator = (generator, tuple(3 * x for x in generator))

    def shear(sign, vector):
        weight = sign * epsilon * sigma(generator, vector)
        return tuple(x + weight * c for x, c in zip(vector, generator))

    def covariance(sign, left, right):
        return dot(shear(sign, left), shear(sign, right)) / 2

    for sign in (1, -1):
        assert sigma(shear(sign, basis[0]), shear(sign, basis[1])) == 1
        for vector in basis:
            assert shear(-sign, shear(sign, vector)) == vector
        matrix = tuple(tuple(covariance(sign, left, right) for right in basis)
                       for left in basis)
        assert determinant(matrix) == Q(1, 4)
        assert matrix[0][0] > 0

    for left in basis + annihilator:
        for right in basis + annihilator:
            difference = covariance(1, left, right) - covariance(-1, left, right)
            expected = 2 * epsilon * (
                sigma(generator, left) * sigma(companion, right)
                + sigma(companion, left) * sigma(generator, right)
            )
            assert difference == expected
    assert all(covariance(1, a, b) == covariance(-1, a, b)
               for a in annihilator for b in annihilator)
    distinct = covariance(1, basis[0], basis[0]) - covariance(-1, basis[0], basis[0])
    assert distinct == -Q(12, 5)
    print(f"pure determinant=1/4, distinguished covariance entry={distinct}")
    print("pinned source, symplectic inverse, and derivative-sector restriction passed")


if __name__ == "__main__":
    main(sys.argv[1:])
