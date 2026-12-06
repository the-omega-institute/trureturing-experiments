"""Exact symbolic replay of the reversible qutrit extension."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import product

QUTRIT = range(3)
SYSTEM = range(8)


@dataclass(frozen=True)
class Laurent:
    """Terms (power of z, power of omega) in Q(omega)[z, z^-1]."""

    terms: dict[tuple[int, int], Fraction]

    @classmethod
    def reduced(cls, terms):
        result = defaultdict(Fraction)
        for (phase, root), coefficient in terms:
            root %= 3
            if root == 2:
                # omega^2 = -1 - omega.
                result[phase, 0] -= coefficient
                result[phase, 1] -= coefficient
            else:
                result[phase, root] += coefficient
        return cls({key: value for key, value in result.items() if value})

    def __add__(self, other):
        return self.reduced((*self.terms.items(), *other.terms.items()))

    def __mul__(self, other):
        return self.reduced(
            ((a + b, r + s), left * right)
            for (a, r), left in self.terms.items()
            for (b, s), right in other.terms.items()
        )

    def conjugate(self):
        return self.reduced(
            ((-phase, -root), coefficient)
            for (phase, root), coefficient in self.terms.items()
        )


def constant(value):
    return Laurent.reduced([((0, 0), Fraction(value))])


ZERO, ONE = constant(0), constant(1)
OMEGA = Laurent({(0, 1): Fraction(1)})
Z = Laurent({(1, 0): Fraction(1)})


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in QUTRIT) for i in QUTRIT)


def multiply(left, right):
    return matrix(lambda i, j: sum((left[i][k] * right[k][j] for k in QUTRIT), ZERO))


def adjoint(value):
    return matrix(lambda i, j: value[j][i].conjugate())


def trace(value):
    return sum((value[i][i] for i in QUTRIT), ZERO)


def verify():
    identity = matrix(lambda i, j: ONE if i == j else ZERO)
    half, third = constant(Fraction(1, 2)), constant(Fraction(1, 3))
    mixed = matrix(lambda i, j: third * identity[i][j])

    # These are the frozen Lean coordinates before the common factor 1/sqrt(2).
    negative_phases = (constant(-1), constant(-1) * OMEGA, constant(-1) * OMEGA * OMEGA)
    vectors = (
        [(ZERO, ONE, phase) for phase in negative_phases]
        + [(phase, ZERO, ONE) for phase in negative_phases]
        + [(ONE, phase, ZERO) for phase in negative_phases]
    )
    projectors = [
        matrix(lambda i, j: half * vector[i] * vector[j].conjugate())
        for vector in vectors
    ]
    for projector in projectors:
        assert adjoint(projector) == projector
        assert multiply(projector, projector) == projector
        assert trace(projector) == ONE
    for i, j in product(range(len(projectors)), repeat=2):
        expected = ONE if i == j else constant(Fraction(1, 4))
        assert trace(multiply(projectors[i], projectors[j])) == expected, (i, j)

    phase_shift = Z + constant(-1)
    unitaries = [
        matrix(lambda i, j: identity[i][j] + phase_shift * projector[i][j])
        for projector in projectors[:len(SYSTEM)]
    ]
    for unitary in unitaries:
        inverse = adjoint(unitary)
        assert multiply(inverse, unitary) == identity
        assert multiply(unitary, inverse) == identity

    # With Re(z) = 1 - 2 eta, this Laurent polynomial is 1 - eta.
    retention = half + constant(Fraction(1, 4)) * (Z + Z.conjugate())
    for i, j in product(SYSTEM, repeat=2):
        left, right = unitaries[i], unitaries[j]
        # Record block multiplying the system matrix unit |i><j|.
        encoded = multiply(multiply(left, mixed), adjoint(right))
        assert trace(encoded) == (ONE if i == j else retention), (i, j)
        decoded = multiply(multiply(adjoint(left), encoded), right)
        assert decoded == mixed, (i, j)
        assert trace(decoded) == ONE, (i, j)

    print(f"Verified {len(projectors)} Hesse projectors and {len(projectors) ** 2} overlaps.")
    print(f"Verified {len(SYSTEM) ** 2} reduced-channel and decoder blocks for symbolic unit phase z.")


if __name__ == "__main__":
    verify()
