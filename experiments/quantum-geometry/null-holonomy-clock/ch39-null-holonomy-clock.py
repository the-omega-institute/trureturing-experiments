"""Exact checks for spin-clock transport around a plane-wave null rotation."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


@dataclass(frozen=True)
class Gaussian:
    real: Q = Q(0)
    imag: Q = Q(0)

    def __add__(self, other):
        return Gaussian(self.real + other.real, self.imag + other.imag)

    def __sub__(self, other):
        return Gaussian(self.real - other.real, self.imag - other.imag)

    def __mul__(self, other):
        return Gaussian(
            self.real * other.real - self.imag * other.imag,
            self.real * other.imag + self.imag * other.real,
        )

    def scale(self, factor):
        return Gaussian(factor * self.real, factor * self.imag)

    def conjugate(self):
        return Gaussian(self.real, -self.imag)

    def norm_squared(self):
        return self.real**2 + self.imag**2


def hermitian(a, b, d):
    return ((Gaussian(a), b), (b.conjugate(), Gaussian(d)))


def shear(z):
    return ((Gaussian(Q(1)), z), (Gaussian(), Gaussian(Q(1))))


def multiply(left, right):
    return tuple(
        tuple(row[0] * col[0] + row[1] * col[1] for col in zip(*right))
        for row in left
    )


def adjoint(matrix):
    return tuple(tuple(value.conjugate() for value in col) for col in zip(*matrix))


def congruence(matrix, form):
    return multiply(matrix, multiply(form, adjoint(matrix)))


def determinant(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def minkowski_form(u, v, x, y):
    return hermitian(2 * v, Gaussian(x, y), u)


def minkowski_vector(form):
    return (form[1][1].real, form[0][0].real / 2, form[0][1].real, form[0][1].imag)


def quadratic_form(matrix, vector):
    column = tuple((entry,) for entry in vector)
    return multiply(adjoint(column), multiply(matrix, column))[0][0]


def check_return(form, z, loops, trial_roots=()):
    inverse = shear(z.scale(-loops))
    returned = congruence(adjoint(inverse), form)
    det = determinant(form).real
    assert form[0][0].real > 0 and det > 0
    q = form[0][0].real**2 * loops**2 * z.norm_squared() / det
    for eigenvalue in {Q(0), Q(1), Q(2), *trial_roots}:
        pencil = tuple(
            tuple(value - original.scale(eigenvalue) for value, original in zip(row, old))
            for row, old in zip(returned, form)
        )
        polynomial = eigenvalue**2 - (2 + q) * eigenvalue + 1
        assert determinant(pencil) == Gaussian(det * polynomial)
    if trial_roots:
        for eigenvalue in trial_roots:
            assert eigenvalue**2 - (2 + q) * eigenvalue + 1 == 0
    assert (returned == form) == (q == 0)
    return q, returned


def main():
    path = (Path(__file__).resolve().parent.parent / "world-operator-holonomy-markings"
            / "ch39-world-operator-holonomy-markings.py")
    earlier = run_path(str(path))
    z = Gaussian(Q(1, 7), Q(-4, 25))
    z_squared = Q(1409, 30625)
    off_diagonal = Gaussian(Q(1, 3), Q(1, 4))
    general_form = hermitian(Q(1), off_diagonal, 1 + off_diagonal.norm_squared())
    identity = hermitian(Q(1), Gaussian(), Q(1))
    optimal = hermitian(Q(1, 2), Gaussian(), Q(2))
    benchmark = Gaussian(Q(9, 10), Q(6, 5))
    roots = (Q(1, 4), Q(4))
    forms = (identity, general_form, optimal)
    for form in forms:
        assert determinant(form) == Gaussian(Q(1))
        assert form[0][0].real + form[1][1].real <= Q(5, 2)  # Condition number at most 4.

    for amplitude, loops in product((Gaussian(), z, benchmark), (-2, 0, 1, 2)):
        lifted = shear(amplitude.scale(loops))
        lorentz = earlier["null_rotation"](loops * amplitude.real, loops * amplitude.imag)
        for index in range(4):
            basis = tuple(Q(i == index) for i in range(4))
            assert minkowski_vector(congruence(lifted, minkowski_form(*basis))) == (
                earlier["apply"](lorentz, basis)
            )
        for form in forms:
            q, returned = check_return(form, amplitude, loops)
            clock = minkowski_vector(hermitian(form[1][1].real, form[0][1].scale(-1),
                                              form[0][0].real))
            clock_after = earlier["apply"](lorentz, clock)
            assert earlier["pairing"](clock, clock) == -1
            assert -2 * (earlier["pairing"](clock, clock_after) + 1) == q
            assert congruence(adjoint(lifted), returned) == form
            assert q >= amplitude.norm_squared() * loops**2 / 4

    assert check_return(optimal, z, 2)[0] == z_squared
    assert check_return(general_form, benchmark, 1, roots)[0] == Q(9, 4)
    q, returned = check_return(optimal, Gaussian(Q(3)), 1, roots)
    vector = (Gaussian(Q(1)), Gaussian(Q(-1)))
    assert quadratic_form(returned, vector) == quadratic_form(optimal, vector).scale(4)
    assert q == Q(9, 4)
    for r in (Q(1), Q(2), Q(5), Q(20)):
        form = hermitian(1 / r**2, Gaussian(), r**2)
        assert check_return(form, z, 1)[0] == z_squared / r**4
        assert check_return(form, z.scale(r**2), 1)[0] == z_squared

    print("Spin congruence agrees with the earlier rational Lorentz null rotation.")
    print("Two marked loops at condition budget 4 attain q = 1409/30625.")
    print("The exact benchmark attains relative squared norm defect 3.")


if __name__ == "__main__":
    main()
