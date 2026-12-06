"""Exact smooth and reducible conic controls for the Ricci probe lower bound."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parent.parent
clock = run_path(str(LAB / "null-holonomy-clock" / "ch39-null-holonomy-clock.py"))
markings = run_path(str(LAB / "world-operator-holonomy-markings"
                           / "ch39-world-operator-holonomy-markings.py"))
Gaussian = clock["Gaussian"]
rank = markings["rank"]
orientation = (1, 1, -1)
unphase = (Gaussian(1), Gaussian(1), Gaussian(0, -1))
slots = tuple(product(range(3), repeat=2))


def outer(left, right):
    return tuple(left[i] * right[j] for i, j in slots)


def map_to_conjugates(flat_matrix):
    # Complex-linear action on the fixtures' common phase choice.
    return tuple(value.scale(orientation[i] * orientation[j])
                 for (i, j), value in zip(slots, flat_matrix))


def real_rank(flat_matrices):
    return rank([tuple(coordinate for value in matrix for coordinate in (value.real, value.imag))
                 for matrix in flat_matrices])


def complex_symmetric_rank(flat_matrices):
    # Congruence by diag(1,1,-i) puts every matrix in these fixtures in real form.
    rows = [tuple(unphase[i] * value * unphase[j]
                  for (i, j), value in zip(slots, matrix))
            for matrix in flat_matrices]
    assert all(value.imag == 0 for row in rows for value in row)
    return rank([[value.real for value in row] for row in rows])


def sample(vector):
    length = sum((entry * entry for entry in vector), Gaussian())
    assert length.imag == 0 and length.real > 0
    symmetric = tuple(entry.scale(1 / length.real) for entry in outer(vector, vector))
    hermitian = tuple(entry.scale(1 / length.real)
                      for entry in outer(vector, tuple(value.conjugate() for value in vector)))
    assert map_to_conjugates(symmetric) == tuple(entry.conjugate() for entry in symmetric)
    shifted = tuple(entry - Gaussian(Fraction(i == j, 3))
                    for (i, j), entry in zip(slots, symmetric))
    return symmetric, hermitian, shifted


def check_ranks(vectors, expected):
    symmetric, hermitian, shifted = zip(*(sample(vector) for vector in vectors))
    dimensions = complex_symmetric_rank(symmetric), real_rank(shifted), real_rank(hermitian)
    assert dimensions == expected
    return dimensions


def check_smooth_conic():
    long_axis = Fraction(5, 3)
    imaginary_axis = Fraction(5, 4)
    phi_coefficients = (
        (Gaussian(long_axis), Gaussian(1), Gaussian()),
        (Gaussian(), Gaussian(), Gaussian(0, 2 * imaginary_axis)),
        (Gaussian(long_axis), Gaussian(-1), Gaussian()),
    )
    conjugate_coefficients = tuple(tuple(value.conjugate() for value in column)
                                   for column in phi_coefficients)
    # Binary quartic coefficients of phi(s,t) f(s,t)^T, f = diag(1,1,-1) phi.
    quartic = []
    for power in range(5):
        products = tuple(outer(left, right)
                         for i, left in enumerate(phi_coefficients)
                         for j, right in enumerate(conjugate_coefficients) if i + j == power)
        quartic.append(tuple(sum(terms, Gaussian()) for terms in zip(*products)))

    parameters = tuple((1, t) for t in range(-4, 4)) + ((0, 1),)
    vectors = []
    for s, t in parameters:
        z = tuple(a.scale(s*s) + b.scale(s*t) + c.scale(t*t)
                  for a, b, c in zip(*phi_coefficients))
        first, second, third = (entry * entry for entry in z)
        assert first.scale(Fraction(9, 25)) - second + third.scale(Fraction(16, 25)) == Gaussian()
        f = tuple(value.scale(sign) for value, sign in zip(z, orientation))
        assert map_to_conjugates(outer(z, z)) == outer(f, f)
        value = tuple(sum((c.scale(s**(4-i) * t**i) for i, c in enumerate(coefficients)),
                          Gaussian()) for coefficients in zip(*quartic))
        assert value == outer(z, tuple(coordinate.conjugate() for coordinate in z))
        vectors.append(z)
    assert all(any(a[i] * b[j] != a[j] * b[i] for i, j in combinations(range(3), 2))
               for a, b in combinations(vectors, 2))
    dimensions = check_ranks(vectors, (5, 4, 5))
    print(f"Smooth conic with {len(vectors)} projective samples, ranks {dimensions}.")


def check_reducible_conics():
    lines = tuple(
        tuple((Gaussian(int(axis == 0)), Gaussian(int(axis == 1)),
               Gaussian(0, Fraction(k, 3))) for k in range(-2, 3))
        for axis in range(2)
    )
    assert all(z[0] * z[1] == Gaussian() for line in lines for z in line)
    pair_dimensions = check_ranks(lines[0] + lines[1], (5, 4, 5))
    assert all(z[1] * z[1] == Gaussian() for z in lines[0])
    double_dimensions = check_ranks(lines[0], (3, 3, 3))
    print(f"Two projective lines, ranks {pair_dimensions}.")
    print(f"Double line, ranks {double_dimensions}.")


if __name__ == "__main__":
    print("Ranks are complex symmetric, real Weyl, and real Hermitian.")
    check_smooth_conic()
    check_reducible_conics()
