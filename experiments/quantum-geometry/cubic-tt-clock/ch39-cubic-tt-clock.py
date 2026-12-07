"""Exact cubic curvature and zero-momentum tensor code replay."""

from fractions import Fraction
from itertools import permutations, product


AXES = range(3)


def matrix_product(left, right):
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in AXES) for j in AXES)
        for i in AXES
    )


def matrix_vector(matrix, vector):
    return tuple(sum(row[i] * vector[i] for i in AXES) for row in matrix)


def connection_symbol(wave, matrix, i, j, k):
    """Return C(S)^k_ij with its common Fourier factor i removed."""
    return wave[i] * matrix[k][j] + wave[j] * matrix[k][i] - wave[k] * matrix[i][j]


def ordered_curvature(first, second, third):
    """One ordered term in the complex Fourier coefficient of integrated R_3."""
    p, left = first
    q, middle = second
    r, right = third
    qr = tuple(q[i] + r[i] for i in AXES)
    middle_right = matrix_product(middle, right)

    def second_connection(i, j, k):
        return connection_symbol(qr, middle_right, i, j, k) - 2 * sum(
            middle[k][ell] * connection_symbol(r, right, i, j, ell) for ell in AXES
        )

    # Each pair of connection terms carries i² = -1.
    connection_term = -2 * sum(
        connection_symbol(p, left, i, ell, k) * second_connection(i, k, ell)
        for i, ell, k in product(AXES, repeat=3)
    )
    inverse_metric_term = 2 * sum(
        left[i][j] * connection_symbol(q, middle, i, ell, k)
        * connection_symbol(r, right, j, k, ell)
        for i, j, ell, k in product(AXES, repeat=4)
    )
    return connection_term + inverse_metric_term


def curvature_triad(a, b):
    triad = (
        ((a, 0, 0), ((0, 0, 0), (0, 1, 0), (0, 0, -1))),
        ((0, b, 0), ((1, 0, 0), (0, 0, 0), (0, 0, -1))),
        ((-a, -b, 0), ((b*b, -a*b, 0), (-a*b, a*a, 0), (0, 0, -a*a-b*b))),
    )
    for wave, matrix in triad:
        assert sum(matrix[i][i] for i in AXES) == 0
        assert matrix_vector(matrix, wave) == (0, 0, 0)
    assert total_momentum(wave for wave, _ in triad) == (0, 0, 0)
    return sum(ordered_curvature(*terms) for terms in permutations(triad))


def total_momentum(waves):
    waves = tuple(waves)
    return tuple(sum(wave[i] for wave in waves) for i in AXES)


def test():
    # Evenness in each wave number, exchange symmetry and degree four leave
    # only A^4+B^4 and A²B². The first two fixtures fix both coefficients.
    assert curvature_triad(1, 1) == 36
    assert curvature_triad(1, 2) == 216
    assert curvature_triad(2, 3) == 8 * (2**4 + 3**4) + 20 * 2**2 * 3**2
    assert Fraction(curvature_triad(1, 1), 4) == 9

    # Physical wave numbers for the unequal-gap code on the 4π torus.
    a, b = (Fraction(gap, 2) for gap in (106704, 426496))
    spatial_curvature = curvature_triad(a, b)
    assert spatial_curvature == 8 * (a**4 + b**4) + 20 * a*a*b*b
    assert spatial_curvature == 19197228131753258418176
    assert -spatial_curvature / 2 < 0  # Hamiltonian sign with M_P² = 1.

    p, minus_p = (a, 0, 0), (-a, 0, 0)
    q, minus_q = (0, b, 0), (0, -b, 0)
    output = (a, b, 0)
    baseline = ((0, 0, 7200), (0, 0, -7200))
    initial = (*baseline, p, minus_p, q, minus_q)
    final = (*baseline, minus_p, minus_q, output)
    assert total_momentum(initial) == total_momentum(final) == (0, 0, 0)
    assert output not in initial
    out_frequency_squared = sum(component**2 for component in output)
    assert 0 < out_frequency_squared < (a + b)**2
    print("Cubic TT curvature, Hamiltonian sign, zero momentum and detuning verified.")


if __name__ == "__main__":
    test()
