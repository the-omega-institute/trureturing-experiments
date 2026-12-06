"""Replay the strict-CFL unequal-mass phase and half-grid TT fixture."""

from fractions import Fraction as Q
from itertools import product

PERIOD = 4
AXES = range(3)
MOMENTA = tuple(product(range(PERIOD), repeat=3))
HALF_SINE_SQUARE = (Q(0), Q(1, 2), Q(1), Q(1, 2))
WEIGHTS = (Q(1, 16), Q(1, 8), Q(1, 8))
HEAVY = Q(105, 256)
LIGHT = Q(7, 64)


def phase_cosine(momentum, mass_square):
    spatial = sum(
        weight * HALF_SINE_SQUARE[index % PERIOD]
        for weight, index in zip(WEIGHTS, momentum)
    )
    return 1 - 2 * (mass_square + spatial)


def gram_determinant(a, b, c):
    return 1 + 2 * a * b * c - a * a - b * b - c * c


def half_grid_coefficient(left, right, output, i, j):
    """Fourier pairing with 1/(a_i a_j) factored out.

    Use zeta = exp(i*pi/4) with zeta**4 = -1. The four integer
    coefficients of 1, zeta, zeta**2, zeta**3 represent phases exactly.
    """
    coefficients = [0] * 4
    sites = [range((axis == i) ^ (axis == j), 2 * PERIOD, 2) for axis in AXES]
    for site in product(*sites):
        for first, second in product((-1, 1), repeat=2):
            exponent = sum(
                (left[axis] + right[axis] - output[axis]) * site[axis]
                for axis in AXES
            )
            exponent += first * (left[i] - right[i])
            exponent += second * (left[j] - right[j])
            exponent %= 8
            sign = 1 if exponent < 4 else -1
            coefficients[exponent % 4] -= sign * first * second
    assert coefficients[1:] == [0, 0, 0]
    return Q(coefficients[0], 4 * PERIOD**3)


def replay():
    assert 0 < LIGHT < HEAVY
    assert HEAVY + sum(WEIGHTS) == Q(185, 256) < 1
    p, k = (0, 1, 0), (2, 0, 0)
    q = tuple(output - heavy for output, heavy in zip(k, p))
    c = phase_cosine(k, Q(0))
    b = phase_cosine(q, LIGHT)
    a = phase_cosine(p, HEAVY)

    # These are the doubled and tripled angle cosines. Since G < pi/3,
    # (2G, 3G) are in the interval where cosine is injective.
    assert c == Q(7, 8) > Q(1, 2)
    assert b == 2 * c**2 - 1 == Q(17, 32)
    assert a == 4 * c**3 - 3 * c == Q(7, 128)
    assert gram_determinant(a, b, c) == 0

    # The output covector points along x. Use the two TT matrices
    # diag(0, 1, -1) and the symmetric yz matrix before normalization.
    for left, right in ((p, q), (q, p)):
        yy = half_grid_coefficient(left, right, k, 1, 1)
        zz = half_grid_coefficient(left, right, k, 2, 2)
        yz = half_grid_coefficient(left, right, k, 1, 2)
        zy = half_grid_coefficient(left, right, k, 2, 1)
        assert yy * WEIGHTS[1] - zz * WEIGHTS[2] == Q(1, 8)
        assert yz == zy == 0

    # At t=y=z=0, the x-edge values are (h_L,h_R)=(1,1)
    # and (l_L,l_R)=(1,-1). In time-step units m^2=4M and a_x=4.
    mass_gap = 4 * (HEAVY - LIGHT)
    antisymmetric_pair = 1 * (-1) - 1 * 1
    assert mass_gap * antisymmetric_pair / (4 * 4) == -Q(77, 512)

    aliases = 0
    for output in MOMENTA[1:]:
        c = phase_cosine(output, Q(0))
        for left in MOMENTA:
            right = tuple(result - index for result, index in zip(output, left))
            a = phase_cosine(left, HEAVY)
            b = phase_cosine(right, LIGHT)
            assert all(-1 < cosine < 1 for cosine in (a, b, c))
            if gram_determinant(a, b, c) == 0:
                assert a < b and a < c
                aliases += 1
    print(f"Exact resonances on {len(MOMENTA) * (len(MOMENTA) - 1)} triads: {aliases}")
    print("Strict-CFL fixture: E_heavy=3G, E_light=2G, unit plus TT=1/(8 sqrt(2)).")
    print("Bare mixed polarization Ward residual on the chosen edge: -77/512.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the exact replay with Python assertions enabled.")
    replay()
