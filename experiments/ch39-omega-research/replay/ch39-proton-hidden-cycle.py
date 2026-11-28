"""Check the Fourier sectors and independently integrate the hidden three-cycle."""
from fractions import Fraction
from itertools import product
from math import cos, fsum, prod, tau


def surviving_edges(size):
    kept = []
    for edges in product((-1, 0, 1), repeat=size):
        leaf_charges = [edges[i - 1] + 2 * edges[i] for i in range(size)]
        if all(charge in (-3, 0, 3) for charge in leaf_charges):
            leaves = tuple(charge // 3 for charge in leaf_charges)
            assert leaves == edges
            kept.append(edges)
    assert kept == [(e,) * size for e in (-1, 0, 1)]


def direct_hidden_integral(theta, signs, a):
    # Each hidden frequency is at most six, so seven equispaced nodes
    # integrate every nonconstant hidden Fourier mode to zero.
    grid = [tau * j / 7 for j in range(7)]
    def integrand(phi):
        return prod((1 + 2*a*cos(2*x + phi[(i + 1) % len(phi)]))
                    * (1 + 2*a*cos(signs[i]*theta[i] - 3*x))
                    for i, x in enumerate(phi))
    return fsum(integrand(phi) for phi in product(grid, repeat=len(theta))) / 7**len(theta)


if __name__ == "__main__":
    for size in range(3, 10):
        surviving_edges(size)
    a = Fraction(1, 10)
    assert 6*a == Fraction(3, 5)
    signs = (1, 1, -1)
    for theta in [(0, 0, 0), (tau/3,)*3, (0.3, 0.4, -0.7)]:
        result = direct_hidden_integral(theta, signs, float(a))
        expected = 1 + 2*float(a**6)*cos(sum(x*k for x, k in zip(theta, signs)))
        assert abs(result - expected) < 2e-14, (result, expected)
    assert 3*a**6 == Fraction(3, 1_000_000)
    print("Three Fourier sectors at each N from 3 through 9.")
    print("Three-site density difference at zero and a common third-turn:", 3*a**6)
    print("Uniform upper bound for the influence row sum:", 6*a)
