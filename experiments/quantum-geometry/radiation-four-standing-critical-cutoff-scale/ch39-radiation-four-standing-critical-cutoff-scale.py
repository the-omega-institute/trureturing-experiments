"""Exact fixtures for the moving occupation scale and norm squeeze."""

from fractions import Fraction as Q
from math import exp, isfinite, log


def occupation_weights():
    # Use e=h^(1/4). The position center scales as e^-4, its fluctuation
    # as e^-1, the phase fluctuation as e, and all other widths as e^0.
    exponents = (-4, -1, 0, 1)
    products = [a+b for i, a in enumerate(exponents) for b in exponents[i:]]
    assert min(products) == -8
    products.remove(-8)  # The center squared is the subtracted scalar.
    assert min(products) == -5
    for j in (8, 16, 32):
        graph_tail = 2-Q(3*j, 8)
        assert graph_tail < 0
        assert graph_tail == 2-j+Q(5*j, 8)
    print("center, centered quadratic and three graph-tail exponents checked")


def bounds(scale, M, buffer, damping, form_bound):
    # The graph-safe comparison at h_M has exactly the first exponent.
    last_interval = form_bound*buffer*(1+1/M)**2
    before_cutoff = -2*damping*scale/(3*buffer**3)
    lower = exp(before_cutoff-2*last_interval*scale)
    upper = exp(before_cutoff)
    return lower, upper


def verify_norm_squeeze():
    buffer, damping, form_bound = 1.3, 1.7, 0.6
    for scale in (0.002, 0.2, 2, 20):
        lo, hi = bounds(scale, 512, buffer, damping, form_bound)
        assert 0 < lo < hi < 1
        direct_loss = -log(hi)
        assert abs(direct_loss - 2*damping*scale/(3*buffer**3)) < 1e-14
    lo, hi = bounds(1e-7, 512, buffer, damping, form_bound)
    assert 1-lo < 1e-6 and hi > lo
    lo, hi = bounds(64, 512, buffer, damping, form_bound)
    assert isfinite(lo) and hi < 1e-10
    for M in (16, 64, 256):
        # For square M the two time powers and the final rates are rational.
        root = {16: 4, 64: 8, 256: 16}[M]
        h = Q(3, root)
        delta = Q(9, M*root)
        assert delta/h**3 == Q(1, 3)
        assert delta*(M+1)**2*h == 27*(1+Q(1, M))**2
    print("finite midpoint regimes, exact final-layer factors and extremal trends checked")


if __name__ == "__main__":
    occupation_weights()
    verify_norm_squeeze()
