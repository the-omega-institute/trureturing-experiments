"""Scalar channel weights and a spacelike inverse-propagator second difference."""
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import arb, ctx

potential = run_path(str(Path(__file__).with_name("ch39-gauge-adjoint-transverse.py")))["potential"]
vacuum = sp.Matrix([-2, -2, -2, 3, 3])
cartans = [(sp.Matrix(entries) / sp.sqrt(2*sum(x*x for x in entries)), mass)
           for entries, mass in [((1, -1, 0, 0, 0), 10), ((1, 1, -2, 0, 0), 10),
                                 ((0, 0, 0, 1, -1), 40), (vacuum, 0)]]


def channel_weights(external):
    """Units eta=v=1. The real-index sum counts both orders for distinct modes."""
    weights = defaultdict(lambda: sp.S.Zero)
    for i, j in combinations(range(5), 2):
        d, e = vacuum[i], vacuum[j]
        mass = 2*(d*d+d*e+e*e-7)
        vertex = 2*((2*d+e)*external[i] + (d+2*e)*external[j])
        weights[(mass, mass)] += 2*vertex**2  # real and imaginary generators

    u, w, t = sp.symbols("u w t")
    for (a, m), (b, n) in product(cartans, repeat=2):
        field = sp.diag(*(vacuum+t*external+u*a+w*b))
        vertex = sp.diff(potential(field), t, u, w).subs({t: 0, u: 0, w: 0})
        weights[tuple(sorted((m, n)))] += vertex**2
    return {key: sp.simplify(value) for key, value in weights.items() if value}


def mean_log(squared_momentum, pair):
    """Integral of log(x*m+(1-x)*n+s*x*(1-x)) from zero to one."""
    s = arb(squared_momentum)
    m, n = map(int, pair)
    if n == 0:
        return s.log()-2
    if m == 0:
        return ((n+s)*(n+s).log()-n*arb(n).log())/s-2
    assert m == n
    r = (1+4*m/s).sqrt()
    return arb(m).log()-2+2*r*(1/r).atanh()


def response(weights, spacing=1):
    total = arb(0)
    for pair, weight in weights.items():
        kernel = (2*mean_log(2*spacing, pair)-mean_log(spacing, pair)
                  - mean_log(3*spacing, pair))
        assert kernel > 0
        total += arb(int(weight.p))/int(weight.q)*kernel
    return total/(32*arb.pi()**2)


if __name__ == "__main__":
    ctx.prec = 170
    octet = channel_weights(cartans[0][0])
    triplet = channel_weights(cartans[2][0])
    assert octet == {(0, 0): 8, (0, 10): sp.Rational(40, 3), (10, 10): 240}
    assert triplet == {(0, 0): 192, (0, 40): sp.Rational(640, 3)}
    first, second = response(octet), response(triplet)
    assert arb(".0076270") < first < arb(".0076272")
    assert arb(".1750204") < second < arb(".1750207")
    assert arb("22.94") < second/first < arb("22.96")
    print("Octet", octet, first.str(12))
    print("Triplet", triplet, second.str(12))
    print("Triplet/octet", (second/first).str(12))
    octet_scale_ratio = response(triplet, 10)/response(octet, 10)
    assert arb("8.08930") < octet_scale_ratio < arb("8.08934")
    assert sum(triplet.values())/sum(octet.values()) == sp.Rational(76, 49)
    print("Triplet/octet at octet squared-mass spacing", octet_scale_ratio.str(12))
