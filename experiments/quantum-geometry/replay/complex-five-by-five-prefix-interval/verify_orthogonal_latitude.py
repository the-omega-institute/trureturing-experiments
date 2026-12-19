"""Replay the full-spread trace bound with exact quadratic minima."""

from fractions import Fraction as Q
from math import comb
import json

A, s = Q(167, 1250), Q(5427, 20000)
y_min, y_max = Q(3, 10), 4*A
v = Q(37, 200)
gamma = Q(25, 24)
moment = Q(1, comb(7, 4))
k = 24*6/(3+2*v)*Q(1, 6)**4
c = 24*6/(3+2*v)*Q(5, 6)**4*moment
K, J = 2+k, 2+k*(1+2*s)
n, m = Q(1, 16), Q(101743, 100000)

def budget(y):
    return gamma*(y_max*y_max-y*y)


def trace_floor(eta, y):
    return 1-s-(1-n)*A-n*eta-m*y

def ell(z):
    return z/(3-z)

def phi(eta, d):
    return (1-d)*(d-eta)

def quadratic_minimum(fn):
    first, middle, last = fn(Q(0)), fn(Q(1, 2)), fn(Q(1))
    quadratic = 2*(first+last)-4*middle
    linear = last-first-quadratic
    vertex = -linear/(2*quadratic) if quadratic > 0 else Q(-1)
    if 0 < vertex < 1:
        return first-linear*linear/(4*quadratic)
    return min(first, last)

def interpolate(left, right, t):
    return left+(right-left)*t

def validate_endpoints(eta, y, split):
    r = trace_floor(eta, y)
    assert 0 < r/2 <= split < min(s, r)
    assert 0 < eta < Q(1, 5)
    assert Q(2, 5)+eta < (1+eta)/2
    return r

def compression_margin(q, d, z):
    if q == 0:
        return z-d*(3-z)
    assert q > 2
    coefficient = Q(q*q, 4)+Q(q, 4*(q-2))
    return (2*q+1+q*d)*z-1-4*q*d-coefficient*d*d

def replay():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    assert 0 < v < Q(1, 4) and 6*v*v > budget(y_min)
    assert (moment, k, c) == (Q(1, 35), Q(100, 3033), Q(12500, 21231))
    assert 0 < n < 1 and m > 0 and m*m > 1+n*n+n/2
    assert all(comb(ones, 3) >= ones-2 for ones in range(5))
    assert all((ones-2)*(ones-3) >= 0 for ones in range(6))
    assert all((ones-2)*(ones-3) >= 2*comb(ones, 4)-4*comb(ones, 5)
               for ones in range(6))
    assert 6*v*v < min(Q(1), Q(2, 3))  # Unconstrained minima with zero or one unit square.
    # At each reciprocal boundary candidate, the nonunit reciprocals coincide.
    for count in range(1, 6):
        inverse = (2+3/v-(5-count))/count
        e2 = comb(5-count, 2)+(5-count)*count/inverse+comb(count, 2)/inverse**2
        trace = 5-count+count/inverse
        assert inverse > 1 and 2*e2-4*trace+6 >= 6*v*v

    eta = Q(33, 2000)
    # Each node is (y, fourth-square split, A-case deficit, B-case deficit).
    nodes = [tuple(map(Q, node.split())) for node in (
        ".3 .248 .0619 .107",
        ".34 .214 .0526 .0909",
        ".38 .181 .0444 .07655",
        ".42 .149 .0354 .062",
        ".5 .089 .015 .0305",
        ".5344 .055 .009 .0186",
    )]
    methods = ((31, 15), (40, 24), (45, 24), (63, 31), (0, 0))
    assert nodes[0][0] == y_min and nodes[-1][0] == y_max
    for y, z, da, db in nodes:
        validate_endpoints(eta, y, z)
        assert 0 <= da < Q(2, 5)+eta and eta < db < Q(2, 5)+eta
    panels = []
    for (left, right), (qa, qb) in zip(zip(nodes, nodes[1:]), methods, strict=True):
        assert left[0] < right[0]
        def margins(t):
            y, z, da, db = (interpolate(lo, hi, t) for lo, hi in zip(left, right))
            r = trace_floor(eta, y)
            a = K*s*r+J*z*(r-z)+c*phi(eta, da)-budget(y)
            b = K*phi(eta, db)+c*s*r-budget(y)
            return a, b, compression_margin(qa, da, r/2), compression_margin(qb, db, z)
        minima = [quadratic_minimum(lambda t: margins(t)[i]) for i in range(4)]
        assert min(minima) > Q(1, 10000)
        panels.append({"y": [str(left[0]), str(right[0])], "phase_ratios": [qa, qb],
                       "minimum_margins": dict(zip(("marked_budget", "coupled_budget", "marked_compression",
                                                 "coupled_compression"), minima, strict=True))})
    return dict(trial=Q(3583, 250), strict_trace_upper=3-eta, marked_square=s,
                y_closed=(y_min, y_max), latitude_coefficients=(k, c),
                nodes=nodes, panels=panels)


if __name__ == "__main__":
    print(json.dumps(replay(), default=str, indent=2))
