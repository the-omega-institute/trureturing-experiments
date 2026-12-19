"""Unit-trace block square from the degree-55 witness recovery."""

from inputs.model.u1_chart import Jet, Series


def row_step(row, state, eta, one, half):
    p, q, u, v, t = state
    keep = one - eta
    if row == "2":
        v, t = keep * v, keep * t
    else:
        sign = 1 if row == "0" else -1
        sheet = half * eta * (p - q)
        axis = half * eta * (v - t.scale(sign))
        p, q = p - sheet, q + sheet
        u, v, t = keep * u, v - axis, t + axis.scale(sign)
    plus = p * p + half * (u * u + v * v)
    minus = q * q + half * t * t
    inv = one / (plus + minus)
    return plus * inv, minus * inv, p * u * inv.scale(2), p * v * inv.scale(2), q * t * inv.scale(2)


def walk(rows, inlet, masses=None):
    base = inlet.value if isinstance(inlet, Jet) else inlet
    size = len(base.coefficients)
    zero, one = (Series.constant(i, size) for i in (0, 1))
    half = one.scale(1, 1)
    eta = Series(tuple(int(i == 1) for i in range(size)))
    if isinstance(inlet, Jet):
        one, half, eta = (Jet(value, zero, zero) for value in (one, half, eta))
        zero = Jet(zero, zero, zero)
    square = inlet * inlet
    p, q, t = one, zero, zero
    a = (one - square) / (one + square)
    d = inlet.scale(2) / (one + square)
    if masses is not None:
        b, q, t = ((eta * eta).scale(value) for value in masses)
        p = one - q
        radius = p - b.scale(2)
        a, d = radius * a, radius * d
    state = p, q, a - d, a + d, t
    for row in rows:
        state = row_step(row, state, eta, one, half)
    _, _, u, v, _ = state
    return (v - u) / (v + u), one - half * (u + v)


def differentiate(rows, inlet, masses=None):
    size = len(inlet.coefficients)
    varied = Jet(inlet, Series.constant(1, size), Series.constant(0, size))
    return walk(rows, varied, masses)
