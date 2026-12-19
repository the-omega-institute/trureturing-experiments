"""Unit-trace recurrence from the archived degree-55 physical derivation."""

from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "inputs/c55-unit-trace"))
from u1_chart import Jet, Series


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
    plus = p*p + half*(u*u + v*v)
    minus = q*q + half*t*t
    inv = one / (plus + minus)
    return plus*inv, minus*inv, p*u*inv.scale(2), p*v*inv.scale(2), q*t*inv.scale(2)


def walk(rows, inlet, masses=(Q(0), Q(0), Q(0))):
    """Read terminal z and loss using the half-angle inlet parameter."""
    base = inlet.value if isinstance(inlet, Jet) else inlet
    size = len(base.coefficients)
    zero, one = (Series.constant(i, size) for i in (0, 1))
    eta = Series(tuple(int(i == 1) for i in range(size)))
    b, q, t = (eta*eta*Series.constant(value, size) for value in masses)
    if isinstance(inlet, Jet):
        one, eta, b, q, t = (Jet(value, zero, zero) for value in (one, eta, b, q, t))
    p = one - q
    radius = p - b.scale(2)
    square = inlet * inlet
    a = radius * (one - square) / (one + square)
    d = radius * inlet.scale(2) / (one + square)
    state = p, q, a-d, a+d, t
    for row in rows:
        state = row_step(row, state, eta, one, one.scale(1, 1))
    _, _, u, v, _ = state
    return (v-u)/(v+u), one - (u+v).scale(1, 1)


def differentiate(rows, inlet, masses=(Q(0), Q(0), Q(0))):
    size = len(inlet.coefficients)
    varied = Jet(inlet, Series.constant(1, size), Series.constant(0, size))
    return walk(rows, varied, masses)


@cache
def critical(rows, degree):
    precision = degree//2 + 1
    inlet = Series.constant(0, 1)
    while len(inlet.coefficients) < precision:
        inlet = inlet.resize(min(precision, 2 * len(inlet.coefficients)))
        _, loss = differentiate(rows, inlet)
        assert loss.curvature.values()[0] == 4
        inlet -= loss.slope / loss.curvature
    terminal, loss = differentiate(rows, inlet)
    assert not any(loss.slope.values()) and terminal.slope.values()[0] == 2
    one = Series.constant(1, precision)
    phase = ((one+terminal.value)/(one-terminal.value)).log_unit()
    return walk(rows, inlet.resize(degree+1))[1].values(), phase, terminal.value


def matched_loss(rows, target, degree, masses=(Q(0), Q(0), Q(0))):
    precision = len(target.coefficients)
    inlet = Series.constant(0, 1)
    while len(inlet.coefficients) < precision:
        size = min(precision, 2 * len(inlet.coefficients))
        inlet = inlet.resize(size)
        terminal, _ = differentiate(rows, inlet, masses)
        assert terminal.slope.values()[0] == 2
        inlet += (target.resize(size) - terminal.value)/terminal.slope
    reached, _ = walk(rows, inlet, masses)
    assert reached.values() == target.values()
    return walk(rows, inlet.resize(degree+1), masses)[1].values()
