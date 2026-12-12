"""Directed rational replay of the complementary Haar moment bound."""

from fractions import Fraction as F
from math import isqrt
import json


S, A = F(69, 250), F(33, 250)
H = 1 - A - S
B, GAMMA = 50 * A**2 / 3, F(25, 24)
DELTA_MAX, SPREAD_MAX = F(1, 20), F(6, 125)
Y_MIN, Y_MAX = F(2, 25), F(9, 20)
F_SPLIT_LOW, F_SPLIT_HIGH, F_MAX = F(3, 100000), F(2, 125), F(1, 40)
ETA = F(1139, 8000)


def rho(y):
    return 5 / (9 * (3 + F(7, 40) + (B - GAMMA * y**2) / F(21, 20)))


J1_DELTA = S / 2 + S / (2 * (F(1, 8) + 2 * S)) + 19 * 9 * S * F(9, 100) / (32 * (1 - DELTA_MAX))
DELTA_CREDIT = 2 * (1 - F(13, 25) - DELTA_MAX) - rho(Y_MAX) * J1_DELTA
SPREAD_CREDIT = F(5, 6) - rho(Y_MAX) * 5 * S / 2


def sqrt_lower(value):
    assert value >= 0
    scale = 10**10
    return F(isqrt(value.numerator * scale**2 // value.denominator), scale)


def sqrt_upper(value):
    lower = sqrt_lower(value)
    return lower if lower**2 == value else lower + F(1, 10**10)


SIGMA = sqrt_upper(F(3, 5))
TOP_TRACE = (1 / S - 1) * sqrt_upper(F(2))


def moment(x):
    return (x**2 + (x - 1)**2) / 12


def maximum_complement(x):
    return ((3 - x)**2 + 1 + (2 - x)**2) / 12


def tile(yl, yu, fl, fu):
    wl, wu = H - yu - fu, H - yl - fl
    rho_low = rho(yl)
    vertex = min(max(S / GAMMA, yl), yu)
    base = (
        GAMMA * vertex**2 + 2 * S * (H - vertex) - B + 2 * fl * wl
        + rho_low * (
            S * (H - yu) / 5 + (1 + (2 - DELTA_MAX) * S) * fl * wl / 5
            + S * wl + min(S, wl) * (wl + S) / 2
        )
    )

    x0 = 2 - A - yu - fu
    trace_slope = 2 / (5 * yl)
    x_min = x0 - trace_slope * SPREAD_MAX
    assert 1 <= x_min <= x0 <= 2
    complement_cap = sqrt_upper(maximum_complement(x_min))
    k = sqrt_upper(fu)
    last_trace = sqrt_upper((1 - wl) / wl) / S
    theta = k * (
        sqrt_upper(1 / min(S, wl))
        + SIGMA * last_trace * max(abs(S - wl), abs(S - wu))
    )
    assert theta <= 1 and theta**2 * moment(x0) <= moment(3 - x0)
    q = sqrt_lower(moment(x0)) - theta * sqrt_upper(moment(3 - x0))
    assert q > 0
    weight = 3 * rho_low * S * wl
    tangent = 2 * weight * q
    trace_loss = tangent * complement_cap * k * SIGMA
    linear_loss = trace_loss * last_trace
    delta_credit = DELTA_CREDIT - linear_loss
    z_credit = 2 * S - linear_loss
    spread_credit = SPREAD_CREDIT - tangent * F(5, 12) * (1 + theta) * trace_slope
    assert min(delta_credit, z_credit, spread_credit) > 0
    delta_loss = (trace_loss * TOP_TRACE)**2 / (4 * delta_credit)
    z_loss = (trace_loss * sqrt_upper(2 * yu) / S)**2 / (4 * z_credit)
    increment = weight * q**2 - delta_loss - z_loss
    return base + increment, increment, F(3, 5) * S * wl * q**2, base


def check_constants():
    assert 9 * F_MAX / 4 < ETA
    assert 1 - DELTA_MAX > S
    assert (1 + 4 * F_MAX) / 9 < 1
    assert 1 > H - Y_MIN >= H - Y_MAX - F_MAX > 0
    assert B > GAMMA * Y_MAX**2
    assert F(5, 12)**2 > F(1, 6)
    assert (DELTA_CREDIT, SPREAD_CREDIT) == (F(1198041567, 1540496575), F(390695, 546114))
    c0 = S * (2 + 1 / (9 * (3 + 2 * F(9, 40))))
    assert F(6, 5) * (B - c0 * H + c0**2 / (4 * GAMMA)) < SPREAD_MAX


def grid(fl, fu, nf, excess_target, increment_target):
    ny = 370
    ys = [Y_MIN + (Y_MAX - Y_MIN) * i / ny for i in range(ny + 1)]
    fs = [fl + (fu - fl) * i / nf for i in range(nf + 1)]
    minimum = minimum_increment = None
    for yl, yu in zip(ys, ys[1:]):
        for left, right in zip(fs, fs[1:]):
            bounds = (yl, yu, left, right)
            excess, increment, _, _ = tile(*bounds)
            assert excess > excess_target, (bounds, excess)
            assert increment > increment_target, (bounds, increment)
            if minimum is None or excess < minimum:
                minimum, worst = excess, bounds
            if minimum_increment is None or increment < minimum_increment:
                minimum_increment, worst_increment = increment, bounds
    return {
        "f_interval": list(map(str, (fl, fu))),
        "grid_shape": [ny, nf],
        "closed_cells": ny * nf,
        "excess_strictly_above": str(excess_target),
        "minimum_cell_excess": str(minimum),
        "minimum_excess_cell_ylo_yhi_flo_fhi": list(map(str, worst)),
        "increment_over_E0_strictly_above": str(increment_target),
        "minimum_cell_increment_over_E0": str(minimum_increment),
        "minimum_increment_cell_ylo_yhi_flo_fhi": list(map(str, worst_increment)),
    }


def main():
    check_constants()
    y, f = F(8, 25), F(1, 200)
    excess, _, j2, base = tile(y, y, f, f)
    assert base == -F(521537041, 126629400000)
    assert -base / (5 * rho(y)) == F(521537041, 105000000000)
    assert excess > F(1, 500) and j2 > F(37, 5000)
    bands = [
        grid(F(0), F_SPLIT_LOW, 1, F(13, 10000), F(3, 1000)),
        grid(F_SPLIT_LOW, F_SPLIT_HIGH, 64, F(77, 100000), F(11, 20000)),
        grid(F_SPLIT_HIGH, F_MAX, 36, F(13, 4000), F(7, 50000)),
    ]
    print(json.dumps({
        "trial_trace": "717/50",
        "crossing_threshold": str(S),
        "y_interval": list(map(str, (Y_MIN, Y_MAX))),
        "bands": bands,
        "gap": {
            "y": str(y),
            "f": str(f),
            "E0": str(base),
            "required_J2_at_zero_auxiliaries": str(-base / (5 * rho(y))),
            "excess_strictly_above": "1/500",
            "excess_lower_bound": str(excess),
            "J2_at_zero_auxiliaries_strictly_above": "37/5000",
            "J2_at_zero_auxiliaries_lower_bound": str(j2),
        },
    }, indent=2))


if __name__ == "__main__":
    main()
