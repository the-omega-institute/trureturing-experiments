"""用 Arb 核对有序权总权锐界和反序双层的曲率反例。"""

import json
from fractions import Fraction as Q
from math import factorial, prod

from flint import arb, ctx


DENOMINATOR = 10**12


def ball(value):
    return arb(value.numerator) / value.denominator


def ticks(value):
    scaled = DENOMINATOR * value
    return [
        int(scaled.lower().fmpq().floor()),
        int(scaled.upper().fmpq().ceil()),
    ]


class Kernels:
    def __init__(self, nodes, layers):
        self.order = len(nodes) - 1
        coefficients = [
            1 / prod(t - s for s in nodes if s != t) for t in nodes
        ]
        assert [
            sum(l * t**k for l, t in zip(coefficients, nodes))
            for k in range(self.order + 1)
        ] == [0] * self.order + [1]
        self.nodes = tuple(zip(map(ball, nodes), map(ball, coefficients)))

        weights = {}
        for z, newton, vacuum in layers:
            previous_n, previous_v = weights.get(z, (0, 0))
            weights[z] = previous_n + newton, previous_v + vacuum
        self.layers = [
            (ball(z), (ball(a), ball(b))) for z, (a, b) in sorted(weights.items()) if z > 0
        ]
        self.factors = []
        moments = []
        for j in (1, 2):
            # 零质量层在 H_j 中与 t 无关，已被精确除差消去。
            sj = sum(w[j - 1] * z**j for z, w in self.layers)
            sigma = sum(l * t**j * t.log() for t, l in self.nodes)
            m = self.order - j
            dj = factorial(self.order) * sigma / (
                (-1)**(m - 1) * factorial(j) * factorial(m - 1)
            )
            assert sj > 0 and dj > 0
            self.factors.append((-1)**(j + 1) * factorial(j) / (sj * sigma))
            moments.append(sj * dj)
        self.c = moments[1] / ((self.order - 2) * moments[0])

    def evaluate(self, y):
        # 原读数 H_j 与其前两阶截止导数分别直接作除差。
        values = []
        for j, factor in enumerate(self.factors, start=1):
            value, first, second = arb(0), arb(0), arb(0)
            for z, weights in self.layers:
                for t, coefficient in self.nodes:
                    x = z * t * y
                    weight = coefficient * weights[j - 1]
                    exponential = weight * (-x).exp()
                    value += weight * x.expint(j + 1)
                    first -= exponential
                    second += (j + 1 + x) * exponential
            values.append((
                factor * value / y**j,
                factor * first / y**(j + 1),
                factor * second / y**(j + 2),
            ))
        return values

    def simplex_ratio(self, y):
        # A(x)=(-1)^n n! [t_0,...,t_n] exp(-x t)/x^n。
        numerator, denominator = arb(0), arb(0)
        n = self.order
        for z, (a, b) in self.layers:
            x = z * y
            difference = sum(l * (-x * t).exp() for t, l in self.nodes)
            laplace = (-1)**n * factorial(n) * difference / x**n
            assert laplace > 0
            numerator += a * z**n * laplace
            denominator += b * z**n * laplace
        return self.c * y * numerator / denominator


def readout(kernels, y):
    (u, du, ddu), (v, dv, ddv) = kernels.evaluate(y)
    assert u > 0 and v > 0 and du < 0 and dv < 0
    ratio = du / dv
    assert ratio.overlaps(kernels.simplex_ratio(y))
    return u, v, ratio, (ddu - ratio * ddv) / dv


def mass_candidates(kernels, a, b, newton, vacuum, concave):
    report_n, report_v = ball(newton), ball(vacuum)
    rho = report_n / report_v
    ua, va, _, _ = readout(kernels, ball(a))
    ub, vb, _, _ = readout(kernels, ball(b))
    assert ua / va < rho < ub / vb
    lo, hi = a, b
    for _ in range(72):
        mid = (lo + hi) / 2
        u, v, _, _ = readout(kernels, ball(mid))
        residual = u - rho * v
        if residual < 0:
            lo = mid
        else:
            assert residual > 0
            hi = mid

    ystar = ball(lo).union(ball(hi))
    (ustar, _, _), (vstar, _, _) = kernels.evaluate(ystar)
    determinant = va * ub - vb * ua
    assert determinant > 0
    wa = (report_v * ub - report_n * vb) / determinant
    wb = (report_n * va - report_v * ua) / determinant
    single = report_v / vstar
    endpoints = wa + wb
    assert wa > 0 and wb > 0
    assert (wa * ua + wb * ub).contains(report_n)
    assert (wa * va + wb * vb).contains(report_v)
    assert (single * ustar).contains(report_n)
    assert (single * vstar).contains(report_v)
    low, high = (single, endpoints) if concave else (endpoints, single)
    assert report_v / va < low < high < report_v / vb
    return {
        "reports_NV": [str(newton), str(vacuum)],
        "single_location": ticks(ystar),
        "single_mass": ticks(single),
        "endpoint_weights": [ticks(wa), ticks(wb)],
        "endpoint_mass": ticks(endpoints),
        "sharp_mass_bounds": [ticks(low), ticks(high)],
    }


def reversed_derivative(kernels, y):
    # 等距节点下 b_2 z_2^3 A(z_2 y) / (b_1 z_1^3 A(z_1 y))。
    exp_neg_y = (-y).exp()
    odds = 64 * exp_neg_y * (1 + exp_neg_y)**3
    p = odds / (1 + odds)
    dlog_odds = -1 - 3 * exp_neg_y / (1 + exp_neg_y)
    return kernels.c * (1 + 8 * p + 8 * y * p * (1 - p) * dlog_odds)


def main():
    if not __debug__:
        raise RuntimeError("区间复算须启用断言")
    ctx.prec = 256
    ordered = Kernels(
        (Q(1), Q(4, 3), Q(7, 4), Q(2)),
        ((Q(0), Q(13), Q(17)), (Q(1, 4), Q(1, 2), Q(3, 4)),
         (Q(1, 4), Q(3, 2), Q(1, 4)), (Q(1, 2), Q(1), Q(1))),
    )
    assert readout(ordered, ball(Q(5, 4)))[3] > 0
    ordered_result = mass_candidates(ordered, Q(1), Q(3, 2), Q(19, 20), Q(1, 2), True)

    reversed_weights = Kernels(
        tuple(map(Q, (1, 2, 3, 4))),
        ((Q(1), Q(1), Q(1)), (Q(2), Q(576), Q(64))),
    )
    point_derivatives = []
    for point, sign in ((1, 1), (4, -1), (10, 1)):
        y = arb(point)
        u, v, ratio, derivative = readout(reversed_weights, y)
        assert derivative.overlaps(reversed_derivative(reversed_weights, y))
        assert sign * derivative > 0
        if point == 4:
            assert u - v * ratio < 0
        point_derivatives.append(ticks(derivative))

    a, b = Q(79, 10), Q(81, 10)
    u, v, ratio, _ = readout(reversed_weights, ball(a))
    difference = u / v - ratio
    assert difference > 0
    # 用有理端点闭区间覆盖全带，排除采样点之间的曲率换号。
    cells = 200
    derivatives = []
    for k in range(cells):
        lo = a + (b - a) * k / cells
        hi = a + (b - a) * (k + 1) / cells
        derivative = reversed_derivative(reversed_weights, ball(lo).union(ball(hi)))
        assert derivative < 0
        derivatives.append(ticks(derivative))
    reversed_result = mass_candidates(
        reversed_weights, a, b, Q(243, 50 * 10**9), Q(1, 10**9), False,
    )
    reversed_result.update({
        "points": [1, 4, 10],
        "point_R_prime": point_derivatives,
        "convex_band": [str(a), str(b)],
        "band_R_prime": [min(lo for lo, _ in derivatives), max(hi for _, hi in derivatives)],
        "U_over_V_minus_R_at_band_left": ticks(difference),
        "band_cells": cells,
    })
    print(json.dumps({
        "denominator": DENOMINATOR,
        "ordered": ordered_result,
        "reversed": reversed_result,
    }, separators=(",", ":")))


if __name__ == "__main__":
    main()
