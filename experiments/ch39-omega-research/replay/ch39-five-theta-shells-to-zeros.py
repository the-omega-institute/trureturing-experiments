#!/usr/bin/env python3
"""Certify the first 36 Riemann zeros by theta Mellin sums and Arb balls."""

from argparse import ArgumentParser
from fractions import Fraction
from math import comb, factorial
import json
import platform

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx, fmpq


HEIGHT = 116
SCALE = 1 << 36
SCAN_STEP = SCALE // 4
CAUCHY_RADIUS = 12
HALF = arb(1) / 2


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def encode(ball):
    """Encode the outward-rounded endpoints as exact binary rationals."""
    return [list(map(int, bound.man_exp())) for bound in (ball.lower(), ball.upper())]


class ThetaMellin:
    def __init__(self, shells):
        pi = arb.pi()
        self.terms = []
        for n in range(1, shells + 1):
            x = pi * (n * n)
            self.terms.append((acb(x), x.log()))
        first_omitted = shells + 1
        x = pi * (first_omitted * first_omitted)
        ratio = (-pi * (2 * first_omitted + 1)).exp()
        # For -1 <= Re(s) <= 2 both real Mellin orders are at most 1.
        self.tail = 2 * (-x).exp() / (x * (1 - ratio))
        self.tail_ball = arb(0, self.tail.upper())

    def sum_shells(self, order):
        return sum(x.gamma_upper(order) * (-order * log_x).exp()
                   for x, log_x in self.terms)

    def real_on_line(self, height):
        s = acb(HALF, height)
        pole_term = -1 / (height * height + arb(1) / 4)
        return pole_term + 2 * self.sum_shells(s / 2).real + self.tail_ball

    def theta_sum(self, s):
        total = self.sum_shells(s / 2) + self.sum_shells((1 - s) / 2)
        return total + acb(self.tail_ball, self.tail_ball)

    def completed(self, s):
        return 1 / (s * (s - 1)) + self.theta_sum(s)

    def xi(self, s):
        return (1 + s * (s - 1) * self.theta_sum(s)) / 2


def find_sign_cells(theta):
    def value(index):
        return theta.real_on_line(arb(index) / SCALE)

    def sign(ball, index):
        require(ball.is_finite() and not ball.contains(0),
                f"five-shell sign unresolved at {index}/{SCALE}: {ball}")
        return 1 if ball > 0 else -1

    cells = []
    scan_signs = []
    min_endpoint = None
    for right in range(0, HEIGHT * SCALE + 1, SCAN_STEP):
        right_value = value(right)
        right_sign = sign(right_value, right)
        if scan_signs and scan_signs[-1] != right_sign:
            a, b = right - SCAN_STEP, right
            va, vb = previous_value, right_value
            left_sign = scan_signs[-1]
            while b - a > 1:
                middle = (a + b) // 2
                test_value = value(middle)
                if sign(test_value, middle) == left_sign:
                    a, va = middle, test_value
                else:
                    b, vb = middle, test_value
            require(not cells or cells[-1]["k"] + 1 < a, "root cells overlap")
            margin = min(abs(va).lower(), abs(vb).lower())
            min_endpoint = margin if min_endpoint is None else min(min_endpoint, margin)
            cells.append({"k": a, "signs": [left_sign, right_sign],
                          "lambda_at_endpoints": [encode(va), encode(vb)]})
        previous_value = right_value
        scan_signs.append(right_sign)
    require(cells, "scan produced no sign changes")
    return cells, scan_signs, min_endpoint


def bernstein_weights(degree):
    """Convert values at u=j/degree to exact Lagrange-Bernstein weights."""
    rows = [[] for _ in range(degree + 1)]
    for node in range(degree + 1):
        polynomial = [1]
        for root in range(degree + 1):
            if root == node:
                continue
            shifted = [0] + polynomial
            for index, coefficient in enumerate(polynomial):
                shifted[index] -= root * coefficient
            polynomial = shifted
        denominator = (-1)**(degree - node) * factorial(node) * factorial(degree - node)
        # Substitute x=degree*u, then use u^k=sum_i C(i,k)/C(degree,k) B_i(u).
        scaled = [Fraction(coefficient * degree**k, denominator * comb(degree, k))
                  for k, coefficient in enumerate(polynomial)]
        for i, row in enumerate(rows):
            coefficient = sum(scaled[k] * comb(i, k) for k in range(i + 1))
            row.append(arb(fmpq(coefficient.numerator, coefficient.denominator)))
    return rows


def certify_path(function, points, weights, width, cauchy_bound):
    """Enclose every panel in an open half-plane and lift its phase."""
    degree = len(weights) - 1
    # Each real coordinate has the real Lagrange error bound by Cauchy.
    error = 2 * cauchy_bound * (width / CAUCHY_RADIUS)**(degree + 1)
    argument = arb(0)
    min_projection = None
    start = function(points[0])
    for left, right in zip(points, points[1:]):
        step = (right - left) / degree
        end = function(right)
        values = [start] + [function(left + step * j) for j in range(1, degree)] + [end]
        direction = values[degree // 2].mid().conjugate()
        require(abs(direction) > 0, f"zero panel direction between {left} and {right}")
        direction /= abs(direction)
        projections = [(direction * value).real for value in values]
        for row in weights:
            projection = sum(weight * value for weight, value in zip(row, projections))
            margin = (projection - error).lower()
            require(margin > 0, f"half-plane unresolved between {left} and {right}: {margin}")
            min_projection = margin if min_projection is None else min(margin, min_projection)
        # The projected endpoints lie in the same open right half-plane.
        argument += (direction * end).arg() - (direction * start).arg()
        start = end
    return argument, {
        "panels": len(points) - 1,
        "degree": degree,
        "complex_interpolation_error": encode(error),
        "projection_margin_lower": encode(min_projection),
        "argument_increment_radians": encode(argument),
    }


def horizontal_points(panels):
    return [acb(2 - (arb(3) * j) / (2 * panels), HEIGHT) for j in range(panels + 1)]


def count_with_gamma():
    theta = ThetaMellin(6)
    points = horizontal_points(6)
    start = points[0]
    log_factor = (start / 2).lgamma() - (start / 2) * arb.pi().log()
    dirichlet_ratio = theta.completed(start) / log_factor.exp()
    require(dirichlet_ratio.real > 0, "endpoint Re(zeta(2+iT)) is unresolved")
    top_angle, panel_certificate = certify_path(
        theta.completed, points, bernstein_weights(26), arb(1) / 4, 2)
    # s(s-1) has phase pi at the critical line when reached from the right.
    count = 1 + (log_factor.imag + dirichlet_ratio.arg() + top_angle) / arb.pi()
    return count, {"shells": 6, "top_lambda": panel_certificate,
                   "normalized_argument": encode(count)}


def count_with_xi():
    theta = ThetaMellin(7)
    weights = bernstein_weights(32)
    right_edge = [acb(2, arb(j) / 2) for j in range(2 * HEIGHT + 1)]
    right_angle, right_certificate = certify_path(
        theta.xi, right_edge, weights, arb(1) / 2, 1 << 14)
    top_angle, top_certificate = certify_path(
        theta.xi, horizontal_points(3), weights, arb(1) / 2, 1 << 14)
    count = (right_angle + top_angle) / arb.pi()
    return count, {"shells": 7, "right_xi": right_certificate, "top_xi": top_certificate,
                   "normalized_argument": encode(count)}


def clock_transfer(cells):
    tau = 2 * arb.pi()
    arc_lengths = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    slopes = [(arc - arc_lengths[0]) / tau for arc in arc_lengths[1:]]
    specifications = (
        (35, 65536, (22133, 21566), (22136, 21569)),
        (36, 262144, (130586, 133998), (130589, 134001)),
    )
    result = {}
    for index, denominator, left, right in specifications:
        k = cells[index - 1]["k"]
        height = arb(2 * k + 1, 1) / (2 * SCALE)
        phases, margins = [], []
        for slope, lo, hi in zip(slopes, left, right):
            turns = slope * height
            period = turns.floor().unique_fmpz()
            require(period is not None, "clock cell crosses an integer")
            phase = turns - period
            margin = min((phase - arb(lo) / denominator).lower(),
                         (arb(hi) / denominator - phase).lower())
            require(margin > 0, f"clock cell for zero {index} missed its fixed box")
            phases.append(encode(phase))
            margins.append(encode(margin))
        result[str(index)] = {"absolute_height": encode(height), "phase_turns": phases,
                              "fixed_box_denominator": denominator,
                              "fixed_box_numerators": list(zip(left, right)),
                              "box_margin_lower_turns": margins}
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=360, help="Arb working precision")
    args = parser.parse_args()
    ctx.prec = args.bits
    ctx.threads = 1

    five_shells = ThetaMellin(5)
    cells, scan_signs, min_endpoint = find_sign_cells(five_shells)
    gamma_count, gamma_certificate = count_with_gamma()
    xi_count, xi_certificate = count_with_xi()
    count = len(cells)
    for estimate in (gamma_count, xi_count):
        require(estimate.unique_fmpz() == count and abs(estimate - count) < arb(1) / 4,
                f"full-band count {estimate} disagrees with {count} sign cells")
    require(count == 36, f"unexpected count for height {HEIGHT}: {count}")
    for index, cell in enumerate(cells, start=1):
        cell["index"] = index
        cell["multiplicity"] = 1
    print(json.dumps({
        "height": HEIGHT, "N": count, "precision_bits": ctx.prec,
        "versions": {"python": platform.python_version(), "python_flint": __version__,
                     "flint": __FLINT_VERSION__},
        "grid_denominator": SCALE, "scan_step_denominator": 4,
        "scan_signs": scan_signs, "line_shells": 5,
        "line_tail_bound": encode(five_shells.tail),
        "endpoint_abs_lambda_lower": encode(min_endpoint),
        "cells": cells, "six_shell_gamma_count": gamma_certificate,
        "seven_shell_xi_winding_count": xi_certificate,
        "clock_transfer": clock_transfer(cells),
    }, separators=(",", ":")))


if __name__ == "__main__":
    main()
