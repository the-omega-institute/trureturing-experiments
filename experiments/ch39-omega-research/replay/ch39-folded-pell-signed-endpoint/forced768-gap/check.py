"""Check analytic derivatives and exact claims from the fixed-suffix replay."""
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from sympy import Matrix, Rational, diff, lambdify, symbols, __version__

import transfer as m

result = json.loads(Path(sys.argv[1]).read_text())
ratio, p, t, h, e, c = symbols("R p t h e c", real=True)
weight = ratio**2 / (1 + ratio**2)
variables = (ratio, p, t, h)
a, b = map(Q, result["eta_closed"])
checked = 0

for row in "123":
    sign = -1 if row == "2" else 1
    if row == "3":
        A, D, J, G = 1, c, t, h
        log_gradient = 0
    else:
        A = (1 - e) / (1 + e * t)
        D = (1 + sign * e * h) / (1 + e * t)
        J = (e + t) / (1 + e * t)
        G = (e + sign * h) / (1 + sign * e * h)
        log_gradient = diff(D / A, h) / (D / A)
    y = (1 - p) * weight * D**2
    z = (1 - p) * ((1 - weight) * A**2 + weight * D**2)
    outputs = Matrix([(1 - z)**2 / (1 + z)**2, (J**2 + G**2 * y) / (1 + z), sign * J * G])
    jacobian = outputs.jacobian(variables)
    entries = [jacobian[i, j] * (ratio if j == 0 else 1) for i in range(3) for j in range(4)]
    exact = lambdify((*variables, e, c), entries + [log_gradient], modules="sympy", cse=True)
    for cell in range(0, 768, 7):
        box = [m.I(*ends) for ends in result["all_path_boxes"][cell]]
        point = [(span.lo + span.hi) // 2 for span in box]
        eta = (a + b) / 2
        er, cr = eta / (2 - eta), 1 - eta
        values = [Rational(value, m.D) for value in point]
        expected = exact(*values, Rational(er.numerator, er.denominator), Rational(cr.numerator, cr.denominator))
        observed, inc = m.partials([m.I(value, value) for value in point], row,
                                   m.enclosure((cr, cr)), m.enclosure((er, er)))
        bounds = [span for line in observed for span in line] + [inc[2]]
        for value, interval in zip(expected, bounds, strict=True):
            assert interval.lo <= value * m.D <= interval.hi, (cell, row, value, interval)
            checked += 1

gap = Q(result["global_gap_upper"])
assert gap < Q(11, 10**889)
assert Q(result["score_excess_upper_at_tau"]) < Q(214, 10**890)
assert Q(result["phase_squared_radius_at_tau"]) < Q(134, 10**446)**2
assert result["smallest_matched_divisor_lower_numerator"] > Q(99997, 100000) * m.D
assert Q(result["pure_inlet_minus_comparator_log_score"][0]) > Q(56, 10**873)
assert Q(result["high_p_inlet_minus_comparator_log_score"][1]) < -Q(87, 10**872)
assert Path("inputs/r643-scope.exit").read_bytes() == b"0\n"
assert json.loads(Path("inputs/r643-ledger.json").read_text())["r643_cap"] == 161_944_095_804
print(json.dumps({
    "sympy": __version__,
    "exact_derivative_comparisons": checked,
    "global_gap_strict_upper": "1.10e-888",
    "squared_score_overshoot_strict_upper_at_tail_crossing": "2.14e-888",
    "whole_itinerary_optimizer_log_ratio_radius": "1.34e-444",
    "matched_denominator_lower": "0.99997",
    "pure_inlet_log_score_gain_lower": "5.6e-872",
    "high_p_inlet_log_score_gain_upper": "-8.7e-871",
}, indent=2))
