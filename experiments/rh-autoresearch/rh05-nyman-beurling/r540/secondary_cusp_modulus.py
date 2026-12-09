"""Exact local logarithmic modulus constants on the unchanged terminal box.

The complete one-step reciprocity and original physical force are analytic
premises. Rational arithmetic and directed evaluations do not prove those
premises, acquire roots, or constitute Lean/kernel verification.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 320
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(value, label):
    assert value, label
    COUNTS[label] += 1


def ball(x):
    return arb(x.numerator) / x.denominator


def outward(x):
    return [x.lower().str(65), x.upper().str(65)]


def frac(x):
    return f"{x.numerator}/{x.denominator}"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


prior_path = HERE.parent / "r521" / "complete_two_step.json"
prior = json.loads(prior_path.read_text())
lo, hi = map(F, prior["terminal_s_box"])
original = lo, hi
K0 = 13 * 10**4045
check(arb(prior["conditional_two_step_force_K2"]) > arb(K0),
      "retained_original_force_lower_bound")

# Collect only the genuinely common digits. The last box will be inverted
# without subtracting an integer, so crossing integer seams is allowed.
boxes, digits = [], []
ma, mb, mc, md = 1, 0, 0, 1
while (1 / lo).__floor__() == (1 / hi).__floor__():
    digit = (1 / lo).__floor__()
    boxes.append((lo, hi))
    digits.append(digit)
    ma, mb, mc, md = mb, ma + digit * mb, md, mc + digit * md
    lo, hi = 1 / hi - digit, 1 / lo - digit
    check(0 < lo < hi < 1, "nondegenerate_common_inverse_box")
    check(ma * md - mb * mc == (-1)**len(digits),
          "unimodular_inverse_prefix")
boxes.append((lo, hi))
check(len(digits) == 14, "exact_common_depth")
check((1 / hi).__floor__() == 27 and (1 / lo).__floor__() == 65,
      "digit_free_final_crossings")

# Analytic proof supplies |C'| <= 1/a+5 and |f| < 1/4. All subsequent
# coefficient calculations are exact rational operations.
coef, linear = F(1), F(3, 2)
for a, b in reversed(boxes):
    coef, linear = b * coef, 1 / a + 5 + F(3, 4) * b*b + b * linear
lower_product = F(1)
for a, b in boxes:
    lower_product *= a
tau = lower_product**2
check(tau > F(1, 10**20), "source_modulus_gap_cutoff")
check(linear < 13, "complete_linear_correction_bound")
check((K0 - linear) / coef > 166 * 10**4053,
      "strict_actual_pair_exponent")

# Shortest denominator in the full unchanged interval, not just in a
# sampled subset. Terminal p/r < 1/27 implies r >= 27p+1 >= 28.
check(lo < F(1, 28) < hi < F(1, 27),
      "shortest_terminal_rational_domain")
shortest = F(ma + 28*mb, mc + 28*md)
check(shortest == F(253213163, 1337468359),
      "same_full_box_shortest_cusp")
check(original[0] < shortest < original[1], "shortest_cusp_in_original_box")
check(coef * shortest.denominator < F(21, 20),
      "within_five_percent_of_unavoidable_log_coefficient")
check(coef * shortest.denominator > 1, "cusp_lower_bound_respected")

# Exact derivative and quadratic-drift identities used in the analytic
# estimate, with independent arbitrary functions rather than Phi'.
t, kappa, beta = sp.symbols("t kappa beta", positive=True)
D = beta - t * (sp.log(1/t) + 1-kappa) - t*t/2
check(sp.simplify(sp.diff(D, t) - (sp.log(t)+kappa-t)) == 0,
      "literal_smooth_correction_sign")
x, z = sp.symbols("x z", positive=True)
check(sp.cancel((1/x-1/z)-(z-x)/(x*z)) == 0,
      "exact_digit_free_gap")
check(sp.cancel((z**3-x**3)/(z-x)-(z*z+z*x+x*x)) == 0,
      "exact_cubic_weight_drift")

# Endpoint-pair tests at the actual final digit split. The small rational
# gaps satisfy the common original cutoff, but include integer crossings
# after the final inversion. No artificial original physical roots are used.
crossings = 0
for digit in range(28, 66):
    u = F(1, digit)
    if not lo < u < hi:
        continue
    eps = min(u-lo, hi-u, F(1, 10**25)) / 3
    v, w = u-eps, u+eps
    iv, iw = v, w
    for digit0 in reversed(digits):
        iv, iw = 1/(digit0+iv), 1/(digit0+iw)
    left, right = sorted((iv, iw))
    gap = right-left
    check(0 < gap < tau, "same_box_pair_below_literal_cutoff")
    check(original[0] < left < right < original[1], "same_original_box_pair")
    check((1/v).__floor__() != (1/w).__floor__(), "last_inversion_crosses_seam")
    check(1/v-1/w < 1, "crossing_transformed_gap_below_one")
    check(tau*(1/v-1/w) < gap, "conservative_total_inverse_gap_bound")
    crossings += 1
check(crossings > 30, "many_secondary_cusps_retained")

review_path = HERE / "review" / "force_descent_review.json"
review = json.loads(review_path.read_text())
for key, val in (
    ("digit_free_local_log_coefficient", coef),
    ("digit_free_local_linear_coefficient", linear),
    ("digit_free_gap_cutoff", tau),
):
    check(arb(review[key]).overlaps(ball(val)), "independent_directed_value_agrees")
check(review["minimal_denominator_cusp"] == frac(shortest),
      "independent_shortest_cusp_agrees")

result = {
    "scope": "conditional written mathematics; no Lean/kernel verification",
    "fixed_repository_input": "dd8e12193bc8a89a26ed7afc7c7b418391651b17",
    "r521_result_sha256": digest(prior_path),
    "original_terminal_interval": list(map(frac, original)),
    "common_digits": digits,
    "common_inverse_prefix_matrix": [[ma, mb], [mc, md]],
    "final_digit_free_interval": [frac(lo), frac(hi)],
    "log_coefficient_exact": frac(coef),
    "linear_coefficient_exact": frac(linear),
    "gap_cutoff_exact": frac(tau),
    "log_coefficient_outward": outward(ball(coef)),
    "linear_coefficient_outward": outward(ball(linear)),
    "gap_cutoff_outward": outward(ball(tau)),
    "smallest_denominator_cusp": frac(shortest),
    "necessary_log_coefficient_outward": outward(1/arb(shortest.denominator)),
    "ratio_to_unavoidable_coefficient_outward": outward(ball(coef)*shortest.denominator),
    "exponent_lower_expression": "166*10^4053",
    "force_lower_expression": "13*10^4045",
    "exponent_coefficient_at_10_power_4055": outward(13/(ball(coef)*10**10)),
    "all_integer_crossing_controls": crossings,
    "actual_physical_root_acquired": False,
    "uniqueness_proved": False,
    "analytic_suppliers_compiled": False,
    "source_tail_omitted": False,
    "assertions": dict(COUNTS),
    "total_assertions": sum(COUNTS.values()),
}
output = HERE / "secondary_cusp_modulus.json"
output.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps({k: result[k] for k in (
    "log_coefficient_outward", "linear_coefficient_outward", "gap_cutoff_outward",
    "smallest_denominator_cusp", "ratio_to_unavoidable_coefficient_outward",
    "all_integer_crossing_controls", "total_assertions")}))
