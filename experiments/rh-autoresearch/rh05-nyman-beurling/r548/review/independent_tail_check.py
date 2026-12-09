"""Independent finite audit of r548 (Python 3.12, python-flint 0.8.0).

Does not import or run the producer.  Mellin acquisition uses the OTHER
integral on printed p219, zeta(s)^2 Gamma(s), on the positive half-contour.
BBLS controls integrate the periodic fractional-part source against trigamma;
they do not use cotangent reciprocity to supply the reference height.
Only this directory is written.  This is neither formal acceptance nor a
certificate about original roots. Run from any working directory with
--primary-pdf PATH pointing to the publisher's Period functions and cotangent
sums PDF, DOI 10.2140/ant.2013.7.215. Its expected digest is checked below.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
import json
import sys
import time
import argparse

import flint
from flint import acb, arb, ctx

assert sys.version_info[:2] == (3, 12), sys.version
assert flint.__version__ == "0.8.0", flint.__version__
sys.set_int_max_str_digits(100000)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--primary-pdf", type=Path, required=True)
PDF = parser.parse_args().primary_pdf
COUNTS = Counter()
NODES = {}
PI = arb.pi()
KAPPA = (2 * PI).log() - arb.const_euler()
MAJORANT = 18 / PI**2 * (1 / (2 * PI) + 1 / PI**2)


def require(condition, label):
    if not condition:
        raise AssertionError(label)
    COUNTS[label] += 1


def ball(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


def display(x, digits=36):
    return x.str(digits)


def ceil_log2(n):
    return (n - 1).bit_length()


def data(h, k):
    """Quotients and remainders, cross-checked by backward reconstruction."""
    assert 0 < h < k and gcd(h, k) == 1
    rem, quot = [k, h], []
    while rem[-1]:
        a, r = divmod(rem[-2], rem[-1])
        quot.append(a)
        rem.append(r)
    backward = [0, 1]
    for a in reversed(quot):
        backward.append(a * backward[-1] + backward[-2])
    assert list(reversed(backward)) == rem
    return list(zip(rem[1:-1], rem[:-2])), quot


@cache
def literal_C(h, k):
    """The full finite definition: no reciprocity, quadrature, or reduction
    of individual angles modulo pi.  Unit denominator is an empty sum.
    """
    if k == 1:
        return arb(0)
    h %= k
    assert 0 < h < k and gcd(h, k) == 1
    total = arb(0)
    for m in range(1, k):
        theta = PI * (m * h) / k
        total += m * theta.cos() / theta.sin()
    return -total / (k * k)


def literal_V(a, b):
    return sum((arb((a * j) % b) / b * (PI * j / b).cot()
                for j in range(1, b)), arb(0))


def E(h, k):
    # Separate integer logarithms instead of the producer's ratio logarithm.
    return (arb(1) / (h * k)
            - ((2 * PI).log() + arb(h).log() - arb(k).log()
               - arb.const_euler()) / h) / PI


def tail(x, T):
    return (18 / PI**2 * ball(x).sqrt() * (-PI * T).exp()
            * ((arb(T) + arb(1) / 2) / PI + 1 / PI**2))


@cache
def mellin(x):
    x = F(x)
    logscale = (2 * PI * ball(x)).log()

    def other_integrand(t, analytic):
        # Meromorphic functions only: balls containing poles are nonfinite.
        s = acb(-arb(1) / 2) + acb(0, 1) * t
        return (s.zeta()**2 * s.gamma() * (-s * logscale).exp()
                / (PI * s / 2).sin())

    T = 24
    raw = acb.integral(other_integrand, 0, T,
                       abs_tol=arb(2)**-90, rel_tol=arb(2)**-90,
                       eval_limit=150000, depth_limit=30)
    require(raw.is_finite(), "independent_gamma_quadrature_finite")
    finite = 2 * raw.real / PI
    omitted = tail(x, T)
    result = finite + arb(0, omitted.upper())
    require(result.rad() < arb(2)**-76, "independent_complete_node_radius")
    # A direct finite cotangent reference, including the terminal h=1 case.
    h, k = x.numerator, x.denominator
    reference = k * (literal_C(h, k) + literal_C(k % h, h) - E(h, k))
    require(result.contains(reference), "mellin_contains_literal_reciprocity_reference")
    require(abs(reference) < MAJORANT * ball(x).sqrt(),
            "sqrt_bound_against_literal_cotangent_reference")
    NODES[str(x)] = {
        "g": display(result, 48),
        "finite_quadrature_radius": display(finite.rad()),
        "both_signs_tail_T24": display(omitted),
        "finite_cotangent_reference": display(reference, 48),
    }
    return result


def denominator_tests():
    # Exhaust every prefix, rather than the producer's three sampled prefixes.
    worst = F(0)
    cases = [(h, k) for k in range(2, 241) for h in range(1, k)
             if gcd(h, k) == 1]
    f0, f1 = 1, 2
    for _ in range(96):
        cases.append((f0, f1))
        f0, f1 = f1, f0 + f1
    for h, k in cases:
        levels, _ = data(h, k)
        denominators = [b for _, b in levels]
        require(levels[-1][0] == 1 and denominators[-1] >= 2,
                "terminal_h1_and_nonterminal_denominator_ge2")
        require(len(levels) <= 2 * ceil_log2(k), "total_level_count")
        total = F(0)
        for j, denominator in enumerate(denominators):
            if j >= 2:
                require(denominators[j - 2] > 2 * denominator,
                        "strict_two_step_growth")
            total += F(1, denominator)
            scaled = total * denominator
            worst = max(worst, scaled)
            require(scaled < 4, "exact_all_prefix_reciprocal_sum")
        require(total < 2, "exact_whole_chain_reciprocal_sum")
        for B in (2, 4, 16, 64, 256):
            retained = [(a, b) for a, b in levels if b <= B]
            require(len(retained) <= 2 * ceil_log2(B), "retained_level_count")
            require(all(F(1, B) <= F(a, b) < 1 for a, b in retained),
                    "retained_ratio_range")
    # Exact requested-p allocation, including arithmetic and both error sums.
    for p in (0, 1, 2, 16, 32, 80, 1000):
        B = 2**(p + 4)
        A, epsilon = F(1, 2**(p + 2)), F(1, 2**(p + 4))
        require(A + F(2, B) + 2 * epsilon == F(1, 2**(p + 1)),
                "exact_p_allocation_ceiling_with_strict_tail_slack")
    return {"coprime_and_fibonacci_cases": len(cases),
            "largest_exact_q_times_prefix_sum": str(worst)}


def primary_controls():
    require(sha256(PDF.read_bytes()).hexdigest() ==
            "36cbf6338547575a1713770e16fe000dfcf6823ef9db840fe4ed966644969d16",
            "publisher_pdf_identity")
    require(MAJORANT < arb(1) / 2, "global_constant_strictly_below_half")
    # Check the functional-equation factor with actual gamma evaluation.
    for t in (F(0), F(1, 3), F(2), F(9)):
        s = acb(-arb(1) / 2, ball(t))
        chi = (2**s * PI**(s - 1) * (PI * s / 2).sin()
               * (1 - s).gamma())
        expected = (ball(t)**2 + arb(1) / 4).sqrt() / (2 * PI)
        require(abs(chi).overlaps(expected), "chi_modulus_from_gamma")
        require(abs((PI * s).sin()).overlaps((PI * ball(t)).cosh()),
                "sine_modulus_direct")
        first = s.zeta()**2 * s.gamma() * (2 * PI)**(-s) / (PI * s / 2).sin()
        second = s.zeta() * (1 - s).zeta() / (PI * s).sin()
        require(first.overlaps(second), "two_publisher_mellin_integrands_agree")
    require(arb(3).zeta() > 1, "zeta_sanity")
    require((arb(3) / 2).zeta() < 3, "zeta_three_halves_majorant")


def finite_enclosure(h, k, J):
    levels, _ = data(h, k)
    base, epsilon = arb(0), arb(0)
    for j, (a, b) in enumerate(levels):
        base += (-1)**j * E(a, b)
        if j >= J:
            g = mellin(F(a, b))
            base += (-1)**j * g.mid() / b
            epsilon += g.rad() / b
    discarded = arb(2) / levels[J - 1][1] if J else arb(0)
    radius = base.rad() + epsilon + discarded
    target = base.mid() + arb(0, radius.upper())
    actual = literal_C(h, k)
    require(target.contains(actual), "actual_finite_sum_whole_prefix_containment")
    require(abs(actual - base.mid()) < radius,
            "actual_finite_sum_complete_error_limit")
    return target, base.rad(), epsilon, discarded


def finite_sum_tests(producer):
    # Every producer Mellin node is checked by the other integral AND by
    # independently evaluated finite cotangent sums, not accepted as data truth.
    for node in producer.get("mellin_acquisitions", []):
        x = F(node["x"])
        independent = mellin(x)
        saved = arb(node["g"])
        require(saved.contains(independent), "producer_g_contains_independent_value")
        require(arb(node["complete_mellin_tail"]).overlaps(tail(x, 18)),
                "producer_T18_both_signs_tail_value")
        qr = arb(node["quadrature_radius"])
        require(0 < qr < arb(2)**-54, "producer_nonzero_per_node_quadrature_radius")
        require(saved.rad() > qr, "producer_serialized_g_retains_quadrature_radius")
        require(saved.rad() < arb(2)**-36, "producer_default_p32_node_budget")
    fixtures = [(1, 2), (1, 3), (2, 3), (1, 4), (3, 7), (5, 13),
                (9, 25), (31, 97), (1, 1000)]
    outputs = []
    for h, k in fixtures:
        levels, _ = data(h, k)
        for J in range(len(levels) + 1):
            result, arithmetic, eps, discarded = finite_enclosure(h, k, J)
            if J == 0:
                require(arithmetic < arb(2)**-34, "finite_arithmetic_p32_allocation")
                require(result.rad() < arb(2)**-33, "finite_complete_p32_half_budget")
                outputs.append({"h": h, "k": k, "C": display(result, 45)})
        for p in (0, 2, 8, 32):
            B = 2**(p + 4)
            J = sum(b > B for _, b in levels)
            result, A, eps, omitted = finite_enclosure(h, k, J)
            require(A < arb(2)**(-p - 2), "actual_arithmetic_requested_p_budget")
            require(eps < arb(2)**(-p - 3), "actual_weighted_node_requested_p_budget")
            require(result.rad() < arb(2)**(-p - 1), "actual_complete_requested_p_budget")
    # A whole-prefix omission must keep E; dropping it fails a literal sum.
    reference = literal_C(1, 1000)
    require(abs(reference) > arb(2) / 1000, "dropping_elementary_logs_counterexample")
    require(abs(reference - E(1, 1000)) < arb(2) / 1000,
            "large_terminal_prefix_with_logs_passes")
    require(literal_C(0, 1).is_zero() and literal_V(4, 1).is_zero(),
            "unit_denominator_empty_sums")
    for entry in producer.get("small_literal_controls", []):
        actual = literal_C(entry["h"], entry["k"])
        require(arb(entry["C"]).contains(actual), "producer_C_contains_full_finite_sum")
        require(arb(entry["total_radius"]) < arb(2)**-33,
                "producer_small_complete_half_budget")
    # Missing inverse, missing outer 1/k, wrong Mellin sign all really change
    # finite examples; these are numerical negative controls, not tautologies.
    for a, b in ((2, 7), (3, 11), (4, 13), (9, 25)):
        v = literal_V(a, b)
        require(v.overlaps(-b * literal_C(pow(a, -1, b), b)),
                "literal_V_correct_inverse")
        require(not v.overlaps(-b * literal_C(a, b)), "literal_V_wrong_inverse_fails")
    g = mellin(F(3, 7))
    target = literal_C(3, 7) + literal_C(1, 3)
    require(not target.overlaps(E(3, 7) - g / 7), "wrong_g_sign_fails")
    require(not target.overlaps(E(3, 7) + g), "missing_g_denominator_fails")
    return outputs


def cotangent_height(v):
    a, b = v.numerator, v.denominator
    ca = literal_C(pow(a, -1, b), b) if b > 1 else arb(0)
    cb = literal_C(pow(b, -1, a), a) if a > 1 else arb(0)
    z = ball(v)
    return ((1 + z) * KAPPA + (1 - z) * z.log()) / (2 * z.sqrt()) + (
        PI * (b * ca + a * cb) / (2 * arb(a * b).sqrt()))


def fractional_integral_height(v):
    """A(v)/sqrt(v) directly from A(v)=int {t}{vt}/t^2 dt.

    Period b, t=b(n+x), gives A(v)=1/b int_0^1
    {b*x}{a*x} sum_(n>=0)(n+x)^(-2) dx.  Trigamma sums the
    COMPLETE infinite tail. Breakpoints are exact rationals. At zero,
    psi1(x)=1/x^2+psi1(1+x) cancels the apparent pole explicitly.
    """
    a, b = v.numerator, v.denominator
    breaks = sorted({F(j, a) for j in range(a + 1)} |
                    {F(j, b) for j in range(b + 1)})
    integral = acb(0)
    for left, right in zip(breaks, breaks[1:]):
        mid = (left + right) / 2
        m, n = (b * mid).__floor__(), (a * mid).__floor__()

        def cell(z, analytic):
            if left == 0:
                return a * b * (1 + z*z*(z + 1).polygamma(1))
            return (b*z - m) * (a*z - n) * z.polygamma(1)

        part = acb.integral(cell, ball(left), ball(right),
                            abs_tol=arb(2)**-85, rel_tol=arb(2)**-85,
                            eval_limit=50000, depth_limit=25)
        require(part.is_finite() and part.imag.contains(0),
                "fractional_source_cell_quadrature")
        integral += part
    return integral.real / b / ball(v).sqrt()


def bbls_and_transport_tests():
    controls = []
    for v in (F(1), F(1, 2), F(2), F(2, 3), F(3, 7), F(5, 4), F(7, 9)):
        source = fractional_integral_height(v)
        formula = cotangent_height(v)
        require(source.contains(formula), "BBLS_normalization_against_full_source_integral")
        require(source.rad() < arb(2)**-65, "BBLS_source_quadrature_radius")
        require(cotangent_height(1/v).overlaps(formula), "BBLS_reciprocal_symmetry")
        controls.append({"v": str(v), "full_source_H": display(source, 45)})
    require(cotangent_height(F(1)).overlaps(KAPPA), "BBLS_unit_height_kappa")
    w = F(1000, 2001)
    H0 = cotangent_height(w)
    # Exact squared height coefficients rationalize all tiny differences.
    def c(z):
        return (1 + ball(z)) / (2 * ball(z).sqrt())
    def source(y):
        v = (1000*y + 1)/(2001*y + 2)
        z = (1000*y + 1)*(2001*y + 2)
        s = ball((v-w)*(1/(v*w)-1)/4)/(c(w)+c(v))
        return s, 2*ball(z).sqrt()**3, v
    for y1, y2 in ((F(1, 5), F(2, 5)), (F(1), F(2)), (F(1, 2), F(3, 2))):
        s, k1, v1 = source(y1)
        u, k2, v2 = source(y2)
        t = s-u
        require(0 < t and 0 < u < s, "same_height_positive_s_u_t")
        H1, H2 = cotangent_height(v1), cotangent_height(v2)
        delta, beta = ball(y2-y1), s/k2
        R = u*k2/(s*k1)-1
        require(R > 0, "same_height_positive_R")
        F1, F2 = k1*(H0-H1), k2*(H0-H2)
        direct = (s*H2-u*H1-t*H0)/(beta*delta)
        transported = (R*F1-(F2-F1))/delta
        require(direct.overlaps(transported), "literal_BBLS_same_T0_equation12")
        coeff = [k2/delta, (1+R)*k1/delta, t/(beta*delta)]
        require((coeff[0]-coeff[1]-coeff[2]).contains(0),
                "same_height_complete_anchor_coefficients")
        # All independent error-box corners, with a common but uncertain T0.
        radii = [F(1, 1000), F(3, 2000), F(1, 700)]
        budget = sum((a*ball(e) for a, e in zip(coeff, radii)), arb(0))
        for signs in product((-1, 1), repeat=3):
            e2, e1, e0 = [sgn*ball(e) for sgn, e in zip(signs, radii)]
            perturbation = (s*e2-u*e1-t*e0)/(beta*delta)
            require(abs(perturbation) < budget + arb(2)**-180,
                    "equation13_all_independent_error_corners")
        require(abs((-s*ball(radii[0])-u*ball(radii[1])-t*ball(radii[2])) /
                    (beta*delta)) > coeff[0]*ball(radii[0])+coeff[1]*ball(radii[1]),
                "omitted_common_T0_budget_really_fails")
    return controls


def physical_tests(producer):
    fixture_path = LANE / "r541/signed_secondary_cusp.json"
    fixture = json.loads(fixture_path.read_text())
    P, Q = (int(fixture["physical_cusp_numerator"]),
            int(fixture["physical_cusp_denominator"]))
    cusp = F(P, Q)
    ys = {"cusp": cusp, "r1": cusp+F(4, Q*Q), "r2": cusp+F(6, Q*Q)}
    heights, reports = {}, {}
    for name, y in ys.items():
        v = (1000*y+1)/(2001*y+2)
        a, b = v.numerator, v.denominator
        cvalues, parts = [], []
        for num, den in ((a, b), (b, a)):
            inverse = pow(num, -1, den)
            require(inverse*num % den == 1, "physical_exact_inverse")
            levels, quotients = data(inverse, den)
            B = 2**36
            J = sum(d > B for _, d in levels)
            base, quadrature = arb(0), arb(0)
            reciprocal_prefix = arb(0)
            for j, (h, k) in enumerate(levels):
                base += (-1)**j * E(h, k)
                if j < J:
                    reciprocal_prefix += arb(1)/k
                else:
                    g = mellin(F(h, k))
                    require(g.rad() < arb(2)**-36, "physical_node_p32_budget")
                    base += (-1)**j * g.mid()/k
                    quadrature += g.rad()/k
            q = levels[J-1][1] if J else None
            discarded = arb(2)/q if q else arb(0)
            if q:
                require(reciprocal_prefix*q < 4, "physical_whole_prefix_reciprocal_bound")
                require(MAJORANT*reciprocal_prefix < discarded,
                        "physical_complete_analytic_discarded_radius")
            arithmetic = base.rad()
            require(arithmetic < arb(2)**-34, "physical_all_logs_arithmetic_budget")
            radius = arithmetic+quadrature+discarded
            result = base.mid()+arb(0, radius.upper())
            require(result.rad() < arb(2)**-33, "physical_complete_C_p32_half_budget")
            cvalues.append(result)
            parts.append({"denominator_digits": len(str(den)), "levels": len(levels),
                          "retained_g_terms": len(levels)-J, "discarded_g_terms": J,
                          "last_discarded_denominator_bits": q.bit_length() if q else 0,
                          "C": display(result, 48), "all_log_arithmetic_radius": display(arithmetic),
                          "weighted_node_radius": display(quadrature),
                          "literal_V_radius_from_normalized_C": display(den*result.rad()),
                          "discarded_radius": display(discarded)})
        z = ball(v)
        base_H = ((1+z)*KAPPA+(1-z)*z.log())/(2*z.sqrt())
        base_H += PI*(b*cvalues[0].mid()+a*cvalues[1].mid())/(2*arb(a*b).sqrt())
        propagated = PI/2*((arb(b)/a).sqrt()*cvalues[0].rad()
                           +(arb(a)/b).sqrt()*cvalues[1].rad())
        H = base_H+arb(0, propagated.upper())
        heights[name] = H
        reports[name] = {"H": display(H, 48), "H_radius": display(H.rad()),
                         "height_arithmetic_radius": display(base_H.rad()), "parts": parts}
    for saved in producer.get("physical_rational_fixtures", []):
        name = saved["name"]
        require(arb(saved["literal_rational_height"]).contains(heights[name]),
                "producer_physical_height_contains_independent_acquisition")
        for left, right in zip(saved["parts"], reports[name]["parts"]):
            for field in ("denominator_digits", "levels", "retained_g_terms",
                          "discarded_g_terms", "last_discarded_denominator_bits"):
                require(left[field] == right[field], "producer_physical_exact_inventory")
            require(arb(left["C"]).contains(arb(right["C"])),
                    "producer_physical_C_contains_independent_acquisition")
    # Keep the actual original y and delta. Do NOT round the endpoints and
    # subtract their nearly equal height coefficients at fixed precision.
    y1, y2 = ys["r1"], ys["r2"]
    delta = y2-y1
    w = F(1000, 2001)
    v1 = (1000*y1+1)/(2001*y1+2)
    v2 = (1000*y2+1)/(2001*y2+2)
    def c(v):
        return (1+ball(v))/(2*ball(v).sqrt())
    s = ball((v1-w)*(1/(v1*w)-1)/4)/(c(w)+c(v1))
    t = ball((v2-v1)*(1-1/(v1*v2))/4)/(c(v1)+c(v2))
    z1 = (1000*y1+1)*(2001*y1+2)
    z2 = (1000*y2+1)*(2001*y2+2)
    k1, k2 = 2*ball(z1).sqrt()**3, 2*ball(z2).sqrt()**3
    ratio = (ball(z2/z1)**3).sqrt()
    k_ratio_minus_one = ball((z2-z1)*(z2*z2+z1*z2+z1*z1)/z1**3)/(ratio+1)
    R = k_ratio_minus_one-(t/s)*(1+k_ratio_minus_one)
    a2, a1, a0 = k2/ball(delta), (1+R)*k1/ball(delta), (t/s)*k2/ball(delta)
    require(R > 0 and t > 0, "physical_stable_positive_R_t")
    require((a2-a1-a0).contains(0), "physical_complete_anchor_coefficient_identity")
    require(arb('1.99')*ball(delta/y1) < R < 7*ball(delta/y1),
            "physical_R_scale_from_exact_same_height")
    require(arb('1e10751') < a2 < arb('1e10752'), "physical_amplification_actual_scale")
    quarter_bits = (4*a2).log()/arb(2).log()
    require(35719 < quarter_bits < 35720, "physical_quarter_unit_precision_bits")
    if producer:
        require(arb(producer["single_height_normalized_residual_amplification"]).contains(a2),
                "producer_amplification_independently_recomputed")
        require(arb(producer["quarter_unit_independent_height_precision_bits"]).contains(quarter_bits),
                "producer_precision_bits_independently_recomputed")
    # BOTH independent heights and the unchanged common T0 enter (13).
    T0 = cotangent_height(w)
    actual_budget = (a2*heights["r2"].rad()+a1*heights["r1"].rad()+a0*T0.rad())
    serialized_budget = arb(0)
    saved_heights = {e["name"]: e for e in producer.get("physical_rational_fixtures", [])}
    if saved_heights:
        serialized_budget = (a2*arb(saved_heights["r2"]["H_radius"])
                             +a1*arb(saved_heights["r1"]["H_radius"])+a0*T0.rad())
        require(serialized_budget > arb('1e10734'),
                "producer_absolute_height_radii_do_not_resolve_normalized_residual")
    # Under a uniform E allocation, a1+a0=a2, so the COMPLETE limit is 2*a2*E.
    full_bits = (2*a2).log()/arb(2).log()
    require(35718 < full_bits < 35719, "complete_unit_error_uniform_height_precision")
    # The p in (8) controls C, not H. Include the BBLS factors in a budget
    # inherited from C, in addition to the already computed H arithmetic.
    def H_from_C_coefficient(v):
        return PI/2*(ball(v).sqrt()+ball(1/v).sqrt())
    c_to_normalized = (a2*H_from_C_coefficient(v2)+a1*H_from_C_coefficient(v1)
                       +a0*H_from_C_coefficient(w))
    c_unit_bits = c_to_normalized.log()/arb(2).log()
    require(35719 < c_unit_bits < 35720, "complete_unit_error_uniform_C_precision")
    arithmetic_H = {name: arb(report["height_arithmetic_radius"])
                    for name, report in reports.items()}
    p32_from_C = (c_to_normalized*arb(2)**-33
                  +a2*arithmetic_H["r2"]+a1*arithmetic_H["r1"]+a0*T0.rad())
    if producer:
        require(producer["source_sha256"] == sha256(fixture_path.read_bytes()).hexdigest(),
                "producer_physical_fixture_data_identity")
    return {"fixture_data_sha256": sha256(fixture_path.read_bytes()).hexdigest(),
            "fixtures": reports, "T0_independent_literal_H": display(T0, 48),
            "R": display(R), "coefficient_H2": display(a2),
            "coefficient_H1": display(a1), "coefficient_common_T0": display(a0),
            "quarter_unit_single_height_bits": display(quarter_bits),
            "complete_unit_uniform_height_bits": display(full_bits),
            "complete_unit_uniform_C_bits_before_H_arithmetic": display(c_unit_bits),
            "complete_normalized_p32_C_budget_with_H_arithmetic": display(p32_from_C),
            "independent_acquisition_complete_normalized_radius": display(actual_budget),
            "producer_acquisition_complete_normalized_radius": display(serialized_budget),
            "original_roots_or_sign_certified": False}


def main():
    started = time.monotonic()
    producer_path = HERE.parent / "cotangent_tail.json"
    producer = json.loads(producer_path.read_text()) if producer_path.exists() else {}
    primary_controls()
    denominators = denominator_tests()
    finite = finite_sum_tests(producer)
    bbls = bbls_and_transport_tests()
    physical = physical_tests(producer)
    result = {"verdict": "PASS within written and directed finite scope",
              "python": sys.version.split()[0], "python_flint": flint.__version__,
              "precision_bits": ctx.prec, "assertions": dict(COUNTS),
              "total_assertions": sum(COUNTS.values()), "denominator_tests": denominators,
              "finite_sum_controls": finite, "independent_mellin_nodes": NODES,
              "BBLS_full_fractional_source_controls": bbls, "physical": physical,
              "producer_json_sha256": sha256(producer_path.read_bytes()).hexdigest()
              if producer else None,
              "limitations": ["Universal analytic inequalities are audited written arguments; finite tests do not prove them.",
                              "Producer is a fixed p=32 diagnostic, not a precision-adaptive implementation.",
                              "Inherited physical-source hypotheses are not reproved; no original roots, separation, joint cancellation, Lean acceptance, or model-diversity claim."],
              "elapsed_seconds": round(time.monotonic()-started, 3)}
    (HERE / "independent_tail_check.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"verdict": result["verdict"], "assertions": result["total_assertions"],
                      "independent_mellin_nodes": len(NODES),
                      "H2_amplification": physical["coefficient_H2"],
                      "complete_normalized_producer_radius": physical["producer_acquisition_complete_normalized_radius"],
                      "complete_unit_uniform_height_bits": physical["complete_unit_uniform_height_bits"],
                      "elapsed_seconds": result["elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
