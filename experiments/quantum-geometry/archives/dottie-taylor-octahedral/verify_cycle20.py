#!/usr/bin/env python3
"""Replay the exact and Arb certificates into the selected bundle directory."""

import argparse
import csv
import json
import platform
from fractions import Fraction
from itertools import permutations, product
from math import comb, factorial, prod
from pathlib import Path

import flint
import sympy as sp
from flint import arb, ctx, nmod_poly

X = sp.Symbol("x")
PRECISIONS = (256, 320)
RATIONAL_BRACKETS = {
    "q1": (73205, 73206, 10**5),
    "q2": (739219, 739220, 10**6),
    "q3": (7390838, 7390839, 10**7),
    "q4": (739085141, 739085142, 10**9),
    "q5": (73908513318, 73908513319, 10**11),
    "q6": (73908513321, 73908513322, 10**11),
    "pade22": (7388959, 7388960, 10**7),
    "pade44": (73908514, 73908515, 10**8),
    "cayley_linear": (3760858, 3760859, 10**7),
    "tribonacci_reciprocal": (5436890, 5436891, 10**7),
}
MODELS = {
    "pade22": X**3 + 5*X**2 + 12*X - 12,
    "pade44": 13*X**5 - 313*X**4 + 660*X**3 + 6900*X**2 + 15120*X - 15120,
    "cayley_linear": 2*X**3 + X**2 + 2*X - 1,
    "tribonacci_reciprocal": X**3 + X**2 + X - 1,
}
CLASSES = ("both", "only_plus", "only_minus", "neither")

ANALYTICAL = {
    "taylor": [
        "On [0,1], the nonzero terms in each cosine or sine alternating series decrease strictly in magnitude. For m >= 1, C'_(2m) = -S_(2m-1), with S_(2m-1)(x) >= x-x^3/6 > 0 for x in (0,1]. F_m' < 0 everywhere on [0,1], also for m=0. C_(2m)(0)=1 and C_(2m)(1) <= C_4(1)=13/24 < 1 for m>=1 by pairing successive terms (with C_2(1)=1/2). Thus each F_m has one root on [0,1].",
        "C_2 < C_6 < ... < cos < ... < C_8 < C_4 < C_0 on (0,1], by strict alternating remainders and C_(2m+4)-C_(2m) having sign (-1)^(m+1). Monotonicity of F_m gives q1 < q3 < ... < theta < ... < q4 < q2 < q0. The derivative bound |F_m'| >= 1 gives |q_m-theta| <= |R_(2m+2)(theta)|, hence q_m -> theta.",
        "For some xi_m strictly between theta and q_m, the mean value theorem gives rho_m=(q_m-theta)/(-R_(2m+2)(theta))=1/(1+S_(2m-1)(xi_m)), with S_(-1)=0. The sine partial sums converge uniformly on [0,1], so rho_m -> 1/(1+sin(theta)). The absolute first omitted term has relative remainder bounded by theta^2/((2m+3)(2m+4)); the leading-term ratio in the data tends to 1.",
    ],
    "rational_invariance": "For 0<=a<=x<=b<=1, C_6(b)<=cos(b)<=cos(x)<=cos(a)<=C_4(a). The alternating sine series gives 0<=sin(x)<=S_5(x)<=S_5(b), since S_5'=C_4>0 on [0,1]. The endpoint inequalities and all Lipschitz constants therefore require only rational arithmetic. Contraction bounds are D*kappa^k, with D identified in the data.",
    "orthogonal": [
        "For chi_Q(lambda)=det(lambda I-Q), factor lambda I-Q=(-Q)(I-lambda Q^T). Taking determinants, then transposing I-lambda Q^T and factoring lambda from each row, gives chi_Q(lambda)=(-lambda)^m det(Q) chi_Q(1/lambda) for lambda != 0. At lambda=det Q in odd dimension the prefactor is -1. In even dimension with determinant -1 it is -1 at both +1 and -1. A singular rational matrix Q-lambda I has a nonzero rational null vector by rational row reduction, giving an axis over Q. Unit normalization can require an irrational scalar.",
        "A signed cycle of length L and sign product s contributes lambda^L-s to chi_Q and (-1)^(L-1)s to det Q. Exactly the even cycles of negative sign avoid both eigenvalues +1 and -1. Every such cycle has determinant +1. Decomposing labeled signed permutations into cycles gives the exponential generating series exp(sum_{k>=1} 2^(2k-1) z^(2k)/(2k))=(1-4z^2)^(-1/4). Its coefficient times (2n)! is a_(2n)=product_{j=1}^n 2(2j-1)(4j-3); division by 2^(2n)(2n)! yields product_{j=1}^n (4j-3)/(4j).",
    ],
    "pade_cayley": [
        "The Padé denominators are positive on [0,1]. The two fixed-point polynomials there have positive derivatives: for [4/4], 1980x^2-1252x^3 >= 728x^2, while all other derivative terms are nonnegative and the constant is positive. Both Cayley cubics have positive derivatives on [0,1]. The endpoint signs then isolate their unique roots on that interval.",
        "For t*=tan(theta/2), the half-angle identity gives theta=(1-t*^2)/(1+t*^2)=2 arctan(t*). If theta were algebraic, exp(i theta) would be algebraic by z^2-2 theta z+1=0, contradicting the Hermite–Lindemann theorem since i theta is nonzero algebraic. If t* were algebraic, the displayed rational expression for theta would make theta algebraic. The algebraic model roots, including 2*t_c, therefore cannot equal the respective exact targets.",
        "Substituting t=1/tau into t^3+t^2+t-1=0 gives tau^3-tau^2-tau-1=0. The unique root tau>1 is the Tribonacci constant.",
    ],
}

FROZEN = {
    "repository": "the-omega-institute/trureturing",
    "branch": "dev",
    "commit": "a5419d6a14d6e295daaf08db78bca78d5fdf4e71",
    "declarations": [
        {
            "gid": "D5/S3/Analytic/PowerSeries/DottieIteration.cos_iterate_tendsto",
            "name": "D5.S3.Analytic.PowerSeries.DottieIteration.cos_iterate_tendsto",
            "kind": "theorem",
            "line": 160,
            "statement_id": "sha256:ed227e8cd03bd1656ff1b56d0fe464acbe14908a8f967764e6b7d546dc59fff1",
            "signature": """∃ θ : ℝ, 0 < θ ∧ θ < 1 ∧ (∀ t : ℝ, Real.cos t = t ↔ t = θ) ∧
      ∀ x : ℝ, Tendsto (fun n : ℕ => Real.cos^[n] x) atTop (𝓝 θ) ∧
        (∀ n : ℕ, |Real.cos^[n + 2] x - θ| ≤ Real.sin 1 ^ n * (1 - θ)) ∧
        ((∀ n : ℕ, Real.cos^[n] x ≠ θ) →
          Tendsto (fun n : ℕ => (Real.cos^[n + 1] x - θ) / (Real.cos^[n] x - θ)) atTop
            (𝓝 (-Real.sin θ)))""",
        },
        {
            "gid": "D5/S3/Analytic/PowerSeries/DottieInverseSeries.rational_inverse_endpoint",
            "name": "D5.S3.Analytic.PowerSeries.DottieInverseSeries.rational_inverse_endpoint",
            "kind": "theorem",
            "line": 545,
            "statement_id": "sha256:68009262b75a20a6159bd6c19332bbca23a4eaacdf08c25178433927d0eef42c",
            "signature": """∃ θ : ℝ, 0 < θ ∧ θ < 1 ∧ Real.cos θ = θ ∧
      (∀ t : ℝ, 0 < t → Real.cos t = t → t = θ) ∧
      Summable (fun n : ℕ => |((PowerSeries.coeff n inverse : ℚ) : ℝ)| * Real.pi ^ n) ∧
      HasSum (fun n : ℕ => ((PowerSeries.coeff n inverse : ℚ) : ℝ) * Real.pi ^ n) θ""",
        },
    ],
}


def cosine_truncation(m, x):
    return sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(m+1))


def sine_bound(x):
    return x - x**3 / 6 + x**5 / 120


def irreducibility_witness(poly, minimum_prime):
    coefficients = [int(c) for c in reversed(poly.all_coeffs())]
    for prime_value in sp.primerange(minimum_prime, 100):
        prime = int(prime_value)
        if coefficients[-1] % prime == 0:
            continue
        reduction = nmod_poly(coefficients, prime)
        unit, factors = reduction.factor()
        if len(factors) != 1 or factors[0][1] != 1:
            continue
        factor = factors[0][0]
        assert factor.degree() == poly.degree() and unit*factor == reduction

        # Rabin's criterion, also used independently by the Lean certificate.
        variable = nmod_poly([0, 1], prime)
        residue = variable
        powers = []
        monic_reduction = factor
        degree = poly.degree()
        checks = {degree // int(divisor) for divisor in sp.factorint(degree)}
        for step in range(1, degree+1):
            residue = residue.pow_mod(prime, monic_reduction)
            row = {"step": step, "residue_ascending": [int(c) for c in residue.coeffs()]}
            if step in checks:
                gcd = (residue - variable).gcd(monic_reduction)
                assert gcd == nmod_poly([1], prime)
                row["gcd_ascending"] = [1]
            powers.append(row)
        assert residue == variable
        return {
            "prime": prime,
            "irreducible_degree_partition": [degree],
            "leading_coefficient_mod_p": int(unit),
            "monic_coefficients_ascending": [int(c) for c in factor.coeffs()],
            "rabin_frobenius_powers": powers,
        }
    raise AssertionError(f"No modular witness for {poly}")


def polynomials():
    expressions = {f"q{m}": sp.expand(factorial(2*m)*(cosine_truncation(m, X)-X))
                   for m in range(7)}
    expressions.update(MODELS)
    exact = {}
    coefficients = {}
    for name, expression in expressions.items():
        poly = sp.Poly(expression, X, domain=sp.ZZ)
        content, primitive = poly.primitive()
        assert content == 1
        unit, factors = sp.factor_list(poly)
        assert len(factors) == 1 and factors[0][1] == 1
        assert unit*factors[0][0] == poly
        assert factors[0][0].degree() == poly.degree()
        coefficients[name] = [int(c) for c in poly.all_coeffs()]
        row = {
            "integer_polynomial": str(poly.as_expr()),
            "coefficient_content": int(content),
            "primitive_part": str(primitive.as_expr()),
            "integer_coefficients_descending": coefficients[name],
            "primitive_coefficients_descending": [int(c) for c in primitive.all_coeffs()],
            "sympy_factor_list": [int(unit), [[str(f.as_expr()), e] for f, e in factors]],
        }
        if name in RATIONAL_BRACKETS:
            a, b, d = RATIONAL_BRACKETS[name]
            left, right = Fraction(a, d), Fraction(b, d)
            numerator_left = horner(coefficients[name], left)*d**poly.degree()
            numerator_right = horner(coefficients[name], right)*d**poly.degree()
            assert numerator_left.denominator == numerator_right.denominator == 1
            assert numerator_left*numerator_right < 0
            assert poly.count_roots(0, 1) == 1
            row["bracket"] = {
                "raw_common_denominator": [a, b, d],
                "endpoints": [str(left), str(right)],
                "scaled_sign_values": [int(numerator_left), int(numerator_right)],
            }
            row["modular_witness"] = irreducibility_witness(poly, 3 if name.startswith("q") else 2)
        exact[name] = row
    return exact, coefficients


def horner(coefficients, x):
    value = 0
    for coefficient in coefficients:
        value = value*x + coefficient
    return value


def exact_intervals():
    specs = [
        ("half_to_one", Fraction(1, 2), Fraction(1), 1, None),
        ("two_thirds_to_four_fifths", Fraction(2, 3), Fraction(4, 5), 3, Fraction(18, 25)),
        ("eight_elevenths_to_three_quarters", Fraction(8, 11), Fraction(3, 4), 3, Fraction(7, 10)),
    ]
    data = {}
    for name, a, b, m, rounded in specs:
        lower = cosine_truncation(m, b)
        upper = cosine_truncation(2, a)
        kappa = sine_bound(b)
        assert a <= lower and upper < b and 0 < kappa < 1
        assert (a < lower) == (m != 1)
        if rounded is not None:
            assert kappa < rounded
        data[name] = {
            "a": a, "b": b, "width": b-a, "lower_C": lower, "upper_C4": upper,
            "kappa_S5": kappa, "lower_margin": lower-a, "upper_margin": b-upper,
            "rounded_kappa": rounded, "rounded_minus_kappa": None if rounded is None else rounded-kappa,
        }
    assert data["half_to_one"]["kappa_S5"] == Fraction(101, 120)
    assert data["two_thirds_to_four_fifths"]["kappa_S5"] == Fraction(33628, 46875)
    assert data["eight_elevenths_to_three_quarters"]["kappa_S5"] == Fraction(27921, 40960)
    for name, quoted in (
        ("two_thirds_to_four_fifths", Fraction(33632, 46875)),
        ("eight_elevenths_to_three_quarters", Fraction(17451, 25600)),
    ):
        interval = data[name]
        assert interval["kappa_S5"] < quoted < interval["rounded_kappa"]
        interval["looser_rational_kappa"] = quoted
        interval["looser_minus_exact_kappa"] = quoted-interval["kappa_S5"]
    return data


def pade_series():
    approximants = {
        "pade22": ((12 - 5*X**2), (12 + X**2), 6, sp.Rational(1, 480)),
        "pade44": ((15120 - 6900*X**2 + 313*X**4), (15120 + 660*X**2 + 13*X**4),
                   10, -sp.Rational(59, 152409600)),
    }
    result = {}
    for name, (numerator, denominator, order, coefficient) in approximants.items():
        series = sp.series(sp.cos(X) - numerator/denominator, X, 0, order+2)
        assert series.removeO() == coefficient*X**order
        assert sp.expand(X*denominator-numerator) == MODELS[name]
        result[name] = {
            "numerator": str(numerator), "denominator": str(denominator),
            "cos_minus_approximant": str(series), "order": order,
            "leading_error_coefficient": str(coefficient),
        }
    t = X
    assert sp.expand(2*t*(1+t*t)-(1-t*t)) == MODELS["cayley_linear"]
    assert sp.expand(t*(1+t*t)-(1-t*t)) == MODELS["tribonacci_reciprocal"]
    assert sp.expand(-t**3*MODELS["tribonacci_reciprocal"].subs(X, 1/t)) == t**3-t*t-t-1
    return result


def as_arb(value):
    return arb(str(value))


def sign(value):
    if value > 0:
        return 1
    if value < 0:
        return -1
    return 0


def bisect(function):
    """Bisect exact dyadic subintervals, moving endpoints only on strict Arb signs."""
    lo, hi = Fraction(0), Fraction(1)
    left_sign, right_sign = sign(function(arb(0))), sign(function(arb(1)))
    assert left_sign*right_sign == -1
    tolerance = Fraction(1, 2**(ctx.prec-14))
    while hi-lo > tolerance:
        middle = (lo+hi)/2
        middle_sign = sign(function(as_arb(middle)))
        if middle_sign == left_sign:
            lo = middle
        elif middle_sign == right_sign:
            hi = middle
        else:
            # A ball containing zero cannot choose a side. Probe two flanking dyadics.
            left_middle, right_middle = (lo+middle)/2, (middle+hi)/2
            assert sign(function(as_arb(left_middle))) == left_sign
            assert sign(function(as_arb(right_middle))) == right_sign
            lo, hi = left_middle, right_middle
    enclosure = as_arb(lo).union(as_arb(hi))
    assert enclosure.contains(as_arb(lo)) and enclosure.contains(as_arb(hi))
    return enclosure


def first_step(bound, tolerance):
    step = 0
    while bound(step) >= tolerance:
        step += 1
    assert step and bound(step-1) > tolerance and bound(step) < tolerance
    return step


def arb_values(precision, intervals, exact, coefficients):
    ctx.prec = precision
    theta = bisect(lambda x: x.cos()-x)
    sin_theta = theta.sin()
    derivative_denominator = 1+sin_theta
    sin_one = arb(1).sin()
    cos_one = arb(1).cos()
    result = {
        "theta": theta, "sin_theta": sin_theta, "one_plus_sin_theta": derivative_denominator,
        "cos_one": cos_one, "sin_one": sin_one, "rho_limit": 1/derivative_denominator,
        "tan_theta_over_two": (theta/2).tan(),
    }
    theta_limit = result["rho_limit"]
    for m in range(7):
        name = f"q{m}"
        q = arb(1) if m == 0 else bisect(lambda x: horner(coefficients[name], x))
        difference = q-theta
        remainder = theta.cos()-cosine_truncation(m, theta)
        leading = theta**(2*m+2)/factorial(2*m+2)
        ratio = difference/(-remainder)
        assert sign(difference) == (-1)**m and sign(remainder) == (-1)**(m+1)
        assert abs(remainder) < leading
        result.update({
            name: q,
            f"{name}_minus_theta": difference,
            f"{name}_taylor_remainder": remainder,
            f"{name}_rho": ratio,
            f"{name}_leading_term_ratio": abs(difference)/(leading*theta_limit),
        })
    for name in MODELS:
        root = bisect(lambda x: horner(coefficients[name], x))
        result[name] = root
    for name, (a, b, d) in RATIONAL_BRACKETS.items():
        assert as_arb(Fraction(a, d)) < result[name] < as_arb(Fraction(b, d))
        for label, numerator, expected in zip(("left", "right"), (a, b), exact[name]["bracket"]["scaled_sign_values"]):
            value = horner(coefficients[name], as_arb(Fraction(numerator, d)))
            rational = Fraction(expected, d**(len(coefficients[name])-1))
            assert value.overlaps(as_arb(rational)) and sign(value) == (1 if expected > 0 else -1)
            result[f"{name}_bracket_{label}_value"] = value
    result.update({
        "pade22_minus_theta": result["pade22"]-theta,
        "pade44_minus_theta": result["pade44"]-theta,
        "cayley_linear_minus_t_star": result["cayley_linear"]-result["tan_theta_over_two"],
        "twice_cayley_linear": 2*result["cayley_linear"],
        "twice_cayley_linear_minus_theta": 2*result["cayley_linear"]-theta,
        "tribonacci_constant": 1/result["tribonacci_reciprocal"],
        "tribonacci_reciprocal_minus_t_star": result["tribonacci_reciprocal"]-result["tan_theta_over_two"],
    })
    for name, interval in intervals.items():
        a, b, lower, upper, kappa = (as_arb(interval[k])
                                    for k in ("a", "b", "lower_C", "upper_C4", "kappa_S5"))
        suffix = 1 if name == "half_to_one" else 3
        assert lower.overlaps(cosine_truncation(suffix, b))
        assert upper.overlaps(cosine_truncation(2, a))
        assert kappa.overlaps(sine_bound(b))
        assert a <= lower < b.cos() <= a.cos() < upper < b
        assert 0 < b.sin() < kappa < 1
        for key, value in interval.items():
            if value is not None:
                result[f"{name}_{key}"] = as_arb(value)
        result[f"{name}_cos_b"] = b.cos()
        result[f"{name}_cos_a"] = a.cos()
        result[f"{name}_sin_b"] = b.sin()
        result[f"{name}_kappa_minus_sin_theta"] = kappa-sin_theta
        if interval["rounded_kappa"] is not None:
            result[f"{name}_rounded_minus_sin_theta"] = as_arb(interval["rounded_kappa"])-sin_theta
            result[f"{name}_looser_minus_sin_theta"] = as_arb(interval["looser_rational_kappa"])-sin_theta

    tight = intervals["eight_elevenths_to_three_quarters"]
    width, kappa = tight["width"], tight["kappa_S5"]
    tolerance = Fraction(1, 10**10)
    theta_lower, theta_upper = Fraction(739, 1000), Fraction(74, 100)
    assert cosine_truncation(3, theta_lower) > theta_lower
    assert cosine_truncation(2, theta_upper) < theta_upper
    assert as_arb(theta_lower) < theta < as_arb(theta_upper)
    result["rational_theta_lower"] = as_arb(theta_lower)
    result["rational_theta_upper"] = as_arb(theta_upper)
    rational_radius = max(theta_upper-tight["a"], tight["b"]-theta_lower)
    start_radius = theta-as_arb(tight["a"])
    assert start_radius > as_arb(tight["b"])-theta
    global_start_radius = theta
    assert theta > 1-theta
    schemes = (
        ("rational_tight_width", width, kappa),
        ("rational_tight_width_looser", width, tight["looser_rational_kappa"]),
        ("rational_tight_rational_start_radius", rational_radius, kappa),
        ("rational_tight_rational_start_radius_looser", rational_radius, tight["looser_rational_kappa"]),
        ("global_sin1_tight_width", width, sin_one),
        ("global_sin1_tight_actual_start_radius", start_radius, sin_one),
        ("global_sin1_global_width", Fraction(1), sin_one),
        ("global_sin1_global_actual_start_radius", global_start_radius, sin_one),
    )
    steps = {}
    for name, scale, rate in schemes:
        result[f"{name}_initial_bound"] = as_arb(scale) if isinstance(scale, Fraction) else scale
        if isinstance(rate, Fraction):
            n = first_step(lambda step: scale*rate**step, tolerance)
            steps[name] = {"k": n, "initial_bound": str(scale), "kappa": str(rate)}
            result[f"{name}_bound_at_k"] = as_arb(scale*rate**n)
            result[f"{name}_bound_at_k_minus_one"] = as_arb(scale*rate**(n-1))
        else:
            scale = result[f"{name}_initial_bound"]
            bound = lambda step: scale*rate**step
            n = first_step(bound, as_arb(tolerance))
            steps[name] = {"k": n, "kappa": "sin(1)"}
            result[f"{name}_bound_at_k"] = bound(n)
            result[f"{name}_bound_at_k_minus_one"] = bound(n-1)
    return result, steps


def guarded_enclosure(value, precision):
    # Include outward slack of order 2^(-precision+16) even for exact inputs.
    # Strict nesting then has the same interpretation for all published balls.
    assert value.is_finite()
    scale = max(arb(1), value.abs_upper())
    guard = scale*arb((1, 16-precision))
    enclosure = value + arb(0, guard.upper())
    assert enclosure.contains_interior(value)
    return enclosure


def dyadic(value):
    mantissa, exponent = value.man_exp()
    return [str(mantissa), int(exponent)]


def ball_record(raw, enclosure, precision):
    return {
        "decimal_ball": enclosure.str(n=precision*301//1000-3, more=True),
        "midpoint_times_power_of_two": dyadic(enclosure.mid()),
        "radius_times_power_of_two": dyadic(enclosure.rad()),
        "raw_midpoint_times_power_of_two": dyadic(raw.mid()),
        "raw_radius_times_power_of_two": dyadic(raw.rad()),
    }


def cycles(permutation):
    unseen = set(range(len(permutation)))
    while unseen:
        start = min(unseen)
        cycle = []
        index = start
        while index in unseen:
            unseen.remove(index)
            cycle.append(index)
            index = permutation[index]
        assert index == start
        yield cycle


def cycle_identity():
    """Check the signed-cycle factor and reciprocal identity symbolically up to degree 6."""
    for length in range(1, 7):
        for cycle_sign in (1, -1):
            matrix = sp.zeros(length)
            for i in range(length):
                matrix[(i+1) % length, i] = cycle_sign if i == length-1 else 1
            factor = X**length-cycle_sign
            assert matrix.charpoly(X).as_expr() == factor
            determinant = (-1)**(length-1)*cycle_sign
            assert determinant == matrix.det()
            assert sp.expand((-X)**length*determinant*factor.subs(X, 1/X)) == factor


def signed_census():
    cycle_identity()
    table = []
    for m in range(1, 7):
        counts = {c: {"+1": 0, "-1": 0} for c in CLASSES}
        for permutation in permutations(range(m)):
            decomposition = list(cycles(permutation))
            permutation_det = (-1)**sum(
                permutation[i] > permutation[j] for i in range(m) for j in range(i+1, m))
            assert permutation_det == (-1)**(m-len(decomposition))
            for signs in product((1, -1), repeat=m):
                signed_cycles = [(len(c), prod(signs[i] for i in c)) for c in decomposition]
                plus = 0 == prod(1-s for _, s in signed_cycles)
                minus = 0 == prod((-1)**length-s for length, s in signed_cycles)
                determinant = permutation_det*prod(signs)
                category = ("both" if minus else "only_plus") if plus else ("only_minus" if minus else "neither")
                counts[category][f"{determinant:+d}"] += 1
                if m % 2:
                    assert plus if determinant == 1 else minus
                elif determinant == -1:
                    assert plus and minus
                if not plus and not minus:
                    assert determinant == 1 and all(length % 2 == 0 and s == -1 for length, s in signed_cycles)
        total = 2**m * factorial(m)
        assert sum(sum(v.values()) for v in counts.values()) == total
        assert sum(v["+1"] for v in counts.values()) == sum(v["-1"] for v in counts.values()) == total//2
        free = sum(counts["neither"].values())
        expected = 0 if m % 2 else prod(2*(2*j-1)*(4*j-3) for j in range(1, m//2+1))
        fraction = Fraction(free, total)
        assert free == expected
        if m % 2 == 0:
            assert fraction == prod(Fraction(4*j-3, 4*j) for j in range(1, m//2+1))
        # Independent coefficient recurrence from the signed-cycle EGF.
        egf_free = [1] + [0]*m
        for size in range(1, m+1):
            egf_free[size] = sum(comb(size-1, length-1)*factorial(length-1)*2**(length-1)
                                 *egf_free[size-length] for length in range(2, size+1, 2))
        assert free == egf_free[m]
        table.append({"m": m, "order": total, "counts": counts, "neither": free, "fraction": str(fraction)})
    return table


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True)+"\n", encoding="utf-8")


def write_csv(path, headers, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(headers)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    output = parser.parse_args().out
    output.mkdir(parents=True, exist_ok=True)
    ctx.threads = 1
    exact, coefficients = polynomials()
    intervals = exact_intervals()
    pade = pade_series()
    census = signed_census()
    raw = {}
    guarded = {}
    steps = {}
    for precision in PRECISIONS:
        raw[precision], steps[precision] = arb_values(precision, intervals, exact, coefficients)
        guarded[precision] = {
            name: guarded_enclosure(value, precision) for name, value in raw[precision].items()
        }
    low, high = PRECISIONS
    assert set(raw[low]) == set(raw[high]) and steps[low] == steps[high]
    names = sorted(raw[low])
    ctx.prec = high
    for name in names:
        assert guarded[low][name].contains_interior(guarded[high][name]), name
        assert raw[low][name].overlaps(raw[high][name]), name

    records = {name: {} for name in names}
    for precision in PRECISIONS:
        ctx.prec = precision
        for name in names:
            records[name][str(precision)] = ball_record(raw[precision][name], guarded[precision][name], precision)

    write_json(output/"certificates.json", {
        "analysis": ANALYTICAL,
        "arb": records,
        "contraction_step_counts": steps[high],
        "frozen_upstream": FROZEN,
        "pade_series": pade,
        "polynomials": exact,
        "rational_intervals": {
            name: {k: None if value is None else str(value) for k, value in row.items()}
            for name, row in intervals.items()
        },
        "signed_permutation_census": census,
    })
    write_csv(output/"arb_enclosures.csv", ["quantity", "Arb bits", "decimal ball", "midpoint mantissa",
              "midpoint exponent", "radius mantissa", "radius exponent", "raw midpoint mantissa",
              "raw midpoint exponent", "raw radius mantissa", "raw radius exponent"],
              ([name, precision, row["decimal_ball"], *row["midpoint_times_power_of_two"],
                *row["radius_times_power_of_two"], *row["raw_midpoint_times_power_of_two"],
                *row["raw_radius_times_power_of_two"]]
               for name in names for precision, row in records[name].items()))
    write_csv(output/"signed_census.csv", ["m", "order"] + [f"{c} det{d}" for c in CLASSES for d in ("+1", "-1")]
              + ["neither", "neither fraction"],
              ([row["m"], row["order"]] + [row["counts"][c][d] for c in CLASSES for d in ("+1", "-1")]
               + [row["neither"], row["fraction"]] for row in census))
    write_json(output/"MANIFEST.json", {
        "schema": "cycle20.phase1.v1",
        "sources": ["verify_cycle20.py", "dottie_taylor_octahedral_check.lean"],
        "generated": ["MANIFEST.json", "arb_enclosures.csv", "certificates.json", "signed_census.csv"],
        "versions": {"Python": platform.python_version(), "python-flint": flint.__version__,
                     "FLINT": flint.__FLINT_VERSION__, "SymPy": sp.__version__, "Lean": "4.35.0"},
        "arb": {"threads": ctx.threads, "precisions_bits": PRECISIONS, "quantity_count": len(names),
                "strict_nesting_failures": 0,
                "representation": "exact dyadic midpoint and outward radius, plus readable decimal balls",
                "guard": "outward radius of at least 2^(16-precision)*max(1,abs_upper(value))",
                "raw_overlap_failures": 0},
        "lean": {"theorem": "cycle20_dottie_taylor_octahedral_check", "command": "decide +kernel",
                 "explicit_imports": 0, "census_sizes": [1, 2, 3, 4], "matrix_count": 442},
        "replay": [
            "In a new directory containing only the two sources, run python verify_cycle20.py.",
            "Run lean +v4.35.0 dottie_taylor_octahedral_check.lean and check its printed axiom report.",
            "Run LC_ALL=C shasum -a 256 MANIFEST.json arb_enclosures.csv certificates.json dottie_taylor_octahedral_check.lean signed_census.csv verify_cycle20.py > SHA256SUMS.",
        ],
    })
    print(f"Verified {len(names)} strict Arb nestings and {sum(row['order'] for row in census)} signed permutations.")


if __name__ == "__main__":
    main()
