#!/usr/bin/env python3
"""Check exact identities and evaluate finite-copy bounds with Decimal."""

import json
from decimal import Decimal as D, ROUND_CEILING, ROUND_HALF_UP, getcontext
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import sys


def density(x, r, slope):
    t = x * slope
    normalization = 1 + t**2
    return 1 / normalization, r * t / normalization, t**2 / normalization


def determinant(matrix):
    a, b, d = matrix
    return a * d - b**2


def preparation_checks():
    x, r = Q(1, 1000), Q(3, 4)
    targets = []
    for slope in (1, 3):
        a, b, d = density(x, r, slope)
        trace = a**2 + 2*b**2 + d**2
        targets.append(((a**2 + b**2) / trace, b * (a+d) / trace, (d**2 + b**2) / trace))
    left, right = targets
    rows = []
    for coefficient in (Q(1, 100), Q(1)):
        alpha, beta = coefficient * x**2, x**2 / 100
        scale = 1 - alpha - beta
        first = tuple(((1-beta)*a - alpha*b)/scale for a, b in zip(left, right))
        second = tuple(((1-alpha)*b - beta*a)/scale for a, b in zip(left, right))
        assert first[0] + first[2] == second[0] + second[2] == 1
        assert tuple((1-alpha)*a + alpha*b for a, b in zip(first, second)) == left
        assert tuple(beta*a + (1-beta)*b for a, b in zip(first, second)) == right
        assert first[0] > 0 and second[0] > 0 and determinant(second) > 0
        assert (determinant(first) > 0) == (coefficient == Q(1, 100))
        rows.append({
            "alpha": str(alpha), "beta": str(beta),
            "determinants": [str(determinant(first)), str(determinant(second))],
        })
    return rows


def multiplicity(k, ell):
    return comb(k, ell) * (k - 2*ell + 1) // (k - ell + 1)


def schur_trace_checks():
    # Character identity for rho1*rho2. The left side is the tensor trace,
    # and each symmetric-power trace obeys the two-root recurrence.
    first, second = (density(Q(1, 7), Q(3, 4), slope) for slope in (1, 3))
    a, b, d = first
    e, f, g = second
    trace, det = a*e + 2*b*f + d*g, determinant(first) * determinant(second)
    symmetric_traces = [Q(1), trace]
    for k in range(2, 17):
        symmetric_traces.append(trace*symmetric_traces[-1] - det*symmetric_traces[-2])
    for k in range(17):
        assert sum(multiplicity(k, ell)*(k-2*ell+1) for ell in range(k//2 + 1)) == 2**k
        assert sum(multiplicity(k, ell)*det**ell*symmetric_traces[k-2*ell]
                   for ell in range(k//2 + 1)) == trace**k
    return list(range(17))


def binomial_log_mass(k, ell, probability):
    return (D(comb(k, ell)).ln() + ell*probability.ln()
            + (k-ell)*(1-probability).ln())


def spectral_inputs(x, r, slopes):
    bloch = []
    small = []
    for slope in slopes:
        a, b, d = density(x, r, slope)
        coordinates = (a-d, 2*b)
        length = sum(coordinate**2 for coordinate in coordinates).sqrt()
        bloch.append(tuple(coordinate / length for coordinate in coordinates))
        small.append(determinant((a, b, d)) / ((1 + length) / 2))
    overlap = (1 + sum(a*b for a, b in zip(*bloch))) / 2
    return (*small, overlap)


def bounds(x, k, p1, p2, overlap, m, s_star):
    big1, big2 = 1-p1, 1-p2
    A = big1**s_star * big2**(1-s_star)
    B = p1**s_star * p2**(1-s_star)
    q_s = overlap*(A+B) + (1-overlap)*(big1**s_star*p2**(1-s_star)
                                          + p1**s_star*big2**(1-s_star))
    global_upper = k*q_s.ln() - D(2).ln()
    ell = int((m*k*x**2).to_integral_value(rounding=ROUND_HALF_UP))
    lower = (min(binomial_log_mass(k, ell, p) for p in (p1, p2))
             + (D(k-2*ell+1)/D(k-ell+1)).ln() + (k-2*ell)*overlap.ln() - D(4).ln())

    # A finite version of (4) with the exact largest eigenvalues at both tilts.
    s_left, s_right = s_star/2, (1+s_star)/2
    eigenvalues = []
    for s in (s_left, s_right):
        u, v = (p1/big1)**s, (p2/big2)**(1-s)
        trace = overlap*(1+u*v) + (1-overlap)*(u+v)
        largest = (trace + (trace**2 - 4*u*v).sqrt()) / 2
        eigenvalues.append((largest, u*v / largest**2))
    largest = max(value for value, _ in eigenvalues)
    geom = 1 / (1 - max(ratio for _, ratio in eigenvalues))
    eta = min(s_star-s_left, s_right-s_star)
    step = abs((p1*big2/(p2*big1)).ln())
    decay = (-eta*step).exp()
    tilted_B = B / largest**2
    normalizer = A + tilted_B
    success = tilted_B / normalizer
    mode = int((k+1)*success)
    refined = (geom/(1-decay)).ln() + k*(largest*normalizer).ln()
    refined += binomial_log_mass(k, mode, success)
    assert lower <= min(global_upper, refined)
    return lower, global_upper, refined


def evaluate(case, powers):
    r, c1, c2 = (D(case[key]) for key in ("r", "c1", "c2"))
    a1, a2 = ((1-r**2)*c**2 for c in (c1, c2))
    b = r**2 * (c2-c1)**2
    ratio_log = (a2/a1).ln()
    m = (a2-a1)/ratio_log
    divergence = a1-m + m*(m/a1).ln()
    assert abs(divergence - (a2-m + m*(m/a2).ln())) < D("1e-90")
    exponent = b + divergence
    s_star = (a2/m).ln()/ratio_log
    rows = []
    for power in powers:
        x = D(10)**(-power)
        L = -x.ln()
        spectral = spectral_inputs(x, r, (c1, c2))
        critical = 2*L/exponent
        center = (2*L-L.ln()/2)/exponent
        k = int((critical/x**2).to_integral_value(rounding=ROUND_CEILING))
        lower, plain, refined = bounds(x, k, *spectral, m, s_star)
        scale = exponent*k*x**2 + (k*x**2).ln()/2
        rows.append({
            "x": str(x), "copies": k,
            "single_copy_rate": str(-(plain+D(2).ln())/(k*x**2)),
            "normalized_lower": str((lower+scale).exp()),
            "normalized_refined_upper": str((refined+scale).exp()),
            "critical_upper_over_x_squared": str((refined+2*L).exp()),
        })
    x = D(10)**(-powers[-1])
    assert abs(D(rows[-1]["single_copy_rate"])-exponent) < D("1e-6")
    assert D(rows[-1]["critical_upper_over_x_squared"]) < D(rows[0]["critical_upper_over_x_squared"])
    before = int(((center-20/exponent)/x**2).to_integral_value(rounding=ROUND_CEILING))
    after = int(((center+20/exponent)/x**2).to_integral_value(rounding=ROUND_CEILING))
    before_lower = bounds(x, before, *spectral, m, s_star)[0]
    after_upper = bounds(x, after, *spectral, m, s_star)[2]
    p1, p2, overlap = spectral
    z1, z2 = (p**2/(p**2+(1-p)**2) for p in (p1, p2))
    necessary = (z1+z2)/(1-overlap.sqrt())
    inverse_cutoffs = []
    for zi, zj in ((z1, z2), (z2, z1)):
        trace = ((1-zj)*overlap+zj*(1-overlap))/(1-zi) + ((1-zj)*(1-overlap)+zj*overlap)/zi
        det = (1-zj)*zj/((1-zi)*zi)
        inverse_cutoffs.append(2/(trace+(trace**2-4*det).sqrt()))
    assert (before_lower+2*L).exp() > necessary/x**2
    assert 4*(after_upper+2*L).exp() < min(inverse_cutoffs)/x**2
    for threshold, a in zip(inverse_cutoffs, (a1, a2)):
        assert abs(threshold/x**2 - a**2/b) < D("1e-45")
    return {
        "case": case, "C": str(exponent), "I": str(divergence),
        "sharp_leading_coefficient": str(2/exponent),
        "critical_sequence": rows,
        "copy_window_checks_at_smallest_x": {
            "left_excluded": True, "right_certified_by_binary_inversion_bound": True,
            "left_copies": before, "right_copies": after,
        },
    }


def main():
    inputs = json.loads(Path(sys.argv[1]).read_text())
    getcontext().prec = inputs["decimal_precision"]
    print(json.dumps({
        "python_version": sys.version.split()[0],
        "inputs": inputs,
        "schur_dimension_and_character_checks_at_copies": schur_trace_checks(),
        "exact_rational_preparations": preparation_checks(),
        "decimal_bound_checks": [evaluate(case, inputs["powers"]) for case in inputs["cases"]],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
