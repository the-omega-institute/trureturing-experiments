#!/usr/bin/env python3
"""Certify the trace minimum for fixed natural prime columns and integer K."""

import json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

FIT = "ch39-natural-coherent-two-prime-five-zeros.py"
FIT_SHA256 = "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d"
SOURCES = ((9246927185, 29, 443), (17407131733, 31, 389))
ROWS = (2, 1, 0)
RHO = ("0.000396", "0.000404")
BUDGET = 609
GRID_DEPTH = 14
PRECISION = 192
LABELS = ("theta12", "theta23", "theta13", "delta", "rho")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def sources():
    path = Path(__file__).with_name(FIT)
    require(sha256(path.read_bytes()).hexdigest() == FIT_SHA256, "source digest changed")
    fit = run_path(str(path))
    phase, ckm = (fit["source"](*entry) for entry in fit["SOURCES"])
    hardy, records = (phase["load_source"](*entry) for entry in phase["SOURCES"])
    return fit, ckm["matrix"], hardy["hardy_sign"], records


def conjugate_transpose(matrix):
    return matrix.conjugate().transpose()


def squared_abs(z):
    return z.real**2 + z.imag**2


def geometry(height, p, q):
    alpha, beta = (acb(0, -height * arb(prime).log()).exp() / arb(prime).sqrt()
                   for prime in (p, q))
    s = acb_mat([[alpha**j, beta**j] for j in ROWS])
    adj = conjugate_transpose(s)
    gram = adj * s
    determinant = gram.det().real
    require(determinant > 0, "independent prime columns")
    raw = ((alpha * beta).conjugate(), -(alpha + beta).conjugate(), acb(1))
    norm = sum(map(squared_abs, raw)).sqrt()
    light = tuple(raw[j] / norm for j in ROWS)
    require(all(squared_abs(w) > 0 for w in light), "nonzero light components")
    return s, adj, gram.inv() * adj, determinant, light, (alpha, beta)


def normalized_kernel(angles, light, left, rho_ends, matrix):
    v, vc, _ = matrix((*angles, rho_ends[0]))
    # On the compatible locus W_i/V_id = conjugate(V_id)/conjugate(W_i).
    factor = left * acb_mat([[vc[i][0] * v[i][j] / w.conjugate()
                              for j in (1, 2)] for i, w in enumerate(light)])
    light_column, heavy_column = [[factor[i, j] for i in range(2)] for j in (0, 1)]
    light_diag, heavy_diag = (tuple(map(squared_abs, col))
                              for col in (light_column, heavy_column))
    light_cross, heavy_cross = (x * y.conjugate()
                                for x, y in (light_column, heavy_column))
    # Each normalized entry is fractional-linear in rho, hence its extrema
    # on the full closed rho interval are at its two endpoints.
    normalized = []
    for rho in rho_ends:
        first, second = [rho * lo + hi for lo, hi in zip(light_diag, heavy_diag)]
        cross = rho * light_cross + heavy_cross
        trace = first + second
        require(trace > 0, "positive reconstructed trace")
        normalized.append((first / trace, cross.real / trace, cross.imag / trace))
    return tuple(x.union(y) for x, y in zip(*normalized))


def box_cover(fit, light, left, matrix):
    endpoints = tuple(tuple(Fraction(x) for x in ends) for ends in fit["ANGLE_BOX"])
    t12_axis, _, _, delta_axis = map(fit["interval"], endpoints)
    cosine_axis = delta_axis.cos()
    rho_ends = tuple(map(fit["rational"], RHO))
    light_squares = tuple(map(squared_abs, light))
    pending = [(endpoints[1:3], 0)]
    retained, discarded_leaves, tested = 0, 0, 0
    minima, maxima = None, None

    while pending:
        cell, depth = pending.pop()
        tested += 1
        t23, t13 = map(fit["interval"], cell)
        derived = fit["eliminated_angles"](t23, t13, light_squares)
        require(derived is not None, "light elimination over full angular box")
        t12, cosine = derived
        if not t12.overlaps(t12_axis) or not cosine.overlaps(cosine_axis):
            discarded_leaves += 2**(GRID_DEPTH - depth)
            continue

        if depth == GRID_DEPTH:
            angles = (t12.intersection(t12_axis), t23, t13,
                      cosine.intersection(cosine_axis).acos().intersection(delta_axis))
            box = normalized_kernel(angles, light, left, rho_ends, matrix)
            lowers, uppers = ([take(x) for x in box] for take in (arb.lower, arb.upper))
            minima = lowers if minima is None else list(map(min, minima, lowers))
            maxima = uppers if maxima is None else list(map(max, maxima, uppers))
            retained += 1
            continue

        axis = depth % 2
        lo, hi = cell[axis]
        mid = (lo + hi) / 2
        for segment in ((lo, mid), (mid, hi)):
            child = list(cell)
            child[axis] = segment
            pending.append((tuple(child), depth + 1))

    require(retained > 0 and retained + discarded_leaves == 2**GRID_DEPTH,
            "complete closed grid")
    # Convert the proven hull to exact rational endpoints before enumeration.
    hull = [[fit["outward"](lo)[0], fit["outward"](hi)[1]]
            for lo, hi in zip(minima, maxima)]
    return {"a_b_c_over_trace": hull, "tested_cells": tested,
            "retained_leaves": retained, "discarded_equivalent_leaves": discarded_leaves}


def direct_readout(s, adj, gram_det, kernel, det):
    a, b, c, d = kernel
    k = acb_mat([[a, acb(b, c)], [acb(b, -c), d]])
    h = s * k * adj
    trace = sum(h[i, i].real for i in range(3))
    # The two nonzero eigenvalues multiply to det(K)*det(S^*S).
    eigen_product = det * gram_det
    gap = (trace**2 - 4 * eigen_product).sqrt()
    high = (trace + gap) / 2
    low = eigen_product / high
    require(high > low > 0 and gap > 0, "simple ordered positive eigenvalues")
    square = h * h
    heavy = [(square[i, i].real - low * h[i, i].real) / (high * gap) for i in range(3)]
    middle = [(high * h[i, i].real - square[i, i].real) / (low * gap) for i in range(3)]
    moduli2 = [[1 - middle[i] - heavy[i], middle[i], heavy[i]] for i in range(3)]
    jarlskog = (h[0, 1] * h[1, 2] * h[2, 0]).imag / (eigen_product * gap)
    c13_squared = 1 - heavy[0]
    s13 = heavy[0].sqrt()
    s12 = (middle[0] / c13_squared).sqrt()
    s23 = (heavy[1] / c13_squared).sqrt()
    c12, c23 = (1 - s12**2).sqrt(), (1 - s23**2).sqrt()
    cos_scaled = (moduli2[1][0] - (s12 * c23)**2 - (c12 * s23 * s13)**2) / 2
    sin_scaled = jarlskog / c13_squared
    values = (s12.asin(), s23.asin(), s13.asin(),
              acb(cos_scaled, sin_scaled).arg(), low / high)
    require(all(value.is_finite() for value in values), "finite physical readouts")
    return values, jarlskog, moduli2


def integer_range(lo, hi, h, denominator):
    return range(-(-lo * h // denominator), (hi * h) // denominator + 1)


def search(s, adj, gram_det, cover, fit):
    denominator, outward = fit["SCALE"], fit["outward"]
    axes = tuple(tuple(map(fit["rational"], ends)) for ends in (*fit["ANGLE_BOX"], RHO))
    combinations = nonpositive = checked = 0
    rejections = dict.fromkeys(LABELS, 0)
    feasible_kernels, minimum_witnesses = [], []
    first_trace = below_first_trace_checks = None
    for h in range(1, BUDGET + 1):
        checks_before_trace = checked
        ranges = (integer_range(lo, hi, h, denominator) for lo, hi in cover["a_b_c_over_trace"])
        for a, b, c in product(*ranges):
            d = h - a
            if a < 1 or d < 1:
                continue
            combinations += 1
            det = a * d - b*b - c*c
            if det <= 0:
                nonpositive += 1
                continue
            kernel = (a, b, c, d)
            values, jarlskog, moduli2 = direct_readout(s, adj, gram_det, kernel, det)
            checked += 1
            outside = next((label for label, x, (lo, hi) in zip(LABELS, values, axes)
                            if x < lo or x > hi), None)
            if outside is not None:
                rejections[outside] += 1
                continue
            require(all(lo <= x <= hi for x, (lo, hi) in zip(values, axes)),
                    f"unresolved closed-box membership {kernel}")
            require(jarlskog > 0, f"CP sign of accepted candidate {kernel}")
            feasible_kernels.append(kernel)
            if first_trace is None:
                first_trace, below_first_trace_checks = h, checks_before_trace
            if h == first_trace:
                minimum_witnesses.append({
                    "a_b_c_d": kernel, "det_K": det,
                    "readouts": dict(zip(LABELS, map(outward, values))),
                    "J": outward(jarlskog),
                    "CKM_modulus_squared": [list(map(outward, row)) for row in moduli2],
                })

    require(combinations == nonpositive + checked
            and checked == len(feasible_kernels) + sum(rejections.values()),
            "complete integer enumeration")
    return {"searched_through": BUDGET,
            "excluded_all_through": first_trace - 1 if first_trace else BUDGET,
            "minimum_H": first_trace, "within_609": first_trace is not None,
            "integer_candidates": combinations, "not_positive_definite": nonpositive,
            "forward_checked": checked, "first_exclusion_counts": rejections, "unresolved": 0,
            "forward_checks_below_minimum": below_first_trace_checks,
            "minimum_witnesses": minimum_witnesses, "feasible_a_b_c_d": feasible_kernels}


def main():
    ctx.prec, ctx.threads = PRECISION, 1
    fit, matrix, hardy_sign, source_records = sources()
    records = {row[2]: row[4] for row in source_records["WITNESSES"]}
    results = []
    for ordinal, p, q in SOURCES:
        height, zero = fit["height_for"](
            ordinal, hardy_sign, records, source_records["DYADIC_DENOMINATOR"])
        s, adj, left, gram_det, light, phases = geometry(height, p, q)
        cover = box_cover(fit, light, left, matrix)
        outcome = search(s, adj, gram_det, cover, fit)
        # A single 19-state equal-weight C3 shell has |C|^2 = Q/19^2, Q integer.
        shell_denominator_matches = [
            (a, b, c, d) for a, b, c, d in outcome["feasible_a_b_c_d"]
            if 19**2 * (b*b + c*c) % (a*d) == 0
        ]
        results.append({"ordinal": ordinal, "primes": (p, q), "zero": zero,
                        "natural_prime_columns_alpha_beta": list(map(fit["complex_bounds"], phases)),
                        "light_column_squared": list(map(fit["outward"], map(squared_abs, light))),
                        "cover": cover, "search": outcome,
                        "one_equal_weight_shell_denominator_matches": shell_denominator_matches})
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "precision_bits": PRECISION, "rational_enclosure_denominator": fit["SCALE"],
        "character_rows": ROWS, "angles_closed_radians": fit["ANGLE_BOX"], "rho_closed": RHO,
        "grid_depth": GRID_DEPTH, "trace_budget": BUDGET,
        "ordinals": results,
    }, indent=2))


if __name__ == "__main__":
    main()
