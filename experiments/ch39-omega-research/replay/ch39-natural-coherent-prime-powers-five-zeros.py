#!/usr/bin/env python3
"""Certify the full natural two-prime-power CKM domain at five indexed zeta zeros."""
import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
from math import isqrt
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

ORDINALS = (1, 8533062591, 9246927185, 11261467729, 17407131733)
ANGLE_BOX = tuple(tuple(map(Fraction, bounds)) for bounds in (
    (".22622", ".22786"), (".04233", ".04317"), (".00369", ".00385"), ("1.116", "1.162")
))
ORDERS = tuple(permutations(range(3)))
LIMIT = 40000
DIGITS = 24
SCALE = 10**DIGITS
MAX_DEPTH = 24


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def real(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def closed(bounds):
    return real(bounds[0]).union(real(bounds[1]))


def bounds(value):
    scaled = value * SCALE
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def dyadic_bounds(value):
    return [[int(part) for part in x.man_exp()] for x in (value.lower(), value.upper())]


def complex_bounds(value):
    return [bounds(value.real), bounds(value.imag)]


def gap(left, right):
    """A rounded-down bound on the signed separation of two Arb intervals."""
    return max((left.lower() - right.upper()).lower(),
               (right.lower() - left.upper()).lower())


def factor_power(number):
    for divisor in range(2, isqrt(number) + 1):
        if number % divisor == 0:
            exponent = 0
            while number % divisor == 0:
                number //= divisor
                exponent += 1
            return (divisor, exponent) if number == 1 else None
    return number, 1


def pair_domain():
    limit = (LIMIT - 1) // 2
    powers = [(value, *factor) for value in range(2, limit + 1)
              if (factor := factor_power(value)) is not None]
    pairs = []
    for i, (p, p_base, p_exponent) in enumerate(powers):
        if p * p >= LIMIT:
            break
        for j in range(i + 1, len(powers)):
            q, q_base, q_exponent = powers[j]
            if p * q >= LIMIT:
                break
            pairs.append((p, q, p_base, q_base, p_exponent, q_exponent, j + 1))
    return powers, pairs


def ckm(angles):
    t12, t23, t13, delta = angles
    s12, c12 = t12.sin_cos()
    s23, c23 = t23.sin_cos()
    s13, c13 = t13.sin_cos()
    e = acb(0, delta).exp()
    return (
        (acb(c12*c13), acb(s12*c13), s13*e.conjugate()),
        (-s12*c23-c12*s23*s13*e, c12*c23-s12*s23*s13*e, acb(s23*c13)),
        (s12*s23-c12*c23*s13*e, -c12*s23-s12*c23*s13*e, acb(c23*c13)),
    )


def model_squared(p, q, height):
    endpoint = arb(1) / (p*q)
    middle = arb(1)/p + arb(1)/q + 2 * endpoint.sqrt() * (height*(arb(q)/p).log()).cos()
    total = 1 + middle + endpoint
    return endpoint/total, middle/total, 1/total


def recover(t23, t13, model):
    u, _, t = model
    c12_squared = u / t13.cos()**2
    if not (0 < c12_squared < 1):
        return None
    c12 = c12_squared.sqrt()
    a = (1-c12_squared).sqrt() * t23.sin()
    b = c12 * t23.cos() * t13.sin()
    require(a > 0 and b > 0, "positive interference factors")
    return c12.acos(), (a*a + b*b - t)/(2*a*b)


def margins(angles):
    return [min((angle-real(lo)).lower(), (real(hi)-angle).lower())
            for angle, (lo, hi) in zip(angles, ANGLE_BOX)]


def refine(model, axes):
    pending = [((ANGLE_BOX[1], ANGLE_BOX[2]), 0)]
    examined = 0
    excluded = Counter()
    best_gaps = {}
    unresolved = []
    cosine_range = axes[3].cos()
    while pending:
        rectangle, depth = pending.pop()
        examined += 1
        derived = recover(*map(closed, rectangle), model)
        if derived is not None:
            separation = {name: gap(value, target) for name, value, target in (
                ("theta12", derived[0], axes[0]), ("cos_delta", derived[1], cosine_range)
            )}
            key = max(separation, key=separation.get)
            if separation[key] > 0:
                excluded[key] += 1
                best_gaps[key] = min(best_gaps.get(key, separation[key]), separation[key])
                continue
        middle = tuple((lo+hi)/2 for lo, hi in rectangle)
        t23, t13 = map(real, middle)
        derived = recover(t23, t13, model)
        if derived is not None and -1 < derived[1] < 1:
            angles = (derived[0], t23, t13, derived[1].acos())
            if all(value > 0 for value in margins(angles)):
                return {"closed_rectangles_examined": examined,
                        "free_angles_theta23_theta13": list(map(str, middle))}, angles
        if depth == MAX_DEPTH:
            unresolved.append([list(map(str, edge)) for edge in rectangle])
            continue
        axis = depth % 2
        lo, hi = rectangle[axis]
        for edge in ((lo, middle[axis]), (middle[axis], hi)):
            child = list(rectangle)
            child[axis] = edge
            pending.append((tuple(child), depth + 1))
    return {"closed_rectangles_examined": examined, "excluded_leaves_by_coordinate": dict(excluded),
            "strict_gap_lower_bound_by_coordinate": {k: bounds(v)[0] for k, v in best_gaps.items()},
            "unresolved_rectangles": unresolved}, None


def complex_source(value, height):
    return acb(0, -height*arb(value).log()).exp()/arb(value).sqrt()


def matrix_adjoint(matrix):
    return matrix.conjugate().transpose()


def reconstruct(p, q, order, height, angles, model):
    alpha, beta = (complex_source(value, height) for value in (p, q))
    kernel = tuple(x.conjugate() for x in (alpha*beta, -alpha-beta, acb(1)))
    norm = sum(abs(x)**2 for x in kernel).sqrt()
    w = tuple(kernel[j]/norm for j in order)
    require(all((abs(w[i])**2).overlaps(model[i]) for i in range(3)),
            "direct complex source agrees with the cosine formula")
    v = acb_mat(ckm(angles))
    d = acb_mat(3, 3)
    for i in range(3):
        d[i, i] = w[i]/v[i, 0]
        require(abs(d[i, i]).contains(1), "unit row phase")
    source = acb_mat([[alpha**j, beta**j] for j in order])
    source_star = matrix_adjoint(source)
    f = d * acb_mat([[v[i, 1]/50, v[i, 2]] for i in range(3)])
    left = (source_star * source).inv() * source_star
    coordinates = left * f
    k = coordinates * matrix_adjoint(coordinates)
    det = k.det().real
    require(k[0, 0].real > 0 and det > 0, "strictly positive Hermitian K")
    h = source * k * source_star
    residual = h - f * matrix_adjoint(f)
    error = max(abs(residual[i, j]).upper() for i in range(3) for j in range(3))
    require(error < real("1e-20") and all(residual[i, j].contains(0)
                                         for i in range(3) for j in range(3)),
            "full Gram identity enclosure")
    trace = sum(h[i, i].real for i in range(3))
    product = sum((h[i, i]*h[j, j] - h[i, j]*h[j, i]).real
                  for i, j in combinations(range(3), 2))
    width = (trace**2-4*product).sqrt()
    high = (trace+width)/2
    low = product/high
    require(0 < low < high and low.contains(real("1/2500")) and high.contains(1),
            "ordered normalized eigenvalues")
    square = h*h
    high_projection = [(square[i, i].real-low*h[i, i].real)/(high*width) for i in range(3)]
    mid_projection = [(high*h[i, i].real-square[i, i].real)/(low*width) for i in range(3)]
    moduli = [[1-m-hh, m, hh] for m, hh in zip(mid_projection, high_projection)]
    require(all(moduli[i][j].overlaps(abs(v[i, j])**2) for i in range(3) for j in range(3)),
            "all nine CKM moduli squared from spectral projections")
    jarlskog = (h[0, 1]*h[1, 2]*h[2, 0]).imag/(product*width)
    expected_j = (v[0, 0]*v[1, 1]*v[0, 1].conjugate()*v[1, 0].conjugate()).imag
    require(jarlskog > 0 and jarlskog.overlaps(expected_j), "signed CKM invariant")
    return {"angles_rad": list(map(bounds, angles)),
            "angle_box_margin_lower_bounds_rad": [bounds(x)[0] for x in margins(angles)],
            "K": [[complex_bounds(k[i, j]) for j in range(2)] for i in range(2)],
            "det_K": bounds(det), "gram_residual_abs_upper": bounds(error)[1],
            "mass_squared_eigenvalues": [bounds(arb(0)), bounds(low), bounds(high)],
            "rho_readout": bounds(low/high), "J": bounds(jarlskog),
            "CKM_modulus_squared_readout": [list(map(bounds, row)) for row in moduli]}


def scan(height, pairs, axes, target):
    counts = Counter()
    weakest = None
    candidates = []
    for p, q, p_base, q_base, p_exponent, q_exponent, rank in pairs:
        kind = "prime_only" if p_exponent == q_exponent == 1 else "composite_extension"
        residue = rank % 6
        base = model_squared(p, q, height)
        for order in ORDERS:
            counts[(kind, residue, "assignments")] += 1
            model = tuple(base[index] for index in order)
            separation = max(gap(value, target_value) for value, target_value in zip(model, target))
            if separation > 0:
                counts[(kind, residue, "marginal_excluded")] += 1
                if kind == "composite_extension" and (weakest is None or separation < weakest[0]):
                    weakest = separation, p, q, order
                continue
            result, angles = refine(model, axes)
            if angles is not None:
                outcome = "feasible"
                result["witness"] = reconstruct(p, q, order, height, angles, model)
            else:
                outcome = "unresolved" if result["unresolved_rectangles"] else "refinement_excluded"
            counts[(kind, residue, outcome)] += 1
            candidates.append({"p": p, "q": q, "bases": [p_base, q_base],
                               "exponents": [p_exponent, q_exponent], "q_rank": rank,
                               "kind": kind, "permutation": order, "status": outcome,
                               "first_column_squared": list(map(bounds, model)), **result})
    labels = ("marginal_excluded", "refinement_excluded", "feasible", "unresolved")
    coverage = {}
    for kind in ("prime_only", "composite_extension"):
        coverage[kind] = []
        for residue in range(6):
            total = counts[kind, residue, "assignments"]
            row = {label: counts[kind, residue, label] for label in labels}
            require(sum(row.values()) == total, "per-shard assignment accounting")
            coverage[kind].append({"q_rank_residue": residue, "assignments": total, **row})
    margin, p, q, order = weakest
    independent = abs(complex_source(p, height)+complex_source(q, height))**2
    endpoint = arb(1)/(p*q)
    total = 1+endpoint+independent
    direct = (endpoint/total, independent/total, 1/total)
    direct_gap = max(gap(direct[j], target[i]) for i, j in enumerate(order))
    require(direct_gap > 0, "direct complex check of near-boundary negative control")
    return {"coverage": coverage, "candidates_after_marginal_screen": candidates,
            "weakest_composite_marginal_exclusion": {"p": p, "q": q, "permutation": order,
                "gap_lower_bound_squared": bounds(margin)[0],
                "direct_complex_gap_lower_bound_squared": bounds(direct_gap)[0]}}


def main():
    ctx.prec, ctx.threads = 224, 1
    axes = tuple(map(closed, ANGLE_BOX))
    target = tuple(abs(row[0])**2 for row in ckm(axes))
    require(all(v > arb(1)/LIMIT for v in target), "strict product cutoff on the entire closed box")
    powers, pairs = pair_domain()
    composite = [row for row in pairs if (row[4], row[5]) != (1, 1)]
    prime_count = len(pairs) - len(composite)
    require(prime_count == 9744, "published prime-pair domain size")
    composite_counts = []
    for residue in range(6):
        shard = [row for row in composite if row[6] % 6 == residue]
        exponent_counts = Counter(f"{row[4]},{row[5]}" for row in shard)
        composite_counts.append({"q_rank_residue": residue, "pairs": len(shard),
                                 "both_composite": sum(row[4] > 1 and row[5] > 1 for row in shard),
                                 "same_base": sum(row[2] == row[3] for row in shard),
                                 "by_ordered_exponents": dict(sorted(exponent_counts.items()))})
    results = []
    for n in ORDINALS:
        zero = acb.zeta_zero(n)
        require(zero.real == real("1/2") and zero.imag > 0, "indexed critical-line zero")
        result = scan(zero.imag, pairs, axes, target)
        results.append({"ordinal": n, "height_dyadic_bounds": dyadic_bounds(zero.imag),
                        "height_decimal": zero.imag.str(34), **result})
    pair_sets = {row["ordinal"]: {(x["p"], x["q"]) for x in row["candidates_after_marginal_screen"]
                                  if x["status"] == "feasible"} for row in results}
    shared = [{"ordinals": [i, j], "pairs": sorted(pair_sets[i] & pair_sets[j])}
              for i, j in combinations(ORDINALS, 2)]
    print(json.dumps({"base_commit": "7e56b2badcf9f8fb7c4d29e04fce4e6067a36b33",
                      "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
                      "precision_bits": ctx.prec, "decimal_bounds_denominator": SCALE,
                      "angles_closed_rad": [[str(v) for v in edge] for edge in ANGLE_BOX],
                      "rho": "1/2500", "full_box_light_moduli_squared": list(map(bounds, target)),
                      "strict_product_cap": LIMIT, "rank_from_one": True,
                      "prefix_max": (LIMIT-1)//2, "prefix_count": len(powers),
                      "distinct_prime_pairs": prime_count, "composite_extension": composite_counts,
                      "ordinal_results": results, "pair_intersections": shared}, indent=2))


if __name__ == "__main__":
    main()
