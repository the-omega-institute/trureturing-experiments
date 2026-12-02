#!/usr/bin/env python3
"""Certify equal-weight C3 shell coherence up to a free common phase."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
CP_SOURCE = "ch39-natural-two-source-cp-phase.py"
CP_SHA = "7f63fbd627256f5de2ec7ad89fde7fa038778c83431aa077b7424d78d87bc287"
MARGINS = (7, 6, 6)
RHO = Fraction(1, 2500)
IDENTITY = ((7, 0, 0), (0, 6, 0), (0, 0, 6))
MAX_DEPTH = 36

# Each segment fixes theta13 and varies theta23 between the stated endpoints.
CASES = (
    ((9246927185, 29, 443), ("0.553", "0.576"),
     ("0.003762", "0.04234", "0.04258"),
     (IDENTITY,) * 3 + (((4, 0, 3), (3, 1, 2), (0, 5, 1)),)),
    ((17407131733, 31, 389), ("0.590", "0.610"),
     ("0.003778", "0.04312", "0.04316"),
     (((6, 1, 0), (0, 5, 1), (1, 0, 5)),)),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def compositions(total):
    for a in range(total + 1):
        for b in range(total - a + 1):
            yield a, b, total - a - b


def differences(table):
    return tuple(sum(table[i][(i + j) % 3] for i in range(3)) for j in range(3))


def norm_numerator(counts):
    a, b, c = counts
    return a*a + b*b + c*c - a*b - b*c - c*a


def transport_counts(h):
    margins = tuple(h * m for m in MARGINS)
    seen = set()
    tables = 0
    for first, second in product(compositions(margins[0]), compositions(margins[1])):
        third = tuple(m - a - b for m, a, b in zip(margins, first, second, strict=True))
        # The column residual has sum margins[2] by conservation of total count.
        if min(third) >= 0:
            seen.add(differences((first, second, third)))
            tables += 1
    return seen, tables


def outward_rational(x):
    return [Fraction(int(m)) * Fraction(2)**int(e) for m, e in
            (x.lower().man_exp(), x.upper().man_exp())]


def strict_rational_lower(x, scale):
    # A floor minus one guarantees a strict inequality even at an integer.
    return Fraction(int((x*scale).lower().floor().unique_fmpz()) - 1, scale)


def enumerate_shells(last_h, outer, rational, scale):
    lo, hi = outer
    one_shell = []
    trials = []
    for h in range(1, last_h + 1):
        size = 19*h
        denominator = size**2
        unrestricted = tuple(compositions(size))
        feasible, tables = transport_counts(h)
        hits = [ns for ns in unrestricted if lo <= Fraction(norm_numerator(ns), denominator) <= hi]
        feasible_hits = [ns for ns in hits if ns in feasible]
        require(bool(feasible_hits) == (h == last_h), "the stated h is the first feasible shell count")
        lower = [norm_numerator(ns) for ns in feasible if Fraction(norm_numerator(ns), denominator) < lo]
        upper = [norm_numerator(ns) for ns in feasible if Fraction(norm_numerator(ns), denominator) > hi]
        trials.append({
            "h": h, "N": size, "all_ordered_triples": len(unrestricted),
            "transport_tables": tables, "transport_feasible_ordered_triples": len(feasible),
            "nearest_transport_numerator_below_outer_box": max(lower),
            "nearest_transport_numerator_above_outer_box": min(upper),
            "unrestricted_hits": [{"counts": ns, "numerator": norm_numerator(ns)} for ns in hits],
            "transport_hits": feasible_hits,
        })
        if h != 1:
            continue
        for numerator in sorted({norm_numerator(ns) for ns in unrestricted}):
            squared = Fraction(numerator, denominator)
            triples = [ns for ns in unrestricted if norm_numerator(ns) == numerator]
            record = {"numerator": numerator, "squared_radius": str(squared),
                      "ordered_triples": triples,
                      "transport_feasible_triples": [ns for ns in triples if ns in feasible]}
            if squared < lo or squared > hi:
                edge = lo if squared < lo else hi
                squared_gap = abs(squared - edge)
                radius_gap = abs(rational(squared).sqrt() - rational(edge).sqrt())
                lower_gap = strict_rational_lower(radius_gap, scale)
                require(lower_gap > 0, "positive strict distance from entire CKM box")
                record.update(squared_distance_gt=str(squared_gap), radius_distance_gt=str(lower_gap))
            one_shell.append(record)
    return trials, one_shell


def sum_tables(tables):
    for table in tables:
        require(all(a >= 0 for row in table for a in row), "nonnegative table entries")
        require(tuple(map(sum, table)) == tuple(map(sum, zip(*table))) == MARGINS,
                "equal character margins separately in each full shell")
    return tuple(tuple(sum(table[i][j] for table in tables) for j in range(3)) for i in range(3))


def evaluate(angles, setup):
    cp, matrix, left, light, model, gram_det, rho = setup
    _, values, v = cp["kernel_enclosure"](angles, left, light, model, rho, matrix)
    if values is None:
        return None
    kpp, real, imag, kqq = values
    diagonal_product = kpp*kqq
    # det K = rho / det(S†S) at every compatible point. The quotient
    # therefore avoids repeated interval use of the off-diagonal factors.
    magnitude2 = 1 - rho/(gram_det*diagonal_product)
    direct = (real**2 + imag**2)/diagonal_product
    magnitude2 = magnitude2.intersection(direct)
    coherence = acb(real, imag)/diagonal_product.sqrt()
    j = (v[0][0]*v[1][1]*(v[0][1]*v[1][0]).conjugate()).imag
    return magnitude2, kpp, kqq, coherence.real, coherence.imag, j


def cover_full_box(parent, cp, setup, outer):
    rational, interval = parent["rational"], parent["interval"]
    angle_box = parent["ANGLE_BOX"]
    axes = [interval(bounds) for bounds in angle_box]
    axes[3] = axes[3].cos()
    domain = tuple(tuple(map(Fraction, angle_box[i])) for i in (1, 2))
    pending = [(domain, 0)]
    counts, terminal = Counter(), Counter()
    minimum, maximum = Fraction(1), Fraction(0)
    while pending:
        bounds, depth = pending.pop()
        counts["examined"] += 1
        angles, rejection = cp["cover"](bounds, setup[4], axes, parent["eliminated_angles"], interval)
        if rejection:
            counts[f"excluded_{rejection}"] += 1
            terminal[depth] += 1
            continue
        data = evaluate(angles, setup)
        if data is not None and rational(outer[0]) < data[0] < rational(outer[1]):
            lo, hi = outward_rational(data[0])
            minimum, maximum = min(minimum, lo), max(maximum, hi)
            counts["retained"] += 1
            terminal[depth] += 1
            continue
        require(depth < MAX_DEPTH, f"unresolved closed cell: {bounds}")
        counts["split"] += 1
        axis = depth % 2
        lo, hi = bounds[axis]
        midpoint = (lo + hi) / 2
        for child_axis in ((lo, midpoint), (midpoint, hi)):
            child = list(bounds)
            child[axis] = child_axis
            pending.append((tuple(child), depth + 1))
    require(counts["retained"] > 0 and counts["examined"] == 2*counts["split"] + 1,
            "complete binary cover")
    require(sum(Fraction(n, 2**depth) for depth, n in terminal.items()) == 1,
            "terminal cells cover the whole rectangle")
    require(outer[0] < minimum <= maximum < outer[1], "strict rational enclosing interval")
    scale = parent["SCALE"]
    return {"counts": dict(counts), "unresolved": 0,
            "terminal_depth_counts": dict(sorted(terminal.items())),
            "squared_radius_strictly_inside": list(map(str, outer)),
            "squared_radius_outward": [int(minimum*scale//1), int(-(-maximum*scale//1))]}


def witness(parent, setup, segment, target, alpha, beta, permutation):
    rational, interval, outward = (parent[name] for name in ("rational", "interval", "outward"))
    t13, lo, hi = map(Fraction, segment)
    angle_box = parent["ANGLE_BOX"]
    rho = setup[-1]
    gram_det = setup[-2]
    subdivisions = 64

    def read(t23):
        theta13 = rational(t13)
        theta12, cosine = parent["eliminated_angles"](t23, theta13, setup[4])
        require(-1 < cosine < 1, "continuous positive arccos branch on witness segment")
        angles = (theta12, t23, theta13, cosine.acos())
        require(all(rational(a) < x < rational(b) for x, (a, b) in zip(angles, angle_box, strict=True)),
                "all four angles strictly inside on witness segment")
        data = evaluate(angles, setup)
        require(data is not None and data[-1] > 0 and rho/gram_det > 0,
                "positive definite kernel and oriented J throughout witness segment")
        return angles, data

    for i in range(subdivisions):
        a = lo + (hi-lo)*i/subdivisions
        b = lo + (hi-lo)*(i+1)/subdivisions
        read(interval((a, b)))

    endpoints = []
    radius = rational(target)
    for t23 in (lo, hi):
        angles, data = read(rational(t23))
        endpoints.append({"theta23": str(t23), "squared_radius": outward(data[0]),
                          "direct_gram_readout": parent["reconstruct"](
                              alpha, beta, permutation, angles, setup[1])})
    require(read(rational(lo))[1][0] > radius > read(rational(hi))[1][0],
            "strict opposite signs for IVT")

    # Tighten a sign-changing bracket. No uniqueness is needed.
    for _ in range(28):
        midpoint = (hi + lo)/2
        value = read(rational(midpoint))[1][0]
        if value > radius:
            lo = midpoint
        elif value < radius:
            hi = midpoint
        else:
            break
    angles, data = read(interval((lo, hi)))
    require(data[0].contains(radius), "localized IVT radius")
    _, kpp, kqq, re, im, j = data
    return {"theta13_fixed": str(t13), "segment_subdivisions_verified": subdivisions,
            "endpoints": endpoints, "theta23_exact_root_bracket": list(map(str, (lo, hi))),
            "angles_at_root_outward": list(map(outward, angles)),
            "squared_radius_outward": outward(data[0]),
            "det_K": outward(rho/gram_det), "K_pp": outward(kpp), "K_qq": outward(kqq),
            "C_at_root_real_imag": list(map(outward, (re, im))), "J_at_root": outward(j)}


def scan(case, parent, cp, ckm, previous, outer_source, inner_source):
    candidate, outer, segment, tables = case
    ordinal, p, q = candidate
    outer = tuple(map(Fraction, outer))
    row = next(row for row in previous["ordinals"] if row["ordinal"] == ordinal)
    prior = next(s for s in row["component_survivors"]
                 if (s["p"], s["q"], s["status"]) == (p, q, "inside"))
    permutation = tuple(prior["permutation"])
    require(permutation == (2, 1, 0), "published CKM source order")
    record = next(r[4] for r in inner_source["WITNESSES"] if r[2] == ordinal)
    height, zero = parent["height_for"](ordinal, outer_source["hardy_sign"],
                                        {ordinal: record}, inner_source["DYADIC_DENOMINATOR"])
    require(zero["height"] == row["zero"]["height"], "recomputed ordinal height")
    alpha, beta, left, light, model, gram_det = cp["source_data"](height, p, q, permutation)
    setup = (cp, ckm["matrix"], left, light, model, gram_det, parent["rational"](RHO))
    cover = cover_full_box(parent, cp, setup, outer)
    h = len(tables)
    trials, one_shell = enumerate_shells(h, outer, parent["rational"], parent["SCALE"])
    aggregate = sum_tables(tables)
    counts = differences(aggregate)
    require(counts in trials[-1]["transport_hits"], "explicit witness survives exact enumeration")
    target = Fraction(norm_numerator(counts), (19*h)**2)
    return {"ordinal": ordinal, "primes": [p, q], "permutation": permutation,
            "zero": zero, "whole_ckm_box": cover, "minimum_shell_copies": h,
            "integer_enumeration": trials, "one_shell_distance_by_numerator": one_shell,
            "witness": {"squared_radius_exact": str(target), "difference_counts": counts,
                        "transport_aggregate": aggregate, "transport_per_shell": tables,
                        **witness(parent, setup, segment, target, alpha, beta, permutation)}}


def main():
    ctx.prec, ctx.threads = 192, 1
    cp_path = ROOT / CP_SOURCE
    require(sha256(cp_path.read_bytes()).hexdigest() == CP_SHA, "fixed CP-phase source")
    cp = run_path(str(cp_path))
    parent = run_path(str(cp["checked_file"](".py", cp["PARENT_CODE_SHA"])))
    previous = json.loads(cp["checked_file"](".json", cp["PARENT_DATA_SHA"]).read_text())
    phase, ckm = [parent["source"](*entry) for entry in parent["SOURCES"]]
    outer_source, inner_source = [phase["load_source"](*entry) for entry in phase["SOURCES"]]
    results = [scan(case, parent, cp, ckm, previous, outer_source, inner_source) for case in CASES]
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "verified_cp_phase_source_sha256": CP_SHA, "precision_bits": ctx.prec,
        "outward_denominator": parent["SCALE"], "closed_ckm_angle_box": parent["ANGLE_BOX"],
        "normalized_squared_mass_spectrum": ["0", str(RHO), "1"],
        "margins_per_source_per_shell": MARGINS, "unit_phase_multiplier_free": True,
        "results": results,
    }, indent=2))


if __name__ == "__main__":
    main()
