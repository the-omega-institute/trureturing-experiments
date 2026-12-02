#!/usr/bin/env python3
"""Certify exclusion and construction arcs for the free (2,3) flavor shape."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import prod
from random import Random
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, arb_series, ctx

HERE = Path(__file__).resolve().parent
PHASE_DENOM = 1000
IDENTITY = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))
PAIRS = ((0, 1), (0, 2), (1, 2))
TARGET_DIVISIONS = 8
EXCLUSION_DEPTH = 11
FIXED_DENOM = 10**6
CENTER = ("0.22704", "0.04275", "0.00377", "1.139", "0.0004")
CYCLIC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
SOURCES = {
    "ch39-seven-anchor-oriented-triangle.py": "898b872e088dc958e1442b7c06dcbfe8b81174734b12b16e88790c9a76f10ab3",
    "ch39-seven-anchor-oriented-triangle.json": "267b8efc2d6c8ebd4a266b3e0f899a8c1ce55becc9d75a666e3c88d188a9a628",
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def load(name):
    path = HERE / name
    data = path.read_bytes()
    require(sha256(data).hexdigest() == SOURCES[name], f"source digest: {name}")
    return json.loads(data) if path.suffix == ".json" else run_path(str(path))


def interval(lower, upper):
    return arb(lower).union(arb(upper))


def hull(values):
    return interval(min(x.lower() for x in values), max(x.upper() for x in values))


def target_boxes(box, matrix, cover):
    minors, cp, cofactors = [], [], []
    for pars in product(*(cover(lo, hi, TARGET_DIVISIONS) for lo, hi in box)):
        v, vc, g = matrix(pars)
        d = [g[i][i].real for i in range(3)]
        rho = pars[-1]
        require(all(x > 0 for x in d), "positive target diagonal")
        minors.append(tuple((rho*v[k][0]*vc[k][0]).real/(d[i]*d[j])
                            for i, j in PAIRS for k in (3-i-j,)))
        s12, c12 = pars[0].sin_cos()
        s23, c23 = pars[1].sin_cos()
        s13, c13 = pars[2].sin_cos()
        cp.append(s12*s23*s13*c12*c23*c13**2*pars[3].sin()*rho*(1-rho)/prod(d))
        cofactors.append(tuple(-vc[i][0]*v[j][0]*g[k][j]*g[i][k] for i, j, k in CYCLIC))
    cp = hull(cp)
    require(cp > 0, "positive target CP")
    require(all(z.imag < 0 for row in cofactors for z in row), "negative target cofactor imaginary parts")
    cofactor_args = tuple(hull(tuple(z.arg() for z in seq)) for seq in zip(*cofactors, strict=True))
    return tuple(hull(p) for p in zip(*minors, strict=True)), cp, cofactor_args


@lru_cache(maxsize=None)
def polar_cell(index, depth):
    """Enclose cos(alpha) and sin(alpha) on a closed dyadic polar interval."""
    first = arb.pi()*index / 2**depth
    last = arb.pi()*(index+1) / 2**depth
    alpha = first.union(last)
    u, z = alpha.sin_cos()
    return z, u


def cofactor_factor(rows, theta_parts, direction):
    """Factor E by sin(alpha_k), using the chart opposite its vanishing pole."""
    (zi, ui), (zj, uj), (zk, uk) = rows
    (sij, cij), (sik, cik), (sjk, cjk) = theta_parts
    denominator = 1-direction*zk
    if not denominator > 0:
        return None
    quotient = uk/denominator
    return (direction*sij*cij*ui*uj*quotient
            + direction*sij*(zi*zj*uk-ui*uj*uk*cik*cjk-zi*uj*zk*cjk-zj*ui*zk*cik)
            - cij*(ui*zj*sik-uj*zi*sjk))


def source_filter(rows, s, c, c2, minors, cp, oriented_checks):
    for (i, j), cosine, goal in zip(PAIRS, (c, c2, c), minors, strict=True):
        zi, ui = rows[i]
        zj, uj = rows[j]
        if not ((1-zi*zj-ui*uj*cosine)/2).overlaps(goal):
            return "minor"
    (z0, u0), (z1, u1), (z2, u2) = rows
    p = s*(2*c*u0*u2*z1-u0*u1*z2-u1*u2*z0)/4
    if not p.overlaps(cp):
        return "cp"
    for indices, parts, direction, sign in oriented_checks:
        factor = cofactor_factor(tuple(rows[i] for i in indices), parts, direction)
        if factor is not None and ((sign < 0 and factor > 0) or (sign > 0 and factor < 0)):
            return "oriented_cofactor"
    return None


def exclude_slab(lo, hi, targets, max_depth):
    minors, cp, cofactors = targets
    theta = interval(arb(lo)/PHASE_DENOM, arb(hi)/PHASE_DENOM)
    s, c = theta.sin_cos()
    c2 = (2*theta).cos()
    # |4P| <= 4 |sin(theta)| by the triangle inequality on the CP polynomial.
    if abs(s) < cp.lower():
        return True, {"cp": 1}
    trig = {-2: (- (2*theta).sin(), c2), -1: (-s, c), 1: (s, c), 2: ((2*theta).sin(), c2)}
    oriented_checks = []
    for indices, target in zip(CYCLIC, cofactors, strict=True):
        i, j, k = indices
        parts = trig[j-i], trig[k-i], trig[k-j]
        sij, cij = parts[0]
        for direction in (1, -1):
            halfplane = (direction*(j-i)*theta+target).sin()
            sign = -1 if halfplane < 0 else int(halfplane > 0)
            if sign:
                oriented_checks.append((indices, parts, direction, sign))
    counts = Counter()
    stack = [((0, 0), (0, 0), (0, 0))]
    while stack:
        indexes = stack.pop()
        reason = source_filter(tuple(polar_cell(*cell) for cell in indexes),
                               s, c, c2, minors, cp, oriented_checks)
        if reason:
            counts[reason] += 1
            continue
        axis = min(range(3), key=lambda i: indexes[i][1])
        index, depth = indexes[axis]
        if depth == max_depth:
            return False, counts
        for child in (2*index+1, 2*index):
            stack.append(indexes[:axis]+((child, depth+1),)+indexes[axis+1:])
    return True, counts


def target_center(matrix, parameters):
    _, _, g = matrix(tuple(map(arb, parameters)))
    d = tuple(g[i][i].real for i in range(3))
    return tuple(2*(g[i][j]*g[j][i]).real/(d[i]*d[j])-1 for i, j in PAIRS)


def dot_equations(alpha, theta, target, derivative):
    sines, cosines = zip(*(a.sin_cos() for a in alpha), strict=True)
    if not derivative:
        return tuple(cosines[i]*cosines[j]+sines[i]*sines[j]*((j-i)*theta).cos()-r
                     for (i, j), r in zip(PAIRS, target, strict=True))
    jacobian = []
    for i, j in PAIRS:
        c = ((j-i)*theta).cos()
        row = [arb(0)]*3
        row[i] = -sines[i]*cosines[j]+cosines[i]*sines[j]*c
        row[j] = -cosines[i]*sines[j]+sines[i]*cosines[j]*c
        jacobian.append(row)
    return arb_mat(jacobian)


def move_center(seed, theta, target):
    value = arb_mat([[a] for a in seed])
    for _ in range(6):
        alpha = tuple(value[i, 0].mid() for i in range(3))
        v = arb_mat([[x] for x in dot_equations(alpha, theta, target, False)])
        inverse = dot_equations(alpha, theta, target, True).inv()
        value = arb_mat([[x] for x in alpha])-inverse*v
    return tuple(value[i, 0].mid() for i in range(3))


def construct_cell(lo, hi, seed, target):
    center = arb(lo+hi)/(2*PHASE_DENOM)
    theta = interval(arb(lo)/PHASE_DENOM, arb(hi)/PHASE_DENOM)
    alpha = move_center(seed, center, target)
    inverse = dot_equations(alpha, center, target, True).inv()
    c = arb_mat([[inverse[i, j].mid() for j in range(3)] for i in range(3)])
    require(not c.det().contains(0), f"invertible approximate inverse {lo}")
    error = c*arb_mat([[x] for x in dot_equations(alpha, theta, target, False)])
    for enlargement in (2, 3, 5, 8):
        offsets = tuple((enlargement*abs(error[i, 0]).upper()+arb("0.0001")).upper() for i in range(3))
        x = tuple(arb(a, r) for a, r in zip(alpha, offsets, strict=True))
        if not all(0 < a < arb.pi() for a in x):
            continue
        derivative = dot_equations(x, theta, target, True)
        linear = arb_mat(IDENTITY)-c*derivative
        # Weighted sup norm for the affine preconditioned fixed-point map.
        weighted_rows = [sum(abs(linear[i, j])*offsets[j] for j in range(3)) for i in range(3)]
        margins = [offsets[i]-abs(error[i, 0])-weighted_rows[i] for i in range(3)]
        if not all(m > 0 for m in margins):
            continue
        u, z = zip(*(a.sin_cos() for a in x), strict=True)
        s, cosine = theta.sin_cos()
        p = s*(2*cosine*u[0]*u[2]*z[1]-u[0]*u[1]*z[2]-u[1]*u[2]*z[0])/4
        require(p > 0, f"constructive positive CP {lo}")
        return alpha, min(m.lower() for m in margins), p.lower()
    raise ArithmeticError(f"no inward image on phase cell {lo, hi}")


def construct_band(lo, hi, seed, parameters, box, matrix, ticks):
    require(all(arb(left) < arb(value) < arb(right)
                for value, (left, right) in zip(parameters, box, strict=True)),
            "strictly interior target parameters")
    target = target_center(matrix, parameters)
    alpha = tuple(map(arb, seed))
    margin = arb(1)
    cp = arb(1)
    for left in range(lo, hi):
        alpha, cell_margin, cell_cp = construct_cell(left, left+1, alpha, target)
        margin, cp = min(margin, cell_margin), min(cp, cell_cp)
    return {"interval": (lo, hi), "cell_width_ticks": 1, "seed": seed,
            "target_parameters": parameters, "inward_margin_lower": ticks(margin)[0],
            "cp_lower": ticks(cp)[0]}


CONSTRUCTIONS = (
    (758, 785, ("3.13", "1.76", "1.4"),
     ("0.227778", "0.043128", "0.003698", "1.1183", "0.0003964")),
    (782, 844, ("3.12", "1.75", "1.394"), CENTER),
    (844, 994, ("1.75", "0.56", "1.17"), CENTER),
    (991, 1013, ("1.39", ".05", ".87"),
     ("0.227778", "0.043128", "0.003698", "1.1183", "0.0004036")),
    (1120, 1150, ("1.39", "2.28", "3.139"),
     ("0.226302", "0.042372", "0.003842", "1.1183", "0.0003964")),
    (1145, 2141, ("1.398", "2.282", "3.135"), CENTER),
    (2138, 2160, ("1.78", "3.1", "2.29"),
     ("0.226302", "0.042372", "0.003842", "1.1597", "0.0003964")),
)
EXCLUSIONS = ((0, 746), (1020, 1112), (2169, 3142))
FIXED_ARCS = (
    ("8533062591", 1371235, 1398500, 100),
    ("2852211511", 1482400, 1483950, 10),
)


def merge_intervals(intervals):
    merged = []
    for lo, hi in sorted(intervals):
        if merged and lo <= merged[-1][1]:
            merged[-1] = merged[-1][0], max(hi, merged[-1][1])
        else:
            merged.append((lo, hi))
    return merged


def exclude_band(lo, hi, targets):
    counts = Counter()
    for left in range(lo, hi, 2):
        right = min(left+2, hi)
        excluded, leaves = exclude_slab(left, right, targets, EXCLUSION_DEPTH)
        require(excluded, f"unresolved within proposed exclusion band: {left, right}")
        counts.update(leaves)
    return {"interval": (lo, hi), "phase_cell_max_width_ticks": 2, "excluded_leaves": counts}


def crosscheck_factors():
    rng = Random(20261203)
    for _ in range(64):
        theta = arb(rng.randint(-40, 40))/17
        alpha = [arb(rng.randint(1, 52))/17 for _ in range(3)]
        eta = acb(0, theta).exp()
        spin = [(acb((a/2).cos()), (a/2).sin()*eta**i) for i, a in enumerate(alpha)]
        rows = tuple((a.cos(), a.sin()) for a in alpha)
        h = [[sum(a*b.conjugate() for a,b in zip(spin[i], spin[j], strict=True))
              for j in range(3)] for i in range(3)]
        for i, j, k in CYCLIC:
            z = (h[j][i]*h[k][k]-h[j][k]*h[k][i])*h[k][j]*h[i][k]
            trigs = tuple(((b-a)*theta).sin_cos() for a,b in ((i,j),(i,k),(j,k)))
            ordered = tuple(rows[m] for m in (i,j,k))
            for sign in (-1, 1):
                direct = 4*(eta**(sign*(j-i))*z).imag
                factored = rows[k][1]*cofactor_factor(ordered, trigs, sign)
                require(abs(direct-factored) < arb("1e-40"), "cyclic oriented cofactor identity")
    return 64*len(CYCLIC)*2


def fixed_quantities(a, b, theta):
    cosines = {1: theta.cos(), 2: (2*theta).cos()}
    diagonal = tuple(x*x+y*y for x, y in zip(a, b, strict=True))
    minors = [(a[i]*b[j]-a[j]*b[i])**2
              + 2*a[i]*a[j]*b[i]*b[j]*(1-cosines[j-i]) for i, j in PAIRS]
    determinant = sum(minors)
    trace = sum(diagonal)
    gap = (trace**2-4*determinant).sqrt()
    high = (trace+gap)/2
    low = determinant/high
    w = tuple(m/determinant for m in reversed(minors))
    p_high = tuple((d-low*(1-x))/gap for d, x in zip(diagonal, w, strict=True))
    h = p_high[0]
    k = 1-h
    u = k-w[0]
    v = p_high[1]
    # Expand the unnormalized CP loop rather than multiplying uncertain complex entries.
    z = tuple(x*x-y*y for x, y in zip(a, b, strict=True))
    kappa = tuple(x*y for x, y in zip(a, b, strict=True))
    cp = theta.sin()*(2*cosines[1]*kappa[0]*kappa[2]*z[1]
                      - kappa[0]*kappa[1]*z[2]-kappa[1]*kappa[2]*z[0])
    j = cp/(determinant*gap)
    x = (w[1]*k**2-u*(k-v)-(k-u)*v*h)/2
    y = j*k
    return (u/k, v/k, h, x, y, low/high, determinant, gap, j)


def fixed_margins(quantities, box):
    s12, s23, s13, x, y, rho, determinant, gap, j = quantities
    result = []
    for value, (lo, hi) in zip((s12, s23, s13), box[:3], strict=True):
        result.extend((value-arb(lo).sin()**2, arb(hi).sin()**2-value))
    lo, hi = map(arb, box[3])
    result.extend((y*lo.cos()-x*lo.sin(), x*hi.sin()-y*hi.cos()))
    lo, hi = map(arb, box[4])
    return (*result, rho-lo, hi-rho, determinant, gap, j)


def fixed_arc(number, lo, hi, width, records, integer, ticks):
    row = records["anchors"][number]
    real, imaginary = records["relative_phases_ticks"][number]
    tick_denominator = records["tick_denominator"]
    anchor = (interval(*real)/tick_denominator).acos()
    a, b = row["A"], row["B"]
    if imaginary[1] < 0:
        a, b = b, a
    require(arb(lo)/FIXED_DENOM < anchor < arb(hi)/FIXED_DENOM, f"fixed arc anchored at {number}")
    sample = anchor.mid()
    eta = acb(0, sample).exp()
    reference = integer["spectral_readout"](a, b, eta)
    q = fixed_quantities(a, b, sample)
    readout = (*(v.sqrt().asin() for v in q[:3]), acb(q[3], q[4]).arg(), q[5])
    require(all((x-y).contains(0) and abs(x-y) < arb("1e-40")
                for x,y in zip(readout, reference, strict=True)), "fixed readout cross-check")
    minima = [None]*13
    for left in range(lo, hi, width):
        right = min(left+width, hi)
        center = arb(left+right)/(2*FIXED_DENOM)
        theta = interval(arb(left)/FIXED_DENOM, arb(right)/FIXED_DENOM)
        radius = theta-center
        at_center = fixed_margins(fixed_quantities(a, b, center), integer["BOX"])
        series = arb_series([theta, 1])
        on_cell = fixed_margins(fixed_quantities(a, b, series), integer["BOX"])
        for i, (value, polynomial) in enumerate(zip(at_center, on_cell, strict=True)):
            bound = (value+radius*polynomial[1]).lower()
            require(bound > 0, f"fixed shape {number}: margin {i} on {left, right}")
            minima[i] = bound if minima[i] is None else min(minima[i], bound)
    return {"ordinal": int(number), "interval": (lo, hi), "A": a, "B": b,
            "cell_width_ticks": width, "strict_margin_lower_ticks": [ticks(v)[0] for v in minima]}


def main():
    ctx.prec, ctx.threads, ctx.cap = 176, 1, 2
    oriented = load("ch39-seven-anchor-oriented-triangle.py")
    anchors = load("ch39-seven-anchor-oriented-triangle.json")
    integer = oriented["load"]("ch39-integer-prime-clock-ckm.py")
    matrix = oriented["load"]("ch39-two-prime-schur-ckm.py")["matrix"]
    ticks = oriented["ticks"]
    identity_checks = crosscheck_factors()
    positive = [construct_band(*setup, integer["BOX"], matrix, ticks) for setup in CONSTRUCTIONS]
    positive_bands = merge_intervals(band["interval"] for band in positive)
    targets = target_boxes(integer["BOX"], matrix, oriented["cover"])
    exclusions = [exclude_band(lo, hi, targets) for lo, hi in EXCLUSIONS]
    require(arb(EXCLUSIONS[-1][1])/PHASE_DENOM > arb.pi(), "seam covered")
    fixed = [fixed_arc(*setup, anchors, integer, ticks) for setup in FIXED_ARCS]
    named = {}
    for number, (real, _) in anchors["relative_phases_ticks"].items():
        theta = (interval(*real)/anchors["tick_denominator"]).acos()
        status = anchors["anchors"][number]["status"]
        bands = positive_bands if status == "feasible" else EXCLUSIONS
        require(any(arb(lo)/PHASE_DENOM < theta < arb(hi)/PHASE_DENOM for lo, hi in bands),
                f"whole interval classifies the published ordinal {number}")
        named[number] = {"absolute_radians_ticks": ticks(theta), "classification": status}
    partition = sorted((*EXCLUSIONS, *positive_bands))
    require(partition[0][0] == 0 and partition[-1][1] == EXCLUSIONS[-1][1]
            and all(a[1] < b[0] for a,b in zip(partition, partition[1:])), "disjoint circle partition")
    open_gaps = [(a[1], b[0]) for a,b in zip(partition, partition[1:])]
    yes_length = arb(2*sum(hi-lo for lo,hi in positive_bands))/PHASE_DENOM
    unresolved_length = arb(2*sum(hi-lo for lo,hi in open_gaps))/PHASE_DENOM
    full_circle = 2*arb.pi()
    no_length = full_circle-yes_length-unresolved_length
    ceiling = (yes_length+unresolved_length)/full_circle
    data = {
        "sources_sha256": SOURCES, "precision_bits": ctx.prec, "outward_denominator": oriented["SCALE"],
        "phase_denominator": PHASE_DENOM, "fixed_phase_denominator": FIXED_DENOM,
        "phase_coordinate": "acos(Re eta) in [0,pi]; reflect closed bands and clip final exclusion at pi",
        "closed_box": dict(zip(integer["NAMES"], integer["BOX"], strict=True)),
        "target_divisions_per_axis": TARGET_DIVISIONS, "source_max_dyadic_depth_per_axis": EXCLUSION_DEPTH,
        "target_M_ticks": [ticks(x) for x in targets[0]], "target_P_ticks": ticks(targets[1]),
        "target_cyclic_cofactor_arg_ticks": [ticks(x) for x in targets[2]],
        "cofactor_identity_crosschecks": identity_checks, "passed_band_proofs": positive,
        "passed_bands": positive_bands, "excluded_band_proofs": exclusions, "open_unresolved_bands": open_gaps,
        "published_ordinals": named, "fixed_upper_half_witnesses": fixed,
        "length_radians_ticks": {"pass": ticks(yes_length), "exclude": ticks(no_length),
                                  "unresolved": ticks(unresolved_length)},
        "free_shape_density_lower_ticks": ticks(yes_length/full_circle)[0],
        "free_shape_density_upper_ticks": ticks(ceiling)[1],
        "any_one_fixed_shape_density_upper_ticks": ticks(ceiling/2)[1],
        "fixed_witness_density_lower_ticks": {
            proof["ordinal"]: ticks(arb(proof["interval"][1]-proof["interval"][0])
                                    /(FIXED_DENOM*full_circle))[0] for proof in fixed},
    }
    print(json.dumps(data, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
