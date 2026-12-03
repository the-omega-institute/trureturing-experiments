#!/usr/bin/env python3
"""Certify the uniform projected quark mass obstruction with python-flint 0.9.0."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt

from flint import acb, acb_mat, arb, arb_series, ctx


RADIUS_SQUARED = 867
CLOCK_LENGTHS_SQUARED = (724, 804)
OFFSET = Fraction(1823, 60)
SOFTENING_NUMERATOR = Fraction(23, 25 * 2**20)
EXTENDED_MAX_DELTA = Fraction(1, 4096)
CHARGES = {"u": -4, "d": 2}
ORDER = ("d1", "u1", "u2", "d2", "d3", "u3")

# Upper endpoints equal (bin + 1)/2**96. The six bins are pinned in the note.
GRAM_BINS = (
    (),
    (79164649776018547114746344827,),
    (78976713806822045219190780366, 79165616124469926724257714927),
    (78671837523006435877920812156, 78982331081163686403340645257,
     79167467220854044217387473963),
)

# Antusch, Hinze and Saad, arXiv:2510.01312v2, Table 2 at 1 TeV.
YUKAWAS = {
    "u": ("0.00000615", "0.00000014"),
    "c": ("0.00311", "0.00005"),
    "t": ("0.8616", "0.0043"),
    "d": ("0.0000135", "0.0000002"),
    "s": ("0.000268", "0.000003"),
    "b": ("0.01401", "0.00009"),
}

# Each pair is a proposed strict bracket. Opposite determinant signs at
# its exact decimal endpoints are checked for both projections.
BRACKETS = {
    "Gram": dict(zip(ORDER, (
        ("15.810274087", "15.810274093"),
        ("15.811133215", "15.811133222"),
        ("18.9643257", "18.9643259"),
        ("18.9822521", "18.9822523"),
        ("19.0175770", "19.0175772"),
        ("19.0349916", "19.0349918"),
    ), strict=True)),
    "Principal rays": dict(zip(ORDER, (
        ("16.0012239", "16.0012241"),
        ("16.0048944", "16.0048946"),
        ("18.8764518", "18.8764520"),
        ("18.9388004", "18.9388006"),
        ("19.0599754", "19.0599756"),
        ("19.1186535", "19.1186538"),
    ), strict=True)),
}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def shell_geometry():
    points = {
        p for p in product(range(isqrt(RADIUS_SQUARED) + 1), repeat=3)
        if dot(p, p) == RADIUS_SQUARED
    }
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    sites = outer + inner + sorted(points.difference(outer, inner))
    require(len(sites) == len(points) == 19 and min(map(min, sites)) > 0, "shell census")
    pole = sites.index((17, 17, 17))
    rays = []
    for axis in range(3):
        a, b = set(range(3)) - {axis}
        candidates = [
            (sum((v - 17)**2 for v in point), i)
            for i, point in enumerate(sites) if point[a] == point[b] < point[axis] <= 5*point[a]
        ]
        candidates.sort()
        require(candidates[0][0] == 68 < candidates[1][0], f"ray {axis}")
        rays.append(candidates[0][1])
    kept = (pole, *rays)
    require(kept == (14, 8, 7, 6), "compression sites")
    softened = tuple(sorted(sites.index(p) for p in ((1, 5, 29), (5, 29, 1), (29, 1, 5))))
    require(softened == (0, 3, 4) and not set(softened).intersection(kept), "soft spoke orbit")
    edges = {}
    degrees = Counter()
    for i, j in combinations(range(len(sites)), 2):
        distance = 2 * (RADIUS_SQUARED - dot(sites[i], sites[j]))
        if distance <= 804:
            edges[i, j] = distance
            degrees.update((i, j))
    require(len(edges) == 135 and all(degrees[i] == 18 for i in kept), "edge census and degrees")
    internal = {pair: d for pair, d in edges.items() if set(pair).issubset(kept)}
    require(len(internal) == 6, "four-site induced graph")
    require(all(d == (68 if pole in pair else 200) for pair, d in internal.items()), "internal lengths")
    require(set(internal.values()).isdisjoint(CLOCK_LENGTHS_SQUARED), "clock support")
    require(all(tuple(sorted((pole, site))) in edges for site in softened), "soft spoke edges")
    # Restrict each neutral spoke incidence vector before forming its outer product.
    incidence = acb_mat([[int(i == pole) - int(i == site) for site in softened] for i in kept])
    correction = incidence * incidence.transpose()
    require(correction == acb_mat([[3 * int(i == j == 0) for j in range(4)] for i in range(4)]),
            "restricted softening perturbation")
    return sites, kept, softened, internal


def four_site_reference(charge, sites, kept, internal):
    pole = sites[kept[0]]
    matrix = acb_mat([[18 * int(i == j) for j in range(4)] for i in range(4)])
    for (i, j), distance in internal.items():  # Original orientation i < j.
        if kept[0] in (i, j):
            phase = acb(1)
        else:
            x, y = sites[i], sites[j]
            det = sum(pole[l] * (x[(l + 1) % 3] * y[(l + 2) % 3]
                                 - x[(l + 2) % 3] * y[(l + 1) % 3]) for l in range(3))
            real = RADIUS_SQUARED*(RADIUS_SQUARED + dot(pole, x) + dot(x, y) + dot(y, pole))
            link = acb(real, -arb(RADIUS_SQUARED).sqrt() * det)
            phase = link / abs(link)
            if distance == 200:
                phase = -phase
        power = (phase.conjugate() if charge < 0 else phase)**abs(charge)
        row, col = kept.index(i), kept.index(j)
        matrix[row, col] = -power
        matrix[col, row] = -power.conjugate()
    return matrix


def gram_sources():
    # Replay the published xi calibration, using Taylor coefficients of xi.
    masses = []
    for j in range(4):
        s = arb_series([arb(1)/2 + j, 1])
        xi = s*(s-1)/2 * ((-s/2)*arb.pi().log()).exp() * (s/2).gamma() * s.zeta()
        masses.append(xi[2]/xi[0] if j == 0 else xi[1]/(2*j*xi[0]))

    lower = [[arb(0) for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(i + 1):
            if i == j:
                gram = arb(1)
            else:
                entry = (i*masses[i] + j*masses[j]) / ((i+j)*(masses[i]*masses[j]).sqrt())
                bin_number = GRAM_BINS[i][j]
                lo, hi = arb(bin_number) / 2**96, arb(bin_number + 1) / 2**96
                require(lo < entry < hi, f"xi Gram bin {i},{j}")
                gram = lo.union(hi)
            residual = gram - sum(lower[i][k]*lower[j][k] for k in range(j))
            if i == j:
                require(residual > 0, f"Cholesky pivot {i}")
                lower[i][j] = residual.sqrt()
            else:
                lower[i][j] = residual / lower[j][j]
    return acb_mat(lower[1:]).transpose()


def certify_spectra(sites, kept, internal):
    gram = gram_sources()
    rays = acb_mat([[int(row == col) for col in (1, 2, 3)] for row in range(4)])
    for sector, charge in CHARGES.items():
        reference = four_site_reference(charge, sites, kept, internal)
        for name, basis in (("Gram", gram), ("Principal rays", rays)):
            adjoint = basis.conjugate().transpose()
            pencil = adjoint * reference * basis
            metric = adjoint * basis
            for rank in range(1, 4):
                label = f"{sector}{rank}"
                lo, hi = BRACKETS[name][label]
                at_lo = (pencil - metric*ball(lo)).det()
                at_hi = (pencil - metric*ball(hi)).det()
                sign = (-1)**(rank - 1)
                require(at_lo.imag.contains(0) and at_hi.imag.contains(0)
                        and sign*at_lo.real > 0 and sign*at_hi.real < 0,
                        f"determinant endpoints for {name} {label}")
    floors = {"Gram": Fraction("0.000859"), "Principal rays": Fraction("0.00367")}
    for name, brackets in BRACKETS.items():
        intervals = [tuple(map(Fraction, brackets[label])) for label in ORDER]
        require(intervals[0][0] > 15 and all(0 < lo < hi for lo, hi in intervals),
                f"positive brackets for {name}")
        require(all(right[0] - left[1] > floors[name] for left, right in zip(intervals, intervals[1:])),
                f"disjoint brackets and reference gaps for {name}")
    return floors


def verify():
    ctx.prec, ctx.cap = 256, 3
    sites, kept, softened, internal = shell_geometry()
    floors = certify_spectra(sites, kept, internal)
    native_delta = SOFTENING_NUMERATOR / OFFSET
    require(native_delta < Fraction("0.000000030"), "native maximum delta over all real heights")
    require(native_delta < EXTENDED_MAX_DELTA, "extended softening range covers the native range")
    native_gap = Fraction("0.0008589")
    extended_gap = Fraction("0.000126")
    require(floors["Gram"] - 3*native_delta > native_gap, "native Weyl gap")
    require(floors["Gram"] - 3*EXTENDED_MAX_DELTA > extended_gap, "extended Weyl gap")
    # A common PSD subtraction moves every level into [lambda - 3*delta, lambda].
    # The gap loss is bounded by 3*delta, including gaps between sectors.
    require(15 - 3*EXTENDED_MAX_DELTA > 0, "uniform spectral positivity")

    intervals = {}
    for flavor, (center, uncertainty) in YUKAWAS.items():
        center, uncertainty = Fraction(center), Fraction(uncertainty)
        intervals[flavor] = center - uncertainty, center + uncertainty
    for sector in ("uct", "dsb"):
        first, second, third = (intervals[flavor] for flavor in sector)
        require(0 < first[0] <= first[1] < second[0] <= second[1] < third[0] <= third[1],
                f"positive and ordered targets in {sector}")
    up_inc = intervals["c"][0] / intervals["u"][1]
    down_inc = intervals["s"][1] / intervals["d"][0]
    up_dec = intervals["t"][0] / intervals["c"][1]
    down_dec = intervals["b"][1] / intervals["s"][0]
    require(up_inc > 486 > 21 > down_inc, "nondecreasing obstruction")
    require(up_dec > 271 > 54 > down_dec, "nonincreasing obstruction")
    evidence = {
        "status": "PASS",
        "height_domain": "all real heights",
        "zero_ordinates_evaluated": 0,
        "charges_6Y": CHARGES,
        "kept_sites_zero_based": {i: sites[i] for i in kept},
        "softened_spoke_endpoints_zero_based": softened,
        "native_delta_max": str(native_delta),
        "gram_weyl_displacement_upper_bound_native": str(3*native_delta),
        "extended_delta_interval": ["0", str(EXTENDED_MAX_DELTA)],
        "merged_ascending_order": ORDER,
        "reference_eigenvalue_brackets": BRACKETS,
        "strict_min_adjacent_gap_bounds": {
            "Gram at delta=0": str(floors["Gram"]),
            "Gram native": str(native_gap),
            "Gram extended": str(extended_gap),
            "Principal rays": str(floors["Principal rays"]),
        },
        "reference_yukawa_1_TeV": {f: list(map(str, bounds)) for f, bounds in intervals.items()},
        "ratios": {
            "nondecreasing": {"lower_c_over_u": str(up_inc), "upper_s_over_d": str(down_inc)},
            "nonincreasing": {"lower_t_over_c": str(up_dec), "upper_b_over_s": str(down_dec)},
        },
    }
    print(json.dumps(evidence, indent=2))


if __name__ == "__main__":
    verify()
