#!/usr/bin/env python3
"""Certify the fixed-strength CKM test over both ±609 Voronoi windows."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
GEOMETRY = "ch39-equal-s3-height-ckm.py"
GEOMETRY_SHA256 = "653bf9cd1069f269ec89396cc72dcaf3785a30a8ef48f130338fec2c1b3d1e51"
SCALE = 10**30
C_DEN = 19 * SCALE
C_DEN_SQUARED = C_DEN**2
X2 = Fraction(1, 24)
RHO = (Fraction("0.000396"), Fraction("0.000404"))
KAPPA = tuple(r / (1+r)**2 for r in RHO)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def square_bounds(lo, hi):
    return (0 if lo <= 0 <= hi else min(lo*lo, hi*hi), max(lo*lo, hi*hi))


def product_bounds(a, b, c, d):
    edges = (a*c, a*d, b*c, b*d)
    return min(edges), max(edges)


def mass_screen(anchor, x, outward):
    """Take every feasible single-anchor triple through the exact integer screen."""
    trace0_lo, trace0_hi = (v*C_DEN for v in outward(anchor.a*x*x + anchor.b))
    real_lo, real_hi = outward(2*x*anchor.cross.real)
    imag_lo, imag_hi = outward(-2*x*anchor.cross.imag)
    product_lo, product_hi = outward(x*x*anchor.det)
    phase = [anchor.phase_boxes[i] for i in anchor.sites]
    max_coordinate = max(abs(endpoint) for box in phase for axis in box for endpoint in axis)
    linear_bound = max(abs(real_lo), abs(real_hi)) + max(abs(imag_lo), abs(imag_hi))
    require(product_lo > 0 and trace0_lo*SCALE > C_DEN*max_coordinate*linear_bound,
            "positive trace lower endpoints over all outward phase boxes")

    # Each term has the same positive denominator after cross multiplying.
    k_lo, k_hi = KAPPA
    low_num, low_den = k_lo.numerator, k_lo.denominator
    high_num, high_den = k_hi.numerator, k_hi.denominator
    stats = Counter()
    margins = {key: None for key in ("below", "above")}
    survivors = []
    for left, (lx, ly) in enumerate(phase):
        for right in range(left, len(phase)):
            rx, ry = phase[right]
            base_re_lo, base_re_hi = 6*(lx[0]+rx[0]), 6*(lx[1]+rx[1])
            base_im_lo, base_im_hi = 6*(ly[0]+ry[0]), 6*(ly[1]+ry[1])
            start, end = anchor.grid.mids(left, right)
            for middle in range(start, end+1):
                mx, my = phase[middle]
                re_lo, re_hi = base_re_lo+7*mx[0], base_re_hi+7*mx[1]
                im_lo, im_hi = base_im_lo+7*my[0], base_im_hi+7*my[1]
                re2_lo, re2_hi = square_bounds(re_lo, re_hi)
                im2_lo, im2_hi = square_bounds(im_lo, im_hi)
                # Exact coherence is a convex combination of unit phases.
                mod_gap_lo = max(0, C_DEN_SQUARED - re2_hi - im2_hi)
                mod_gap_hi = C_DEN_SQUARED - re2_lo - im2_lo
                re_trace_lo, re_trace_hi = product_bounds(real_lo, real_hi, re_lo, re_hi)
                im_trace_lo, im_trace_hi = product_bounds(imag_lo, imag_hi, im_lo, im_hi)
                trace_lo = trace0_lo + re_trace_lo + im_trace_lo
                trace_hi = trace0_hi + re_trace_hi + im_trace_hi
                below = low_num*trace_lo**2 - low_den*SCALE*product_hi*mod_gap_hi
                if below > 0:
                    stats["below"] += 1
                    previous = margins["below"]
                    margins["below"] = below if previous is None else min(previous, below)
                    continue
                above = high_den*SCALE*product_lo*mod_gap_lo - high_num*trace_hi**2
                if above > 0:
                    stats["above"] += 1
                    previous = margins["above"]
                    margins["above"] = above if previous is None else min(previous, above)
                    continue
                stats["survivors"] += 1
                survivors.append((left, middle, right))

    minimum = {key: value // (den*SCALE*C_DEN_SQUARED) for (key, value), den in
               zip(margins.items(), (low_den, high_den), strict=True) if value is not None}
    require(all(v > 0 for v in minimum.values()), "strict global mass rejection margins")
    return stats, minimum, survivors


def readout(anchor, c, x, helper, outward, rational):
    """Independently recover the spectrum and signed PDG angles from the 3x3 Gram."""
    kernel = acb_mat([[x*x, x*c], [x*c.conjugate(), 1]])
    gram = anchor.source * kernel * anchor.adjoint
    trace = sum(gram[i, i].real for i in range(3))
    product = helper["product"](gram)
    require(product.overlaps(x*x*anchor.det*(1-abs(c)**2)), "independent product check")
    high = (trace + (trace**2 - 4*product).sqrt())/2
    low = product/high
    require(0 < low < high, "positive nondegenerate spectrum")
    rho = low/high
    bounds = tuple(map(rational, RHO))
    if rho < bounds[0] or rho > bounds[1]:
        mass = "outside"
    else:
        require(rho > bounds[0] and rho < bounds[1], "unresolved mass ratio")
        mass = "inside"

    gap = high-low
    light = anchor.light
    heavy = [(gram[i, i].real-low*(1-light[i]))/gap for i in range(3)]
    s13 = heavy[0].sqrt()
    s12 = ((1-heavy[0]-light[0])/(1-heavy[0])).sqrt()
    s23 = (heavy[1]/(1-heavy[0])).sqrt()
    cos_scaled = (light[1]-s12**2*(1-s23**2)-(1-s12**2)*s23**2*s13**2)/2
    j = (gram[0, 1]*gram[1, 2]*gram[2, 0]).imag/(product*gap)
    require(j > 0 or j < 0, "unresolved signed J")
    delta = acb(cos_scaled, j/(1-heavy[0])).arg()
    if j < 0:
        delta += 2*arb.pi()
    angles = [s12.asin(), s23.asin(), s13.asin(), delta]
    angle_state = helper["classification"](angles)
    require(angle_state != "unresolved", "unresolved angle box")
    accepted = mass == angle_state == "inside" and j > 0
    return accepted, {
        "C": [outward(c.real), outward(c.imag)],
        "rho": outward(rho),
        "angles": list(map(outward, angles)),
        "J": outward(j),
        "mass": mass,
        "angle_box": angle_state,
        "accepted": accepted,
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    geometry_path = ROOT / GEOMETRY
    require(sha256(geometry_path.read_bytes()).hexdigest() == GEOMETRY_SHA256,
            "pinned geometry and zero-height reader from 7e8cfa79f")
    geo = run_path(str(geometry_path))
    pinned, outward, rational = (geo[n] for n in ("pinned", "outward", "rational"))
    zero = json.loads(pinned(geo["ZERO_FILE"]).read_bytes())
    target = json.loads(pinned(geo["TARGET_FILE"]).read_bytes())
    helper = run_path(str(pinned(geo["READOUT"])))
    require(zero["outward_denominator"] == SCALE == geo["SCALE"]
            and zero["maximum_window_radius"] == geo["H"]
            and zero["ckm_closed_angles_radians"] == target["angle_box_closed"]
            and tuple(map(tuple, target["angle_box_closed"])) == helper["ANGLES"]
            and zero["exponential"] == "exp(+i*(gamma_(n+j)-gamma_n)*log(q/p))"
            and zero["kernel_coordinate"] == "K_pq/sqrt(K_pp*K_qq), S_0p=S_0q=1",
            "fixed height and flavor conventions")
    indices = {entry["ordinal"]: entry for entry in target["results"]}
    anchors = [geo["Anchor"](case, heights, indices[case[0]], target["bounds_denominator"])
               for case, heights in zip(geo["CASES"], zero["results"], strict=True)]
    first, second = (anchor.domain for anchor in anchors)
    require(geo["before"](first[0], second[0]) and geo["before"](second[1], first[1]),
            "the second block defines both ends of the closed intersection")
    for anchor in anchors:
        anchor.clip(second)
    events = sorted(edge for anchor in anchors for edge in anchor.grid.edges[1:-1])
    common = geo["Grid"]([second[0], *events, second[1]])
    common_geometry = common.count()
    require(common_geometry["cells"] == 2401 and common_geometry["feasible_triples"] == 5763811,
            "reproduce published common cell and triple counts")

    x = rational(X2).sqrt()
    reports, own_mass, own_hits, mass_catalogs, hit_catalogs, owners = [], [], [], [], [], []
    for anchor, expected_count in zip(anchors, (1399089, 1485254), strict=True):
        stats, margins, candidates = mass_screen(anchor, x, outward)
        require(sum(stats.values()) == expected_count and stats["survivors"] == len(candidates),
                "reproduce published single-anchor total")
        mass, hits = {}, {}
        rechecked, angle_counts, j_counts = Counter(), Counter(), Counter()
        for cells in candidates:
            accepted, values = readout(anchor, anchor.coherence(cells), x, helper, outward, rational)
            rechecked[values["mass"]] += 1
            angle_counts[values["angle_box"]] += 1
            j_counts["positive" if values["J"][0] > 0 else "negative"] += 1
            if values["mass"] == "inside":
                mass[cells] = values
            if accepted:
                ordinal_indices = [anchor.sites[i] for i in cells]
                hits[cells] = {
                    **values,
                    "ordinals": [anchor.n-geo["H"]+i for i in ordinal_indices],
                    "absolute_zero_height_numerators": [anchor.heights[i] for i in ordinal_indices],
                }
        mass_catalog, _ = geo["shared_catalog"](common, anchor, mass)
        hit_catalog, owner = geo["shared_catalog"](common, anchor, hits)
        own_mass.append(mass)
        own_hits.append(hits)
        mass_catalogs.append(mass_catalog)
        hit_catalogs.append(hit_catalog)
        owners.append(owner)
        reports.append({
            "anchor_ordinal": anchor.n,
            "cells": anchor.grid.size,
            "feasible_actual_ordinal_triples": expected_count,
            "ordinal_span": [anchor.n-geo["H"]+anchor.sites[i] for i in (0, -1)],
            "integer_screen": dict(stats),
            "mass_rejection_minimum_lower": margins,
            "arb_mass_recheck": dict(rechecked),
            "arb_angle_recheck": dict(angle_counts),
            "arb_J_signs": dict(j_counts),
            "mass_pass_shared_triples": len(mass_catalog),
            "hits_shared_triples": len(hit_catalog),
            "hits_actual_ordinal_triples": len(hits),
            "hits_actual_ordinal_collision_counts": dict(Counter(map(geo["pattern"], hits))),
            "hits": [{**geo["witness"](anchor.grid, cells), **row} for cells, row in hits.items()],
        })

    common_mass = sorted(mass_catalogs[0].keys() & mass_catalogs[1].keys())
    common_hits = sorted(hit_catalogs[0].keys() & hit_catalogs[1].keys())
    total, repeated, lifted, joint = geo["count_from_midpoints"](common, owners, own_hits)
    require(total == common_geometry["feasible_triples"]
            and lifted == [len(catalog) for catalog in hit_catalogs]
            and joint == len(common_hits), "independent midpoint-first enumeration and lift agree")
    for report, patterns in zip(reports, repeated, strict=True):
        report["shared_triples_by_actual_ordinal_collision"] = dict(patterns)

    result = {
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "input_sha256": {GEOMETRY: GEOMETRY_SHA256, **geo["INPUTS"]},
        "precision_bits": ctx.prec,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "outward_denominator": SCALE,
        "closed_common_domain": second,
        "geometry_endpoint_denominator": geo["HEIGHT_SCALE"],
        "tie": "smaller ordinal; the first cell is closed, the others left open and right closed",
        "weights": [6, 7, 6],
        "x_squared": str(X2),
        "rho_closed": list(map(str, RHO)),
        "angle_box_radians_closed": helper["ANGLES"],
        "geometry_common": common_geometry,
        "common_midpoint_first_recount": total,
        "common_mass_triples": len(common_mass),
        "common_mass_triples_passing_each_anchor": [
            sum(cells in hits for cells in common_mass) for hits in hit_catalogs
        ],
        "common_mass_readouts": [
            {"cells": cells, "anchors": [
                mass[catalog[cells]] for mass, catalog in zip(own_mass, mass_catalogs, strict=True)]}
            for cells in common_mass
        ],
        "common_hits": [
            {**geo["witness"](common, cells), "anchors": [
                hit[catalog[cells]] for hit, catalog in zip(own_hits, hit_catalogs, strict=True)]}
            for cells in common_hits
        ],
        "anchors": reports,
        "unresolved": 0,
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
