#!/usr/bin/env python3
"""Certify a common 19-path real-height shell at the two indexed CKM anchors."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
UPSTREAM = "ch39-directed-height-ckm.py"
UPSTREAM_SHA256 = "0c82fb216dc4853438178f0f59e1bf6d7baa30fd1646e5e415c40c94f064ed5a"
TOLERANT = ("1216.2192923", "702.5938195")
EXACT_CENTER = ("1216.21915964944328573414", "17004.25209641791561103787")
BOX_RADIUS = "0.000000000000001"


def main():
    ctx.prec, ctx.threads = 192, 1
    if sha256((ROOT / UPSTREAM).read_bytes()).hexdigest() != UPSTREAM_SHA256:
        raise ArithmeticError("pinned directed-height input")
    previous = run_path(str(ROOT / UPSTREAM))
    require, rational = (previous[key] for key in ("require", "rational"))
    indexed_name, coherence_name, strength_name = (previous[key] for key in (
        "INDEXED_ZEROS", "COHERENCE_BOX", "STRENGTH_BOX"))
    data = {name: json.loads(previous["pinned"](name).read_text())
            for name in (indexed_name, coherence_name, strength_name)}
    helpers = run_path(str(previous["pinned"](previous["READOUT"])))
    for source in data.values():
        require(source.get("rho", source.get("rho_exact")) == "1/2500"
                and source["bounds_denominator"] == helpers["SCALE"]
                and tuple(map(tuple, source["angle_box_closed"])) == helpers["ANGLES"],
                "same source mass ratio and CKM box")
    indexed, coherence, strength = ({row["ordinal"]: row for row in data[name][key]}
                                    for name, key in ((indexed_name, "results"),
                                                      (coherence_name, "results"),
                                                      (strength_name, "anchors")))
    anchors = [previous["Anchor"](case, indexed[case[0]], coherence[case[0]],
                                  strength[case[0]], helpers) for case in previous["CASES"]]
    outward = helpers["outward"]
    rho = arb(1) / 2500
    x = (arb(1) / 24).sqrt()

    def character(anchor, c, h):
        L = anchor.frequency
        R = (7 + 12 * (L * h).cos()) / 19
        E = acb(0, L * c).exp()
        return R, E

    def residual(anchor, c, h):
        R, E = character(anchor, c, h)
        crossing = anchor.cross * E
        slope = -12 * anchor.frequency * (anchor.frequency * h).sin() / 19
        factor = (1 + rho) * (anchor.det * x**2 / rho).sqrt()
        radical = (1 - R**2).sqrt()
        value = (anchor.a * x**2 + anchor.b + 2 * x * R * crossing.real
                 - factor * radical)
        derivative_c = -2 * x * R * anchor.frequency * crossing.imag
        derivative_h = slope * (2 * x * crossing.real + factor * R / radical)
        return value, (derivative_c, derivative_h)

    def readout(anchor, c, h, height_error=arb(0)):
        R, E = character(anchor, c, h)
        C = R * E
        error = anchor.frequency * height_error
        C += acb(arb(0, error), arb(0, error))
        require(abs(C) < 1, "positive definite kernel")
        kernel = acb_mat([[x**2, x * C], [x * C.conjugate(), 1]])
        gram = anchor.source * kernel * anchor.adjoint
        trace = sum(gram[i, i].real for i in range(3))
        second = helpers["product"](gram)
        high = (trace + (trace**2 - 4 * second).sqrt()) / 2
        low = second / high
        angles, j, moduli = helpers["readout"](gram, low, high)
        require(len(angles) == 4 and j > 0, "positive CKM phase")
        margin = min(delta.lower() for angle, (lo, hi) in
                     zip(angles, helpers["ANGLES"], strict=True)
                     for delta in (angle - rational(lo), rational(hi) - angle))
        require(margin > 0, "strict four-angle box membership")
        ratio = low / high
        require(rational("0.99") * rho < ratio < rational("1.01") * rho,
                "strict spectral tolerance")
        return {"ordinal": anchor.ordinal, "C_re_im": helpers["complex_bounds"](C),
                "abs_C": outward(abs(C)), "angles": list(map(outward, angles)),
                "minimum_angle_margin_lower": outward(margin)[0],
                "J": outward(j), "squared_mass_ratio": outward(ratio),
                "relative_mass_ratio_error": outward(ratio/rho - 1),
                "moduli_squared": [[outward(v) for v in row] for row in moduli]}

    # The published exact-rho rectangles imply a narrow common first positive
    # lobe interval. Negative radii can never reach the required modulus.
    lo, hi = Fraction("0.339620"), Fraction("0.343000")
    first_lobe = []
    for anchor, endpoints in zip(anchors, (("0.331380", "0.343000"),
                                           ("0.339620", "0.350297")), strict=True):
        a, b = map(rational, endpoints)
        require(arb(5)/19 < anchor.modulus[0] and 0 < a < b < arb.pi()/anchor.frequency,
                "negative radius excluded and first lobe strictly decreasing")
        require(character(anchor, arb(0), a)[0] > anchor.modulus[1]
                and character(anchor, arb(0), b)[0] < anchor.modulus[0],
                "strict exact-rho first-lobe widths")
        first_lobe.append(endpoints)
    gaps = []
    for j in range(128):
        h = rational(lo + (hi-lo)*j/128).union(rational(lo + (hi-lo)*(j+1)/128))
        roots = []
        for anchor in anchors:
            R, _ = character(anchor, arb(0), h)
            small, large = anchor.strength_roots(R**2, anchor.rectangle)
            require(large > anchor.strength[1], "larger root outside exact-rho strength range")
            roots.append(small)
        gaps.append((roots[1] - roots[0]).lower())
    gap = min(gaps)
    require(gap > rational("0.002"), "shared strength excluded on common first lobe")

    tolerance = [readout(a, *map(rational, TOLERANT)) for a in anchors]
    height_error = "0.000000000001"
    rounded = [readout(a, *map(rational, TOLERANT), rational(height_error)) for a in anchors]

    # A rational preconditioner and a closed box certify a fixed point of
    # z -> z - B F(z). A strict contraction also gives uniqueness in the box.
    center = list(map(rational, EXACT_CENTER))
    radius = rational(BOX_RADIUS)
    box = [v + arb(0, radius) for v in center]
    point = [residual(a, *center) for a in anchors]
    J = [residual(a, *box)[1] for a in anchors]
    p = [row[1] for row in point]
    det = p[0][0]*p[1][1] - p[0][1]*p[1][0]
    require(not det.contains(0), "invertible midpoint derivative")
    inverse = [[p[1][1]/det, -p[0][1]/det], [-p[1][0]/det, p[0][0]/det]]
    scale = 10**12
    B_exact = [[Fraction(int((entry.mid()*scale).floor().unique_fmpz()), scale)
                for entry in row] for row in inverse]
    require(B_exact[0][0]*B_exact[1][1] != B_exact[0][1]*B_exact[1][0],
            "invertible rational preconditioner")
    B = [[rational(v) for v in row] for row in B_exact]
    errors = [sum(abs(arb(int(i == j)) - sum(B[i][k]*J[k][j] for k in range(2)))
                  for j in range(2)) for i in range(2)]
    contraction = max(e.upper() for e in errors)
    shift = max(abs(sum(B[i][k]*point[k][0] for k in range(2))).upper()
                for i in range(2))
    require(contraction < 1 and shift + contraction*radius < radius,
            "strictly self-mapping contraction on closed rational box")
    exact = [readout(a, *box) for a in anchors]
    print(json.dumps({
        "precision_bits": ctx.prec, "bounds_denominator": helpers["SCALE"],
        "upstream_sha256": UPSTREAM_SHA256, "upstream_inputs": previous["INPUTS"],
        "angle_box_closed": helpers["ANGLES"], "m": 1, "path_counts": [6, 7, 6],
        "strength_squared_exact": "1/24", "mass_ratio_target": "1/2500",
        "first_lobe_exact_ratio": {"individual_h_outer": first_lobe,
             "common_h_outer_exact": list(map(str, (lo, hi))),
             "cells": 128, "strength_gap_lower": outward(gap)[0]},
        "tolerance_witness": {"center_exact": TOLERANT[0], "half_width_exact": TOLERANT[1],
                              "anchors": tolerance,
                              "max_height_rounding_error_exact": height_error,
                              "rounding_enclosure": rounded},
        "exact_witness": {"center_coordinates": EXACT_CENTER, "box_radius_exact": BOX_RADIUS,
                          "preconditioner_exact": [[str(v) for v in row] for row in B_exact],
                          "contraction_upper": outward(contraction)[1],
                          "center_shift_upper": outward(shift)[1],
                          "anchors": exact}
    }, indent=2))


if __name__ == "__main__":
    main()
