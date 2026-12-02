#!/usr/bin/env python3
"""Certify directed uniform height windows for two actual CKM anchors."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
INDEXED_ZEROS = "ch39-adjacent-zero-coherent-kernel.json"
COHERENCE_BOX = "ch39-nineteen-shell-source-coherence.json"
STRENGTH_BOX = "ch39-shared-strength-ckm.json"
READOUT = "ch39-nineteen-state-zero-occupations.py"
INPUTS = {
    INDEXED_ZEROS: "81ea7205d11d4aef08f6826823d78c2089c2a0a0a5ef585c82398881259e4d6a",
    COHERENCE_BOX: "f553e33ba942eda02322fb241f2f3ebfdbf82c6b57123099a97631e2774ef5c8",
    STRENGTH_BOX: "ae0306effe1404d65b809cf02d9fe65b0e49a760c630d16d5b790bdb24e1c764",
    READOUT: "5ced0306f1a4a25eceb1a3d7ce5587498b2a0f174cbd50b12a8436032c617ec8",
}
CASES = (
    (9246927185, 29, 443, ("0.458369", "0.474614")),
    (17407131733, 31, 389, ("0.469538", "0.484441")),
)
WITNESSES = (
    ("before", "-1083.8465", "0.47165"),
    ("after", "66.1861", "0.47140"),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def pinned(name):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == INPUTS[name], f"pinned input {name}")
    return path


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def sinc(frequency, width):
    argument = frequency * width
    return argument.sin() / argument


class Anchor:
    def __init__(self, case, indexed, coherence, strength, helpers):
        self.ordinal, p, q, width = case
        self.primes = (p, q)
        self.width = tuple(map(Fraction, width))
        n = self.ordinal
        require((indexed["p"], indexed["q"]) == (coherence["p"], coherence["q"]) == (p, q)
                and strength["primes"] == [p, q], "same prime pairs across all inputs")
        require(indexed["permutation"] == [2, 1, 0]
                and indexed["full_strip_counts"] == [n - 10, n + 9],
                "source order and published full-strip counts")
        central = next(row for row in indexed["zeros"] if row["offset"] == 0)
        require(central["ordinal"] == n, "central indexed zero")
        dyadic = helpers["dyadic"]
        height = dyadic(central["height_dyadic_bounds"][0]).union(
            dyadic(central["height_dyadic_bounds"][1]))
        lo, hi = map(dyadic, coherence["zero"]["height"])
        self.height = height.intersection(lo.union(hi))
        alpha, beta = (acb(0, -self.height * arb(prime).log()).exp() / arb(prime).sqrt()
                       for prime in self.primes)
        self.source = acb_mat([[alpha**j, beta**j] for j in indexed["permutation"]])
        self.adjoint = self.source.conjugate().transpose()
        gram = self.adjoint * self.source
        self.a, self.b = gram[0, 0].real, gram[1, 1].real
        self.cross = gram[1, 0]
        self.det = self.a * self.b - abs(self.cross)**2
        require(self.a > 0 and self.b > 0 and self.det > 0, "positive source Gram")
        self.frequency = (arb(q) / p).log()
        scale = helpers["SCALE"]
        target = coherence["all_compatible"]
        self.rectangle = acb(*(helpers["ball"](*target[key], scale)
                               for key in ("Re_C", "Im_C")))
        self.modulus = tuple(arb(v) / scale for v in target["abs_C"])
        self.strength = tuple(arb(v) / scale for v in strength["x"])

    def certify_width(self):
        # At h >= 1, 1/(L*h) is below the target. For 0 <= h <= 1,
        # the entire argument is in the positive, strictly decreasing first lobe.
        lo, hi = map(rational, self.width)
        require(0 < lo < hi < 1 and 1 / self.frequency < self.modulus[0]
                and self.frequency < arb.pi(), "large widths and all later lobes excluded")
        require(sinc(self.frequency, lo) > self.modulus[1]
                and sinc(self.frequency, hi) < self.modulus[0],
                "strict bounds for all compatible widths")

    def strength_roots(self, radius_squared, coherence):
        rho = arb(1) / 2500
        coefficient = ((1 + rho) * (self.det * (1 - radius_squared) / rho).sqrt()
                       - 2 * (self.cross * coherence).real)
        discriminant = coefficient**2 - 4 * self.a * self.b
        require(coefficient > 0 and discriminant > 0, "continuous two-root region")
        numerator = coefficient + discriminant.sqrt()
        return 2 * self.b / numerator, numerator / (2 * self.a)

    def verify_point(self, center, half_width, helpers):
        radius = sinc(self.frequency, rational(half_width))
        coherence = radius * acb(0, self.frequency * rational(center)).exp()
        x, other = self.strength_roots(radius**2, coherence)
        require(self.strength[0] < x < self.strength[1] < other, "published strength branch")
        kernel = acb_mat([[x**2, x * coherence], [x * coherence.conjugate(), 1]])
        gram = self.source * kernel * self.adjoint
        trace = sum(gram[i, i].real for i in range(3))
        second = helpers["product"](gram)
        high = (trace + (trace**2 - 4 * second).sqrt()) / 2
        low = second / high
        require((low / high).contains(arb(1) / 2500), "independent spectral readback")
        angles, j, _ = helpers["readout"](gram, low, high)
        margins = [delta.lower() for angle, (lo, hi) in
                   zip(angles, helpers["ANGLES"], strict=True)
                   for delta in (angle - rational(lo), rational(hi) - angle)]
        require(min(margins) > 0 and j > 0, "strict positive-phase CKM readback")
        outward = helpers["outward"]
        return {
            "ordinal": self.ordinal,
            "C_re_im": helpers["complex_bounds"](coherence),
            "x": outward(x),
            "angles": list(map(outward, angles)),
            "minimum_angle_margin": outward(min(margins))[0],
            "J": outward(j),
            "m_squared_ratio": outward(low / high),
        }


def prove_strength_gap(anchors, lower, upper, subdivisions):
    all_gaps = []
    for j in range(subdivisions):
        a = rational(lower + (upper - lower) * j / subdivisions)
        b = rational(lower + (upper - lower) * (j + 1) / subdivisions)
        width = a.union(b)
        roots = []
        for anchor in anchors:
            radius = sinc(anchor.frequency, width)
            small, large = anchor.strength_roots(radius**2, anchor.rectangle)
            require(large > anchor.strength[1], "greater root excludes full-box strength")
            roots.append(small)
        all_gaps.append((roots[1] - roots[0]).lower())
    require(min(all_gaps) > rational("0.00287"), "strict strength gap on every shared width")
    return min(all_gaps)


def main():
    ctx.prec, ctx.threads = 192, 1
    data = {name: json.loads(pinned(name).read_text())
            for name in (INDEXED_ZEROS, COHERENCE_BOX, STRENGTH_BOX)}
    helpers = run_path(str(pinned(READOUT)))
    for source in data.values():
        require(source.get("rho", source.get("rho_exact")) == "1/2500", "same exact mass ratio")
        require(source["bounds_denominator"] == helpers["SCALE"]
                and tuple(map(tuple, source["angle_box_closed"])) == helpers["ANGLES"],
                "same CKM closed box and fixed-point scale")
    indexed, coherence, strength = ({row["ordinal"]: row for row in data[name][key]}
                                    for name, key in ((INDEXED_ZEROS, "results"),
                                                      (COHERENCE_BOX, "results"),
                                                      (STRENGTH_BOX, "anchors")))
    anchors = [Anchor(case, indexed[case[0]], coherence[case[0]], strength[case[0]], helpers)
               for case in CASES]
    for anchor in anchors:
        anchor.certify_width()
    lower = max(a.width[0] for a in anchors)
    upper = min(a.width[1] for a in anchors)
    require(lower < upper, "overlapping necessary half-width bounds")
    subdivisions = 128
    gap = prove_strength_gap(anchors, lower, upper, subdivisions)
    first, second = anchors
    difference = first.rectangle - second.rectangle
    re_min, im_min = difference.real.lower(), (-difference.imag).lower()
    require(re_min > 0 and im_min > 0 and first.frequency > second.frequency,
            "strict rectangle separation and frequency order")
    moment = (re_min**2 + im_min**2).sqrt() / (first.frequency - second.frequency)
    require(moment > rational("1.6769"), "strict common absolute-moment lower bound")

    points = {}
    for side, c, h in WITNESSES:
        center, half_width = map(Fraction, (c, h))
        left, right = center - half_width, center + half_width
        require(lower < half_width < upper
                and ((side == "before" and right < 0) or (side == "after" and left > 0)),
                "one interval entirely on the stated side")
        points[side] = {
            "center_exact": c,
            "half_width_exact": h,
            "offset_endpoints_exact": [str(left), str(right)],
            "width_exact": str(2 * half_width),
            "anchors": [anchor.verify_point(center, half_width, helpers) for anchor in anchors],
        }
    outward = helpers["outward"]
    print(json.dumps({
        "precision_bits": ctx.prec,
        "bounds_denominator": helpers["SCALE"],
        "pinned_sha256": INPUTS,
        "angle_box_closed": helpers["ANGLES"],
        "m_squared_ratio_exact": "1/2500",
        "phase_convention": "C = E exp(+i log(q/p) t), with t a signed offset from each anchor",
        "anchors": [{
            "ordinal": anchor.ordinal,
            "primes": anchor.primes,
            "height": outward(anchor.height),
            "frequency": outward(anchor.frequency),
            "modulus_outer": [outward(anchor.modulus[0])[0], outward(anchor.modulus[1])[1]],
            "half_width_strictly_inside": [str(v) for v in anchor.width],
        } for anchor in anchors],
        "common_half_width_strictly_inside": [str(lower), str(upper)],
        "common_width_strictly_inside": [str(2 * lower), str(2 * upper)],
        "strength_gap_x2_minus_x1_strict_gt": "0.00287",
        "strength_gap_closed_width_cells": subdivisions,
        "strength_gap_certified_lower": outward(gap)[0],
        "any_common_probability_law_absolute_moment_strict_gt": "1.6769",
        "witnesses": points,
    }, indent=2))


if __name__ == "__main__":
    main()
