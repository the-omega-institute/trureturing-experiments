#!/usr/bin/env python3
"""Certify the minimum shared-strength, shared-weight actual-zero CKM window."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
COMMON_SHA = "a873bd832b6254c3824e59b8c6ce823357b6c0149b862133466deaa83d1de804"
READOUT_SHA = "5ced0306f1a4a25eceb1a3d7ce5587498b2a0f174cbd50b12a8436032c617ec8"
CONVENTION = (2, 1, 0)
SECTIONS = ("0.042359", "0.043141")
ROOT_BRACKETS = (("0.0038353", "0.0038354"), ("0.0038265", "0.0038266"))
RATIO_OUTER = (("0.04005", "0.04195"), ("0.04035", "0.04200"))
SUPPORT = (-4, -3, -2, -1, 3)
NORMAL = (-29040, 591666, -409922, -1000000)
NORMAL_DENOMINATOR = 10**6
TILT = Fraction(17, 4)
ANCHOR_CUTS = ("-0.2584", "0.6284")
RHO = Fraction(1, 2500)
LAMBDA = Fraction(1, 25)
RATIO = LAMBDA / (1 - LAMBDA)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def pinned(name, digest):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"pinned input {name}")
    return path


class Anchor:
    def __init__(self, row, dyadic, cp, parent, matrix):
        self.n, self.p, self.q = (row[key] for key in ("ordinal", "p", "q"))
        require(row["permutation"] == list(CONVENTION), "published row permutation")
        require(row["full_strip_counts"] == [self.n - 10, self.n + 9],
                "published full strip counts")
        heights = {}
        for entry in row["zeros"]:
            j = entry["offset"]
            if abs(j) <= 4:
                require(entry["ordinal"] == self.n + j, "published consecutive labels")
                lo, hi = map(dyadic, entry["height_dyadic_bounds"])
                require(lo.is_exact() and hi.is_exact() and 0 < lo < hi, "finite height box")
                heights[j] = lo.union(hi)
        require(sorted(heights) == list(range(-4, 5)), "all nine indexed heights")
        require(all(heights[j-1] < heights[j] for j in range(-3, 5)), "distinct heights")
        log_ratio = (arb(self.q) / self.p).log()
        self.phases = {j: acb(0, (h - heights[0]) * log_ratio).exp() if j else acb(1)
                       for j, h in sorted(heights.items())}
        alpha, beta, self.left, self.light, self.model, self.gram_det = cp["source_data"](
            heights[0], self.p, self.q, CONVENTION
        )
        self.source = acb_mat([[alpha**j, beta**j] for j in CONVENTION])
        self.cp, self.parent, self.matrix = cp, parent, matrix

    def angles(self, theta23, theta13):
        theta12, cosine = self.parent["eliminated_angles"](theta23, theta13, self.model)
        require(-1 < cosine < 1, "continuous positive phase branch on section")
        return theta12, theta23, theta13, cosine.acos()

    def evaluate(self, angles):
        _, kernel, _ = self.cp["kernel_enclosure"](
            angles, self.left, self.light, self.model, self.parent["rational"](RHO), self.matrix
        )
        if kernel is None:
            return None
        pp, re, im, qq = kernel
        return pp / qq, acb(re, im) / (pp * qq).sqrt()


def cover(anchor, normal, tilt, ratio_outer, cut, outward):
    """Bound the ratio and a linear combination of coherence and ratio on a full box."""
    parent = anchor.parent
    rational, interval = parent["rational"], parent["interval"]
    angle_box = parent["ANGLE_BOX"]
    axes = [interval(axis) for axis in angle_box]
    axes[3] = axes[3].cos()
    domain = tuple(tuple(map(Fraction, angle_box[i])) for i in (1, 2))
    pending = [(domain, 0)]
    terminals, counts = Counter(), Counter()
    ranges = [(arb.pos_inf(), arb.neg_inf())] * 2
    ratio_lo, ratio_hi = map(rational, ratio_outer)
    while pending:
        bounds, depth = pending.pop()
        counts["examined"] += 1
        angles, rejection = anchor.cp["cover"](
            bounds, anchor.model, axes, parent["eliminated_angles"], interval
        )
        if rejection:
            counts[f"excluded_{rejection}"] += 1
            terminals[depth] += 1
            continue
        evaluated = anchor.evaluate(angles)
        if evaluated is not None:
            r, coherence = evaluated
            projection = (normal[0] * coherence.real + normal[1] * coherence.imag
                          ) / NORMAL_DENOMINATOR + tilt * r
            if ratio_lo < r < ratio_hi and projection > cut:
                ranges = anchor.cp["update_ranges"](ranges, (r, projection))
                counts["retained"] += 1
                terminals[depth] += 1
                continue
        require(depth < 32, f"unresolved box at {anchor.n}: {bounds}")
        counts["split"] += 1
        axis = depth % 2
        lo, hi = bounds[axis]
        middle = (lo + hi) / 2
        for segment in ((lo, middle), (middle, hi)):
            child = list(bounds)
            child[axis] = segment
            pending.append((tuple(child), depth + 1))
    require(counts["retained"] > 0 and counts["examined"] == 2 * counts["split"] + 1,
            "complete binary subdivision")
    require(sum(Fraction(n, 2**d) for d, n in terminals.items()) == 1,
            "all closed subrectangles accounted for")
    r, projection = (lo.union(hi) for lo, hi in ranges)
    return {
        "x_squared": outward(r),
        "x": outward(r.sqrt()),
        "tilted_projection": outward(projection),
        "counts": {**counts, "unresolved": 0},
        "terminal_depth_counts": dict(sorted(terminals.items())),
    }


def section(anchor, fixed23, initial_bracket, outward):
    parent = anchor.parent
    rational, interval = parent["rational"], parent["interval"]
    t23 = rational(fixed23)
    lo, hi = map(Fraction, initial_bracket)
    ratio = rational(RATIO)

    def evaluate(t13):
        return anchor.evaluate(anchor.angles(t23, t13))[0] - ratio

    initial_signs = evaluate(rational(lo)), evaluate(rational(hi))
    require(initial_signs[0] < 0 < initial_signs[1], "section has an interior root")
    initial_angles = anchor.angles(t23, interval((lo, hi)))
    require(all(rational(a) < angle < rational(b) for angle, (a, b) in
                zip(initial_angles, parent["ANGLE_BOX"], strict=True)),
            "whole initial section lies in the CKM box")
    for _ in range(48):
        mid = (lo + hi) / 2
        residual = evaluate(rational(mid))
        require(not residual.contains(0), "strict bisection sign")
        if residual < 0:
            lo = mid
        else:
            hi = mid
    final_signs = evaluate(rational(lo)), evaluate(rational(hi))
    require(final_signs[0] < 0 < final_signs[1], "certified final root bracket")
    angles = anchor.angles(t23, interval((lo, hi)))
    r, coherence = anchor.evaluate(angles)
    require(r.contains(ratio) and abs(coherence) < 1, "root ratio and positive determinant")
    ratio_image = [outward(ratio + initial_signs[0])[1],
                   outward(ratio + initial_signs[1])[0]]
    require(ratio_image[0] < outward(ratio)[0] <= outward(ratio)[1] < ratio_image[1],
            "section ratio image contains an interval around the common value")
    return coherence, {
        "theta23_exact": fixed23,
        "initial_theta13_bracket_exact": initial_bracket,
        "theta13_bracket_exact": list(map(str, (lo, hi))),
        "initial_ratio_minus_target_endpoint_signs": list(map(outward, initial_signs)),
        "final_ratio_minus_target_signed_endpoint_bounds_dyadic": [
            parent["dyadic"](s.upper() if s < 0 else s.lower()) for s in final_signs
        ],
        "ratio_image_inner": ratio_image,
        "angles": list(map(outward, angles)),
        "C": parent["complex_bounds"](coherence),
    }


def direct_readout(anchor, weights, readout, outward):
    """Read the spectrum and CKM from the common-weight Gram at exact density."""
    rational = anchor.parent["rational"]
    ratio, rho = rational(RATIO), rational(RHO)
    coherence = sum(w * anchor.phases[j] for j, w in zip(SUPPORT, weights, strict=True))
    require(abs(coherence) < 1, "positive kernel from shared weights")
    kqq = (rho / (anchor.gram_det * ratio * (1 - abs(coherence)**2))).sqrt()
    kpp = ratio * kqq
    kpq = ratio.sqrt() * kqq * coherence
    kernel = acb_mat([[kpp, kpq], [kpq.conjugate(), kqq]])
    gram = anchor.source * kernel * anchor.source.conjugate().transpose()
    total = sum(gram[i, i].real for i in range(3))
    product = readout["product"](gram)
    gap = (total**2 - 4 * product).sqrt()
    high = (total + gap) / 2
    low = product / high
    require(high.contains(1) and low.contains(rho), "normalized Gram eigenvalues")
    require((low / high).contains(rho) and (kpp / kqq).contains(ratio),
            "Gram and density ratio readback")
    angles, jarlskog, moduli = readout["readout"](gram, low, high)
    require(all(rational(a) < angle < rational(b) for angle, (a, b) in
                zip(angles, anchor.parent["ANGLE_BOX"], strict=True)) and jarlskog > 0,
            "strict positive-phase CKM readback")
    return {
        "K_pp": outward(kpp), "K_qq": outward(kqq),
        "K_pq": anchor.parent["complex_bounds"](kpq),
        "Tr_K": outward(kpp + kqq),
        "C": anchor.parent["complex_bounds"](coherence),
        "eigenvalues": [outward(arb(0)), outward(low), outward(high)],
        "rho": outward(low / high),
        "angles": list(map(outward, angles)),
        "J": outward(jarlskog),
        "CKM_modulus_squared": [list(map(outward, row)) for row in moduli],
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    common = run_path(str(pinned("ch39-common-offset-ckm.py", COMMON_SHA)))
    readout = run_path(str(pinned("ch39-nineteen-state-zero-occupations.py", READOUT_SHA)))
    near = run_path(str(pinned(common["ADJACENT"] + ".py", common["ADJACENT_CODE_SHA"])))
    data = json.loads(pinned(common["ADJACENT"] + ".json", common["ADJACENT_DATA_SHA"]).read_text())
    cp = run_path(str(pinned(near["CP_SOURCE"], near["CP_SHA"])))
    parent = run_path(str(cp["checked_file"](".py", cp["PARENT_CODE_SHA"])))
    matrix = parent["source"](*parent["SOURCES"][1])["matrix"]
    rational, outward = parent["rational"], parent["outward"]
    anchors = [Anchor(row, near["dyadic"], cp, parent, matrix) for row in data["results"]]
    require(tuple((a.n, a.p, a.q) for a in anchors) == near["CASES"], "published anchors")

    original = []
    boxes = []
    for i, (anchor, row) in enumerate(zip(anchors, data["results"], strict=True)):
        fixed = row["fixed_witness"]["theta23_theta13"]
        angles = anchor.angles(*map(rational, fixed))
        r, _ = anchor.evaluate(angles)
        original.append(r.sqrt())
        boxes.append(cover(anchor, NORMAL[2*i:2*i+2], rational(TILT * (-1)**i),
                           RATIO_OUTER[i], rational(ANCHOR_CUTS[i]), outward))
    require(original[0] < original[1], "fixed witnesses require different strengths")

    vertices = {j: tuple(c for a in anchors for c in (a.phases[j].real, a.phases[j].imag))
                for j in range(-4, 5)}
    vertex_scores = {
        j: sum(n*c for n, c in zip(NORMAL, vertices[j], strict=True)) / NORMAL_DENOMINATOR
        for j in range(-3, 4)
    }
    lower = sum(map(rational, ANCHOR_CUTS))
    upper = max(score.upper() for score in vertex_scores.values())
    require(lower - upper > rational("0.00279"), "strict H=3 separation on the shared ratio")

    first, second = [section(a, t, b, outward)
                     for a, t, b in zip(anchors, SECTIONS, ROOT_BRACKETS, strict=True)]
    target = (first[0].real, first[0].imag, second[0].real, second[0].imag)
    simplex = common["simplex"](vertices, target, SUPPORT, outward)
    columns = tuple(vertices[j] + (arb(1),) for j in SUPPORT)
    weights = common["coordinates"](columns, target + (arb(1),), common["determinant"](columns))
    verification = [direct_readout(a, weights, readout, outward) for a in anchors]
    for row, fixed_x, box, result, projected in zip(
            data["results"], original, boxes, (first[1], second[1]), verification, strict=True):
        box.update({
            "ordinal": row["ordinal"], "primes": [row["p"], row["q"]],
            "fixed_witness_theta23_theta13": row["fixed_witness"]["theta23_theta13"],
            "fixed_witness_x": outward(fixed_x),
            "shared_strength_root": result, "joint_weight_gram_readout": projected,
        })
    joint_inner = [max(box["shared_strength_root"]["ratio_image_inner"][0] for box in boxes),
                   min(box["shared_strength_root"]["ratio_image_inner"][1] for box in boxes)]
    require(joint_inner[0] < joint_inner[1], "strict overlap of both ratio images")
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "indexed_zero_certificate_sha256": common["ADJACENT_DATA_SHA"],
        "precision_bits": ctx.prec,
        "bounds_denominator": parent["SCALE"],
        "angle_box_closed": parent["ANGLE_BOX"],
        "phase_convention": "p<q, positive unit constants, exp(+i delta_gamma log(q/p))",
        "rho_exact": str(RHO), "lambda_exact": str(LAMBDA), "x_squared_exact": str(RATIO),
        "x": outward(rational(RATIO).sqrt()),
        "fixed_witness_directed_x_gap_lower": outward(original[1] - original[0])[0],
        "shared_x_squared_interval_inside_both_images": joint_inner,
        "radius_three_separator": {
            "normal_numerators": NORMAL, "normal_denominator": NORMAL_DENOMINATOR,
            "tilt_on_x1_squared_minus_x2_squared": str(TILT),
            "anchor_lower_thresholds_exact": ANCHOR_CUTS,
            "vertex_scores": {j: outward(s) for j, s in vertex_scores.items()},
            "target_lower": outward(lower)[0],
            "vertex_upper": outward(upper)[1],
            "directed_gap_lower": outward(lower - upper)[0],
        },
        "minimum_radius": 4,
        "radius_four_simplex": simplex,
        "anchors": boxes,
    }, indent=2))


if __name__ == "__main__":
    main()
