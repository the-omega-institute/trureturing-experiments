#!/usr/bin/env python3
"""Certify the actual nearest-zero readouts of two published CKM witnesses."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
WITNESS = "ch39-common-three-height-shell.json"
DIRECTED = "ch39-directed-height-ckm.py"
INPUTS = {
    WITNESS: "2a9d1132c8f93ee661231fb513a84b2cea9076a3afb76538891bbc37208fa36f",
    DIRECTED: "0c82fb216dc4853438178f0f59e1bf6d7baa30fd1646e5e415c40c94f064ed5a",
}
SCALE = 10**30
COUNT_BITS = 32
WEIGHTS = (6, 7, 6)
POSITIONS = ("left", "middle", "right")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def outward(value):
    require(value.is_finite(), "finite interval")
    scaled = value * SCALE
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def complex_bounds(value):
    return [outward(value.real), outward(value.imag)]


def pinned(name):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == INPUTS[name], f"pinned {name}")
    return path


def count_outside(height, side):
    """Full-strip N(T) at an exact dyadic beyond the given ball."""
    endpoint = height.lower() if side < 0 else height.upper()
    numerator = int((endpoint * 2**COUNT_BITS).floor().unique_fmpz()) + side
    ordinate = arb((numerator, -COUNT_BITS))
    require(ordinate.is_exact() and (ordinate < height if side < 0 else ordinate > height),
            "exact count ordinate strictly on its stated side")
    count = ordinate.zeta_nzeros().unique_fmpz()
    require(count is not None, f"unambiguous full-strip count at {numerator}/2^{COUNT_BITS}")
    return {"t_numerator": numerator, "N_t": int(count)}


def heights_on_line(roots):
    require(all(z.real == arb(1) / 2 and z.imag.is_finite() and z.imag > 0 for z in roots),
            "enclosures for positive critical-line zeros")
    return [z.imag for z in roots]


def check_anchor(anchor):
    height, = heights_on_line([acb.zeta_zero(anchor.ordinal)])
    require(anchor.height.contains(height), "recomputed anchor lies in published height box")
    before, after = count_outside(height, -1), count_outside(height, 1)
    require((before["N_t"], after["N_t"]) == (anchor.ordinal - 1, anchor.ordinal),
            "full-strip counts certify the anchor index and multiplicity one")
    return height, {"height": outward(height), "before": before, "after": after}


def nearest(height, offset, frequency):
    target = height + offset
    target_lo, target_hi = count_outside(target, -1), count_outside(target, 1)
    n = target_lo["N_t"]
    require(n == target_hi["N_t"], "whole target interval in one zero-free gap")
    below, above = heights_on_line(acb.zeta_zeros(n, 2))
    t_lo, t_hi = (arb((row["t_numerator"], -COUNT_BITS)) for row in (target_lo, target_hi))
    require(below < t_lo < target < t_hi < above, "target dyadics between the two zeros")
    before, after = count_outside(below, -1), count_outside(above, 1)
    require((before["N_t"], after["N_t"]) == (n - 1, n + 1),
            "full-strip counts certify consecutiveness, indices and multiplicity one")
    midpoint = (below + above) / 2
    signed_distance = target - midpoint
    require(not signed_distance.contains(0), "strict midpoint decision for the entire interval")
    selected, gamma = (n, below) if signed_distance < 0 else (n + 1, above)
    error = gamma - target
    phase = acb(0, (gamma - height) * frequency).exp()
    return phase, error, {
        "target_offset": outward(offset),
        "target_height": outward(target),
        "bracketing_ordinals": [n, n + 1],
        "bracketing_heights": [outward(below), outward(above)],
        "full_strip_counts": {
            "before_below": before, "below_target": target_lo,
            "above_target": target_hi, "after_above": after,
        },
        "midpoint_height": outward(midpoint),
        "target_minus_midpoint": outward(signed_distance),
        "nearest_ordinal": selected,
        "nearest_offset": outward(gamma - height),
        "signed_height_error": outward(error),
        "phase_re_im": complex_bounds(phase),
    }


def spectral_readout(anchor, coherence, x, rho, helpers, rational):
    kernel = acb_mat([[x**2, x * coherence], [x * coherence.conjugate(), 1]])
    gram = anchor.source * kernel * anchor.adjoint
    trace = sum(gram[i, i].real for i in range(3))
    second = helpers["product"](gram)
    require(trace > 0 and second > 0 and trace**2 - 4 * second > 0, "simple rank-two spectrum")
    high = (trace + (trace**2 - 4 * second).sqrt()) / 2
    low = second / high
    gap = high - low

    # Use both spectral projectors so that delta is computed even outside the box.
    square = gram * gram
    heavy = [(square[i, i].real - low * gram[i, i].real) / (high * gap) for i in range(3)]
    middle = [(high * gram[i, i].real - square[i, i].real) / (low * gap) for i in range(3)]
    s13_sq = heavy[0]
    s12_sq = middle[0] / (1 - s13_sq)
    s23_sq = heavy[1] / (1 - s13_sq)
    require(all(0 < s < 1 for s in (s12_sq, s23_sq, s13_sq)), "nondegenerate mixing angles")
    light_mu = 1 - middle[1] - heavy[1]
    cos_scaled = (light_mu - s12_sq * (1 - s23_sq) - (1 - s12_sq) * s23_sq * s13_sq) / 2
    j = (gram[0, 1] * gram[1, 2] * gram[2, 0]).imag / (second * gap)
    sin_scaled = j / (1 - s13_sq)
    require(not sin_scaled.contains(0), "nondegenerate oriented phase")
    angles = [s.sqrt().asin() for s in (s12_sq, s23_sq, s13_sq)]
    angles.append(acb(cos_scaled, sin_scaled).arg())
    states = []
    for angle, (lo, hi) in zip(angles, helpers["ANGLES"], strict=True):
        lower, upper = rational(lo), rational(hi)
        if angle < lower:
            states.append("below")
        elif angle > upper:
            states.append("above")
        else:
            require(lower < angle < upper, "decisive interval comparison with the angle box")
            states.append("inside")

    ratio = low / high
    return ratio, {
        "x": outward(x),
        "angles": list(map(outward, angles)),
        "angle_box_status": states,
        "J": outward(j),
        "squared_mass_ratio": outward(ratio),
        "relative_mass_ratio_error": outward(ratio / rho - 1),
    }


def rounded_anchor(anchor, height, offsets, x, rho, helpers, rational):
    samples = {}
    phases, errors = [], []
    for position, offset in zip(POSITIONS, offsets, strict=True):
        phase, error, samples[position] = nearest(height, offset, anchor.frequency)
        phases.append(phase)
        errors.append(abs(error))
    coherence = sum(weight * phase for weight, phase in zip(WEIGHTS, phases, strict=True)) / sum(WEIGHTS)
    require(abs(coherence) < 1, "positive definite rounded source kernel")
    ratio, fixed = spectral_readout(anchor, coherence, x, rho, helpers, rational)
    require(ratio < rational("0.99") * rho or ratio > rational("1.01") * rho,
            "rounded witness fails the mass ratio tolerance")

    roots = anchor.strength_roots(abs(coherence)**2, coherence)
    require(0 < roots[0] < roots[1], "two ordered positive exact-ratio roots")
    results = []
    for root in roots:
        ratio, result = spectral_readout(anchor, coherence, root, rho, helpers, rational)
        require(ratio.overlaps(rho), "exact-ratio root agrees with independent Gram spectrum")
        results.append(result)
    return roots, {
        "ordinal": anchor.ordinal,
        "C_re_im": complex_bounds(coherence),
        "max_abs_height_error": [max(outward(error)[0] for error in errors),
                                 max(outward(error)[1] for error in errors)],
        "samples": samples,
        "fixed_strength": fixed,
        "exact_mass_ratio_strength_roots": results,
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    witness = json.loads(pinned(WITNESS).read_text())
    previous = run_path(str(pinned(DIRECTED)))
    indexed_name, coherence_name, strength_name = (previous[key] for key in
                                                  ("INDEXED_ZEROS", "COHERENCE_BOX", "STRENGTH_BOX"))
    indexed, coherence, strength = (
        {row["ordinal"]: row for row in json.loads(previous["pinned"](name).read_text())[key]}
        for name, key in ((indexed_name, "results"), (coherence_name, "results"), (strength_name, "anchors"))
    )
    helpers = run_path(str(previous["pinned"](previous["READOUT"])))
    rational = previous["rational"]
    require(witness["angle_box_closed"] == list(map(list, helpers["ANGLES"]))
            and witness["path_counts"] == list(WEIGHTS) and witness["m"] == 1
            and witness["strength_squared_exact"] == "1/24"
            and witness["mass_ratio_target"] == "1/2500", "published model inputs")
    rho = rational(witness["mass_ratio_target"])
    x = rational(witness["strength_squared_exact"]).sqrt()

    anchors = []
    anchor_proofs = []
    for case in previous["CASES"]:
        n = case[0]
        anchor = previous["Anchor"](case, indexed[n], coherence[n], strength[n], helpers)
        height, proof = check_anchor(anchor)
        anchors.append((anchor, height))
        anchor_proofs.append({"ordinal": n, "primes": anchor.primes, **proof})

    tolerance, exact = (witness[key] for key in ("tolerance_witness", "exact_witness"))
    cases = (
        ("rational_witness", (tolerance["center_exact"], tolerance["half_width_exact"]), "0"),
        ("exact_root_box", exact["center_coordinates"], exact["box_radius_exact"]),
    )
    rounded = {}
    for label, center, radius in cases:
        c, h = map(Fraction, center)
        epsilon = Fraction(radius)
        offsets = [rational(center_offset - inflation * epsilon).union(
                   rational(center_offset + inflation * epsilon))
                   for center_offset, inflation in ((c - h, 2), (c, 1), (c + h, 2))]
        root_sets, reports = zip(*(rounded_anchor(anchor, height, offsets, x, rho, helpers, rational)
                                   for anchor, height in anchors), strict=True)
        gaps = [[abs(a - b) for b in root_sets[1]] for a in root_sets[0]]
        require(all(gap > 0 for row in gaps for gap in row), "all four exact-ratio root pairs disjoint")
        rounded[label] = {
            "center_c_h": center,
            "parameter_radius_exact": radius,
            "anchors": reports,
            "cross_anchor_exact_ratio_x_gap_matrix": [list(map(outward, row)) for row in gaps],
        }

    print(json.dumps({
        "precision_bits": ctx.prec,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "bounds_denominator": SCALE,
        "count_ordinate_denominator": 2**COUNT_BITS,
        "pinned_sha256": INPUTS | previous["INPUTS"],
        "angle_box_closed": helpers["ANGLES"],
        "path_counts": WEIGHTS,
        "strength_squared_exact": witness["strength_squared_exact"],
        "mass_ratio_target": witness["mass_ratio_target"],
        "tie_rule": "smaller ordinal; all certified midpoint decisions are strict",
        "anchors": anchor_proofs,
        "rounded": rounded,
    }, indent=2))


if __name__ == "__main__":
    main()
