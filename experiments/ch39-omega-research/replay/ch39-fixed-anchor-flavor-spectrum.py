#!/usr/bin/env python3
"""Certify the fixed-strength CKM spectral bounds and actual-zero competitors."""

import json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

HERE = Path(__file__).resolve().parent
INPUTS = {
    "ch39-two-prime-schur-ckm.py": "7a3fe3882623062a9b5577b31d585a7380dcbac56f16c377a3b9e1bc4da68cf9",
    "ch39-natural-coherent-two-prime-five-zeros.json": "1bbef722d770a9c0b2fea903873a204b32b2af9d665e9940a4933cc4ea34f0b3",
    "ch39-fixed-anchor-actual-zero-translation.json": "b18346aa87eb04402a006bb1ea8a681a13efd93f4c5f5fa50d339c2206f1c897",
}
TILES = 4
DENOMINATOR = 10**18
LOWER_TRANSLATION, UPPER_TRANSLATION = Fraction(6, 5), Fraction(0)
SMALL_BETA, LARGE_BETA = Fraction(1, 10), Fraction(20)
LIGHT_GAP, HEAVY_LIGHT_GAP = Fraction(1, 20000), Fraction(18, 25)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def ticks(value):
    scaled = value * DENOMINATOR
    return [
        int(scaled.lower().floor().unique_fmpz()),
        int(scaled.upper().ceil().unique_fmpz()),
    ]


def target_axes(ckm):
    axes = []
    for center, half_width in zip(ckm["CENTRAL"], ckm["HALF_WIDTHS"], strict=True):
        lo, step = Fraction(center) - Fraction(half_width), 2 * Fraction(half_width) / TILES
        edges = [ball(lo + step * j) for j in range(TILES + 1)]
        axes.append([a.union(b) for a, b in zip(edges, edges[1:])])
    return axes


def gram_entries(p, q, height):
    length = (arb(q) / p).log()
    cross = acb(0, length * height).exp() / (arb(p) * q).sqrt()
    return length, (cross**2, cross, acb(1))


def admissible_bounds(ckm, x, p, q, cross):
    offsets = [x*x / arb(p)**j + 1 / arb(q)**j for j in (2, 1, 0)]
    overlap = sum(cross)
    bounds = None
    count = 0
    for parameters in product(*target_axes(ckm)):
        _, _, normalized = ckm["matrix"](parameters)
        # Match the three diagonal entries, which row rephasings preserve.
        system = arb_mat([
            [2*x*entry.real, -2*x*entry.imag, -normalized[i][i].real]
            for i, entry in enumerate(cross)
        ])
        require(not system.det().contains(0), "nonsingular CKM diagonal system")
        solution = system.solve(arb_mat([[-offset] for offset in offsets]))
        coherence = acb(solution[0, 0], solution[1, 0])
        heavy = solution[2, 0]
        light = parameters[-1] * heavy
        values = {
            "trace": heavy * (1 + parameters[-1]),
            "heavy": heavy,
            "light": light,
            "imag_overlap_times_coherence": (overlap * coherence).imag,
        }
        if bounds is None:
            bounds = values
        else:
            bounds = {name: old.union(values[name]) for name, old in bounds.items()}
        count += 1
    require(count == TILES**5, "complete closed CKM box cover")
    require(bounds["light"] > 0, "positive light eigenvalue on CKM box")
    return bounds, count


def nearest(target):
    index = target.mid().zeta_nzeros().unique_fmpz()
    require(index is not None and index > 0, "certified full-strip count at midpoint")
    lower, upper = acb.zeta_zeros(index, 2)
    require(lower.real == upper.real == arb(1)/2, "critical-line zeros")
    require(lower.imag < target < upper.imag, "target strictly between consecutive zeros")
    midpoint = (lower.imag + upper.imag) / 2
    if target < midpoint:
        return int(index), lower.imag, midpoint - target
    require(target > midpoint, "strict nearest-zero midpoint separation")
    return int(index) + 1, upper.imag, target - midpoint


def competitor(ordinal, height, c, half_step, weights, length, cross, x, p, q):
    coherence, zeros = acb(0), []
    for k, weight in zip((-1, 0, 1), weights, strict=True):
        target = height + ball(c) + k * half_step
        if c == 0 and k == 0:
            j, root, margin = ordinal, height, None
        else:
            j, root, margin = nearest(target)
        coherence += weight * acb(0, length * (root - height)).exp()
        zeros.append({
            "ordinal": j,
            "height": ticks(root),
            "midpoint_separation": None if margin is None else ticks(margin),
        })
    coherence /= sum(weights)
    overlap = sum(cross)
    a, b = (sum(arb(prime)**(-j) for j in (2, 1, 0)) for prime in (p, q))
    trace = a*x*x + b + 2*x*(overlap * coherence).real
    determinant = (a*b - abs(overlap)**2) * x*x * (1 - abs(coherence)**2)
    require(determinant > 0 and trace > 0, "positive rank-two spectrum at competitor")
    heavy = (trace + (trace*trace - 4*determinant).sqrt()) / 2
    return {"trace": trace, "heavy": heavy, "light": determinant / heavy}, coherence, zeros


def verify_order_and_heat(lower, fit, upper):
    for field in ("heavy", "trace"):
        require(lower[field] < fit[field] < upper[field], f"strict partial sums for {field}")
    # The heat trace reverses the trace ordering for sufficiently small beta.
    for a, b in ((lower, fit), (fit, upper)):
        require(b["trace"] - a["trace"] > ball(SMALL_BETA) * b["trace"]**2 / 2,
                "small-beta heat-trace separation")
    # At large beta the order is governed by the light eigenvalue.
    for a, b in ((upper, fit), (fit, lower)):
        require(b["light"] - a["light"] > ball(LIGHT_GAP), "uniform light-eigenvalue gap")
        require(b["heavy"] - a["light"] > ball(HEAVY_LIGHT_GAP), "uniform heavy-light gap")


def main():
    ctx.prec, ctx.threads = 160, 1
    for name, digest in INPUTS.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, f"input digest of {name}")
    schur_name, zero_name, shell_name = INPUTS
    ckm = run_path(str(HERE / schur_name))
    require(Fraction(ckm["CENTRAL"][-1]) == Fraction(1, 2500)
            and Fraction(ckm["HALF_WIDTHS"][-1]) == Fraction(1, 250000), "mass window")
    source = {entry["ordinal"]: entry["zero"]
              for entry in json.loads((HERE / zero_name).read_bytes())["ordinals"]}
    shell = json.loads((HERE / shell_name).read_bytes())
    half_step, x = ball(shell["half_step"]), ball(shell["strength_squared"]).sqrt()
    weights = shell["path_counts"]
    require(Fraction(shell["half_step"]) == Fraction("702.5938195")
            and Fraction(shell["strength_squared"]) == Fraction(1, 24)
            and weights == [6, 7, 6], "fixed shell and strengths")
    require(1 - (-ball(LARGE_BETA * LIGHT_GAP)).exp() >
            (-ball(LARGE_BETA * HEAVY_LIGHT_GAP)).exp(), "large-beta heat-trace separation")
    rows = []
    for anchor, lower_bound, derivative_bound in zip(
        shell["anchor_readout"], ("0.9719", "0.8291"), ("0.77", "0.38"), strict=True,
    ):
        ordinal, (p, q) = anchor["ordinal"], anchor["primes"]
        zero = source[ordinal]
        require(zero["counts"] == [ordinal - 1, ordinal] and zero["recounted"],
                "published simple anchor certificate")
        lo, hi = (arb(tuple(endpoint)) for endpoint in zero["inner"])
        height = lo.union(hi)
        length, cross = gram_entries(p, q, height)
        fit, count = admissible_bounds(ckm, x, p, q, cross)
        derivative = -2*x*length*fit["imag_overlap_times_coherence"]
        require(fit["trace"] > ball(lower_bound), "strict stated trace lower bound")
        require(derivative > ball(derivative_bound), "strict continuous trace slope")
        comparisons, spectra = {}, []
        for c in (LOWER_TRANSLATION, UPPER_TRANSLATION):
            spectrum, coherence, zeros = competitor(
                ordinal, height, c, half_step, weights, length, cross, x, p, q,
            )
            spectra.append(spectrum)
            comparisons[str(c)] = {
                "nearest_zeros": zeros,
                "coherence_real": ticks(coherence.real),
                "coherence_imag": ticks(coherence.imag),
                **{name: ticks(value) for name, value in spectrum.items()},
            }
        verify_order_and_heat(spectra[0], fit, spectra[1])
        require(spectra[1]["trace"] > ball("1.33"), "upper competitor trace")
        rows.append({
            "ordinal": ordinal,
            "primes": [p, q],
            "closed_boxes": count,
            "admissible": {name: ticks(value) for name, value in fit.items()},
            "continuous_trace_derivative": ticks(derivative),
            "competitors_by_translation": comparisons,
        })
    print(json.dumps({
        "inputs_sha256": INPUTS,
        "fixed_half_step": shell["half_step"],
        "fixed_strength_squared": shell["strength_squared"],
        "weights": weights,
        "ckm_mass_closed_window": [
            [str(Fraction(c) - Fraction(w)), str(Fraction(c) + Fraction(w))]
            for c, w in zip(ckm["CENTRAL"], ckm["HALF_WIDTHS"], strict=True)
        ],
        "bounds_denominator": DENOMINATOR,
        "precision_bits": ctx.prec,
        "heat_small_beta_upper": str(SMALL_BETA),
        "heat_large_beta_lower": str(LARGE_BETA),
        "heat_large_beta_light_gap_lower": str(LIGHT_GAP),
        "heat_large_beta_heavy_light_gap_lower": str(HEAVY_LIGHT_GAP),
        "anchors": rows,
    }, indent=2))


if __name__ == "__main__":
    main()
