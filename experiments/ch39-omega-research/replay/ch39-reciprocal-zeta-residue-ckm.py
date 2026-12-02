#!/usr/bin/env python3
"""Enclose reciprocal-zeta residue weights and the CKM coherence hull."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import flint
from flint import acb, acb_series, arb, ctx


HEIGHT_COMMIT = "cab0a4d8aecccd6aa8d10daee7c370fcfd08454d"
HEIGHT_SHA = "b6d6964ff0569d9a4dada52b6f89b190df57b3c2c66a5c56b7538c7ce1624856"
HEIGHT_FILE = Path(__file__).with_name("ch39-actual-zero-phase-windows.json")
CASES = ((9246927185, 29, 443), (17407131733, 31, 389))
NORMALS = ((0, 1), (1, 1))
RADIUS = 609
SCALE = 10**30


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(endpoints):
    lo, hi = (arb(endpoint) / SCALE for endpoint in endpoints)
    return lo.union(hi)


def outward(value):
    scaled = value * SCALE
    lo = scaled.lower().floor().unique_fmpz()
    hi = scaled.upper().ceil().unique_fmpz()
    require(lo is not None and hi is not None, "finite outward endpoints")
    return [int(lo), int(hi)]


def complex_box(value):
    return [outward(value.real), outward(value.imag)]


def separate_ckm(block, normal):
    re_coeff, im_coeff = normal
    means = [mean for _, mean in block["prefixes"]]
    imag_bounds = [min(im[0] for _, im in means), max(im[1] for _, im in means)]
    lower_support = [
        re_coeff * re[0] + im_coeff * im[0] for re, im in means
    ]
    radius = min(range(len(means)), key=lower_support.__getitem__)
    target_re, target_im = block["whole_ckm_set_re_im_outer"]
    target_upper = re_coeff * target_re[1] + im_coeff * target_im[1]
    gap = lower_support[radius] - target_upper
    require(gap > 0, f"strict full CKM box separation at ordinal {block['ordinal']}")
    distance = arb(gap) / SCALE / arb(re_coeff**2 + im_coeff**2).sqrt()
    return {
        "hull_imaginary_outer": imag_bounds,
        "normal_real_imag": list(normal),
        "window_support_lower": lower_support[radius],
        "window_support_lower_radius": radius,
        "ckm_support_upper": target_upper,
        "support_gap_lower": gap,
        "euclidean_distance_lower": outward(distance)[0],
    }


def block_evidence(case, source):
    n, p, q = case
    require((source["ordinal"], *source["primes"]) == case, "fixed anchor and primes")
    require(source["first_ordinal"] == n - RADIUS
            and source["last_ordinal"] == n + RADIUS
            and source["multiplicity_per_interval"] == 1
            and source["number_of_disjoint_zero_intervals"] == 2 * RADIUS + 1,
            "fixed counted block of simple zeros")
    heights = list(map(ball, source["heights"]))
    require(len(heights) == 2 * RADIUS + 1
            and source["anchor"] == source["heights"][RADIUS],
            "all height intervals and anchor")
    anchor = heights[RADIUS]
    frequency = (arb(q) / p).log()
    require(frequency > 0, "positive phase frequency")

    half = arb((1, -1))
    weights, terms, zeros = [], [], []
    for j, height in enumerate(heights, start=-RADIUS):
        zeta_prime = acb_series([acb(half, height), 1], prec=2).zeta()[1]
        require(zeta_prime.is_finite() and not zeta_prime.contains(0),
                f"finite nonzero zeta derivative at ordinal {n + j}")
        residue = 1 / zeta_prime
        norm_squared = zeta_prime.real**2 + zeta_prime.imag**2
        require(norm_squared > 0, f"positive derivative norm at ordinal {n + j}")
        weight = 1 / norm_squared
        bounds = outward(weight)
        require(bounds[0] > 0, f"positive exported weight at ordinal {n + j}")
        phase = acb(0, (height - anchor) * frequency).exp() if j else acb(1)
        weights.append(weight)
        terms.append(weight * phase)
        zeros.append([complex_box(zeta_prime), complex_box(residue), bounds])

    mass, total = weights[RADIUS], terms[RADIUS]
    prefixes = [[outward(mass), complex_box(acb(1))]]
    for h in range(1, RADIUS + 1):
        left, right = RADIUS - h, RADIUS + h
        mass += weights[left] + weights[right]
        total += terms[left] + terms[right]
        prefixes.append([outward(mass), complex_box(total / mass)])
    return {
        "ordinal": n,
        "primes": [p, q],
        "first_ordinal": n - RADIUS,
        "last_ordinal": n + RADIUS,
        "derivatives_excluding_zero": len(zeros),
        "zeros": zeros,
        "prefixes": prefixes,
        "whole_ckm_set_re_im_outer": source["whole_ckm_set_re_im_outer"],
        "ckm_interior_witness_re_im": source["ckm_interior_witness_re_im"],
        "ckm_interior_witness_theta23_theta13": source["ckm_interior_witness_theta23_theta13"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--heights", type=Path, default=HEIGHT_FILE)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    raw = args.heights.read_bytes()
    require(sha256(raw).hexdigest() == HEIGHT_SHA, "cab0a4d8 height and CKM certificate")
    source = json.loads(raw)
    require(source["outward_denominator"] == SCALE
            and source["maximum_window_radius"] == RADIUS
            and source["spectrum"] == ["0", "1/2500", "1"]
            and source["exponential"] == "exp(+i*(gamma_(n+j)-gamma_n)*log(q/p))",
            "fixed endpoint scale, model spectrum and phase sign")
    report = {
        "heights_commit": HEIGHT_COMMIT,
        "heights_sha256": HEIGHT_SHA,
        "ckm_commit": source["ckm_commit"],
        "ckm_certificate_sha256": source["ckm_certificate_sha256"],
        "ckm_closed_angles_radians": source["ckm_closed_angles_radians"],
        "spectrum": source["spectrum"],
        "kernel_coordinate": source["kernel_coordinate"],
        "phase": source["exponential"],
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "endpoint_denominator": SCALE,
        "maximum_radius": RADIUS,
        "zero_row_fields": ["zeta_prime_re_im", "reciprocal_zeta_residue_re_im", "weight"],
        "prefix_row_fields": ["mass", "normalized_mean_re_im"],
        "results": [block_evidence(case, row)
                    for case, row in zip(CASES, source["results"], strict=True)],
    }
    for block, normal in zip(report["results"], NORMALS, strict=True):
        block["full_ckm_box_separation"] = separate_ckm(block, normal)
    print(json.dumps(report, separators=(",", ":")))


if __name__ == "__main__":
    main()
