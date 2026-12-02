#!/usr/bin/env python3
"""Certify normalized permutation traces in two full oriented CKM boxes."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import ctx

ROOT = Path(__file__).resolve().parent
COHERENCE_SHA = "5880b9289fd99dba64da4a3d53947c8d2cd9b3f81d929a645555fa042e0737ea"
COHERENCE_DATA_SHA = "b9d83837a8e0944bd64cff91edabdf06f086a547c98705b34c54fd9d7ca5406c"
N = 19
MODES = (
    "permutations",
    "commuting_with_C3",
    "powers_of_C5",
    "powers_of_C5_commuting_with_C3",
)
# For each distinct witness: shell count, fixed-point count, theta13, theta23 interval.
CASES = (
    (9246927185, ("0.553", "0.5755"), (
        (3, 43, ("0.003811", "0.04235", "0.04259")),
        (5, 71, ("0.003710", "0.04235", "0.04256")),
        (13, 187, ("0.003842", "0.04235", "0.04259")),
    )),
    (17407131733, ("0.590", "0.6093"), (
        (3, 44, ("0.003729", "0.04312", "0.04316")),
        (5, 74, ("0.003836", "0.04313", "0.04316")),
        (7, 103, ("0.003765", "0.04312", "0.04316")),
    )),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def checked_source(stem, extension, digest):
    path = ROOT / f"{stem}.{extension}"
    require(sha256(path.read_bytes()).hexdigest() == digest, f"fixed input {path.name}")
    return path


def shell_geometry():
    points = tuple(p for p in product(range(isqrt(867) + 1), repeat=3)
                   if sum(x*x for x in p) == 867)
    require(len(points) == N, "original shell size")

    def edge(p, q):
        squared = sum((x-y)**2 for x, y in zip(p, q, strict=True))
        return squared if squared <= 804 else -1

    profiles = {p: tuple(sorted(edge(p, q) for q in points)) for p in points}
    first = Counter(profiles.values())
    anchor = (13, 13, 23)
    require(first[profiles[anchor]] == 3, "the fifth-order action fixes the anchor")
    refined = Counter((profiles[p], edge(p, anchor)) for p in points)
    require(max(refined.values()) < 5, "the labelled graph has no nontrivial fifth-order action")
    return {
        "sites": points,
        "short_edge_cutoff_squared": 804,
        "edge_label_profile_class_sizes": sorted(first.values()),
        "anchor": anchor,
        "anchor_initial_class_size": first[profiles[anchor]],
        "anchor_refined_class_sizes": sorted(refined.values()),
    }


def fixed_counts(mode):
    if mode == "permutations":
        return set(range(N + 1)) - {N - 1}
    if mode == "commuting_with_C3":
        return set(range(1, N + 1, 3))
    if mode == "powers_of_C5":
        return set(range(4, N + 1, 5))
    return {4, N}


def modulus_squared(fixed, shells):
    return Fraction(fixed, N*shells)**2


def minimum_certificate(mode, outer, expected_shells, expected_fixed):
    totals = {0}
    counts = fixed_counts(mode)
    trials = []
    for shells in range(1, expected_shells + 1):
        totals = {total + fixed for total in totals for fixed in counts}
        radii = [(modulus_squared(fixed, shells), fixed) for fixed in sorted(totals)]
        hits = [fixed for radius, fixed in radii if outer[0] <= radius <= outer[1]]
        require(hits == ([expected_fixed] if shells == expected_shells else []),
                f"unexpected {mode} count in CKM envelope at h={shells}: {hits}")
        trials.append({
            "shells": shells,
            "attainable_count_total": len(totals),
            "counts_in_outer_box": hits,
            "nearest_below": max((fixed for radius, fixed in radii if radius < outer[0]),
                                 default=None),
            "nearest_above": min((fixed for radius, fixed in radii if radius > outer[1]),
                                 default=None),
        })
    return trials


def permutation(cycles):
    image = list(range(N))
    for cycle in cycles:
        for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True):
            image[a] = b
    require(sorted(image) == list(range(N)), "witness is a permutation")
    return image


def fixed_in(permutation_map):
    return sum(i == j for i, j in enumerate(permutation_map))


def explicit_blocks(mode, shells, fixed):
    # Site 0 denotes the pole. Label the six directed C3 orbits consecutively.
    orbits = [list(range(1 + 3*k, 4 + 3*k)) for k in range(6)]
    coordinate_rotation = permutation(orbits)
    identity = permutation([])
    remaining = N*shells - fixed
    witness = []
    for _ in range(shells):
        if mode == "permutations":
            moved = min(N, remaining)
            cycles = [list(range(moved))] if moved else []
        elif mode == "commuting_with_C3":
            moved = min(18, remaining)
            cycles = orbits[:moved//3]
        else:
            moved = min(15, remaining)
            cycles = [list(cycle) for cycle in zip(*orbits[:5], strict=True)] if moved else []
        relative = permutation(cycles)
        require(N - fixed_in(relative) == moved, "block supports exactly the requested moved count")
        remaining -= moved
        if mode in (MODES[1], MODES[3]):
            require(all(relative[coordinate_rotation[i]] == coordinate_rotation[relative[i]]
                        for i in range(N)), "block commutes with the native C3")
        if mode in MODES[2:]:
            require(all(len(cycle) == 5 for cycle in cycles), "relative has order dividing five")
            # Nonidentity blocks use U=W and V=W². Tr(U†V) then counts fixes of W.
            first = relative
            second = [relative[j] for j in relative]
        else:
            first, second = identity, relative
        common_images = sum(u == v for u, v in zip(first, second, strict=True))
        require(common_images == N - moved, "Tr(U†V) agrees with the cycle count")
        witness.append({"U_images": first, "V_images": second, "fixed_points": common_images})
    require(remaining == 0 and sum(b["fixed_points"] for b in witness) == fixed,
            "explicit block witness realizes the exact total")
    return witness


def scan(case, coherence, cp, parent, ckm, phase, height_input, prior):
    ordinal, box, witness_specs = case
    row = next(row for row in prior["results"] if row["ordinal"] == ordinal)
    permutation_order = tuple(row["permutation"])
    require(permutation_order == (2, 1, 0), "fixed source order")
    p, q = row["primes"]
    record = next(r[4] for r in height_input["WITNESSES"] if r[2] == ordinal)
    height, zero = parent["height_for"](ordinal, phase["hardy_sign"], {ordinal: record},
                                        height_input["DYADIC_DENOMINATOR"])
    require(zero == row["zero"], "recounted full-strip and Hardy certificates")
    alpha, beta, left, light, model, gram_det = cp["source_data"](height, p, q, permutation_order)
    setup = (cp, ckm["matrix"], left, light, model, gram_det, parent["rational"](coherence["RHO"]))
    outer = tuple(map(Fraction, box))
    cover = coherence["cover_full_box"](parent, cp, setup, outer)
    witnesses = []
    for shells, fixed, segment in witness_specs:
        target = modulus_squared(fixed, shells)
        witnesses.append({
            "squared_radius_exact": str(target),
            **coherence["witness"](parent, setup, segment, target, alpha, beta, permutation_order),
        })

    cases = {}
    for mode, index in zip(MODES, (0, 1, 2, 2), strict=True):
        shells, fixed, _ = witness_specs[index]
        cases[mode] = {
            "minimum_copies": shells,
            "one_shell_attainable_fixed_counts": sorted(fixed_counts(mode)),
            "number_fixed": fixed,
            "minimum_certificate": minimum_certificate(mode, outer, shells, fixed),
            "per_block_witness": explicit_blocks(mode, shells, fixed),
            "ckm_witness": witnesses[index],
        }
    require(Fraction(14, N)**2 < outer[0] < outer[1] < Fraction(15, N)**2,
            "full box misses even the unrestricted one-shell grid")
    return {
        "ordinal": ordinal,
        "primes": [p, q],
        "zero": zero,
        "whole_ckm_box": cover,
        "one_shell_is_excluded_between_fixed_counts": [14, 15],
        "independent_block_assignments": cases,
        "identical_block_assignments": {
            "any_h_feasible": False,
            "reason": "repeating identical blocks leaves the normalized trace unchanged",
        },
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    stem = "ch39-equal-shell-coherence-modulus"
    coherence = run_path(str(checked_source(stem, "py", COHERENCE_SHA)))
    prior = json.loads(checked_source(stem, "json", COHERENCE_DATA_SHA).read_text())
    cp = run_path(str(checked_source(
        Path(coherence["CP_SOURCE"]).stem, "py", coherence["CP_SHA"],
    )))
    parent = run_path(str(cp["checked_file"](".py", cp["PARENT_CODE_SHA"])))
    phase_source, ckm = [parent["source"](*entry) for entry in parent["SOURCES"]]
    phase, height_input = [phase_source["load_source"](*entry) for entry in phase_source["SOURCES"]]
    output = {
        "precision_bits": ctx.prec,
        "outward_denominator": parent["SCALE"],
        "closed_ckm_angle_box": parent["ANGLE_BOX"],
        "normalized_squared_mass_spectrum": ["0", str(coherence["RHO"]), "1"],
        "equal_weight": True,
        "arbitrary_common_phase": True,
        "original_labelled_shell": shell_geometry(),
        "results": [scan(case, coherence, cp, parent, ckm, phase, height_input, prior)
                    for case in CASES],
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
