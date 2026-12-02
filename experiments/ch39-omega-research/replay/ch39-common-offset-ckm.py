#!/usr/bin/env python3
"""Certify joint actual-zero CKM coherences with a single offset measure."""

import json
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parent
PARENT_COMMIT = "73cd2502654e2a61155e2048a3b48f486d18028f"
ADJACENT = "ch39-adjacent-zero-coherent-kernel"
ADJACENT_CODE_SHA = "44be645637d4bc2eefe342654316554b64cfe74a15afd8bc4c1d005abbae0bd7"
ADJACENT_DATA_SHA = "81ea7205d11d4aef08f6826823d78c2089c2a0a0a5ef585c82398881259e4d6a"
BOX_COORDINATES = (("0.042331", "0.0038498"), ("0.043169", "0.0036902"))
FIXED_SUPPORT = (-3, -2, -1, 2, 4)
BOX_SUPPORT = (-3, -2, -1, 2, 3)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def checked_source(name, digest):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"pinned input {name}")
    return path


def determinant(columns):
    return arb_mat(list(zip(*columns, strict=True))).det()


def separation(vertices, target, radius, normal, numerator, outward):
    """Verify a strict rational cut for every vertex and every target enclosed."""
    def project(point):
        return sum(n * x for n, x in zip(normal, point, strict=True)) / 10**6

    threshold = arb(numerator) / 10**6
    stock = [project(vertices[j]) for j in range(-radius, radius + 1)]
    vertex_max_upper = max(s.upper() for s in stock)
    target_projection = project(target)
    require(vertex_max_upper < threshold < target_projection,
            f"strict rational separator at radius {radius}")
    return {
        "radius": radius,
        "normal": normal,
        "threshold_numerator": numerator,
        "normal_and_threshold_denominator": 10**6,
        "vertex_max_upper": outward(vertex_max_upper)[1],
        "target_projection": outward(target_projection),
        "min_gap": outward(target_projection - vertex_max_upper)[0],
    }


def coordinates(columns, target, denominator):
    require(not denominator.contains(0), "affinely independent vertices")
    return tuple(
        determinant((*columns[:i], target, *columns[i+1:])) / denominator
        for i in range(len(columns))
    )


def simplex(vertices, target, support, outward):
    columns = tuple(vertices[j] + (arb(1),) for j in support)
    target_column = target + (arb(1),)
    det = determinant(columns)
    weights = coordinates(columns, target_column, det)
    require(all(w > 0 for w in weights), f"strictly positive simplex weights {support}")
    require(sum(weights).contains(1), "weights sum to one")
    for k in range(4):
        residual = sum(w * v[k] for w, v in zip(weights, columns, strict=True)) - target[k]
        require(residual.contains(0), "common weight reconstruction enclosure")
    return {"offsets": support, "determinant": outward(det),
            "weights": [outward(w) for w in weights]}


def support_exhaustion(vertices, target, outward):
    """Exclude every support of at most four, and classify all five-point supports."""
    homogeneous_vertices = {j: v + (arb(1),) for j, v in vertices.items()}
    target_column = target + (arb(1),)
    four_det_lower_bounds = []
    for offsets in combinations(vertices, 4):
        cols = tuple(homogeneous_vertices[j] for j in offsets)
        det = determinant((*cols, target_column))
        require(not det.contains(0), f"target off affine span of {offsets}")
        four_det_lower_bounds.append(abs(det).lower())

    feasible = []
    count_five = 0
    for offsets in combinations(vertices, 5):
        cols = tuple(homogeneous_vertices[j] for j in offsets)
        weights = coordinates(cols, target_column, determinant(cols))
        count_five += 1
        if all(w > 0 for w in weights):
            feasible.append(offsets)
        else:
            require(any(w < 0 for w in weights), f"strictly excluded support {offsets}")
    require(len(vertices) == 9 and (len(four_det_lower_bounds), count_five) == (126, 126),
            "complete enumeration on nine offsets")
    require(FIXED_SUPPORT in feasible, "five-point support attains the lower bound")
    return {
        "radius": 4,
        "subsets_excluded_by_size": {size: comb(len(vertices), size) for size in range(1, 5)},
        "min_abs_homogeneous_four_vertex_and_target_determinant": (
            outward(min(four_det_lower_bounds))[0]
        ),
        "five_subsets_checked": count_five,
        "five_subsets_excluded": count_five - len(feasible),
        "five_subsets_feasible": feasible,
        "minimum_support": 5,
    }


def anchor_inputs(row, free_coordinates, near, parent, cp, matrix):
    n, p, q = (row[key] for key in ("ordinal", "p", "q"))
    permutation = tuple(row["permutation"])
    recorded = {entry["offset"]: entry for entry in row["zeros"]}
    require(row["full_strip_counts"] == [n-10, n+9], "published complete local zero count")
    require(permutation == (2, 1, 0), "published source permutation")
    heights = {}
    for offset in range(-4, 5):
        entry = recorded[offset]
        require(entry["ordinal"] == n + offset, "matching relative zero labels")
        lo, hi = map(near["dyadic"], entry["height_dyadic_bounds"])
        require(lo.is_exact() and hi.is_exact() and lo < hi, "published dyadic zero enclosure")
        heights[offset] = lo.union(hi)
    log_ratio = (arb(q) / p).log()
    phases = {
        j: acb(0, (height - heights[0]) * log_ratio).exp() if j else acb(1)
        for j, height in heights.items()
    }

    a, b, left, light, model, _ = cp["source_data"](heights[0], p, q, permutation)
    rational = parent["rational"]
    theta23, theta13 = map(rational, free_coordinates)
    theta12, cosine = parent["eliminated_angles"](theta23, theta13, model)
    require(-1 < cosine < 1, "strict positive-branch CKM phase")
    angles = theta12, theta23, theta13, cosine.acos()
    readout = parent["reconstruct"](a, b, permutation, angles, matrix)
    _, k, _ = cp["kernel_enclosure"](angles, left, light, model, rational("1/2500"), matrix)
    require(k is not None, "positive diagonal source strengths")
    kpp, re_kpq, im_kpq, kqq = k
    target = acb(re_kpq, im_kpq) / (kpp * kqq).sqrt()
    record = {
        "ordinal": n, "primes": (p, q), "theta23_theta13": free_coordinates,
        "C": parent["complex_bounds"](target),
        "K_pp_Re_K_pq_Im_K_pq_K_qq": list(map(parent["outward"], k)),
        "direct_gram_readout": readout,
    }
    return phases, (target.real, target.imag), record


def main():
    ctx.prec, ctx.threads = 192, 1
    near = run_path(str(checked_source(ADJACENT + ".py", ADJACENT_CODE_SHA)))
    data = json.loads(checked_source(ADJACENT + ".json", ADJACENT_DATA_SHA).read_text())
    require(data["source_sha256"] == ADJACENT_CODE_SHA, "published replay provenance")
    cp = run_path(str(checked_source(near["CP_SOURCE"], near["CP_SHA"])))
    parent = run_path(str(cp["checked_file"](".py", cp["PARENT_CODE_SHA"])))
    matrix = parent["source"](*parent["SOURCES"][1])["matrix"]
    outward = parent["outward"]
    scale = parent["SCALE"]
    require(data["bounds_denominator"] == scale, "published interval unit")

    # The fixed target and the entire compatible-box enclosure come from the
    # hash-pinned directed replay. The alternate witness is reconstructed here.
    rows = data["results"]
    require(tuple((r["ordinal"], r["p"], r["q"]) for r in rows) == near["CASES"],
            "published anchors and prime pairs")
    first, second = [anchor_inputs(row, point, near, parent, cp, matrix)
                     for row, point in zip(rows, BOX_COORDINATES, strict=True)]

    def from_published(section):
        return tuple(
            (arb(lo) / scale).union(arb(hi) / scale)
            for row in rows for lo, hi in row[section]["C"]
        )

    fixed = from_published("fixed_witness")
    whole_box = from_published("whole_compatible_box")
    alternate = first[1] + second[1]
    vertices = {}
    for j in range(-4, 5):
        z1, z2 = first[0][j], second[0][j]
        vertices[j] = (z1.real, z1.imag, z2.real, z2.imag)

    fixed_cut = separation(vertices, fixed, 3, (-29040, 591666, -409922, -1000000), 374000, outward)
    box_cut = separation(vertices, whole_box, 2, (-1942184, -442754, 0, 0), 350000, outward)
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "parent_commit": PARENT_COMMIT,
        "parent_certificate_sha256": ADJACENT_DATA_SHA,
        "precision_bits": ctx.prec,
        "bounds_denominator": scale,
        "angle_box_closed": parent["ANGLE_BOX"],
        "rho": "1/2500",
        "joint_coordinates": ["Re C1", "Im C1", "Re C2", "Im C2"],
        "vertices": {j: list(map(outward, v)) for j, v in vertices.items()},
        "fixed_published_witnesses": {
            "source_parameters": [
                {key: row["fixed_witness"][key] for key in (
                    "theta23_theta13", "C", "K_pp_Re_K_pq_Im_K_pq_K_qq")}
                for row in rows
            ],
            "minimum_radius": 4,
            "radius_three_separator": fixed_cut,
            "simplex": simplex(vertices, fixed, FIXED_SUPPORT, outward),
            "support_exhaustion": support_exhaustion(vertices, fixed, outward),
        },
        "compatible_box_product": {
            "source_parameters": [first[2], second[2]],
            "minimum_existential_radius": 3,
            "radius_three_separates_entire_product": False,
            "radius_three_contains_entire_product": False,
            "radius_two_separator_for_outer_box": box_cut,
            "radius_three_simplex": simplex(vertices, alternate, BOX_SUPPORT, outward),
        },
    }, indent=2))


if __name__ == "__main__":
    main()
