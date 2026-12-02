#!/usr/bin/env python3
"""Certify the minimum reflection TV for the three natural two-source CKM boxes."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
PREVIOUS = "ch39-natural-two-source-cp-phase"
PREVIOUS_CODE_SHA = "7f63fbd627256f5de2ec7ad89fde7fa038778c83431aa077b7424d78d87bc287"
PREVIOUS_DATA_SHA = "5593dc72a3958eccf220915052d37d7d822c635b4afc8a8e55ff9b6b76188383"
GAP = Fraction(1, 100000)
MAX_DEPTH = 44


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def checked_previous(suffix, digest):
    path = ROOT / (PREVIOUS + suffix)
    require(sha256(path.read_bytes()).hexdigest() == digest, f"SHA-256: {path.name}")
    return path


def normalized_cross(angles, left, light, model, rho, matrix, previous):
    _, entries, _ = previous["kernel_enclosure"](angles, left, light, model, rho, matrix)
    if entries is None:
        return None
    kpp, real, imag, kqq = entries
    denominator = (kpp * kqq).sqrt()
    return acb(real / denominator, imag / denominator)


def tv_from_magnitudes(real_abs, imag_abs):
    # Monotone for 0 <= real_abs < 1, imag_abs >= 0, including across the join.
    excess = (real_abs + imag_abs - 1).max(arb(0))
    return imag_abs + excess**2 / (2 * (1 - real_abs))


def box_lower_bound(cross):
    if cross is None:
        return arb(0)
    real_abs = max(arb(0), abs(cross.real).lower())
    imag_abs = max(arb(0), abs(cross.imag).lower())
    require(real_abs < 1, "normalized real part at compatible points")
    return tv_from_magnitudes(real_abs, imag_abs).lower()


def minimizing_offsets(cross, tv, frequency, outward):
    # All three optimized witnesses lie in the open lower-left quadrant.
    real, imag = cross.real, cross.imag
    require(real < 0 and imag < 0 and tv < 1, "orientation of the interior witness")
    if -real - imag < 1:
        nonreal = acb(0, -1)
        zero_weight = (1 - tv + real) / 2
        half_turn_weight = (1 - tv - real) / 2
        branch = "diamond"
    else:
        require(-real - imag > 1, "interior witness separated from the join")
        nonreal = acb((real + 1 - tv) / tv, imag / tv)
        zero_weight = arb(0)
        half_turn_weight = 1 - tv
        branch = "outside_diamond"
    require(nonreal.imag < 0 and abs(nonreal).contains(1), "one nonreal phase")
    half_turn = arb.pi() / frequency
    offsets = (
        (arb(0), zero_weight, acb(1)),
        (-half_turn, half_turn_weight / 2, acb(-1)),
        (half_turn, half_turn_weight / 2, acb(-1)),
        (nonreal.arg() / frequency, tv, nonreal),
    )
    require(all(weight.is_zero() or weight > 0 for _, weight, _ in offsets), "positive masses")
    require(sum(weight for _, weight, _ in offsets).contains(1), "normalized masses")
    mean = sum(weight * point for _, weight, point in offsets)
    require(mean.overlaps(cross), "sharp first moment")
    require(all(acb(0, frequency * offset).exp().overlaps(point)
                for offset, _, point in offsets), "offset realizes the phase")
    return {
        "formula_branch": branch,
        "height_half_width": outward(half_turn),
        "height_atoms": [
            {"offset": outward(offset), "weight": outward(weight)}
            for offset, weight, _ in offsets if not weight.is_zero()
        ],
    }


def scan(record, parent, previous, matrix):
    ordinal, p, q = (record[key] for key in ("ordinal", "p", "q"))
    permutation = tuple(record["permutation"])
    require(permutation == (2, 1, 0), "published PDG row order")
    lo, hi = (arb(tuple(endpoint)) for endpoint in record["zero"]["height"])
    height = lo.union(hi)
    alpha, beta, left, light, model, _ = previous["source_data"](height, p, q, permutation)
    rational, interval, outward = (parent[key] for key in ("rational", "interval", "outward"))
    angle_box = parent["ANGLE_BOX"]
    eliminated = parent["eliminated_angles"]
    rho = rational(Fraction(1, 2500))
    axes = [interval(axis) for axis in angle_box]
    axes[3] = axes[3].cos()
    domain = tuple(tuple(map(Fraction, angle_box[i])) for i in (1, 2))

    def kernel(angles):
        return normalized_cross(angles, left, light, model, rho, matrix, previous)

    def feasible_point(point):
        t23, t13 = map(rational, point)
        t12, cosine = eliminated(t23, t13, model)
        if not cosine.overlaps(axes[3]):
            return None
        angles = (t12, t23, t13, cosine.acos())
        if not all(rational(lo) < angle < rational(hi)
                   for angle, (lo, hi) in zip(angles, angle_box, strict=True)):
            return None
        cross = kernel(angles)
        require(cross is not None and abs(cross) < 1, "positive kernel at a compatible point")
        return tv_from_magnitudes(abs(cross.real), abs(cross.imag)), angles, cross

    best_point = tuple(map(Fraction, record["near_upper_witness"]["theta23_theta13"]))
    best = feasible_point(best_point)
    require(best is not None, "published interior witness")

    pending = [(domain, 0)]
    count, terminal_depth = Counter(), Counter()
    lower = arb.pos_inf()
    gap = rational(GAP)
    while pending:
        bounds, depth = pending.pop()
        count["examined"] += 1
        angles, rejected_by = previous["cover"](bounds, model, axes, eliminated, interval)
        if rejected_by:
            count[f"excluded_{rejected_by}"] += 1
            terminal_depth[depth] += 1
            continue
        midpoint = tuple((lo + hi) / 2 for lo, hi in bounds)
        bound = box_lower_bound(kernel(angles))
        if bound > best[0].upper() - gap:
            lower = min(lower, bound)
            count["enclosed"] += 1
            terminal_depth[depth] += 1
            continue
        point = feasible_point(midpoint)
        if point is not None and point[0].upper() < best[0].upper():
            best, best_point = point, midpoint
        require(depth < MAX_DEPTH, f"unresolved closed box at ordinal {ordinal}: {bounds}")
        count["split"] += 1
        axis = depth % 2
        for segment in ((midpoint[axis], bounds[axis][1]), (bounds[axis][0], midpoint[axis])):
            child = list(bounds)
            child[axis] = segment
            pending.append((tuple(child), depth + 1))

    count["unresolved"] = 0
    require(count["examined"] == 2 * count["split"] + 1 and count["enclosed"],
            "complete nonempty binary grid")
    require(sum(Fraction(amount, 2**depth) for depth, amount in terminal_depth.items()) == 1,
            "terminal closed boxes cover the entire free rectangle")
    best_tv, best_angles, best_cross = best
    # Subtract one output unit so the reported lower bound is itself strict.
    strict_lower = outward(lower)[0] - 1
    feasible_upper = outward(best_tv)[1]
    require(0 < strict_lower < feasible_upper, "positive strict lower and feasible upper")
    require(Fraction(feasible_upper - strict_lower, parent["SCALE"]) < GAP,
            "reported near-sharp directed bracket")

    direct = parent["reconstruct"](alpha, beta, permutation, best_angles, matrix)
    k = direct["K"]
    scale = parent["SCALE"]

    def from_output(bounds):
        return interval(tuple(Fraction(endpoint, scale) for endpoint in bounds))

    kpp, kqq = from_output(k[0][0][0]), from_output(k[1][1][0])
    kpq = acb(*map(from_output, k[0][1]))
    require((kpq / (kpp * kqq).sqrt()).overlaps(best_cross), "direct Gram cross readout")
    frequency = (arb(q) / p).log()
    anchor_character = acb(0, height * frequency).exp()
    return {
        "ordinal": ordinal,
        "p": p,
        "q": q,
        "permutation": permutation,
        "published_zero": record["zero"],
        "anchor_character_alpha_conj_beta_phase": parent["complex_bounds"](anchor_character),
        "box_counts": dict(count),
        "terminal_depth_counts": dict(sorted(terminal_depth.items())),
        "strict_minimum_tv_lower": strict_lower,
        "feasible_minimum_tv_upper": feasible_upper,
        "witness": {
            "theta23_theta13": list(map(str, best_point)),
            "C": parent["complex_bounds"](best_cross),
            "minimum_tv": outward(best_tv),
            **minimizing_offsets(best_cross, best_tv, frequency, outward),
            "direct_gram_readout": direct,
        },
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    previous = run_path(str(checked_previous(".py", PREVIOUS_CODE_SHA)))
    records = json.loads(checked_previous(".json", PREVIOUS_DATA_SHA).read_text())
    parent = run_path(str(previous["checked_file"](".py", previous["PARENT_CODE_SHA"])))
    matrix = parent["source"](*parent["SOURCES"][1])["matrix"]
    require(records["angle_box_closed"] == [list(axis) for axis in parent["ANGLE_BOX"]],
            "published complete CKM box")
    require(records["normalized_squared_mass_spectrum"] == ["0", "1/2500", "1"],
            "published squared mass spectrum")
    require(tuple((r["ordinal"], r["p"], r["q"]) for r in records["results"])
            == previous["CANDIDATES"], "three published witnesses")
    results = [scan(record, parent, previous, matrix) for record in records["results"]]
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "prior_code_sha256": PREVIOUS_CODE_SHA,
        "prior_data_sha256": PREVIOUS_DATA_SHA,
        "precision_bits": ctx.prec,
        "bounds_denominator": parent["SCALE"],
        "angle_box_closed": parent["ANGLE_BOX"],
        "normalized_squared_mass_spectrum": records["normalized_squared_mass_spectrum"],
        "maximum_tv_bracket_width": str(GAP),
        "results": results,
    }, indent=2))


if __name__ == "__main__":
    main()
