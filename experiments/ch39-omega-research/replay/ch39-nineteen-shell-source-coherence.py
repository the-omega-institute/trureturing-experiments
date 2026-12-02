#!/usr/bin/env python3
"""Certify phase-character hulls and the equal-weight nineteen-state lattice."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
CP_PHASE = "ch39-natural-two-source-cp-phase"
INPUTS = {
    CP_PHASE + ".py": "7f63fbd627256f5de2ec7ad89fde7fa038778c83431aa077b7424d78d87bc287",
    CP_PHASE + ".json": "5593dc72a3958eccf220915052d37d7d822c635b4afc8a8e55ff9b6b76188383",
    "ch39-nineteen-lattice-shells.py": "0e86125c3515d7faddb093857bd0dde465ef10fe619dd322b8da97fb3cce3b93",
}
MARGINS = (7, 6, 6)
STATES = sum(MARGINS)
DEPTH = 16


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def checked(name):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == INPUTS[name], f"SHA-256: {name}")
    return path


def shell_cycles():
    source = run_path(str(checked("ch39-nineteen-lattice-shells.py")))
    points = set(source["shell"](3 * 17**2))
    pending = points.copy()
    cycles = Counter()
    while pending:
        x, y, z = min(pending)
        cycle = {(x, y, z), (y, z, x), (z, x, y)}
        require(cycle <= pending, "disjoint coordinate cycles")
        pending.difference_update(cycle)
        cycles[len(cycle)] += 1
    require(len(points) == STATES and cycles == {1: 1, 3: 6}, "shell character counts")
    return dict(sorted(cycles.items()))


def compositions(total):
    for a in range(total + 1):
        for b in range(total - a + 1):
            yield a, b, total - a - b


def relative_counts(table):
    return tuple(
        sum(table[a][(a - k) % 3] for a in range(3)) for k in range(3)
    )


def pairing_lattice():
    tables = Counter()
    examples = {}
    for first in compositions(MARGINS[0]):
        for second in compositions(MARGINS[1]):
            third = tuple(m - a - b for m, a, b in zip(MARGINS, first, second, strict=True))
            if min(third) < 0:
                continue
            table = (first, second, third)
            counts = relative_counts(table)
            tables[counts] += 1
            examples.setdefault(counts, table)
    require(all(sum(counts) == STATES for counts in tables), "integer trace normalization")
    return tables, examples


def lattice_point(counts, root_three):
    n0, n1, n2 = counts
    return acb(arb(3 * n0 - STATES) / (2 * STATES),
               (n1 - n2) * root_three / (2 * STATES))


def measurements(c, root_three, edge, fifth_support, fifth_normals):
    # All three C3 outward unit normals have support 1/2.
    x, y = c.real, c.imag
    half = arb(1) / 2
    clearances = (half + x, half - (x + root_three * y) / 2,
                  half - (x - root_three * y) / 2)
    fourth = 1 - abs(x) - abs(y)
    fifth = tuple(fifth_support - (c * normal).real for normal in fifth_normals)
    values = {
        "Re_C": x, "Im_C": y, "abs_C": abs(c),
        "C3_left_clearance": clearances[0],
        "C3_upper_clearance": clearances[1],
        "C3_lower_clearance": clearances[2],
        "C4_min_facet_margin_times_sqrt2": fourth,
        **{f"C5_facet_{i}_clearance": v for i, v in enumerate(fifth)},
    }
    if edge is None:
        values.update({
            "weight_1": 2 * clearances[0] / 3,
            "weight_omega": 2 * clearances[2] / 3,
            "weight_omega_squared": 2 * clearances[1] / 3,
        })
    else:
        projection = half - clearances[edge]
        tangent = y if edge == 0 else (root_three * x + y) / 2
        distance = projection - half
        # Use the rationalized sine of the angle difference to this facet.
        endpoint = (projection**2 + tangent**2 - half**2).sqrt()
        sine_term = (projection**2 + tangent**2) * distance * (projection + half)
        sine_term /= endpoint * projection + abs(tangent) * half
        cosine_term = half * projection + endpoint * abs(tangent)
        values.update({
            "distance_to_C3": distance,
            "least_rigid_rotation_radians": acb(cosine_term, sine_term).arg(),
            "lower_bound_on_non_C3_unit_disk_mass": 2 * distance,
        })
    return values


def update_bounds(ranges, values):
    for key, value in values.items():
        require(value.is_finite(), f"finite enclosure for {key}")
        if key in ranges:
            lo, hi = ranges[key]
            ranges[key] = min(lo, value.lower()), max(hi, value.upper())
        else:
            ranges[key] = value.lower(), value.upper()


def complex_coherence(angles, source, phase, matrix, rho):
    left, light, model = source
    _, raw, _ = phase["kernel_enclosure"](angles, left, light, model, rho, matrix)
    require(raw is not None, "positive kernel diagonal")
    kpp, real, imag, kqq = raw
    return acb(real, imag) / (kpp * kqq).sqrt()


def rectangle_distance_lower(real_bounds, imag_bounds, point):
    gaps = []
    for (lo, hi), axis in ((real_bounds, point.real), (imag_bounds, point.imag)):
        gaps.append(max(arb(0), (lo - axis.upper()).lower(), (axis.lower() - hi).lower()))
    return sum(gap**2 for gap in gaps).sqrt().lower()


def lattice_distances(real_bounds, imag_bounds, witness, lattice, root_three, outward):
    results = []
    for counts in lattice:
        point = lattice_point(counts, root_three)
        distance = rectangle_distance_lower(real_bounds, imag_bounds, point)
        results.append((counts, distance, abs(witness - point)))
    require(all(distance > 0 for _, distance, _ in results), "equal-weight lattice disjoint")
    nearest = min(results, key=lambda row: row[2].upper())
    counts, _, witness_distance = nearest
    require(all(other == counts or witness_distance.upper() < distance.lower()
                for other, _, distance in results), "unique nearest witness lattice point")
    return {
        "points": len(results),
        "full_rectangle_distance_lower_bound": outward(
            min(distance.lower() for _, distance, _ in results)
        )[0],
        "nearest_witness_counts": counts,
        "nearest_witness_distance": outward(witness_distance),
    }


def scan(candidate, witness, prior_phase, height, parent, phase, matrix, tables, examples):
    ordinal, p, q = candidate
    angle_box = parent["ANGLE_BOX"]
    rational, interval = parent["rational"], parent["interval"]
    outward = parent["outward"]
    rho = rational(Fraction(1, 2500))
    root_three = arb(3).sqrt()
    fifth_support = (arb.pi() / 5).cos()
    fifth_normals = tuple(acb(0, -arb.pi() * (2 * k + 1) / 5).exp() for k in range(5))
    permutation = tuple(witness["permutation"])
    require(permutation == (2, 1, 0), "fixed PDG row order")
    _, _, left, light, model, _ = phase["source_data"](height, p, q, permutation)
    source = left, light, model
    axes = list(map(interval, angle_box))
    axes[3] = axes[3].cos()
    domain = tuple(tuple(map(Fraction, angle_box[i])) for i in (1, 2))
    edge = {1: 0, 9246927185: 2, 17407131733: None}[ordinal]
    k = prior_phase["all_compatible_K"]
    scale = parent["SCALE"]

    def prior_ball(bounds):
        return interval(tuple(Fraction(v, scale) for v in bounds))

    normalization = (prior_ball(k["K_pp"]) * prior_ball(k["K_qq"])).sqrt()
    prior_real = prior_ball(k["Re_K_pq"]) / normalization
    prior_imag = prior_ball(prior_phase["phase_range"])
    ranges = {}
    counts = Counter()
    terminal_depths = Counter()
    pending = [(domain, 0)]
    while pending:
        bounds, depth = pending.pop()
        counts["examined"] += 1
        angles, exception = phase["cover"](
            bounds, model, axes, parent["eliminated_angles"], interval
        )
        if exception is not None:
            counts[f"excluded_{exception}"] += 1
            terminal_depths[depth] += 1
            continue
        if depth == DEPTH:
            c = complex_coherence(angles, source, phase, matrix, rho)
            if not (c.real.overlaps(prior_real) and c.imag.overlaps(prior_imag)):
                counts["excluded_prior_phase"] += 1
            else:
                c = acb(c.real.intersection(prior_real), c.imag.intersection(prior_imag))
                update_bounds(ranges, measurements(c, root_three, edge, fifth_support, fifth_normals))
                counts["enclosed"] += 1
            terminal_depths[depth] += 1
            continue
        axis = depth % 2
        low, high = bounds[axis]
        mid = (low + high) / 2
        for segment in ((low, mid), (mid, high)):
            child = list(bounds)
            child[axis] = segment
            pending.append((tuple(child), depth + 1))

    require(counts["enclosed"] and sum(Fraction(n, 2**d)
            for d, n in terminal_depths.items()) == 1, "closed rectangle cover")
    require(ranges["Im_C"][1] < 0 and ranges["abs_C"][1] < 1, "lower half unit disk")
    require(all(ranges[f"C5_facet_{i}_clearance"][0] > 0 for i in range(5)),
            "whole compatible set strictly inside anchored C5")
    if edge is None:
        require(all(ranges[f"weight_{key}"][0] > 0 for key in ("1", "omega", "omega_squared")),
                "whole compatible set strictly inside C3")
        require(ranges["C4_min_facet_margin_times_sqrt2"][1] < 0,
                "whole compatible set outside anchored C4")
    else:
        require(ranges["distance_to_C3"][0] > 0
                and ranges["least_rigid_rotation_radians"][0] > 0,
                "positive distance and smallest angle to C3")
        require(ranges["C4_min_facet_margin_times_sqrt2"][0] > 0,
                "whole compatible set strictly inside anchored C4")

    t23, t13 = map(rational, witness["free_coordinates"])
    t12, cosine = parent["eliminated_angles"](t23, t13, model)
    angles = (t12, t23, t13, cosine.acos())
    require(all(rational(lo) < x < rational(hi) for x, (lo, hi) in zip(angles, angle_box)),
            "strict four-angle witness")
    c = complex_coherence(angles, source, phase, matrix, rho)
    witness_values = measurements(c, root_three, edge, fifth_support, fifth_normals)
    require(all(lo <= value.lower() and value.upper() <= hi
                for key, value in witness_values.items() for lo, hi in [ranges[key]]),
            "full cover contains published witness")

    rectangle = ranges["Re_C"], ranges["Im_C"]
    arbitrary = lattice_distances(*rectangle, c, tuple(compositions(STATES)), root_three, outward)
    fixed = lattice_distances(*rectangle, c, tables, root_three, outward)
    closest = fixed["nearest_witness_counts"]
    fixed["nearest_witness_table_count"] = tables[closest]
    fixed["nearest_witness_example_table"] = examples[closest]
    return {
        "ordinal": ordinal, "p": p, "q": q, "permutation": permutation,
        "box_counts": dict(counts), "terminal_depth_counts": dict(sorted(terminal_depths.items())),
        "all_compatible": {key: [outward(lo)[0], outward(hi)[1]]
                           for key, (lo, hi) in ranges.items()},
        "witness": {
            "theta23_theta13": witness["free_coordinates"],
            "measurements": {key: outward(value) for key, value in witness_values.items()},
        },
        "equal_19_unrestricted_margins": arbitrary,
        "equal_19_fixed_margins": fixed,
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    phase = run_path(str(checked(CP_PHASE + ".py")))
    phase_data = json.loads(checked(CP_PHASE + ".json").read_text())
    parent = run_path(str(phase["checked_file"](".py", phase["PARENT_CODE_SHA"])))
    enumeration = json.loads(phase["checked_file"](".json", phase["PARENT_DATA_SHA"]).read_text())
    clock, ckm = [parent["source"](*entry) for entry in parent["SOURCES"]]
    outer, inner = [clock["load_source"](*entry) for entry in clock["SOURCES"]]
    records = {row[2]: row[4] for row in inner["WITNESSES"]}
    survivors = {}
    for row in enumeration["ordinals"]:
        for witness in row["component_survivors"]:
            require(witness["status"] in ("inside", "outside"), "resolved prime enumeration")
            if witness["status"] == "inside":
                survivors[row["ordinal"], witness["p"], witness["q"]] = witness
    require(tuple(survivors) == phase["CANDIDATES"], "the three certified pairs")
    tables, examples = pairing_lattice()
    cycles = shell_cycles()
    results = []
    for candidate, prior_phase in zip(survivors, phase_data["results"], strict=True):
        n, p, q = candidate
        require(candidate == (prior_phase["ordinal"], prior_phase["p"], prior_phase["q"]),
                "matching full-box phase row")
        height, evidence = parent["height_for"](
            n, outer["hardy_sign"], records, inner["DYADIC_DENOMINATOR"]
        )
        require(evidence["height"] == prior_phase["zero"]["height"], "matching height certificate")
        result = scan(candidate, survivors[candidate], prior_phase, height,
                      parent, phase, ckm["matrix"], tables, examples)
        result["zero"] = evidence
        results.append(result)
    prep_table = ((3, 2, 2), (2, 2, 2), (2, 2, 2))
    require(tuple(map(sum, prep_table)) == MARGINS
            and tuple(map(sum, zip(*prep_table))) == MARGINS
            and relative_counts(prep_table) == MARGINS, "positive preparation table")
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "pinned_sha256": INPUTS,
        "precision_bits": ctx.prec, "bounds_denominator": parent["SCALE"],
        "angle_box_closed": parent["ANGLE_BOX"], "rho": "1/2500", "terminal_depth": DEPTH,
        "shell_coordinate_cycles": cycles, "shell_character_multiplicities": MARGINS,
        "equal_weight_fixed_margin_tables": tables.total(),
        "equal_weight_fixed_margin_lattice": [
            {"counts": counts, "tables": tables[counts]} for counts in sorted(tables)
        ],
        "positive_preparation_example_table": prep_table,
        "results": results,
    }, indent=2))


if __name__ == "__main__":
    main()

