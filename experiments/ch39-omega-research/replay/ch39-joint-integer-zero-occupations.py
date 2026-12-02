#!/usr/bin/env python3
"""Certify a common integral occupation for the two indexed CKM windows."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parent
SCALE = 10**18
BASE = (0, 1, 2, 5, 6)
FACE_ROW = BASE.index(5)
FREE = (3, 4)
MAX_PART = ("1.02442", "-1.88952")
SHELL_TOTALS = (361, 6859)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def checked(name, digest):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"pinned input {name}")
    return path


def inner(coefficients, coordinates):
    return sum(a * b for a, b in zip(coefficients, coordinates, strict=True))


def load_inputs():
    old = run_path(str(checked("ch39-nineteen-state-zero-occupations.py",
                              "5ced0306f1a4a25eceb1a3d7ce5587498b2a0f174cbd50b12a8436032c617ec8")))
    near = run_path(str(checked("ch39-adjacent-zero-coherent-kernel.py",
                               "44be645637d4bc2eefe342654316554b64cfe74a15afd8bc4c1d005abbae0bd7")))
    cp = run_path(str(checked(near["CP_SOURCE"], near["CP_SHA"])))
    parent = run_path(str(cp["checked_file"](".py", cp["PARENT_CODE_SHA"])))
    matrix = parent["source"](*parent["SOURCES"][1])["matrix"]
    data = json.loads(checked(old["SOURCE"], old["SOURCE_DIGEST"]).read_text())
    rows = data["results"]
    require(data["rho"] == "1/2500" and data["bounds_denominator"] == SCALE
            and tuple(map(tuple, data["angle_box_closed"])) == old["ANGLES"]
            and [(row["ordinal"], row["p"], row["q"]) for row in rows] == old["CASES"],
            "fixed model and phase inputs")
    anchors = [old["data"](row) for row in rows]
    return old, cp, parent, matrix, rows, anchors


def target_evaluator(row, cp, parent, matrix):
    axis = [parent["interval"](v) for v in parent["ANGLE_BOX"]]
    axis[3] = axis[3].cos()
    first, last = next(z["height_dyadic_bounds"] for z in row["zeros"] if z["offset"] == 0)
    height = parent["interval"](tuple(m * Fraction(2)**e for m, e in (first, last)))
    _, _, left, light, model, _ = cp["source_data"](height, row["p"], row["q"], row["permutation"])

    def evaluate(bounds):
        angles, rejection = cp["cover"](bounds, model, axis, parent["eliminated_angles"],
                                        parent["interval"])
        if rejection:
            return None
        _, kernel, _ = cp["kernel_enclosure"](angles, left, light, model, arb(1) / 2500, matrix)
        require(kernel is not None, "finite positive kernel enclosure")
        kpp, real, imag, kqq = kernel
        normalization = (kpp * kqq).sqrt()
        return real / normalization, imag / normalization

    return evaluate


def bisect(bounds, axis):
    lower, upper = bounds[axis]
    middle = (lower + upper) / 2
    for part in ((lower, middle), (middle, upper)):
        yield bounds[:axis] + (part,) + bounds[axis + 1:]


def cover_face(domain, evaluate, face, threshold, *, cap):
    """Two closed covers: certify a cap, then retain cells above a necessary floor."""
    pending = [(domain, 0)]
    retained, counts = [], Counter()
    while pending:
        bounds, depth = pending.pop()
        point = evaluate(bounds)
        if point is None:
            counts["angle_excluded"] += 1
            continue
        projection = inner(face, point)
        if projection < threshold:
            counts["cap_proved" if cap else "face_excluded"] += 1
            continue
        if not cap and all(value.rad() < arb("0.00004") for value in point):
            retained.append(point)
            counts["retained"] += 1
            continue
        require(depth < 42, f"unresolved full-angle cover {bounds}, {projection}")
        counts["split"] += 1
        pending.extend((child, depth + 1) for child in bisect(bounds, depth % 2))
    require(sum(counts.values()) == 2 * counts["split"] + 1, "complete angle cover")
    return retained, dict(sorted(counts.items()))


def joint_cuts(vertices, evaluate, angle_box, outward):
    homogeneous = [point + (arb(1),) for point in vertices]
    inverse = arb_mat(list(zip(*(homogeneous[j] for j in BASE), strict=True))).inv()
    forms = [tuple(inverse[i, j] for j in range(5)) for i in range(5)]
    face = forms[FACE_ROW]
    free_face = [inner(face, homogeneous[j]) for j in FREE]
    require(all(coefficient > 0 for coefficient in free_face), "nonnegative simplex face variable")
    caps = tuple(map(arb, MAX_PART))
    domain = tuple(tuple(map(Fraction, angle_box[i])) for i in (1, 2))
    partitions = []
    for i in range(2):
        part = face[2*i:2*i+2]
        floor = -face[4] - caps[1-i]
        _, proof = cover_face(domain, evaluate[i], part, caps[i], cap=True)
        cells, census = cover_face(domain, evaluate[i], part, floor, cap=False)
        require(cells, "nonempty restricted cover")
        partitions.append((cells, {"cap": proof, "restricted": census}))

    # Raw coordinates and two near-tangent normals tighten the integer cuts.
    # The rational choices only guide the enclosure; their validity is replayed.
    raw_normals = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
                   (-106, 1000, 0, 0), (0, 0, -345, 1000))
    forms += [tuple(map(arb, normal)) + (arb(0),) for normal in raw_normals]
    cuts = []
    for i, form in enumerate(forms):
        limit_lo, limit_hi = outward(form[4])
        for anchor, (cells, _) in enumerate(partitions):
            projection = [outward(inner(form[2*anchor:2*anchor+2], cell)) for cell in cells]
            limit_lo += min(lo for lo, _ in projection)
            limit_hi += max(hi for _, hi in projection)
        coefficients = [outward(inner(form, vertex)) for vertex in homogeneous]
        if i < len(BASE):
            # The columns used to define the inverse give exact identity entries.
            for k, vertex in enumerate(BASE):
                coefficients[vertex] = [SCALE * int(i == k)] * 2
        if i == FACE_ROW:
            limit_hi = min(limit_hi, outward(face[4] + sum(caps))[1])
        cuts.append((coefficients, (limit_lo, limit_hi)))
    return cuts, [report for _, report in partitions]


def ceil_div(numerator, positive_denominator):
    return -(-numerator // positive_denominator)


def inequalities(cuts):
    """From each outward slab derive two exact integer upper inequalities."""
    for coefficients, (lower, upper) in cuts:
        yield tuple(lo for lo, _ in coefficients), upper
        yield tuple(-hi for _, hi in coefficients), -lower


def candidates(total, cuts, census):
    """Branch on nonnegative counts, with the last count fixed by their sum."""
    face, (_, face_upper) = cuts[FACE_ROW]
    require(all(lo >= 0 for lo, _ in face), "nonnegative face coefficients")
    bounds = [min(total, total * face_upper // lo) if lo > 0 else total
              for lo, _ in face]
    if any(hi < 0 for hi in bounds):
        return
    others = sorted(range(6), key=lambda j: (bounds[j], j))
    order = (*others, 6)
    all_rows = [(tuple(coeff[j] - coeff[6] for j in others), total * (limit - coeff[6]))
                for coeff, limit in inequalities(cuts)]
    # With m[6] = total - sum(m[j] for j < 6), enforce both bounds of m[6].
    all_rows += [((1,) * 6, total), ((-1,) * 6, bounds[6] - total)]
    limits = [bounds[j] for j in others]
    branch_rows = []
    for coeff, limit in all_rows:
        minima = [0] * 7
        for depth in range(5, -1, -1):
            minima[depth] = minima[depth + 1] + min(0, coeff[depth] * limits[depth])
        branch_rows.append((coeff, limit, minima))

    def branch(depth, remaining, prefix):
        census["nodes"] += 1
        if depth == 6:
            require(all(available >= 0 for available in remaining), "all integer cuts at leaf")
            m = [0] * 7
            for j, count in zip(order, (*prefix, total - sum(prefix)), strict=True):
                m[j] = count
            require(all(x >= 0 for x in m), "nonnegative simplex leaf")
            yield tuple(m)
            return
        lower, upper = 0, limits[depth]
        for (coeff, _, minima), available in zip(branch_rows, remaining, strict=True):
            spare = available - minima[depth + 1]
            a = coeff[depth]
            if a > 0:
                upper = min(upper, spare // a)
            elif a < 0:
                lower = max(lower, ceil_div(-spare, -a))
            elif spare < 0:
                return
            if lower > upper:
                return
        for count in range(lower, upper + 1):
            next_remaining = [available - coeff[depth] * count
                              for (coeff, _, _), available in zip(branch_rows, remaining, strict=True)]
            yield from branch(depth + 1, next_remaining, (*prefix, count))

    yield from branch(0, [rhs for _, rhs, _ in branch_rows], ())


def scan(total, cuts, anchors, old):
    census = Counter()
    hits = []
    for counts in candidates(total, cuts, census):
        census["candidates"] += 1
        readouts = []
        for i, (phases, _, source, light) in enumerate(anchors):
            c = inner(counts, phases) / total
            result, branches = old["invert"](c, source, light)
            require(sum(branches.values()) in (1, 2), "every root accounted for")
            census[f"anchor_{i + 1}_evaluated"] += 1
            if not result:
                break
            independent, _ = old["invert"](c, source, light, independent=True)
            require([r["branch"] for r in result] == [r["branch"] for r in independent],
                    "both projectors give the same root classification")
            for first, second in zip(result, independent, strict=True):
                old["check_readouts"](first, second)
                # Both reconstructions normalize by the largest squared mass.
                for first_row, second_row in zip(first["K"], second["K"], strict=True):
                    for a, b in zip(first_row, second_row, strict=True):
                        require(all(lo <= end and start <= hi
                                    for (lo, hi), (start, end) in zip(a, b, strict=True)),
                                "independent normalized kernel enclosure")
            readouts.append(result)
        if len(readouts) == len(anchors):
            hits.append({"m": counts, "readouts": readouts})
    return {"total": total, "all_compositions": comb(total + 6, 6),
            "branch_nodes": census["nodes"], "slab_survivors": census["candidates"],
            "evaluated_by_anchor": [census[f"anchor_{i+1}_evaluated"] for i in range(2)],
            "joint_hits": hits}


def summarize(scan_result, angle_box):
    """Keep every occupation and one witness ranked by directed relative margin."""
    def margin(readout):
        return min(min(lo - lower, upper - hi) / (upper - lower)
                   for (lo, hi), (lower, upper) in
                   zip(readout["angles"], angle_grid, strict=True))

    angle_grid = [tuple(Fraction(s) * SCALE for s in axis) for axis in angle_box]
    hits = scan_result["joint_hits"]
    ranked = max(hits, key=lambda hit: min(max(map(margin, results)) for results in hit["readouts"]),
                 default=None)
    return {**scan_result, "joint_hits": sorted(hit["m"] for hit in hits), "witness": ranked}


def main():
    ctx.prec, ctx.threads = 192, 1
    old, cp, parent, matrix, rows, anchors = load_inputs()
    vertices = [tuple(v for anchor in anchors for v in
                     (anchor[0][j].real, anchor[0][j].imag)) for j in range(7)]
    evaluate = [target_evaluator(row, cp, parent, matrix) for row in rows]
    cuts, covers = joint_cuts(vertices, evaluate, old["ANGLES"], old["outward"])
    shell_scans = [scan(total, cuts, anchors, old) for total in SHELL_TOTALS]
    totals = []
    for total in range(1, SHELL_TOTALS[-1] + 1):
        result = scan(total, cuts, anchors, old)
        totals.append(result)
        if result["joint_hits"]:
            break
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "phase_data_sha256": old["SOURCE_DIGEST"],
        "precision_bits": ctx.prec,
        "bounds_denominator": SCALE,
        "rho": "1/2500",
        "angle_box_closed": old["ANGLES"],
        "offsets": list(range(-3, 4)),
        "anchors": [[row["ordinal"], row["p"], row["q"]] for row in rows],
        "angle_covers": covers,
        "slabs": cuts,
        "consecutive_scan": {
            "checked_range": [1, totals[-1]["total"]],
            "excluded_range": [1, totals[-1]["total"] - bool(totals[-1]["joint_hits"])],
            "branch_nodes": sum(result["branch_nodes"] for result in totals),
            "slab_survivors": sum(result["slab_survivors"] for result in totals),
            "first_hit": summarize(totals[-1], old["ANGLES"]) if totals[-1]["joint_hits"] else None,
        },
        "shell_scans": [summarize(result, old["ANGLES"]) for result in shell_scans],
    }, indent=2))


if __name__ == "__main__":
    main()
