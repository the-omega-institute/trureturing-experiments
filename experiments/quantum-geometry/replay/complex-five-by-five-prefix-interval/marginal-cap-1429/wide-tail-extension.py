"""Exact fifth-square continuation and latitude extension. See wide-tail-extension.md."""

import json
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location

WIDE_TAIL_SHA256 = "1e82c1f8cd29b95b184dc0321588f78f1b6b2084e32c7cfe3754a97ecd97670c"
LATITUDE = Q(147, 500), Q(153, 500)
FIFTH_FLOOR = Q(57, 500)
CHARGED_K = Q(211, 200)


def load_wide_tail():
    path = Path(__file__).with_name("wide-tail.py")
    if sha256(path.read_bytes()).hexdigest() != WIDE_TAIL_SHA256:
        raise SystemExit("Unexpected #3698 wide-tail.py SHA-256")
    spec = spec_from_file_location("wide_tail", path)
    if spec is None or spec.loader is None:
        raise SystemExit("Cannot load the sibling wide-tail replay")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def compare_cell(wide, cell):
    lower, upper = wide.spectra(cell)
    slack, radicand = wide.score_bounds(cell[0], cell[1][0], *upper[:2], *lower[3:])
    if slack < 0:
        return "score", -slack
    caps = wide.mass_caps(lower)
    derivative, base, savings = wide.even_derivative(lower, upper, caps, wide.MIDDLE_RADII)
    costs, energy = wide.charged_tail(lower, CHARGED_K, strengthened=True)
    charged_savings = savings[0] * caps[0] + wide.pooled_cap(savings[1:], costs, caps[1:], energy)
    derivative = max(derivative, base - charged_savings)
    return wide.comparison(slack, radicand, derivative, wide.charged_upper(caps, costs, energy))


def cover_panel(wide, box):
    pending = [(box, 0)]
    counts = Counter()
    minima = {}
    max_depth = 0
    while pending:
        box, depth = pending.pop()
        cell = wide.restrict_order(box)
        if cell is None:
            counts["order"] += 1
            max_depth = max(max_depth, depth)
            continue
        label, gap = compare_cell(wide, cell)
        if label is not None:
            assert gap > 0
            counts[label] += 1
            if label not in minima or gap < minima[label]["gap"]:
                minima[label] = {"gap": gap, "box": box}
            max_depth = max(max_depth, depth)
            continue
        assert depth < 26, (box, gap)
        axis = max(range(len(box)), key=lambda j: (box[j][1] - box[j][0]) * wide.BISECTION_SCALES[j])
        lo, hi = box[axis]
        assert lo < hi
        mid = (lo + hi) / 2
        for half in ((mid, hi), (lo, mid)):
            pending.append((box[:axis] + (half,) + box[axis + 1:], depth + 1))
    return {"counts": dict(counts), "minima": minima, "max_depth": max_depth}


def cover_region(wide, y, fourth, fifth, cutoffs):
    cutoff = cutoffs[0]
    slack, _ = wide.score_bounds(y, wide.Z[0], Q(1), cutoff, fourth[0], fifth[0])
    assert slack < 0
    panels = []
    for lo, hi in zip(cutoffs[:-1], cutoffs[1:], strict=True):
        leading = lo, hi
        box = y, wide.Z, (lo, Q(1)), leading, fourth, fifth
        panels.append({"x2": leading, **cover_panel(wide, box)})
    return {"y": y, "x4": fourth, "x5": fifth, "low_x2": (0, cutoff),
            "score_gap": -slack, "panels": panels}


def mark_bounds(wide, trace, ceiling):
    scale, offset, radius = Q(1531, 2500), Q(49, 10000), Q(1, 100000)

    def level(y):
        return (wide.M - scale * y - 2) / 2 - offset

    yl, yh = LATITUDE
    lower, upper = level(yh) - radius, level(yl) + radius
    assert trace[1] < wide.M - scale * yh
    assert wide.FIFTH < lower and 1 + 4 * upper < wide.M - yh

    third_min = trace[0] - 2 - ceiling - FIFTH_FLOOR
    third_bound_at_lower_latitude = wide.M - yl + wide.Z[0] - 2 - ceiling - FIFTH_FLOOR
    assert ceiling < lower <= upper < third_min
    # At fixed y the guaranteed third-square gap uses the upper mark at that y.
    # The numerator decreases in y and the upper bound on the denominator uses yl.
    assert 0 < scale < 2
    tail_sum = trace[0] - 2 - level(yh) - radius
    assert ceiling < tail_sum / 2 < lower
    denominator = wide.roots(third_bound_at_lower_latitude)[1] + wide.roots(upper)[1]
    gaps = Q(19, 1000), Q(1, 5)
    assert (third_min - level(yh) - radius) / denominator > gaps[0]
    assert wide.roots(lower)[0] - wide.roots(ceiling)[1] > gaps[1]
    return {
        "outer_band": (lower, upper), "possible_indices": (3, 4),
        "base_x3_strict_lower": third_min,
        "central_x3_mark_tail_sum_lower": tail_sum,
        "central_mark_x4_lower": tail_sum / 2,
        "singular_value_gap_strict_lower": gaps,
        "squared_overlap_strict_upper": tuple((1 - gap**2 / 2)**2 for gap in gaps),
    }


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    wide = load_wide_tail()
    assert 0 < LATITUDE[0] < wide.Y[0] < wide.Y[1] < LATITUDE[1]
    seam, ceiling = wide.TAIL
    assert 0 < FIFTH_FLOOR < seam < ceiling < 1
    cutoff = wide.LOW_PANELS[0][0]
    cutoffs = cutoff, wide.LOW_PANELS[0][1], wide.LOW_JOIN, wide.HIGH_JOIN, Q(1)
    assert (Q(0), *cutoffs) == tuple(sorted(set((Q(0), *cutoffs))))

    trace = wide.M - LATITUDE[1] + wide.Z[0], wide.M - LATITUDE[0] + wide.Z[1]
    # These inequalities order every majorizing packet over the full trace range.
    assert ceiling < trace[0] - 2 - 2 * ceiling
    assert trace[1] - 2 * cutoff - 2 * FIFTH_FLOOR < cutoff
    cube_gap = min(wide.defect((1,) * j + (wide.FIFTH,) * (5 - j)) for j in range(6))
    cube_gap -= wide.budget(LATITUDE[0])
    assert cube_gap > 0
    for j in range(6):
        vertex = (1,) * j + (0,) * (5 - j)
        assert wide.defect(vertex) >= 2 * wide.elementary(vertex, 4) - 4 * wide.elementary(vertex, 5)

    lower_strip = cover_region(wide, LATITUDE, (FIFTH_FLOOR, ceiling), (FIFTH_FLOOR, seam), cutoffs)
    wide_extensions = [
        cover_region(wide, y, wide.TAIL, wide.TAIL, cutoffs)
        for y in ((LATITUDE[0], wide.Y[0]), (wide.Y[1], LATITUDE[1]))
    ]
    receipt = json.dumps({
        "base_wide_box": {"y": wide.Y, "x4_and_x5": wide.TAIL},
        "y": LATITUDE, "z": wide.Z, "trace": trace, "x2": (0, 1),
        "tail_seam": seam, "lower_strip": lower_strip, "wide_extensions": wide_extensions,
        "even_squared_radii": wide.MIDDLE_RADII, "charged_squared_radius": CHARGED_K**2 - 1,
        "fifth_cube_gap": cube_gap, "marks": mark_bounds(wide, trace, ceiling),
    }, default=str, sort_keys=True) + "\n"
    assert sha256(receipt.encode()).hexdigest() == "a6266cdef16050ab3483efeab722642bff946916bf61052ec2eb817a479102a7", "Unexpected exact receipt"
    print("Verified the closed central latitude and fifth-square extension.")


if __name__ == "__main__":
    main()
