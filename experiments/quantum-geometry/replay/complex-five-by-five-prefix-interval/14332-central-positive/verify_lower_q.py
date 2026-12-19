"""Certify the complete lower-q, high-f central cell under the accepted guards."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import chain, pairwise, product
from pathlib import Path
from runpy import run_path


Y = (F(67, 200), F(273, 800))
SMALL_SQUARE = (F(27, 5000), F(11, 2000))
Q = (F(2, 5), F(11, 25))
L = (F(0), F(47, 4000))
LOW_Y, TINY, MIDDLE, HIGH = F(27, 80), F(1, 2000), F(1, 500), F(3, 500)


def panel_groups():
    coarse_q = tuple(pairwise((Q[0], F(21, 50), Q[1])))
    tiny_lower_y = product(((Y[0], LOW_Y),), (SMALL_SQUARE,), coarse_q, ((L[0], TINY),))
    tiny_upper_y = product(
        pairwise((LOW_Y, F(271, 800), F(17, 50), Y[1])),
        (SMALL_SQUARE,),
        pairwise((Q[0], F(41, 100), F(21, 50), F(43, 100), Q[1])),
        pairwise((L[0], F(1, 8000), F(1, 4000), TINY)),
    )
    low_slack = product(
        pairwise((Y[0], LOW_Y, Y[1])), (SMALL_SQUARE,), coarse_q,
        pairwise((TINY, F(1, 1000), MIDDLE))
    )
    return {
        "tiny_slack": chain(tiny_lower_y, tiny_upper_y),
        "low_slack": low_slack,
        "middle_slack": ((Y, SMALL_SQUARE, Q, (MIDDLE, HIGH)),),
        "high_slack": ((Y, SMALL_SQUARE, Q, (HIGH, L[1])),),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")

    central = run_path(str(Path(__file__).with_name("verify.py")))
    core, connected, _ = central["load_sources"]()
    cell = (Y, SMALL_SQUARE, Q, L)
    margins = central["guard_margins"](core, connected, cell)
    assert margins["strict_trace_lower"] == F(1593, 40000)

    boxes = tuple(tuple((axis[0], axis[-1]) for axis in grid) for grid in central["KNOTS"])
    union = central["compose"](boxes)
    seam = central["intersection"](cell, union["high_f"])
    assert seam == (Y, SMALL_SQUARE, (Q[1], Q[1]), L) and Q[1] == union["high_f"][2][0]
    assert Q[1] < union["broad"][2][0]

    groups = {}
    panels = []
    for name, group in panel_groups().items():
        rows = []
        for panel in group:
            assert all(a <= lo < hi <= b for (a, b), (lo, hi) in zip(cell, panel, strict=True))
            result = central["cover"](core, connected, panel, minimum=1)
            rows.append(result)
            panels.append(panel)
        weakest = min(rows, key=lambda row: row["weakest"]["bracket_1e12"][0])
        groups[name] = {
            "panels": len(rows),
            "positive_leaves": sum(row["positive_leaves"] for row in rows),
            "outside_ordered_leaves": sum(row["outside_ordered_leaves"] for row in rows),
            "maximum_depth": max(row["max_depth"] for row in rows),
            "weakest_panel": weakest,
            "ordered_cover_sha256": sha256(central["encode"](rows).encode()).hexdigest(),
        }

    # The rational grid at every boundary and every open stratum verifies coverage.
    representatives = []
    for axis in range(len(cell)):
        edges = sorted({endpoint for panel in panels for endpoint in panel[axis]})
        assert (edges[0], edges[-1]) == cell[axis]
        representatives.append([*edges, *((lo + hi) / 2 for lo, hi in pairwise(edges))])
    strata = 0
    for point in product(*representatives):
        assert any(all(lo <= x <= hi for x, (lo, hi) in zip(point, panel, strict=True))
                   for panel in panels), point
        strata += 1

    floor = min(entry["weakest_panel"]["weakest"]["bracket_1e12"][0] for entry in groups.values())
    assert floor == 104411
    assert groups["high_slack"]["weakest_panel"]["weakest"]["bracket_1e12"] == [223362402, 223362403]
    print(central["encode"]({
        "trial": central["TRIAL"],
        "marked_square": central["MARK"],
        "floor_scale": central["SCALE"],
        "coordinate_order": ["y", "f", "q", "L"],
        "closed_cell": cell,
        "central_high_f_face": seam,
        "strict_trace_lower": margins["strict_trace_lower"],
        "covered_strata": strata,
        "minimum_down_1e12": floor,
        "groups": groups,
    }, indent=2))


if __name__ == "__main__":
    main()
