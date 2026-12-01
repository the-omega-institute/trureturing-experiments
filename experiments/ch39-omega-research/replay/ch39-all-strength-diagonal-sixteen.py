"""Certify the sixteen quarter-turn target cells in the public full-strength cover."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
INPUT_SHA = "f04acc22de5f6f92119bb6813fc51c5c50c880918d5765f41eb6b1f83117390b"
GEOMETRY_SHA = "8a9c916b45ea1fc392635638ca21e781aa0673b640d1684b295e41b3243e455f"
REFINER_SHA = "a3423d97cb5370c54429b642e59e28f76dbd9a319b74b3f3e49c18db97b2c1ab"
GRID, FINE, TICKS = 1024, 32768, 10**12
TARGETS = tuple((i, j, 4) for i, j in product(range(248, 264, 4), repeat=2))
REFERENCE = (0, 0, GRID)
FULL = (Fraction(0), Fraction(1))


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def read_input(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == INPUT_SHA, "input SHA-256"
    report = json.loads(raw.splitlines()[-1])
    assert report["schema"] == "ch39-all-strength-refined-joint-cells-v1"
    assert (report["angle_denominator"], report["rectangle_denominator"],
            report["parameter_denominator"]) == (GRID, FINE, TICKS)
    assert report["strength_parts"] == 2 and tuple(map(Fraction, report["strength"])) == FULL
    rows = report["remaining"]
    assert digest(rows) == report["remaining_sha256"] == GEOMETRY_SHA
    selected = {tuple(row["target"]): row for row in rows if tuple(row["target"]) in TARGETS}
    assert tuple(sorted(selected)) == TARGETS and len(rows) == 68
    reference_tiles = {(i, j, 64) for i, j in product(range(0, GRID, 64), repeat=2)}
    for (i, j, side), row in selected.items():
        ratio = FINE//GRID
        assert row["target_closed_rectangles"] == [[i*ratio, (i+side)*ratio,
                                                    j*ratio, (j+side)*ratio]]
        branches = row["reference_parameter_branches"]
        expected = {(tile, slab) for tile in reference_tiles
                    for slab in (("0", "1/2"), ("1/2", "1"))}
        assert len(branches) == len(expected)
        assert {(tuple(tile), tuple(slab)) for tile, _, slab in branches} == expected
        assert all(len(box) == 2 and all(type(a) is type(b) is int and a <= b for a, b in box)
                   for _, box, _ in branches)
    return selected, report["source_sha256"], Fraction(report["target_area_upper"])


def magnetic_check(upstream):
    implementation = upstream["source"]("newton-remainder-magnetic")
    public = upstream["source"]("free-torus-magnetic-cover")
    with ctx.workprec(128):
        kernel = implementation["Kernel"](implementation["prepare"]())
        cluster = tuple(map(Fraction, (248, 248, 16, 16)))
        rough = kernel.certificate(cluster)
        assert rough is None
        rough_variation = kernel.variation(Fraction(8), Fraction(8))
        assert rough_variation < arb(884)/1000
        emit({"kind": "magnetic_cluster", "box": [248, 248, 16, 16],
              "rough_variation_upper": "221/250", "coarse_certificate": None})

        for i, j, index, gap in ((250, 250, 3, 6), (262, 254, 2, 7)):
            counts = public["fixed_inertia"](kernel.matrix(i, j), arb(gap)/1000)
            assert counts == [518+index, 518-index]
            # Transfer the signed center subspaces to a small closed box.
            half_width = Fraction(1, 32)
            loss = kernel.variation(half_width, half_width) + arb(1)/10**9
            margin = implementation["round_gap"](arb(gap)/1000-loss)
            assert margin > 0
            emit({"kind": "magnetic_control", "center": [i, j], "half_width": str(half_width),
                  "inertia": counts, "index": index, "schur_gap_lower_e12": margin})


def bisect(box, axis):
    lo, hi = box[axis]
    cut = (lo+hi)//2
    assert lo < cut < hi
    for part in ([lo, cut], [cut, hi]):
        child = box.copy()
        child[axis] = part
        yield child


def param_cover(gauge, target, reference, box, strength, budget, trace):
    """Cover the inherited parameter rectangle by closed interval subdivisions."""
    image, proof = gauge.test(target, reference, box, strength)
    trace.append(dict(input_e12=box, output_e12=image, **proof))
    if image is None:
        assert proof["gap_e12"] > 0
        return []
    assert all(a <= c <= d <= b for (a, b), (c, d) in zip(box, image, strict=True))
    if budget == 0:
        return [image]
    # Scale comparable to the inherited window, 0.05 in w and 2.3 in L.
    w, length = image
    axis = int(length[1]-length[0] > 40*(w[1]-w[0]))
    if image[axis][1]-image[axis][0] < 2:
        return [image]
    return [item for child in bisect(image, axis) for item in
            param_cover(gauge, target, reference, child, strength, budget-1, trace)]


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path)
    parser.add_argument("--parameter-depth", type=int, default=10)
    args = parser.parse_args()
    assert 0 <= args.parameter_depth <= 16
    path = ROOT/"ch39-all-strength-refined-joint-cells.py"
    assert sha256(path.read_bytes()).hexdigest() == REFINER_SHA
    refiner = runpy.run_path(str(path))
    path = ROOT/refiner["SOURCE"]
    assert sha256(path.read_bytes()).hexdigest() == refiner["SOURCE_SHA"]
    upstream = runpy.run_path(str(path))
    rows, pins, parent_area = read_input(args.cover, refiner["digest"])
    magnetic_check(upstream)
    with redirect_stdout(sys.stderr):
        gauge, used_pins = refiner["local_gauge"](upstream, pins)
    remaining = []
    gaps = []
    counts = Counter()
    for target, row in rows.items():
        inherited = [(ref, box) for ref, box, _ in row["reference_parameter_branches"]]
        box = refiner["parameter_hull"](inherited)
        trace = []
        unresolved = param_cover(gauge, target, REFERENCE, box, FULL, args.parameter_depth, trace)
        emit({"kind": "gauge_cell", "target": target, "reference": REFERENCE,
              "strength": ["0", "1"], "trace": trace, "unresolved_e12": unresolved})
        counts["gauge_tests"] += len(trace)
        gaps.extend(step["gap_e12"] for step in trace if step["output_e12"] is None)
        if unresolved:
            remaining.append(target)
    cell_area = Fraction(2*4**2, GRID**2)
    area_before = len(TARGETS)*cell_area
    assert area_before == Fraction(1, 2048)
    area_after = len(remaining)*cell_area
    emit({"kind": "summary", "input_sha256": INPUT_SHA, "source_sha256": used_pins,
          "targets": len(TARGETS), "remaining_targets": remaining,
          "target_area_before": str(area_before), "target_area_upper": str(area_after),
          "global_target_area_upper": str(parent_area-area_before+area_after),
          "checks": counts, "minimum_gap_e12": min(gaps, default=None),
          "inverse_alpha_lower_e12": gauge.minimum_inverse})


if __name__ == "__main__":
    main()
