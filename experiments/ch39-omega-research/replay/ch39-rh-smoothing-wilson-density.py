"""Replay the zero-36 counterexample and enclose Wilson singular phase boxes."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from hashlib import sha256
from importlib import import_module
import json
import os
from pathlib import Path
import runpy
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
WITNESS_SHA = "18fe1a8b328ef0481ea4af4036ab25c06c501a1292fce9936bb1f6325b270685"
COVER_SHA = "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5"
MATRIX_SOURCE = "ch39-newton-remainder-magnetic"
MATRIX_SHA = "c2c79b17f2c0aa5e5075a9ce63814624d9288a1bdfb5af3a6e20e3b40482765c"
# The pinned cover checks the free gap > 1/10 and the maximum address row sum 18.
FREE_GAP = Fraction(1, 10)
PHASE_LIPSCHITZ = Fraction(2 * 355 * 18, 113)


def checked_bytes(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    return data


def witness(path):
    rows = [json.loads(line) for line in checked_bytes(path, WITNESS_SHA).splitlines()]
    assert len(rows) == 17
    assert [row["endpoint_counts"] for row in rows[:2]] == [[34, 35], [35, 36]]
    offset = next(row["gamma36_minus_g36_e18"] for row in rows
                  if row.get("kind") == "height_difference")
    assert offset == [-75044094826687631, -75044094826687630]
    endpoints = {}
    for label in ("prime36", "smooth36"):
        magnetic = [row for row in rows
                    if row.get("kind") == "magnetic" and row["height"] == label]
        assert [(row["winding"], row["power"]) for row in magnetic] == [
            (75, k) for k in range(1, 5)]
        assert all(row["status"] == "invertible" and row["wilson_ticks"] > 0
                   and row["negative"] + row["positive"] == 1036
                   and row["I"] == row["negative"] - 518 for row in magnetic)
        endpoints[label] = {
            "indices": [row["I"] for row in magnetic],
            "wilson_gap_lower_e12": [row["wilson_ticks"] for row in magnetic],
        }
    assert endpoints["prime36"]["indices"] == [3, 3, 0, 1]
    assert endpoints["smooth36"]["indices"] == [3, 0, 3, 0]
    return {"index": 36, "winding": 75, "powers": [1, 2, 3, 4],
            "gamma_minus_g_e18": offset, "endpoints": endpoints,
            "certificate_sha256": WITNESS_SHA}


@cache
def prepare_kernel():
    cover_path = ROOT / "ch39-free-torus-magnetic-cover.py"
    checked_bytes(ROOT / f"{MATRIX_SOURCE}.py", MATRIX_SHA)
    cover = runpy.run_path(str(cover_path))
    mag = cover["load_magnetic"]()
    edges, sites = mag["closed"]["paths"]()
    assert cover["digest"](sorted([*x, k, p, q] for (x, k), (p, q) in edges.items())) == (
        cover["EDGE_SHA"])
    roots = mag["powers"](mag["primitive13"](), 13)
    spin, hops = mag["spin_coefficients"]()
    green = mag["green_compression"](sites, roots, spin, hops)
    base = green.inv()
    offsets = {site: 4 * index for index, site in enumerate(sites)}
    links = [(offsets[x], offsets[mag["shift"](x, mag["STEPS"][k])], k, p, q)
             for (x, k), (p, q) in edges.items()]
    kernel = import_module(MATRIX_SOURCE)
    return kernel.Kernel((base, None, hops, links)), kernel.norm_upper, kernel.GRID


def cell_clear(cell, multiples, radius):
    """Exclude singularities in the closed cell enlarged by radius on each side."""
    depth, i, j = cell
    denominator = 2**(depth + 1)
    center = Fraction(2*i+1, denominator), Fraction(2*j+1, denominator)
    half_width = Fraction(1, denominator) + radius
    for multiple in multiples:
        phase_radius = abs(multiple) * half_width
        point = tuple((multiple * x) % 1 for x in center)
        dist_to_free = max(min(x, 1-x) for x in point) + phase_radius
        if PHASE_LIPSCHITZ * dist_to_free < FREE_GAP:
            continue
        kernel, norm_upper, grid = prepare_kernel()
        variation = kernel.variation(grid * phase_radius, grid * phase_radius)
        try:
            inverse = kernel.matrix(*(grid * x for x in point)).inv()
        except ZeroDivisionError:
            return False
        if not norm_upper(inverse) * variation < 1:
            return False
    return True


def cover_boxes(args):
    from flint import ctx

    ctx.prec, ctx.threads = args.precision, 1
    multiples = sorted(set(args.multiples) - {0})
    initial_depth, i, j = args.cell
    cells = [(initial_depth, i, j)]
    area = Fraction(0)
    attempted = 0
    if multiples:
        checked_bytes(ROOT / "ch39-free-torus-magnetic-cover.py", COVER_SHA)
        for depth in range(initial_depth, args.depth + 1):
            attempted += len(cells)
            cells = [cell for cell in cells
                     if not cell_clear(cell, multiples, args.radius)]
            area = Fraction(len(cells), 4**depth)
            if area <= args.epsilon or depth == args.depth:
                break
            cells = [(depth + 1, 2*i+a, 2*j+b)
                     for _, i, j in cells for a in (0, 1) for b in (0, 1)]
    else:
        cells = []
    return {"multiples": multiples, "radius": str(args.radius), "epsilon": str(args.epsilon),
            "initial_cell": args.cell, "precision_bits": args.precision, "tested_cells": attempted,
            "closed_cells": cells, "area_upper": str(area), "epsilon_met": area <= args.epsilon}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    counterexample = commands.add_parser("witness")
    counterexample.add_argument("certificate", type=Path)
    boxes = commands.add_parser("cover")
    boxes.add_argument("--multiples", type=int, nargs="+", required=True)
    boxes.add_argument("--depth", type=int, required=True)
    boxes.add_argument("--epsilon", type=Fraction, required=True)
    boxes.add_argument("--radius", type=Fraction, default=Fraction(0))
    boxes.add_argument("--precision", type=int, default=128)
    boxes.add_argument("--cell", type=int, nargs=3, metavar=("D", "I", "J"),
                       default=(0, 0, 0), help="Restrict the cover to one starting dyadic cell.")
    args = parser.parse_args()

    if args.command == "witness":
        result = witness(args.certificate)
    else:
        depth, i, j = args.cell
        if not (0 <= depth <= args.depth and 0 <= i < 2**depth and 0 <= j < 2**depth
                and args.precision >= 64
                and 0 < args.epsilon <= 1 and 0 <= args.radius <= Fraction(1, 2)):
            parser.error("invalid starting cell, depth, precision, epsilon or radius")
        result = cover_boxes(args)
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
