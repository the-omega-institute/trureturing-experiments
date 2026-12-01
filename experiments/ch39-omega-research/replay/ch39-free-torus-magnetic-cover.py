"""Certify closed target-angle cells using the unit-charge Wilson kernel."""
from argparse import ArgumentParser
import ast
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
SIZE = 512
FINE = 32768
REFINE = FINE // SIZE
BASELINE_SHA = "afafdfcb65db297cc719aa85832cf3ec2d618edc03ab8d839f552f51126daf20"
EDGE_SHA = "ffbad628156065657951b7e462616f085d81dcefcbec026cda8a0360068f2039"
GAP_SCALE = 10**6
INVERSE_ERROR = Fraction(1, 10**9)
OLD_BOX_SOURCE = "ch39-joint-gauge-chiral-index-area.py"
SOURCES = {
    "ch39-closed-five-link-three-clock38.py": "a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1",
    "ch39-closed-five-link-three-patches.py": "f536462b52ae922d4081c44b227eade6eeeb2c360874742aac9b28bba686dc12",
    "ch39-fifth-root-index-torus.py": "78c5376530238712db750bb159a6d01de3422c4ad34ac2d91778df73b185f5e5",
    "ch39-full-index-three-local-patches.py": "aade421b02533957a698a45f151e6cdd815b9cd246293e5040d53b088e84eedf",
    OLD_BOX_SOURCE: "adc0a5af41837c3324734395e1f8616031bc50073bcdfc1cfa8a06bea339a237",
    "ch39-rh-driven-local-index-certificate.py": "524caca70a954c863af95b3c0fe6ca70a48469f346463f933fa7df7b0442ea80",
    "ch39-rh-driven-local-index-search.py": "d510f1a2fceb51e51ae926b448ef0a875a53ed4fae023e24e512c2ec60e71f02",
    "ch39-weyl-full-clock-endpoint.py": "81a691e593868ed9251c323fc79de37e2719a0102360a81c602867feb2c46956",
    "ch39-weyl-two-zero-clocks.py": "e345fb12f6341f689c4abe94277c760fefb3d2d1e855aaf1d1f4359524b52aaa",
}

# Center in fine-grid turns, half-width in fine cells, I, center gap in millionths.
# Candidates near the axes and the quarter-turn sectors only set the replay budget.
BOXES = (
    (608, 31456, 181, 0, 653494),
    (1440, 32160, 170, 0, 612025),
    (1024, 31744, 175, 0, 630964),
    (1024, 2048, 169, 0, 608858),
    (2048, 1024, 157, 0, 565576),
    (512, 31744, 193, 0, 697288),
    (2048, 512, 157, 0, 567966),
    (1888, 16288, 81, 0, 294801),
    (2464, 17568, 68, 0, 245241),
    (1024, 32256, 188, 0, 679476),
    (7520, 288, 54, 0, 196566),
    (1120, 15200, 61, 0, 220899),
    (7712, 15648, 52, 0, 188791),
    (416, 7456, 49, 0, 179229),
    (14240, 32352, 51, 0, 186712),
    (13984, 31776, 46, 0, 169010),
    (7168, 7680, 2, 2, 7408),
    (7168, 24064, 2, 2, 7896),
    (8800, 24224, 4, 3, 15767),
    (7680, 7168, 3, 3, 11468),
    (9056, 24864, 3, 3, 13000),
)


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def digest(value):
    return sha256(encode(value).encode("ascii")).hexdigest()


def full_cover(representatives):
    return set(representatives) | {(SIZE-1-i, SIZE-1-j) for i, j in representatives}


def read_baseline(path):
    report = json.loads(path.read_text(encoding="utf-8").splitlines()[-1])
    reps = [tuple(cell) for cell in report["remaining_representatives"]]
    assert reps == sorted(set(reps))
    assert all(0 <= i < SIZE//2 and 0 <= j < SIZE for i, j in reps)
    cells = full_cover(reps)
    assert len(cells) == report["remaining_full_cells"] == 12076
    assert digest(sorted(cells)) == report["remaining_full_sha256"] == BASELINE_SHA
    return cells


def checked_source(path):
    assert path.parent == ROOT and path.name in SOURCES, path
    data = path.read_bytes()
    assert sha256(data).hexdigest() == SOURCES[path.name], path
    return data


def load_magnetic():
    run_path = runpy.run_path

    def checked_run_path(path, *args, **kwargs):
        checked_source(Path(path))
        return run_path(path, *args, **kwargs)

    with patch.object(runpy, "run_path", checked_run_path):
        return checked_run_path(str(ROOT / "ch39-fifth-root-index-torus.py"))


def old_zero_cover():
    module = ast.parse(checked_source(ROOT / OLD_BOX_SOURCE))
    boxes = next(ast.literal_eval(node.value) for node in module.body
                 if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                 and node.targets[0].id == "BOXES")
    origins = [(i, j, w) for w, coords in boxes.items() for i, j in coords]
    assert len(origins) == 90
    # Subdividing the published parent boxes does not change their closed union.
    origins.append((-6, -6, 12))
    old = {((2*i+a) % SIZE, (2*j+b) % SIZE)
           for i, j, w in origins for a, b in product(range(2*w), repeat=2)}
    return full_cover(old)


def fixed_inertia(matrix, gap):
    # Only the proposal for the two fixed subspaces uses NumPy.
    values, vectors = np.linalg.eigh(np.array(matrix.tolist(), dtype=complex))
    counts = []
    for sign in (-1, 1):
        columns = acb_mat(vectors[:, sign*values > 0].tolist())
        adjoint = columns.conjugate().transpose()
        shifted = matrix*sign
        for k in range(shifted.nrows()):
            shifted[k, k] -= gap
        gram = adjoint * (shifted * columns)
        for i in range(gram.nrows()):
            row = sum(abs(gram[i, j]) for j in range(gram.ncols()) if i != j)
            assert gram[i, i].real > row, ("signed compression", sign, i)
        counts.append(columns.ncols())
    assert sum(counts) == matrix.nrows()
    return counts


def prepare(mag):
    addresses, sites = mag["closed"]["paths"]()
    assert len(sites) == 259 and len(addresses) == 425
    assert digest(sorted([*x, k, p, q] for (x, k), (p, q) in addresses.items())) == EDGE_SHA
    roots = mag["powers"](mag["primitive13"](), 13)
    for k in product(range(13), repeat=4):
        z = [roots[j % 13] for j in (*k, -sum(k))]
        scalar = arb(61)/40 - sum(t.real for t in z)
        s = [t.imag for t in z]
        assert scalar**2 + sum(t*t for t in s) - sum(s)**2/5 > arb(1)/100
    g5, hops = mag["spin_coefficients"]()
    green = mag["green_compression"](sites, roots, g5, hops)
    base, error = mag["inverse_certificate"](green)
    del green
    assert error < arb(INVERSE_ERROR.numerator)/INVERSE_ERROR.denominator
    assert fixed_inertia(base, arb(1)/10) == [518, 518]

    offset = {site: 4*i for i, site in enumerate(sites)}
    links = [(offset[x], offset[mag["shift"](x, mag["STEPS"][k])], k, p, q)
             for (x, k), (p, q) in addresses.items()]
    degree = Counter()
    for x, y, _, p, q in links:
        degree[x] += abs(p)+abs(q)
        degree[y] += abs(p)+abs(q)
    assert max(degree.values()) == 18
    return base, hops, links, max(degree.values())


def certify_box(data, box):
    base, hops, links, degree = data
    i, j, radius, index, gap_ticks = box
    center = base*1
    cached = {}
    unit = 2*arb.pi()/FINE
    for x, y, k, p, q in links:
        key = (k, p, q)
        if key not in cached:
            cached[key] = hops[k]*(acb(0, unit*(p*i+q*j)).exp()-1)
        block = cached[key]
        for a, b in product(range(4), repeat=2):
            entry = block[a, b]
            center[x+a, y+b] += entry
            center[y+b, x+a] += entry.conjugate()

    counts = fixed_inertia(center, arb(gap_ticks)/GAP_SCALE)
    assert counts == [518+index, 518-index], (box, counts)
    variation = Fraction(2*355*radius*degree, 113*FINE)
    schur = Fraction(gap_ticks, GAP_SCALE) - variation - INVERSE_ERROR
    assert schur > 0
    # Woodbury, using the independently checked free gap and ||K|| <= 20.
    wilson = 1/(10+100*(20+400/schur))
    return {"center": [i, j], "radius": radius, "I": index, "inertia": counts,
            "center_gap": str(Fraction(gap_ticks, GAP_SCALE)),
            "variation_upper": str(variation), "schur_gap_lower": str(schur),
            "wilson_gap_lower": str(wilson)}


def add_box(paint, allowed, i, j, radius, index):
    """Clip the closed fine-grid square to eligible coarse cells, including seams."""
    for u in range((i-radius)//REFINE, (i+radius-1)//REFINE+1):
        for v in range((j-radius)//REFINE, (j+radius-1)//REFINE+1):
            cell = (u % SIZE, v % SIZE)
            if cell not in allowed:
                continue
            r0 = max(i-radius-u*REFINE, 0)
            r1 = min(i+radius-u*REFINE, REFINE)
            c0 = max(j-radius-v*REFINE, 0)
            c1 = min(j+radius-v*REFINE, REFINE)
            mask = ((1 << (c1-c0))-1) << c0
            rows = paint.setdefault(cell, {}).setdefault(index, [0]*REFINE)
            for r in range(r0, r1):
                rows[r] |= mask


def area_partition(paint):
    """Canonical form using whole cells and disjoint runs of remaining fine cells."""
    whole, fine_rows = [], []
    partial, complete = Counter(), Counter()
    all_bits = (1 << REFINE)-1
    for (i, j), layers in sorted(paint.items()):
        occupied = [0]*REFINE
        for index, rows in sorted(layers.items()):
            assert all(a & b == 0 for a, b in zip(occupied, rows))
            occupied = [a | b for a, b in zip(occupied, rows)]
            if all(row == all_bits for row in rows):
                whole.append([i, j, index])
                complete[index] += 1
                continue
            for r, mask in enumerate(rows):
                partial[index] += mask.bit_count()
                c = 0
                while c < REFINE:
                    if not mask & (1 << c):
                        c += 1
                        continue
                    start = c
                    while c < REFINE and mask & (1 << c):
                        c += 1
                    fine_rows.append([i*REFINE+r, j*REFINE+start, j*REFINE+c, index])
    cover = {"size": SIZE, "fine_size": FINE, "whole": whole,
             "fine_rows": sorted(fine_rows)}
    return cover, complete, partial


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="continuous target gauge refinement JSONL")
    args = parser.parse_args()
    baseline = read_baseline(args.baseline)
    old = old_zero_cover()
    assert baseline.isdisjoint(old) and len(old) == 14400
    # Exclude even boundary contact with the earlier magnetic boxes.
    blocked = {((i+a) % SIZE, (j+b) % SIZE)
               for i, j in old for a, b in product((-1, 0, 1), repeat=2)}
    allowed = baseline - blocked
    ctx.prec = 128
    ctx.threads = 1
    data = prepare(load_magnetic())
    paint = {}
    for box in BOXES:
        record = certify_box(data, box)
        print(encode(record), flush=True)
        i, j, radius, index, _ = box
        add_box(paint, allowed, i, j, radius, index)
        add_box(paint, allowed, (-i) % FINE, (-j) % FINE, radius, index)

    cover, complete, partial = area_partition(paint)
    excluded = sum(n*REFINE**2 for k, n in complete.items() if k != 3)
    excluded += sum(n for k, n in partial.items() if k != 3)
    plus_three = complete[3]*REFINE**2 + partial[3]
    assert excluded > 0 and plus_three > 0
    print(encode({
        "baseline_sha256": BASELINE_SHA, "old_closed_cells": len(old),
        "old_cells_sha256": digest(sorted(old)), "eligible_cells": len(allowed),
        "edges_sha256": EDGE_SHA,
        "sources_sha256": digest(sorted(SOURCES.items())),
        "union_sha256": digest(cover), "cover": cover,
        "whole_counts": complete, "fine_counts": partial,
        "excluded_area": str(Fraction(excluded, FINE**2)),
        "index_3_area_lower": str(Fraction(plus_three, FINE**2)),
        "joint_area_upper": str(Fraction(len(baseline), SIZE**2)-Fraction(excluded, FINE**2)),
    }), flush=True)


if __name__ == "__main__":
    main()
