"""Replay closed-window gauge exclusion on the six magnetic index +3 boxes."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
DENOMINATOR = 32768
BOXES = ((7680, 7168, 6), (8800, 24224, 8), (9056, 24864, 6))
MAGNETIC_COMMIT = "549d9b148f532584de6b129b8e38fb6e28789451"
GAUGE_COMMIT = "9b2e249712b03962eb6da66b3020e17698687a79"
MAGNETIC_SHA = "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be"
SOURCES = {
    "ch39-continuous-target-gauge-refinement.py":
        "3a924c879c99d162b7b0d6ae10b3e39738ece5d255fbbe7e6f3ac678bb1ea230",
    "ch39-refined-340-gauge.py":
        "c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc",
    "ch39-real34-free-reference-gauge.py":
        "236e222533a997a954ec4ffdabf1ed065eba45a43b8a650e0c6395e88d6d8e84",
}
TICKS = 10**12


def digest(data):
    return sha256(json.dumps(data, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def square_cells(tile):
    i, j, width = tile
    return set(product(range(i, i+width), range(j, j+width)))


def rectangle(tile):
    i, j, width = tile
    return [[i, i+width], [j, j+width]]


def reflect_rectangle(tile):
    i, j, width = tile
    return [[-i-width, -i], [-j-width, -j]]


def read_magnetic(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == MAGNETIC_SHA
    *records, report = map(json.loads, data.splitlines())
    cover = report["cover"]
    assert cover["fine_size"] == DENOMINATOR
    assert digest(cover) == report["union_sha256"] == (
        "7692f94b45da4c035a0a312442fab960911ef70a6e9700e51c8a5bf8a3859674")
    assert not any(index == 3 for _, _, index in cover["whole"])
    certified = {(i, j) for i, start, stop, index in cover["fine_rows"]
                 if index == 3 for j in range(start, stop)}
    assert len(certified) == report["fine_counts"]["3"] == 272
    records = {(r["center"][0], r["center"][1], 2*r["radius"]): r
               for r in records if r["I"] == 3}
    assert records.keys() == set(BOXES)
    representatives = [(i-width//2, j-width//2, width) for i, j, width in BOXES]
    cells = set()
    gaps = {}
    for tile, center in zip(representatives, BOXES, strict=True):
        record = records[center]
        direct = square_cells(tile)
        reflected = {((-i-1) % DENOMINATOR, (-j-1) % DENOMINATOR) for i, j in direct}
        assert len(direct | reflected) == 2*tile[2]**2
        assert not cells.intersection(direct | reflected)
        cells.update(direct | reflected)
        assert record["inertia"] == [521, 515]
        assert Fraction(record["schur_gap_lower"]) > 0
        assert Fraction(record["wilson_gap_lower"]) > 0
        gaps[tile] = record["wilson_gap_lower"]
    assert cells == certified
    assert Fraction(report["index_3_area_lower"]) == Fraction(len(cells), DENOMINATOR**2)
    return representatives, gaps


def ticks(ball):
    scaled = ball*TICKS
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def collect(representatives, magnetic_gaps, refined, local, tower, model, global_bands,
            flow, reference, support):
    tile_tables = local["tile_tables"]
    empty_references = [[] for _ in global_bands]
    records, excluded, pending = [], [], []
    for tile in representatives:
        queue = [tile]
        while queue:
            part = queue.pop()
            tables = tile_tables(tower, model, global_bands, empty_references, *part)
            target = [row[:9] for row in tables]
            proof = refined["exclude"](flow, target, reference, support)
            i, j, width = part
            record = {"target": rectangle(part), "reflected_target": reflect_rectangle(part),
                      "wilson_gap_lower": magnetic_gaps[tile], "proof": proof}
            records.append(record)
            if proof is not None:
                excluded.extend(square_cells(part))
            elif width > 1:
                # Odd widths can go directly to unit squares.
                step = width//2 if width % 2 == 0 else 1
                queue.extend((a, b, step) for a, b in product(
                    range(i, i+width, step), range(j, j+width, step)))
            else:
                pending.append((i, j))

    def signed(cells):
        return sorted([*cells, *((-i-1, -j-1) for i, j in cells)])

    excluded, pending = signed(excluded), signed(pending)
    assert len(excluded)+len(pending) == len(set(excluded+pending)) == 272
    return records, excluded, pending


def replay(magnetic_path):
    representatives, magnetic_gaps = read_magnetic(magnetic_path)
    for name, fingerprint in SOURCES.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == fingerprint
    ctx.prec, ctx.threads = 160, 1
    local = runpy.run_path(str(ROOT/"ch39-continuous-target-gauge-refinement.py"))
    loaded = {}
    with local["fixed_sources"](loaded):
        free = runpy.run_path(str(ROOT/"ch39-free-reference-chiral-gauge.py"))
        refined = runpy.run_path(str(ROOT/"ch39-refined-340-gauge.py"))
        assert len(loaded) == 37 and digest(sorted(loaded.items())) == (
            "f3991a496c4bcbaa521011590affb1ee8008a892ccc4c03addcb7f924ca84076")
        control = runpy.run_path(str(ROOT/"ch39-real34-free-reference-gauge.py"))
        height, word = control["indexed_height"]()
        model = free["same"]["load_model"]()
        tower = free["tower"]
        flow = refined["GaugeFlow"](free)
        assert all(v >= 0 for row in flow.b for v in row)
        assert all(v >= 0 for matrix in flow.m for row in matrix for v in row)
        assert all(flow.m0[i][j] >= 0 for i, j in product(range(3), repeat=2) if i != j)
        global_bands = tower["rank_bounds"](model)
        assert tuple(global_bands) == tuple(free["CHARGES"])
        log32 = arb(32).log()
        reference = [[lo.union(hi).log()/2-log32 for lo, hi in row]
                     for row in global_bands.values()]
        support = flow.reference_support(model, global_bands)

        with ctx.workprec(384):
            phases = model["phases"](height)
            control_angles = [ticks(phases[k].arg()) for k in (724, 804)]
        exact = flow.charged["phase_spectra"](model, phases, radius_text="1e-12")
        assert all(level.rad() < arb("1e-10") for row in exact for level in row)
        negative_control = refined["exclude"](flow, exact, reference, support)
        assert negative_control is not None

        with patch.dict(local["tile_tables"].__globals__, {"SIZE": DENOMINATOR}):
            records, excluded, pending = collect(
                representatives, magnetic_gaps, refined, local, tower, model, global_bands,
                flow, reference, support)

    assert len(loaded) == 38 and digest(sorted(loaded.items())) == (
        "c8f9a73aba44e8618f1b28afeaf837718525a963642fc72c75bf6a3ad3be221f")

    return {
        "magnetic_commit": MAGNETIC_COMMIT,
        "magnetic_stdout_sha256": MAGNETIC_SHA,
        "gauge_commit": GAUGE_COMMIT,
        "sources": SOURCES,
        "loaded_source_count": len(loaded),
        "loaded_source_sha256": digest(sorted(loaded.items())),
        "negative_control": {"actual_zero": 34, "height_word": word,
                             "phase_radian_ticks": control_angles, **negative_control},
        "denominator": DENOMINATOR,
        "parameter_ticks_per_unit": TICKS,
        "reference_rank_bands": [[ticks(v) for v in row] for row in reference],
        "reference_score_bands": [ticks(v) for v in support],
        "rectangles": records,
        "excluded_cells": len(excluded),
        "excluded_cells_sha256": digest(excluded),
        "excluded_area": str(Fraction(len(excluded), DENOMINATOR**2)),
        "undecided_cells": pending,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_stdout", type=Path, help="stdout from the 549d9b14 replay")
    args = parser.parse_args()
    print(json.dumps(replay(args.magnetic_stdout), separators=(",", ":"), sort_keys=True),
          flush=True)


if __name__ == "__main__":
    main()
