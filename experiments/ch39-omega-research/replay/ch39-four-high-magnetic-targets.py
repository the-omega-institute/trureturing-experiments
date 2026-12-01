"""Certify four fixed zeta targets' magnetic cells and free-reference gauge exclusion."""

from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path

for variable in (
    "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
INDICES = (89706, 897428, 1117804, 1558711)
GRID = 32768
HEIGHT_SCALE = 1 << 24
COVER_SHA = "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be"
MAGNETIC_SHA = "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5"
GAUGE_SHA = "c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc"
FREE_SHA = "8a28264ba1ac774c36c95e29b42bedf97e4ac44206c243600fefb1cd2c0b54c5"


def checked_bytes(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    return data


def checked_module(filename, digest):
    path = ROOT / filename
    checked_bytes(path, digest)
    return run_path(str(path))


def hardy_z(height):
    phase = acb(arb(1)/4, height/2).lgamma().imag - height * arb.pi().log()/2
    value = acb(arb(1)/2, height).zeta() * acb(0, phase).exp()
    assert value.imag.contains(0)
    return value.real


def certify_height(index, theta):
    with ctx.workprec(192):
        zero = acb.zeta_zero(index)
        assert zero.real == arb(1)/2
        height = zero.imag
        tick = int((height*HEIGHT_SCALE).floor().unique_fmpz())
        left, right = (arb(k)/HEIGHT_SCALE for k in (tick, tick+1))
        assert 60000 < left < height < right < 2**20
        counts = [int(h.zeta_nzeros().unique_fmpz()) for h in (left, right)]
        assert counts == [index-1, index]
        signs = [hardy_z(h) for h in (left, right)]
        assert signs[0] < 0 < signs[1] or signs[1] < 0 < signs[0]

        slopes = [(theta(d)-theta(244))/(2*arb.pi()) for d in (724, 804)]
        lifted = [left.union(right)*slope for slope in slopes]
        turns = [int(value.floor().unique_fmpz()) for value in lifted]
        coords = [(value-turn)*GRID for value, turn in zip(lifted, turns, strict=True)]
        cell = [int(value.floor().unique_fmpz()) for value in coords]
        margin = min(
            min((value-edge).lower(), (edge+1-value).lower())
            for value, edge in zip(coords, cell, strict=True)
        )
        assert margin > 0
        return height, {
            "index": index,
            "height_ball": height.str(38, more=True),
            "guard_ticks_over_2_to_24": [tick, tick+1],
            "counts": counts,
            "hardy_z": [value.str(18, more=True) for value in signs],
            "turns": turns,
            "fine_cell": cell,
            "fine_cell_margin_floor_e6": int((margin*10**6).floor().unique_fmpz()),
        }


def magnetic_box_candidates(magnetic):
    for i, j, radius, index, gap in magnetic["BOXES"]:
        if index == 3:
            yield i, j, radius, index, gap
            yield (-i) % GRID, (-j) % GRID, radius, index, gap


def cover_box(magnetic, cover, record):
    u, v = record["fine_cell"]
    row, = (
        row for row in cover["fine_rows"]
        if row[0] == u and row[1] <= v < row[2] and row[3] == 3
    )
    box, = (
        box for box in magnetic_box_candidates(magnetic)
        if box[0]-box[2] <= u < box[0]+box[2]
        and box[1]-box[2] <= v < box[1]+box[2]
    )
    record["public_fine_row"] = row
    return box


def gauge_certificate(gauge, flow, target, reference, projection):
    # Reuse the all-reference inclusion test. Only a strictly separating
    # coordinate on every leaf yields an exclusion.
    try:
        result = gauge["exclude"](flow, target, reference, projection)
    except (ArithmeticError, AssertionError, ValueError) as error:
        return {"status": "unknown", "reason": f"{type(error).__name__}: {error}"}
    if result is None:
        return {"status": "unknown", "reason": "no strict separation in the enclosure budget"}
    return {"status": "excluded_for_every_reference", **result}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, help="Published magnetic cover replay JSONL")
    args = parser.parse_args()

    cover_report = json.loads(checked_bytes(args.cover, COVER_SHA).splitlines()[-1])
    cover = cover_report["cover"]
    assert cover["fine_size"] == GRID
    assert not any(index == 3 for _, _, index in cover["whole"])
    assert sum(hi-lo for _, lo, hi, index in cover["fine_rows"] if index == 3) == 272
    magnetic = checked_module("ch39-free-torus-magnetic-cover.py", MAGNETIC_SHA)
    gauge = checked_module("ch39-refined-340-gauge.py", GAUGE_SHA)
    free = checked_module("ch39-free-reference-chiral-gauge.py", FREE_SHA)
    ctx.threads = 1
    model = free["same"]["load_model"]()
    flow = gauge["GaugeFlow"](free)
    targets = []
    for index in INDICES:
        height, record = certify_height(index, model["theta"])
        box = cover_box(magnetic, cover, record)
        phases = model["phases"](height)
        levels = flow.charged["phase_spectra"](model, phases, radius_text="1e-12")
        assert len(levels) == 5 and all(len(row) == 9 for row in levels)
        assert all(value.rad() < arb("1e-10") for row in levels for value in row)
        targets.append((record, box, levels))

    tower, charges = free["tower"], free["CHARGES"]
    bands = tower["rank_bounds"](model)
    log32 = arb(32).log()
    reference = [[lo.union(hi).log()/2-log32 for lo, hi in bands[q]] for q in charges]
    projection = flow.reference_support(model, bands)
    for record, _, target in targets:
        result = gauge_certificate(gauge, flow, target, reference, projection)
        record["gauge"] = result
        record["max_target_log_mass_radius_upper"] = max(
            value.rad() for row in target for value in row
        ).str(18, more=True)
        print("gauge", record["index"], json.dumps(result, sort_keys=True), flush=True)

    with ctx.workprec(128):
        data = magnetic["prepare"](magnetic["load_magnetic"]())
        certificates = {
            box: magnetic["certify_box"](data, box)
            for box in sorted({box for _, box, _ in targets})
        }
    for record, box, _ in targets:
        record["magnetic"] = certificates[box]
    report = {
        "gauge_reference_support": gauge["ball_bounds"](projection),
        "cover_sha256": COVER_SHA,
        "cover_index_three_fine_cells": 272,
        "targets": [record for record, _, _ in targets],
    }
    print(json.dumps(report, sort_keys=True, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
