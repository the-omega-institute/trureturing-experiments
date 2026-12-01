"""Certify which actual zero indices survive the free-reference closed cover."""

from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path

for variable in (
    "BLIS_NUM_THREADS", "GOTO_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
SIZE = 512
FROZEN_COUNT = 72152
EXTENSION_COUNT = 5000
HEIGHT_SCALE = 1 << 80
SLOPE_SCALE = 1 << 96
CHORDS = (244, 724, 804)
REPRESENTATIVE_SHA = "22143c214dee0fb1e49f221b5e8f21e681b2615b54fda1663b7b6c68b1b2568f"
HEIGHTS_SHA = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"


def compact(data):
    return json.dumps(data, separators=(",", ":")).encode("ascii")


def read_cover(path):
    last = None
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if line.strip():
                last = line
    if last is None:
        raise ValueError(f"Missing cover output in {path}")
    cover = json.loads(last)["cover"]
    representatives = cover["representative_cells"]
    assert len(representatives) == 6138 and cover["size"] == SIZE
    assert sha256(compact(representatives)).hexdigest() == REPRESENTATIVE_SHA
    assert cover["representative_cells_sha256"] == REPRESENTATIVE_SHA
    first_half = {tuple(cell) for cell in representatives}
    assert len(first_half) == len(representatives)
    assert all(0 <= i < SIZE // 2 and 0 <= j < SIZE for i, j in first_half)
    reflected = {((-i - 1) % SIZE, (-j - 1) % SIZE) for i, j in first_half}
    assert all(SIZE // 2 <= i < SIZE for i, _ in reflected)
    cells = first_half | reflected
    assert len(cells) == cover["full_undecided"] == 12276
    return cells


def height_ball(code):
    return arb(2 * code, 1) / (2 * HEIGHT_SCALE)


def frozen_codes():
    raw = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert len(raw) == 12 * FROZEN_COUNT and sha256(raw).hexdigest() == HEIGHTS_SHA
    codes = [int.from_bytes(raw[i:i + 12], "big") for i in range(0, len(raw), 12)]
    assert 0 < codes[0] and all(a < b for a, b in zip(codes, codes[1:]))
    assert height_ball(codes[-1]) < 56000
    assert arb(56000).zeta_nzeros().unique_fmpz() == FROZEN_COUNT
    for index, code in ((1, codes[0]), (FROZEN_COUNT, codes[-1])):
        zero = acb.zeta_zero(index)
        assert zero.real == arb(1) / 2 and height_ball(code).contains(zero.imag)
    return codes


def extension_codes():
    first = FROZEN_COUNT + 1
    last = FROZEN_COUNT + EXTENSION_COUNT
    zeros = acb.zeta_zeros(first, EXTENSION_COUNT)
    assert len(zeros) == EXTENSION_COUNT and all(z.real == arb(1) / 2 for z in zeros)
    heights = [z.imag for z in zeros]
    assert 56000 < heights[0] and all(a < b for a, b in zip(heights, heights[1:]))
    cuts = heights[0].lower() - arb(1) / 1024, heights[-1].upper() + arb(1) / 1024
    counts = [int(cut.zeta_nzeros().unique_fmpz()) for cut in cuts]
    assert counts == [first - 1, last]
    codes = [int((h * HEIGHT_SCALE + arb(1) / 2).floor().unique_fmpz()) for h in heights]
    assert all(height_ball(code).contains(h) for code, h in zip(codes, heights, strict=True))
    return codes, counts


def arb_slopes():
    base, a, b = [(1 - arb(d) / 1734).acos() for d in CHORDS]
    full_turn = 2 * arb.pi()
    return ((a - base) / full_turn, (b - base) / full_turn)


def integer_slope_floors():
    # Locate each algebraic unit phase between adjacent 2^96-th roots of unity.
    ring = run_path(str(ROOT / "ch39-integer-only-joint-box-clock.py"))
    mul, conj, power = (ring[k] for k in ("mul", "conjugate", "power"))
    primitive = ring["ZERO"], ring["ONE"]
    for _ in range(94):
        primitive = ring["positive_half_angle"](primitive)

    source = ring["source_phase"]
    origin = conj(source(CHORDS[0]))
    floors = []
    for chord in CHORDS[1:]:
        clock = mul(source(chord), origin)
        assert clock[0].lo > 0 and clock[1].lo > 0
        lo, hi = 0, SLOPE_SCALE // 4
        while hi - lo > 1:
            mid = (lo + hi) // 2
            cross = mul(clock, conj(power(primitive, mid)))[1]
            if cross.lo > 0:
                lo = mid
            elif cross.hi < 0:
                hi = mid
            else:
                raise ArithmeticError(f"Unresolved unit-circle comparison at {chord}, {mid}")
        floors.append(lo)
    return floors


def arb_cell(angle, index, chord):
    cell = angle.floor().unique_fmpz()
    if cell is None or not cell < angle < cell + 1:
        raise ArithmeticError(f"Closed cell boundary unresolved at index {index}, chord {chord}")
    return int(cell)


def scan(first, codes, cells, slopes, slope_floors):
    denominator = 2 * HEIGHT_SCALE * SLOPE_SCALE
    candidates, excluded, blocks = [], [], []
    packed_cells = sha256()
    min_margin = (denominator, 0, 0)
    for position, code in enumerate(codes):
        index = first + position
        height = height_ball(code)
        coords = []
        for chord, slope, floor in zip(CHORDS[1:], slopes, slope_floors, strict=True):
            lift = arb_cell(height * slope * SIZE, index, chord)
            # Use both closed input endpoints before reducing the lift modulo SIZE.
            lo = (2 * code - 1) * floor * SIZE
            hi = (2 * code + 1) * (floor + 1) * SIZE
            integer_cell, remainder = divmod(lo, denominator)
            margin = min(remainder, (integer_cell + 1) * denominator - hi)
            assert margin > 0 and lift == integer_cell, (index, chord, lift, integer_cell)
            min_margin = min(min_margin, (margin, index, chord))
            coords.append(lift % SIZE)
        i, j = coords
        packed_cells.update((SIZE * i + j).to_bytes(3, "big"))
        survives = (i, j) in cells
        (candidates if survives else excluded).append(index)
        if position % 10000 == 0:
            blocks.append({"first": index, "last": min(index + 9999, first + len(codes) - 1),
                           "candidates": 0, "excluded": 0})
        blocks[-1]["candidates" if survives else "excluded"] += 1

    count = len(codes)
    margin, index, chord = min_margin
    return {
        "first": first, "last": first + count - 1, "total": count,
        "candidates": len(candidates), "excluded": len(excluded),
        "candidate_indices_sha256": sha256(compact(candidates)).hexdigest(),
        "excluded_indices_sha256": sha256(compact(excluded)).hexdigest(),
        "packed_cells_sha256": packed_cells.hexdigest(),
        "height_codes_sha256": sha256(b"".join(q.to_bytes(12, "big") for q in codes)).hexdigest(),
        "min_grid_boundary_distance_lower_in_1e_minus_12_cell": margin * 10**12 // denominator,
        "min_grid_boundary_distance_witness": [index, chord],
        "blocks": blocks,
    }, candidates


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, help="Stdout from the pinned --part cover --cells run")
    parser.add_argument("--extend", action="store_true", help="Certify the next 5000 heights with Arb")
    parser.add_argument("--indices", action="store_true", help="Include the candidate lists in the JSON")
    args = parser.parse_args()

    ctx.prec = 160
    ctx.threads = 1
    cells = read_cover(args.cover)
    slopes = arb_slopes()
    slope_floors = integer_slope_floors()
    report = {
        "size": SIZE,
        "representative_cells_sha256": REPRESENTATIVE_SHA,
        "full_cells": len(cells),
        "full_cells_sha256": sha256(compact(sorted(cells))).hexdigest(),
        "turn_slope_floors_over_2_to_96": slope_floors,
    }
    batches = [("frozen", 1, frozen_codes())]
    if args.extend:
        codes, counts = extension_codes()
        report["extension_endpoint_counts"] = counts
        batches.append(("extension", FROZEN_COUNT + 1, codes))
    for key, first, codes in batches:
        result, indices = scan(first, codes, cells, slopes, slope_floors)
        if args.indices:
            result["candidate_indices"] = indices
        report[key] = result
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
