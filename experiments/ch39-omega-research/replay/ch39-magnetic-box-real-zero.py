"""Find a positive zeta zero in a frozen unit-charge I=+3 fine cell."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
GRID = 32768
HEIGHT_SCALE = 1 << 80
SLOPE_SCALE = 1 << 96
WINDOW_SCALE = 1 << 24
LIMIT = 8_000_000
CHORDS = (244, 724, 804)
FLOORS = (5196497859748491246312295324, 5898555020299856066413017401)
COVER_SHA = "538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be"
FROZEN_SHA = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
EXTENSION_SHA = "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b"
RING_SHA = "042d619bc24cc07727756518cf29100a706548261320c33f3bdaf49f6e0fc42e"


def checked_bytes(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    return data


def fine_cells(cover_path):
    final = json.loads(checked_bytes(cover_path, COVER_SHA).splitlines()[-1])
    cover = final["cover"]
    assert cover["fine_size"] == GRID
    assert all(index != 3 for _, _, index in cover["whole"])
    cells = set()
    for u, lo, hi, index in cover["fine_rows"]:
        if index == 3:
            assert 0 <= u < GRID and 0 <= lo < hi <= GRID
            for v in range(lo, hi):
                assert (u, v) not in cells
                cells.add((u, v))
    assert len(cells) == final["fine_counts"]["3"] == 272
    return cells


def check_slopes():
    path = ROOT / "ch39-integer-only-joint-box-clock.py"
    checked_bytes(path, RING_SHA)
    ring = run_path(str(path))
    mul, conjugate, power = (ring[k] for k in ("mul", "conjugate", "power"))
    primitive = ring["ZERO"], ring["ONE"]
    for _ in range(94):
        primitive = ring["positive_half_angle"](primitive)
    origin = conjugate(ring["source_phase"](CHORDS[0]))
    for chord, floor in zip(CHORDS[1:], FLOORS, strict=True):
        phase = mul(ring["source_phase"](chord), origin)
        assert phase[0].lo > 0 and phase[1].lo > 0
        assert 0 < floor < floor + 1 < SLOPE_SCALE // 4
        assert mul(phase, conjugate(power(primitive, floor)))[1].lo > 0
        assert mul(phase, conjugate(power(primitive, floor + 1)))[1].hi < 0


def height_codes(path, expected, count):
    raw = checked_bytes(path, expected)
    assert len(raw) == 12 * count
    codes = [int.from_bytes(raw[i:i + 12], "big") for i in range(0, len(raw), 12)]
    assert 0 < codes[0] and all(a < b for a, b in zip(codes, codes[1:]))
    return codes


def exclude_prefix(codes, cells):
    denominator = 2 * HEIGHT_SCALE * SLOPE_SCALE
    packed_cells = sha256()
    min_margin = (denominator, 0, 0)
    for index, q in enumerate(codes, 1):
        coords = []
        for chord, floor in zip(CHORDS[1:], FLOORS, strict=True):
            lo = (2*q - 1) * floor * GRID
            hi = (2*q + 1) * (floor + 1) * GRID
            cell, rem = divmod(lo, denominator)
            margin = min(rem, (cell + 1) * denominator - hi)
            assert margin > 0, (index, chord)
            min_margin = min(min_margin, (margin, index, chord))
            coords.append(cell % GRID)
        u, v = coords
        assert (u, v) not in cells, (index, u, v)
        packed_cells.update((GRID*u + v).to_bytes(4, "big"))
    margin, index, chord = min_margin
    return {
        "excluded": len(codes),
        "packed_cells_sha256": packed_cells.hexdigest(),
        "grid_margin_floor_times_1e12": margin * 10**12 // denominator,
        "grid_margin_index_and_chord": [index, chord],
    }


def inner_ticks(cell, floor):
    """Extreme dyadic ticks giving strict membership in one lifted cell."""
    scale = SLOPE_SCALE * WINDOW_SCALE
    lower = cell * scale // (GRID * floor) + 1
    upper = ((cell + 1) * scale - 1) // (GRID * (floor + 1))
    return lower, upper


def outer_ticks(cell, floor):
    """Outward dyadic enclosure of the entire closed cell preimage."""
    scale = SLOPE_SCALE * WINDOW_SCALE
    lower = cell * scale // (GRID * (floor + 1))
    upper = -(-((cell + 1) * scale) // (GRID * floor))
    return lower, upper


def crossing_windows(cells, start):
    """Enclose the lifts in increasing first coordinate, then second coordinate."""
    first_slope, second_slope = FLOORS
    denominator = WINDOW_SCALE * SLOPE_SCALE
    stop = LIMIT * WINDOW_SCALE
    first_turn = start * first_slope // denominator
    last_turn = stop * (first_slope + 1) // denominator
    rows = {}
    for u, v in sorted(cells):
        rows.setdefault(u, set()).add(v)
    for turn in range(first_turn, last_turn + 1):
        for u, row in rows.items():
            lift_u = GRID * turn + u
            lo, hi = outer_ticks(lift_u, first_slope)
            lo, hi = max(lo, start), min(hi, stop)
            if lo > hi:
                continue
            first_v = (lo * GRID * second_slope - 1) // denominator
            last_v = hi * GRID * (second_slope + 1) // denominator
            for lift_v in range(first_v, last_v + 1):
                if lift_v % GRID not in row:
                    continue
                v_lo, v_hi = outer_ticks(lift_v, second_slope)
                left, right = max(lo, v_lo), min(hi, v_hi)
                if left <= right:
                    yield left, right, lift_u, lift_v


def find_witness(cells, last_code):
    from flint import acb, arb, ctx

    ctx.prec = 160
    ctx.threads = 1

    def hardy_z(height):
        theta = acb(arb(1)/4, height/2).lgamma().imag - height * arb.pi().log()/2
        value = acb(arb(1)/2, height).zeta() * acb(0, theta).exp()
        assert value.imag.contains(0)
        return value.real

    def count_zeros(height):
        count = height.zeta_nzeros().unique_fmpz()
        if count is None:
            raise ArithmeticError(f"Unresolved zero count at {height}")
        return int(count)

    start = (2*last_code + 1) * 1024 // (2*HEIGHT_SCALE) + 1
    start_ticks = start * (WINDOW_SCALE // 1024)
    offset = arb(1) / (2 * WINDOW_SCALE)
    start_height = arb(start) / 1024
    assert [count_zeros(start_height + d) for d in (-offset, offset)] == [77152, 77152]
    empty_windows = []
    unresolved_windows = 0
    for outer_lo, outer_hi, u, v in crossing_windows(cells, start_ticks):
        before = count_zeros(arb(outer_lo - 1) / WINDOW_SCALE)
        after = count_zeros(arb(outer_hi + 1) / WINDOW_SCALE)
        if before == after:
            empty_windows.append([outer_lo, outer_hi, u, v, before])
            continue
        u_lo, u_hi = inner_ticks(u, FLOORS[0])
        v_lo, v_hi = inner_ticks(v, FLOORS[1])
        left = max(u_lo, v_lo, start_ticks)
        right = min(u_hi, v_hi, LIMIT * WINDOW_SCALE)
        if left >= right:
            unresolved_windows += 1
            continue
        heights = [arb(tick)/WINDOW_SCALE for tick in (left, right)]
        z = [hardy_z(h) for h in heights]
        if not (z[0] < 0 < z[1] or z[1] < 0 < z[0]):
            unresolved_windows += 1
            continue
        # Counts bracketing each endpoint also rule out a zero at that height.
        guards = [h + delta for h in heights for delta in (-offset, offset)]
        counts = [count_zeros(h) for h in guards]
        a_before, a_after, b_before, b_after = counts
        if a_before != a_after or b_before != b_after or b_before != a_after + 1:
            unresolved_windows += 1
            continue
        assert a_after >= 77152
        zero = acb.zeta_zero(b_before)
        assert zero.real == arb(1)/2 and heights[0] < zero.imag < heights[1]
        # Check the whole height interval against both unreduced grid cells.
        base = WINDOW_SCALE * SLOPE_SCALE
        margins = []
        for lift, floor in zip((u, v), FLOORS, strict=True):
            lo = left * GRID * floor - lift * base
            hi = (lift + 1) * base - right * GRID * (floor + 1)
            assert lo > 0 and hi > 0
            margins.append([lo * 10**6 // base, hi * 10**6 // base])
        return {
            "index": b_before,
            "height_window": [str(Fraction(tick, WINDOW_SCALE)) for tick in (left, right)],
            "height_ball": zero.imag.str(35),
            "fine_cell": [u % GRID, v % GRID],
            "grid_lifts": [u, v],
            "edge_distances_floor_in_millionths_of_cell": margins,
            "hardy_z": [value.str(20) for value in z],
            "guard_heights": [
                str(Fraction(2*tick + delta, 2*WINDOW_SCALE))
                for tick in (left, right) for delta in (-1, 1)
            ],
            "guard_counts": counts,
            "start_height": str(Fraction(start, 1024)),
            "outer_ticks": [outer_lo, outer_hi],
            "outer_guard_counts": [before, after],
            "earlier_empty_windows": len(empty_windows),
            "earlier_empty_windows_sha256": sha256(
                json.dumps(empty_windows, separators=(",", ":")).encode("ascii")
            ).hexdigest(),
            "earlier_unresolved_windows": unresolved_windows,
            "first_in_frozen_closed_union": (
                unresolved_windows == 0 and before == a_after and after == b_before
            ),
        }
    raise RuntimeError(f"No witness returned by the window rule below {LIMIT}")


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, help="Frozen magnetic cover JSONL")
    parser.add_argument("extension", type=Path, help="Frozen 5000-height u96be extension")
    parser.add_argument("--prefix-only", action="store_true", help="Use only integer arithmetic")
    args = parser.parse_args()
    cells = fine_cells(args.cover)
    check_slopes()
    frozen = height_codes(ROOT / "ch39-prime-two-zero-heights.u96be", FROZEN_SHA, 72152)
    extension = height_codes(args.extension, EXTENSION_SHA, 5000)
    assert frozen[-1] < extension[0]
    report = {
        "cover_sha256": COVER_SHA,
        "frozen_sha256": FROZEN_SHA,
        "extension_sha256": EXTENSION_SHA,
        "grid": GRID,
        "fine_cells": len(cells),
        "turn_slope_floors_over_2_to_96": FLOORS,
        "prefix": exclude_prefix(frozen + extension, cells),
    }
    if not args.prefix_only:
        report["witness"] = find_witness(cells, extension[-1])
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
