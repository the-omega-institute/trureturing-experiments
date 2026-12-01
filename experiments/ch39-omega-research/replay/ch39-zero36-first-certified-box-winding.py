"""First positive winding of zero #36 into the 24 fixed magnetic boxes."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import ceil, floor, isqrt
from pathlib import Path

from flint import acb, arb, ctx


CERTIFICATE_SHA256 = "9514e065edbcde912623fd3e11a66c4a4af3160304b45d343dad2bb608f46a03"
SEARCH_LIMIT = 2**22
SCREEN_SCALE = 2**64
GUARD_SCALE = 2**112
REPORT_SCALE = 10**24
GAUGE_RECTS = {
    36: ((130586, 130589), (133998, 134001), 262144),
    35: ((22133, 22136), (21566, 21569), 65536),
}


def rational_ball(value):
    return arb(value.numerator) / value.denominator


def outward(interval):
    scaled = interval * REPORT_SCALE
    lower = int(scaled.lower().floor().unique_fmpz())
    upper = int(scaled.upper().ceil().unique_fmpz())
    assert lower < scaled < upper
    return [lower, upper]


def read_boxes(path):
    raw = path.read_bytes()
    digest = sha256(raw).hexdigest()
    if digest != CERTIFICATE_SHA256:
        raise ValueError(f"Fixed magnetic certificate SHA-256 mismatch: {digest}")
    boxes = []
    for line, raw_line in enumerate(raw.splitlines(), 1):
        record = json.loads(raw_line)
        if "boxes" not in record:
            continue
        contracts = record["contracts"]
        assert [(c["power"], c["index"]) for c in contracts] == [(1, 3), (2, 3), (3, 0)]
        gaps = tuple(Fraction(c["wilson_gap_lower"]) for c in contracts)
        assert all(gap > 0 for gap in gaps)
        for side, endpoints in enumerate(record["boxes"], 1):
            x0, x1, y0, y1 = map(Fraction, endpoints)
            assert 0 < x0 < x1 < 1 and 0 < y0 < y1 < 1
            boxes.append(((x0, x1, y0, y1), gaps, line, side))
    assert len(boxes) == 24
    assert sum((b-a)*(d-c) for (a, b, c, d), *_ in boxes) == Fraction(35, 536870912)
    for ((a, b, c, d), *_), ((e, f, g, h), *_) in combinations(boxes, 2):
        assert b < e or f < a or d < g or h < c
    return boxes


def counted_phase(index, slopes):
    zero = acb.zeta_zero(index)
    assert zero.real == arb(1) / 2
    tick = int((zero.imag * GUARD_SCALE).floor().unique_fmpz())
    left, right = (arb(k) / GUARD_SCALE for k in (tick, tick + 1))
    assert left < zero.imag < right
    counts = [int(cut.zeta_nzeros().unique_fmpz()) for cut in (left, right)]
    assert counts == [index - 1, index]
    height = arb(2 * tick + 1, 1) / (2 * GUARD_SCALE)
    lifts = [height * slope for slope in slopes]
    periods = [int(lift.floor().unique_fmpz()) for lift in lifts]
    turns = [lift - period for lift, period in zip(lifts, periods, strict=True)]
    x, y, scale = GAUGE_RECTS[index]
    for turn, (lo, hi) in zip(turns, (x, y), strict=True):
        assert arb(lo) / scale < turn < arb(hi) / scale
    return turns, {
        "zero": index,
        "guard_ticks": [tick, tick + 1],
        "guard_counts": counts,
        "turns_e24": list(map(outward, turns)),
        "gauge_rectangle": {"ticks": [x, y], "denominator": scale},
    }


def screen_interval(lo, hi):
    # A lifted remainder lies between r and r+h, in units of 1/SCREEN_SCALE.
    lower = ceil(lo * SCREEN_SCALE) - SEARCH_LIMIT
    upper = floor(hi * SCREEN_SCALE)
    assert 0 <= lower <= upper < SCREEN_SCALE
    return lower, upper


def screen(boxes, codes):
    modulus = SCREEN_SCALE
    x_code, y_code = codes
    intervals = [(screen_interval(a, b), screen_interval(c, d))
                 for (a, b, c, d), *_ in boxes]
    stride = Fraction(x_code, modulus).limit_denominator(isqrt(SEARCH_LIMIT)).denominator
    signed_step = (stride * x_code + modulus // 2) % modulus - modulus // 2
    step = abs(signed_step)
    assert step > 0
    candidates = []
    for residue in range(1, stride + 1):
        last = (SEARCH_LIMIT - residue) // stride
        start = residue * x_code % modulus
        if signed_step < 0:
            start += last * signed_step
        end = start + last * step
        for box, ((xlo, xhi), (ylo, yhi)) in enumerate(intervals, 1):
            # Intersect the increasing progression with every translated x interval.
            first_lift = -((xhi - start) // modulus)
            last_lift = (end - xlo) // modulus
            for lift in range(first_lift, last_lift + 1):
                lower = max(0, -((start - xlo - lift * modulus) // step))
                upper = min(last, (xhi + lift * modulus - start) // step)
                for j in range(lower, upper + 1):
                    k = j if signed_step > 0 else last - j
                    h = residue + stride * k
                    if ylo <= h * y_code % modulus <= yhi:
                        candidates.append((h, box))
    return sorted(candidates), stride


def check_candidate(turns, h, box_number, box):
    (a, b, c, d), gaps, line, side = box
    lifts = [h * turn for turn in turns]
    periods = [int(lift.floor().unique_fmpz()) for lift in lifts]
    x, y = (lift - period for lift, period in zip(lifts, periods, strict=True))
    margins = (x - rational_ball(a), rational_ball(b) - x,
               y - rational_ball(c), rational_ball(d) - y)
    inside = all(margin > 0 for margin in margins)
    if not inside and not any(margin < 0 for margin in margins):
        raise ArithmeticError(f"Unresolved closed-box boundary at h={h}, box={box_number}")
    return {
        "h": h,
        "box": box_number,
        "certificate_line": line,
        "box_in_line": side,
        "inside": inside,
        "box_endpoints": list(map(str, (a, b, c, d))),
        "periods": periods,
        "turns_e24": [outward(x), outward(y)],
        "face_margins_e24": list(map(outward, margins)),
        "indices": [3, 3, 0],
        "wilson_gap_lowers": list(map(str, gaps)),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path, help="Fixed 15-line magnetic certificate JSONL")
    args = parser.parse_args()
    boxes = read_boxes(args.certificate)
    ctx.prec, ctx.threads = 256, 1
    base, clock_724, clock_804 = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    slopes = [(clock - base) / (2 * arb.pi()) for clock in (clock_724, clock_804)]
    turns, target = counted_phase(36, slopes)
    _, reference = counted_phase(35, slopes)
    codes = [int((turn * SCREEN_SCALE).floor().unique_fmpz()) for turn in turns]
    for code, turn in zip(codes, turns, strict=True):
        assert arb(code) / SCREEN_SCALE < turn < arb(code + 1) / SCREEN_SCALE
    candidates, stride = screen(boxes, codes)
    checked = [check_candidate(turns, h, i, boxes[i - 1]) for h, i in candidates]
    first = next((row for row in checked if row["inside"]), None)
    if first is None:
        raise ArithmeticError(f"No strictly certified hit through h={SEARCH_LIMIT}")
    result = {
        "certificate_sha256": CERTIFICATE_SHA256,
        "boxes": len(boxes),
        "guard_denominator": GUARD_SCALE,
        "zeros": [target, reference],
        "screen": {
            "range": [1, SEARCH_LIMIT],
            "denominator": SCREEN_SCALE,
            "phase_floor_codes": codes,
            "stride": stride,
            "endpoint_candidates_checked": len(checked),
        },
        "candidates": checked,
        "first_positive_h": first["h"],
        "earlier_positive_h_excluded": first["h"] - 1,
        "gauge_root_certificate": {
            "commit": "fcb5c88f840f89138ca3ed7ab9a12858fc331fbd",
            "feedback": ["0", "1"],
            "unique_in_w_L": [["-0.435", "-0.427"], ["28.51", "28.76"]],
        },
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
