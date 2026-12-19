"""Exact interval certificate for rooted tag-0 entries to suffix 122."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys

PREVIOUS = Path(__file__).resolve().parent
intervals = run_path(str(PREVIOUS / "certify_band.py"))
I, SCALE, ONE, M = (intervals[key] for key in ("Interval", "SCALE", "ONE", "M"))
beat, blend, phi, pinched = (intervals[key] for key in ("beat", "blend", "phi", "pinched"))
floor_ratio, ceil_ratio = (intervals[key] for key in ("floor_ratio", "ceil_ratio"))
CAP_SQUARED = I.rational(2799, 1000).square()
UNIT = I(0, SCALE)
ZERO = I(0, 0)
LOW = Q("0.81916")
HIGH = Q("0.8192")


def parameter(low, high):
    e_low, e_high = ((1 - c) / (1 + c) for c in (high, low))
    return I(floor_ratio(e_low.numerator, e_low.denominator),
             ceil_ratio(e_high.numerator, e_high.denominator))


def side_predecessors(e):
    p = phi(e, I(M, M)).square().hi
    assert 0 < p < M < e.lo
    e_min = I(e.lo, e.lo)
    min_side_t = (e_min.square() / I.rational(2)).lo
    min_side_h = (e_min * phi(e_min, I(-M, -M))).lo
    row3_limit = I(M, M).square().hi
    return {
        "21": (I(min_side_t, p), I(-p, -min_side_h)),
        "31": (I(0, row3_limit), I(-row3_limit, row3_limit)),
    }


def radius_bound(e, r, share, previous_t, previous_h, row3):
    # The domain is the plus disk before row 1, in coordinates of its pinched
    # image. The separate scale factors along U and V give this ellipse.
    inv_u = ONE / (ONE - e).square()
    inv_v = ONE / (ONE + e * previous_h).square()
    axes = blend(inv_u, inv_v, share)
    before = ONE
    if row3:
        # Undo the anisotropy of row 1 to find the share after row 3.
        c = (ONE - e) / (ONE + e)
        share3_lower = (share * inv_v / axes).lo
        share3 = I(share3_lower, share3_lower)
        pinch3 = (ONE / (ONE + (ONE / c.square() - ONE) * share3)).hi
        pinch3 = min(pinch3, SCALE)
        before = I(0, ceil_ratio(4 * pinch3 * SCALE, (SCALE + pinch3)**2))
    radius_limit = (before / ((ONE + e * previous_t).square() * axes)).hi
    if r.lo > radius_limit:
        return None
    return I(r.lo, min(r.hi, radius_limit))


def last_row_one(e, r, share, previous_t, previous_h):
    mix = I(floor_ratio(r.lo, SCALE + r.lo), ceil_ratio(r.hi, SCALE + r.hi))
    radius_sq = I(floor_ratio(4 * r.lo * SCALE, (SCALE + r.lo)**2),
                  ceil_ratio(4 * r.hi * SCALE, (SCALE + r.hi)**2))
    j, g = phi(e, previous_t), phi(e, previous_h)
    return radius_sq, share, blend(j.square(), g.square() * share, mix), j * g


def bell_below(e, state):
    for sign in (1, -1):
        state = beat(e, *state, sign)
    r, share, j, g = pinched(e, *state[:3], -state[3])
    # S_arm^2 = 16 C r / (A + D r)^2. Upper-bound C and lower-bound A, D.
    closest = min(max(SCALE // 2, share.lo), share.hi)
    radicand = closest * (SCALE - closest)
    root = isqrt(radicand)
    C = SCALE + 2 * (root + (root**2 < radicand))
    A = (ONE + j.square()).lo
    D = (ONE + g.square() * share).lo
    # Maximize the rational function in r by clipping its critical point A/D.
    if r.hi * D < A * SCALE:
        radius = r.hi
    elif r.lo * D > A * SCALE:
        radius = r.lo
    else:
        return 4 * C * SCALE**2 < CAP_SQUARED.lo * A * D
    return 16 * C * radius * SCALE**3 < CAP_SQUARED.lo * (A * SCALE + D * radius)**2


def certify_boxes(box, weights, test):
    stack = [(0, box)]
    boxes = deepest = 0
    while stack:
        depth, box = stack.pop()
        boxes += 1
        deepest = max(deepest, depth)
        if test(*box):
            continue
        assert depth < 100 and boxes < 4_000_000, (depth, boxes, [(x.lo, x.hi) for x in box])
        axis = max(range(len(box)), key=lambda i: (box[i].hi - box[i].lo) * weights[i])
        current = box[axis]
        mid = (current.lo + current.hi) // 2
        assert current.lo < mid < current.hi
        for half in (I(mid, current.hi), I(current.lo, mid)):
            stack.append((depth + 1, box[:axis] + (half,) + box[axis + 1:]))
    return boxes, deepest


def returning_below(e, r, share, t, h, row3):
    r = radius_bound(e, r, share, t, h, row3)
    return r is None or bell_below(e, last_row_one(e, r, share, t, h))


def certify(high):
    assert LOW < Q("0.81917") <= high <= Q("0.81921")
    e = parameter(LOW, high)
    print(f"Certified retention target [{LOW}, {high}]", flush=True)
    seed = (ONE, I.rational(9, 25), ZERO, ZERO)
    boxes, depth = certify_boxes((e,), (1,), lambda e: bell_below(e, seed))
    print(f"Empty prefix: {boxes} boxes, depth {depth}", flush=True)
    for ending, (t, h) in side_predecessors(e).items():
        boxes, depth = certify_boxes(
            (e, UNIT, UNIT, t, h), (24, 1, 5, 3, 3),
            lambda *box: returning_below(*box, row3=(ending == "31")),
        )
        print(f"Ending {ending}: {boxes} boxes, depth {depth}", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    certify(Q(sys.argv[1]) if len(sys.argv) == 2 else HIGH)
