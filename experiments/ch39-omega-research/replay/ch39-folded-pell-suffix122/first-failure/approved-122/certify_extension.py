"""Cover the empty prefix, bare 31 and endings 21 in the extension band."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

REPLAY = Path(__file__).resolve().parents[3]
base = run_path(str(REPLAY / "ch39-folded-pell-suffix122/certify_reachable.py"))
I, SCALE, ONE, M, UNIT, ZERO = (base[name] for name in ("I", "SCALE", "ONE", "M", "UNIT", "ZERO"))
parameter, phi, blend, radius_bound, last_row_one, bell_below, certify_boxes = (
    base[name] for name in ("parameter", "phi", "blend", "radius_bound", "last_row_one", "bell_below", "certify_boxes")
)
LOW = Q("0.819200")
HIGH = Q("0.8192037")
TWO = I.rational(2)


def point(value):
    return I(value, value)


def test_21(e, r, share, t, h):
    inv_u = ONE / (ONE - e).square()
    inv_v = ONE / (ONE + e * h).square()
    axes = blend(inv_u, inv_v, share)
    old_share = share * inv_v / axes
    old_share = I(max(0, old_share.lo), min(SCALE, old_share.hi))
    low_t = ((e.square() + phi(e, point(-M)).square() * old_share) / TWO).lo
    if low_t > t.hi:
        return True
    t = I(max(t.lo, low_t), t.hi)
    r = radius_bound(e, r, share, t, h, False)
    return r is None or bell_below(e, last_row_one(e, r, share, t, h))


def short_31(e, seed):
    c2 = ((ONE - e) / (ONE + e)).square()
    r, share, _, _ = seed
    retain = blend(ONE, c2, share)
    pinched_r = r * retain
    upper = min(pinched_r.hi, SCALE)
    radial = I(base["floor_ratio"](4 * pinched_r.lo * SCALE, (SCALE + pinched_r.lo)**2),
               base["ceil_ratio"](4 * upper * SCALE, (SCALE + upper)**2))
    state = base["beat"](e, radial, share * c2 / retain, ZERO, ZERO, 1)
    return bell_below(e, state)


def verify_topology():
    transitions = run_path(str(REPLAY / "ch39-folded-pell-native-language.py"))["TRANSITIONS"]
    expected = {
        0: {(2, 1), (3, 1)},
        2: {(0, 2), (7, 2)},
        7: {(2, 3), (13, 3)},
        3: {(0, 3), (8, 3)},
        8: {(3, 2), (13, 2)},
    }
    for tag, edges in expected.items():
        incoming = {(source, row) for source, targets in enumerate(transitions)
                    for row, target in enumerate(targets, 1) if target == tag}
        assert incoming == edges, tag


def main():
    assert __debug__
    verify_topology()
    e = parameter(LOW, HIGH)
    print(f"New band [{LOW}, {HIGH}]", flush=True)
    seed = (ONE, I.rational(9, 25), ZERO, ZERO)
    side_t, side_h = base["side_predecessors"](e)["21"]
    print("empty", certify_boxes((e,), (1,), lambda q: bell_below(q, seed)), flush=True)
    print("bare 31", certify_boxes((e,), (1,), lambda q: short_31(q, seed)), flush=True)
    h_limit = (phi(e, point(M)) * phi(e, point(M).square())).hi
    aligned_h = I(max(side_h.lo, -h_limit), side_h.hi)
    stats = certify_boxes((e, UNIT, UNIT, side_t, aligned_h), (10, 1, 5, 2, 2), test_21)
    print("21", stats, flush=True)


if __name__ == "__main__":
    main()
