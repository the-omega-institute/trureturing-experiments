"""Certify all stationary phases of the original equal-weight square action."""

from collections import Counter
from hashlib import sha256
from importlib import import_module
from itertools import combinations
import json
from pathlib import Path
from typing import NamedTuple

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-magnetic-action-low-energy-density":
        "c14dbaf694f8956f918d49e586b6cf0f6fb9968b862e40cf82bc4a43798b7024",
    "ch39-free-reference-candidate-magnetic-index":
        "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
}
PHASE_SCALE = 10**13
ACTION_SCALE = 10**8
GRID = 2**24
FIXED = ((0, 0), (0, PHASE_SCALE//2), (PHASE_SCALE//2, 0),
         (PHASE_SCALE//2, PHASE_SCALE//2))
PAIRS = (
    (13512217901, 2556073466242),
    (1962309535290, 7449148285911),
    (1990487345116, 2540179705921),
    (1993821771867, -4133474316),
    (1997297280706, 4993948036431),
    (3559861655563, 7446437018828),
    (3573104543689, 5007303197295),
    (3578832436583, -79661149),
    (3582636027866, 2559350733173),
    (4994101316712, 7445861056125),
)


class Stationary(NamedTuple):
    center: tuple[int, int]
    isolator: tuple[arb, arb]
    enclosure: tuple[arb, arb]
    kind: str


def load(name):
    assert sha256((ROOT / (name + ".py")).read_bytes()).hexdigest() == SOURCES[name]
    return import_module(name)


def emit(row):
    print(json.dumps(row, sort_keys=True, separators=(",", ":")), flush=True)


def derivatives(faces, phase, hessian=False):
    """Gradient and, when requested, Hessian in radians at a phase in turns."""
    x, y = phase
    g0, g1, h00, h01, h11 = (arb(0) for _ in range(5))
    for p, q, count in faces:
        angle_over_pi = 2*(p*x+q*y)
        if hessian:
            sine, cosine = angle_over_pi.sin_cos_pi()
            h00 += count*p*p*cosine
            h01 += count*p*q*cosine
            h11 += count*q*q*cosine
        else:
            sine = angle_over_pi.sin_pi()
        g0 += count*p*sine
        g1 += count*q*sine
    return (g0, g1), (h00, h01, h11)


def krawczyk(faces, box, tau):
    center = tuple(x.mid() for x in box)
    (g0, g1), (a, b, d) = derivatives(faces, center, hessian=True)
    det = a*d-b*b
    assert not det.contains(0)
    # The point preconditioner approximates the inverse of the turn Jacobian.
    r, s, t = ((entry/(tau*det)).mid() for entry in (d, -b, a))
    assert not (r*t-s*s).contains(0)
    _, (a, b, d) = derivatives(faces, box, hessian=True)
    a, b, d = tau*a, tau*b, tau*d
    e00, e01 = 1-r*a-s*b, -r*b-s*d
    e10, e11 = -s*a-t*b, 1-s*b-t*d
    assert abs(e00)+abs(e01) < 1 and abs(e10)+abs(e11) < 1
    x, y = (value-mid for value, mid in zip(box, center))
    image = (center[0]-r*g0-s*g1+e00*x+e01*y,
             center[1]-s*g0-t*g1+e10*x+e11*y)
    assert all(value.contains_interior(mapped) for value, mapped in zip(box, image))
    return image


def hessian_kind(faces, box):
    _, (a, b, d) = derivatives(faces, box, hessian=True)
    det = a*d-b*b
    if det < 0:
        return "saddle"
    assert det > 0 and not a.contains(0)
    if a < 0:
        return "maximum"
    assert a > 1000 and (a-1000)*(d-1000)-b*b > 0
    return "minimum"


def stationary_points(faces, tau):
    def lift(tick):
        return (tick+PHASE_SCALE//16) % PHASE_SCALE-PHASE_SCALE//16

    reflected = [tuple(lift(-tick) for tick in pair) for pair in PAIRS]
    centers = sorted(set(FIXED + PAIRS + tuple(reflected)))
    assert len(centers) == 24
    roots = []
    left, right = -arb(1)/16, arb(15)/16
    for center in centers:
        wide = tuple(arb(arb(tick)/PHASE_SCALE, arb(1)/256) for tick in center)
        narrow = tuple(arb(arb(tick)/PHASE_SCALE, arb(10)/PHASE_SCALE)
                       for tick in center)
        assert all(left < value < right for value in wide)
        assert all(a.contains_interior(b) for a, b in zip(wide, narrow))
        krawczyk(faces, wide, tau)
        enclosed = krawczyk(faces, narrow, tau)
        assert all(value.contains_interior(bound)
                   for value, bound in zip(narrow, enclosed))
        if center in FIXED:
            # Every harmonic has integer angle-over-pi at these exact phases.
            enclosed = tuple(arb(tick)/PHASE_SCALE for tick in center)
            assert all(value.contains_interior(point) for value, point in zip(narrow, enclosed))
        roots.append(Stationary(center, wide, enclosed, hessian_kind(faces, enclosed)))
    for first, second in combinations(roots, 2):
        assert any(not a.overlaps(b) for a, b in zip(first.isolator, second.isolator))
    return roots


def cover_torus(faces, roots):
    # Closed dyadic boxes keep split edges and the periodic seam in the proof.
    span = (-GRID//16, 15*GRID//16)
    pending = [(span, span)]
    counts = Counter()
    while pending:
        cell = pending.pop()
        box = tuple(arb(lo+hi, hi-lo)/(2*GRID) for lo, hi in cell)
        if any(all(outer.contains(inner) for outer, inner in zip(root.isolator, box))
               for root in roots):
            counts["inside_isolator"] += 1
            continue
        gradient, _ = derivatives(faces, box)
        if any(not value.contains(0) for value in gradient):
            counts["gradient_excluded"] += 1
            continue
        axis = int(cell[1][1]-cell[1][0] > cell[0][1]-cell[0][0])
        lo, hi = cell[axis]
        mid = (lo+hi)//2
        assert lo < mid < hi, cell
        for interval in ((lo, mid), (mid, hi)):
            child = list(cell)
            child[axis] = interval
            pending.append(tuple(child))
        counts["split"] += 1
    assert counts["inside_isolator"] + counts["gradient_excluded"] == counts["split"] + 1
    return dict(counts)


def action_ticks(faces, root):
    x, y = root.enclosure
    action = sum(count*(1-(2*(p*x+q*y)).cos_pi()) for p, q, count in faces)
    scaled = action*ACTION_SCALE
    lo = int(scaled.lower().fmpq().floor())
    hi = int(scaled.upper().fmpq().ceil())
    return [lo, hi]


def certify_minima(faces, minima, tau, wilson):
    data = wilson.prepare()
    emit({"free_wilson_gap_lower": "1/10", "gap_scale": wilson.SCALE})
    free = {"status": "invertible", "I": 0, "negative": 518, "positive": 518,
            "wilson_ticks": wilson.SCALE//10}
    for root in minima:
        if root.center not in FIXED + PAIRS:
            continue
        lines = {}
        for power in (1, 2, 3):
            if root.center == FIXED[0] or (root.center == FIXED[1] and power == 2):
                lines[power] = free
            elif root.center == FIXED[1] and power == 3:
                lines[power] = lines[1]
            else:
                angles = tuple(power*tau*x for x in root.enclosure)
                lines[power] = wilson.certify(data, angles)
                assert lines[power]["status"] == "invertible", (root.center, power)
        indices = [lines[k]["I"] for k in (1, 2, 3)]
        f1, f2, f3 = indices
        emit({
            "minimum_center_ticks": root.center,
            "multiplicity_under_negation": 1 if root.center in FIXED else 2,
            "action_ticks": action_ticks(faces, root),
            "lines": lines,
            "singlet_indices_color_summed": [3*f2, 3*f1, f3],
            "singlet_spin_constraint": f3-3*f2+3*f1,
        })


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec, ctx.threads = 128, 1
    low = load("ch39-magnetic-action-low-energy-density")
    wilson = load("ch39-free-reference-candidate-magnetic-index")
    fourth = low.load("ch39-prime-response-magnetic-fourth-moment.py")
    magnetic = low.load("ch39-fifth-root-index-torus.py")
    square, _, _ = fourth["square_replay"](magnetic)
    faces = [(p, q, m) for p, q, m in square["square_address_counts"] if p or q]
    assert len(faces) == 14
    tau = 2*arb.pi()
    roots = stationary_points(faces, tau)
    cover = cover_torus(faces, roots)
    minima = [root for root in roots if root.kind == "minimum"]
    emit({
        "edge_sha256": square["edge_sha256"],
        "faces": faces,
        "phase_scale": PHASE_SCALE,
        "action_scale": ACTION_SCALE,
        "counts": dict(Counter(root.kind for root in roots)),
        "cover": cover,
        "stationary_points": [
            [root.center, root.kind, action_ticks(faces, root)] for root in roots
        ],
    })
    certify_minima(faces, minima, tau, wilson)


if __name__ == "__main__":
    main()
