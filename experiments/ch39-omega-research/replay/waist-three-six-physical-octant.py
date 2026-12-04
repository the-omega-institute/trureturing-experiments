"""Enclose the actual positive-length six-edge response in the surviving octant."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


HERE = Path(__file__).resolve().parent
EXACT = run_path(str(HERE / "waist-independent-return.py"))
GEOMETRY = run_path(str(HERE / "waist-four-four-direct-scan.py"))["geometry"]
CLOCK = run_path(str(HERE / "waist-four-five-fixed-four.py"))["clock_direction"]
ADD, SCALE, DOT, CROSS = (EXACT[name] for name in ("add", "scale", "dot", "cross"))


def exact_ball(value):
    return arb(fmpq(value.numerator, value.denominator))


def circle(value):
    square = value**2
    return (1-square)/(1+square), 2*value/(1+square)


def acute_angle(cosine):
    lower, upper = cosine.lower(), cosine.upper()
    lo = upper.acos().lower() if upper < 1 else arb(0)
    hi = lower.acos().upper() if lower > 0 else (arb.pi()/2).upper()
    assert lo.is_finite() and hi.is_finite()
    return lo.union(hi)


def main():
    ctx.prec = 96
    order, mounting = Q(3, 14), -1
    start, end, (reply, target) = GEOMETRY(order, mounting, EXACT["core"])
    path, cosines = EXACT["return_path"](start, end, target, Q(615, 748), -1, Q(4, 5))
    transported = EXACT["transport"](path, reply)
    clock = CLOCK(start, end, target, order, mounting, EXACT["core"])
    assert DOT(clock, clock) == 1
    direction = CROSS(start, reply)
    arrival = CROSS(end, transported)
    frame = start, direction, reply
    for vector, diagonal_lower, mixed_lower in (
        (transported, (Q(1, 10), Q(3, 10), Q(7, 10)), (0, -Q(2, 5), 0)),
        (end, (Q(1, 10), Q(3, 5), Q(1, 2)), (0, 0, -Q(1, 2))),
    ):
        k = tuple(DOT(clock, axis) for axis in frame)
        v = tuple(DOT(vector, axis) for axis in frame)
        kv = DOT(clock, vector)
        for ki, vi, bound in zip(k, v, diagonal_lower, strict=True):
            assert kv-ki*vi > bound
        for (i, j, sign), bound in zip(((0, 1, 1), (0, 2, -1), (1, 2, 1)), mixed_lower, strict=True):
            assert sign*(k[i]*v[j]+k[j]*v[i]) > bound
    # The lower quadratic forms are at least 1/50 and 1/10 on the unit octant.
    # Hence q >= |K dot (L-ell U)| > 1/50 even at outer control boundaries.
    q_range = exact_ball(Q(1, 2500)).union(arb(1))
    a, d, u, p, k, w, h = (tuple(map(exact_ball, vector))
                            for vector in (start, end, reply, transported, clock, direction, arrival))
    reset = exact_ball(cosines[0]*cosines[1]*cosines[2])
    length = sum(cos.acos() for cos in map(exact_ball, cosines))

    def exclude(box):
        ((alo, ahi), (blo, bhi), (clo, chi)) = box
        ca, sa = circle(exact_ball(alo).union(exact_ball(ahi)))
        cb, sb = circle(exact_ball(blo).union(exact_ball(bhi)))
        cc, sc = circle(exact_ball(clo).union(exact_ball(chi)))
        y = ADD(SCALE(ca, a), SCALE(sa, w))
        v = ADD(SCALE(cc, y), SCALE(-sc, u))
        normal = ADD(SCALE(-sc, y), SCALE(-cc, u))
        penultimate = ADD(SCALE(cb, d), SCALE(-sb, p))
        last_tangent = ADD(SCALE(-cb, p), SCALE(-sb, d))
        ell = DOT(normal, last_tangent)
        n, m = DOT(normal, h), DOT(normal, penultimate)
        c3_numerator = -DOT(v, last_tangent)
        if ell <= 0 or m <= 0 or c3_numerator <= 0:
            return "acute"
        if any(DOT(k, vertex) <= 0 for vertex in (
            y, v, ADD(SCALE(ell, normal), SCALE(-1, last_tangent)),
            ADD(SCALE(m, penultimate), SCALE(n, h)), penultimate
        )):
            return "clock"
        q2 = (m**2+n**2).intersection(q_range)
        assert q2 > 0
        reset_difference = ca*cb*cc*ell*c3_numerator*m-reset*q2
        assert reset_difference.is_finite()
        if not reset_difference.contains(0):
            return "reset"
        q = q2.sqrt()
        edges = ca, cc, c3_numerator/q, ell, m/q, cb
        if not (sum(map(acute_angle, edges))-length).contains(0):
            return "length"

    stack = [(((Q(-1), Q(0)), (Q(0), Q(1)), (Q(0), Q(1))), 0)]
    rejected = Counter()
    unresolved = []
    while stack:
        box, depth = stack.pop()
        reason = exclude(box)
        if reason:
            rejected[reason] += 1
            continue
        if depth == 42:
            unresolved.append(box)
            continue
        axis = depth % 3
        low, high = box[axis]
        mid = (low+high)/2
        for pair in ((low, mid), (mid, high)):
            stack.append((box[:axis]+(pair,)+box[axis+1:], depth+1))
    print(dict(sorted(rejected.items())), "unresolved", len(unresolved))
    if unresolved:
        print(unresolved[:3])
    assert not unresolved


if __name__ == "__main__":
    main()
