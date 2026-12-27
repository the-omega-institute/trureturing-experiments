"""Lower bounds and exact radii for six-clock-covering.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/six-clock-covering.py
With the argument `phases` it only prints the rounded phases that six-clock-covering.cpp reads.
"""

import sys
from bisect import bisect_left

from flint import acb, arb, ctx

ctx.prec = 176
PRIMES = (2, 3, 5, 7, 11, 13)
FIRST, COUNT, Q = 270, 380, 2**48
ZEROS = [z.imag for z in acb.zeta_zeros(FIRST, COUNT)]
RATES = [arb(p).log()/arb.pi() for p in PRIMES]
PHASE = [[int((Q*g*r).floor().unique_fmpz()) % Q for r in RATES] for g in ZEROS]
if sys.argv[1:] == ["phases"]:
    for row in PHASE:
        print(*row)
    sys.exit()

from notes_common import check, finish  # noqa: E402


def mod1(x):
    return x - int(x.floor().unique_fmpz())


def circle(x):
    return abs(mod1(x + arb(1)/2) - arb(1)/2)


def exact(combination, axis):
    """Half of the fractional part of (signed sum of zeros) * log p / pi."""
    return mod1(sum(s*ZEROS[n - FIRST] for n, s in combination)*RATES[axis])/2


# name, integer radius in 1/(2Q), hardest target in 1/(4Q), formula and value
CASES = [
    ("fixed reference", 168932907502861,
     (310087363560954, 798324766110578, 11884239546130, 983662551656202, 1046509922023658, 56715484257690),
     [(638, 1), (400, -1)], 0, "0.300085125642475568691540286557"),
    ("two free zeros", 85498256042227,
     (589214241550952, 814943621519244, 718100292397992, 290168243490726, 157767712967582, 215738553629646),
     [(272, 1), (334, -1), (353, 1), (466, -1)], 3, "0.151875411877404213588735242870"),
    ("start before end", 97632965742152,
     (753293381837850, 806111594852562, 606275616939566, 504245493625252, 242212406821552, 142209850608982),
     [(437, 1), (541, 1), (370, -1), (594, -1)], 3, "0.173430986447002732584601028975"),
]
for name, radius, target, formula, axis, value in CASES:
    if name == "fixed reference":
        labels = [(None, j) for j in range(COUNT)]
        points = [tuple(row) for row in PHASE]
    else:
        labels = [(i, j) for i in range(COUNT) for j in range(i if name.startswith("start") else 0, COUNT)]
        points = [tuple((y - x) % Q for x, y in zip(PHASE[i], PHASE[j])) for i, j in labels]
    # the target keeps all rounded points at a distance of more than (radius - 1)/(2Q), hence at least radius/(2Q)
    distance = []
    for p in points:
        worst = 0
        for x, y in zip(p, target):
            d = (4*x - y) % (4*Q)
            worst = max(worst, min(d, 4*Q - d))
        distance.append(worst)
    check("%s: the target has the distance >= %d/2^49 from all %d rounded points" % (name, radius, len(points)),
          min(distance) > 2*(radius - 1))
    # directed arcs between two points in one coordinate whose length is within 4/Q of radius/Q
    forms = set()
    for d in range(6):
        order = sorted((p[d], k) for k, p in enumerate(points))
        values = [v for v, _ in order]
        for v, k in order:
            for shift in (0, Q):
                n = bisect_left(values, v + radius - 4 - shift)
                while n < len(values) and values[n] <= v + radius + 4 - shift:
                    count = {}
                    for (a, b), sign in ((labels[order[n][1]], 1), (labels[k], -1)):
                        for t, s in ((b, sign), (a, -sign)):
                            if t is not None:
                                count[t + FIRST] = count.get(t + FIRST, 0) + s
                    forms.add((d, tuple(sorted((t, s) for t, s in count.items() if s))))
                    n += 1
    got = exact(formula, axis)
    # the opposite orientation of the same arc has the length 1 - ..., so the sign of the form is determined
    check("%s: %d candidate for the critical arc, exact radius %s" % (name, len(forms), got.str(18, radius=False)),
          forms == {(axis, tuple(sorted(formula)))} and abs(got - arb(value)) < arb("1e-29")
          and abs(got*2*Q - radius) < 2)
    if name != "fixed reference":
        near = sorted(range(len(points)), key=distance.__getitem__)[:3]
        contact = [(370, 541), (437, 594)] if name.startswith("start") else [(272, 466), (334, 353)]
        spare = []
        for k in near[:2]:
            for d in range(6):
                if d != axis:
                    v = (4*points[k][d] - target[d]) % (4*Q)
                    spare.append(2*radius - min(v, 4*Q - v))
        check("%s: only %s and %s are nearest, and only the clock 7 limits them" % (name, contact[0], contact[1]),
              sorted(tuple(t + FIRST for t in labels[k]) for k in near[:2]) == contact and distance[near[2]] > 2*radius + 100
              and min(spare) > 100)
    if name.startswith("start"):
        # the reversed target
        i, j = 370 - FIRST, 541 - FIRST
        k, l = 437 - FIRST, 594 - FIRST
        a, b = (mod1((ZEROS[y] - ZEROS[x])*RATES[axis]) for x, y in ((i, j), (k, l)))
        goal = [arb(t)/(4*Q) for t in target]
        goal[axis] = mod1(a + got) if (mod1(b - a)/2).overlaps(got) else mod1(b + got)
        check("in the clock 7 both have the exact distance",
              circle(goal[axis] - a).overlaps(got) and circle(goal[axis] - b).overlaps(got))
        opposite = []
        for p in points:
            worst = 0
            for x, y in zip(p, target):
                d = (4*x + y) % (4*Q)
                worst = max(worst, min(d, 4*Q - d))
            opposite.append(worst)
        near = sorted(range(len(points)), key=opposite.__getitem__)[:2]
        i, j = labels[near[0]]
        size = max((circle(-t - (ZEROS[j] - ZEROS[i])*r) for t, r in zip(goal, RATES)), key=lambda v: v.mid())
        check("the reversed target is nearest to the zeros %d, %d with the distance %s" % (i + FIRST, j + FIRST, size.str(15, radius=False)),
              (i + FIRST, j + FIRST) == (274, 275) and opposite[near[1]] > opposite[near[0]] + 100
              and abs(size - arb("0.0995117674203737")) < arb("1e-15"))
finish()
