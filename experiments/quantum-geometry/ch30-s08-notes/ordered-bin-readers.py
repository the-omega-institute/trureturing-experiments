#!/usr/bin/env python3
"""Best guarantees of five- and six-bin readers for signed contrasts.

Python standard library, integer and rational arithmetic only.
See ordered-bin-readers.md.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

checks = 0


def check(name, ok):
    global checks
    if not ok:
        raise SystemExit("FAIL " + name)
    checks += 1
    print("ok  ", name)


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def real20(w, q5):
    a, b, c, d, e, f = w
    return mul(mul((1, a, b, c), q5), (1, -d, -e, -f))[0]


def neg(z):
    return tuple(-t for t in z)


V, JV = (0, 0, -3, 4), (0, 0, -4, -3)
MARKERS = (neg(V), JV, V, neg(JV))
ADDRESSES = list(product((-1, 1), repeat=6))


def contrast(w, q):
    a, b, c, d, e, f = w
    i = real20(w, q)
    return real20((a, -b, -c, d, e, f), q)-i, real20((a, b, c, e, d, f), q)-i


def h(z, y=(0, 0)):
    u, v = z[0]-y[0], z[1]-y[1]
    return max(abs(u), abs(v), abs(u-v))


row = [Counter(contrast(w, q) for w in ADDRESSES) for q in MARKERS]
centers = sorted(set().union(*row))
check("24 ideal contrast points, closed under negation, smallest h-distance 4",
      len(centers) == 24 and all(neg(c) in centers for c in centers)
      and min(h(a, b) for a, b in combinations(centers, 2)) == 4)
check("reversing the marker negates every ideal contrast",
      all(contrast(w, neg(q)) == neg(contrast(w, q)) for w in ADDRESSES for q in MARKERS))

near = {c: [d for d in centers if h(c, d) == 4] for c in centers}
parts, seen = [], set()
for c in centers:
    if c not in seen:
        comp, todo = [], [c]
        while todo:
            x = todo.pop()
            if x not in comp:
                comp.append(x)
                todo += near[x]
        seen.update(comp)
        parts.append(tuple(sorted(comp)))
POS = [((12, -4), (12, 0), (16, 0), (16, 4)), ((12, 12), (12, 16), (16, 12), (16, 16)),
       ((12, -16), (16, -12)), ((12, 28), (16, 28))]
NEG = [tuple(neg(c) for c in p) for p in POS]
check("the contact graph has these four components and their negatives",
      sorted(parts) == sorted(tuple(sorted(p)) for p in POS+NEG))
PAIRS = list(combinations(range(4), 2))


def guarantee(lab):
    """64 * least total variation over marker pairs, for one label per center."""
    count = []
    for r in row:
        k = Counter()
        for c, n in r.items():
            k[lab[c]] += n
        count.append(k)
    return min(sum(abs(count[i][l]-count[j][l]) for l in count[i] | count[j]) for i, j in PAIRS)//2


# ---- upper bound, continuous odd scalar with symmetric cuts, m bins
def minimal_profiles(part, m):
    """Lower ends of the inclusion-minimal label intervals obeying the contact rule."""
    for low in product(range(m), repeat=len(part)):
        l = dict(zip(part, low))
        u = {c: max([l[c]]+[l[d]-1 for d in near[c]]) for c in part}
        if all(l[c] == u[c] or any(u[d] == l[c]-1 for d in near[c]) for c in part):
            yield l


def odd_bound(m):
    contrib = []
    for part in POS:
        vecs = set()
        for l in minimal_profiles(part, m):
            v = [[0]*m for _ in range(4)]
            for c, k in l.items():
                for i in range(4):
                    v[i][k] += row[i][c]
                    v[i][m-1-k] += row[i][neg(c)]
            vecs.add(tuple(x for r in v for x in r))
        contrib.append(vecs)
    left = {tuple(map(sum, zip(a, b))) for a in contrib[0] for b in contrib[1]}
    right = {tuple(map(sum, zip(a, b))) for a in contrib[2] for b in contrib[3]}
    best = 0
    for a in left:
        for b in right:
            v = [x+y for x, y in zip(a, b)]
            low = min(sum(abs(v[i*m+k]-v[j*m+k]) for k in range(m)) for i, j in PAIRS)
            best = max(best, low//2)
    return best


bounds = [odd_bound(m) for m in range(1, 6)]
check(f"odd readers with 1..5 bins: guarantees at most {bounds} over 64, so at most 8/64",
      max(bounds) == 8 and bounds[4] == 8)

# ---- upper bound for every continuous scalar with ordered bins
TRI = [((12, -4), (12, 0), (16, 0)), ((12, 12), (12, 16), (16, 16))]
TRI += [tuple(neg(c) for c in t) for t in TRI]
check("four disjoint triangles of touching regions",
      all(h(a, b) == 4 for t in TRI for a, b in combinations(t, 2)) and len({c for t in TRI for c in t}) == 12)
best = 0
for pick in product(range(3), repeat=4):
    lab = {c: c for c in centers}
    for t, k in zip(TRI, pick):
        a, b = list(combinations(t, 2))[k]
        lab[b] = a
    best = max(best, guarantee(lab))
check("merging one pair in each triangle leaves at most 12/64 in all 81 cases", best == 12)

# ---- readers that attain the bounds
FIVE = [(1, 0, 0, 1), (0, 1, 1, 0), (0, 1), (0, 1)]
SIX = [(1, 0, 0, 1), (1, 1, 1, 0), (2, 3), (2, 3)]


def ball_dist(z, cs):
    return min(max(0, h(z, c)-2) for c in cs)


def reader(rows, m, base_parts, b, tent):
    lab = {}
    for part, r in zip(POS, rows):
        for c, k in zip(part, r):
            lab[c], lab[neg(c)] = k, m-1-k
    D = [c for p in base_parts for c in POS[p]]
    ND = [neg(c) for c in D]

    def scalar(z):
        s = max(0, b-ball_dist(z, ND))-max(0, b-ball_dist(z, D))
        for c, k in lab.items():
            s += tent(k)*max(0, 2-h(z, c))
        return s
    return lab, D, ND, scalar


def binning(s, cuts):
    assert s not in cuts
    return sum(s > c for c in cuts)


for name, rows, m, base, b, tent, cuts, want in (
        ("five", FIVE, 5, (0, 1, 2, 3), 1, lambda k: F(1, 8) if k in (1, 4) else -F(1, 8),
         (-1, -F(1, 2), F(1, 2), 1), 8),
        ("six", SIX, 6, (0, 1), 4, lambda k: F(1, 2) if k % 2 else -F(1, 2), (-4, -2, 0, 2, 4), 12)):
    lab, D, ND, scalar = reader(rows, m, base, b, tent)
    rest = [c for c in centers if c not in D and c not in ND]
    check(f"{name} bins: the base function is constant on every region",
          all(h(c, d)-4 >= b for c in D for d in ND+rest) and all(h(c, d)-4 >= b for c in ND for d in rest))
    steps = [F(i, 8) for i in range(-16, 17)]
    good = True
    for c in centers:
        for u in steps:
            for v in steps:
                if h((u, v)) < 2:
                    z = (c[0]+u, c[1]+v)
                    s = scalar(z)
                    good = good and binning(s, cuts) == lab[c] and scalar(neg(z)) == -s
    check(f"{name} bins: on a grid in every region the label is constant and the scalar is odd", good)
    check(f"{name} bins: guarantee {want}/64", guarantee(lab) == want)
    w = (-1, -1, -1, 1, -1, -1)
    got = [lab[contrast(w, q)] for q in MARKERS]
    if m == 5:
        check("address (-1,-1,-1,+1,-1,-1): readings (14,-2,-14,2), contrasts "
              "(-12,-16),(16,-12),(12,16),(-16,12)",
              [real20(w, q) for q in MARKERS] == [14, -2, -14, 2]
              and [contrast(w, q) for q in MARKERS] == [(-12, -16), (16, -12), (12, 16), (-16, 12)])
    check(f"{name} bins: labels {tuple(got)} there", got == ([3, 1, 1, 3] if m == 5 else [4, 3, 1, 2]))
print(f"PASS {checks} checks")
