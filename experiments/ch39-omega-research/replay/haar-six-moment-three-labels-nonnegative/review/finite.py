"""The finite enumeration behind theorem 1, own implementation
(written from section 2 and lemmas 4, 5; the author's part 5 not read).

A label not in T is (n, m, s), s = sign of sin 2phi.  Labels in T are 'K'
or 'U'.  A placement chooses, for every pair of labels with equal right
axis, where the crossing sits, and for every pair (label, K) on which of the
two circles of the missing coset the crossing sits.
"""
import sys
from itertools import combinations_with_replacement, product, combinations
from collections import Counter

NEED = 2            # lemma 4: at least two points of either sign


def label_points(n, m, s):
    """list of (circle, sign, multiplicity)"""
    e = (n - m) % 3
    out = []
    if e != 0:
        out += [(('u', n), 0, 2), (('w', n), s, 2)]
    if e != 1:
        out += [(('c+', (n + 1) % 3), s, 2), (('c-', (n + 1) % 3), s, 2)]
    if e != 2:
        out += [(('c+', (n - 1) % 3), -s, 2), (('c-', (n - 1) % 3), s, 2)]
    return out


def k_options(n, m, s):
    e = (n - m) % 3
    if e == 0:
        return [(('u', n), 0, 1), (('w', n), s, 1)]
    if e == 1:
        return [(('c+', (n + 1) % 3), s, 1), (('c-', (n + 1) % 3), s, 1)]
    return [(('c+', (n - 1) % 3), -s, 1), (('c-', (n - 1) % 3), s, 1)]


def cross_options(a, b):
    """crossing of two labels with equal right axis"""
    n, n2 = a[0], b[0]
    if n == n2:
        return ['T', ('O', 'rho', n), ('O', 'i+', n), ('O', 'i-', n),
                (('u', n), 0, 1), (('w', n), 1, 1), (('w', n), -1, 1)]
    j = 3 - n - n2
    return ['T', ('O', 'rho', j), ('O', 'i+', j), ('O', 'i-', j),
            (('c+', j), 1, 1), (('c+', j), -1, 1),
            (('c-', j), 1, 1), (('c-', j), -1, 1)]


THROUGH = {}
for j in range(3):
    THROUGH['rho', j] = [('u', j), ('c+', j), ('c-', j)]
    THROUGH['i+', j] = [('w', j), ('c+', j)]
    THROUGH['i-', j] = [('w', j), ('c-', j)]


def uncovered(labels_pts, choice, need=NEED):
    cnt = {}
    omega = set()
    for it in list(labels_pts) + [c for c in choice]:
        if it == 'T':
            continue
        if it[0] == 'O':
            omega.add((it[1], it[2]))
            continue
        circ, s, mult = it
        d = cnt.setdefault(circ, [0, 0, 0])
        d[s] += mult            # index 0: unsigned, 1: +, -1 (=2): -
    miss = 0
    for w, circs in THROUGH.items():
        if w in omega:
            continue
        good = False
        for c in circs:
            d = cnt.get(c)
            if d is None:
                continue
            if c[0] == 'u':
                good |= d[0] > 0
            else:
                good |= d[1] >= need and d[-1] >= need
        if not good:
            miss += 1
    return miss


def placements(labs):
    """yields the list of choices"""
    nt = [l for l in labs if l not in ('K', 'U')]
    nk = sum(1 for l in labs if l == 'K')
    opts = []
    for a, b in combinations(range(len(nt)), 2):
        if nt[a][1] == nt[b][1]:
            opts.append(cross_options(nt[a], nt[b]))
    for l in nt:
        for _ in range(nk):
            opts.append(k_options(*l))
    return nt, product(*opts)


NT = [(n, m, s) for n in range(3) for m in range(3) for s in (1, -1)]
ALL = NT + ['K', 'U']


def parity_ok(nt, ch):
    """O/T has order two and y_a y_c^-1 = (y_a y_b^-1)(y_b y_c^-1): when two of
    the three crossings of labels a,b,c lie in O, so does the third, and the
    number of crossings in O\\T among them is even."""
    idx = {}
    i = 0
    for a, b in combinations(range(len(nt)), 2):
        if nt[a][1] == nt[b][1]:
            c = ch[i]
            idx[a, b] = 0 if c == 'T' else (1 if c[0] == 'O' else None)
            i += 1
    for a, b, c in combinations(range(len(nt)), 3):
        v = [idx.get(k) for k in ((a, b), (b, c), (a, c))]
        if any(k not in idx for k in ((a, b), (b, c), (a, c))):
            continue
        known = [t for t in v if t is not None]
        if len(known) == 2:
            return False
        if len(known) == 3 and sum(known) % 2:
            return False
    return True


def run(k, need=NEED, parity=False):
    pats = plc = feas = 0
    best = Counter()
    feasible_pats = []
    for labs in combinations_with_replacement(ALL, k):
        pats += 1
        nt, P = placements(labs)
        pts = [p for l in nt for p in label_points(*l)]
        f = False
        for ch in P:
            plc += 1
            if parity and not parity_ok(nt, ch):
                continue
            u = uncovered(pts, ch, need)
            best[u] += 1
            if u == 0:
                feas += 1
                f = True
        if f:
            feasible_pats.append(labs)
    return pats, plc, feas, best, feasible_pats


if __name__ == "__main__":
    ok = True
    p, q, f, best, fp = run(3)
    print("three labels, lemmas 4 and 5 only: patterns", p, "placements", q,
          "that satisfy both lemmas", f, "(patterns", len(fp), ")")
    print("   uncovered O\\T classes -> number of placements:",
          dict(sorted(best.items())))
    ok &= (p, q) == (1540, 82015)
    raw = f
    p, q, f, best, fp = run(3, parity=True)
    print("three labels, with the group constraint on three crossings:",
          "feasible", f)
    print("   uncovered O\\T classes -> number of placements:",
          dict(sorted(best.items())))
    ok &= f == 0
    print("   so the group constraint is needed for", raw, "placements")
    # controls
    p, q, f, best, fp = run(3, need=1, parity=True)
    print("control, lemma 4 with one point instead of two: feasible "
          "placements", f, "patterns", len(fp))
    ok &= f > 0
    # the book's four labels g, g^-1, gh, g^-1 h:  g around i:
    # (n,e) = (0,0),(0,0),(0,1),(0,1), signs +,-,+,-
    s = 1
    labs = [(0, 0, s), (0, 0, -s), (0, 2, s), (0, 2, -s)]
    nt, Pl = placements(labs)
    pts = [p for l in nt for p in label_points(*l)]
    f4 = sum(1 for ch in Pl if parity_ok(nt, ch) and uncovered(pts, ch) == 0)
    print("control, the book's four labels: feasible placements", f4)
    ok &= f4 > 0
    # one or two labels
    for k in (1, 2):
        p, q, f, best, fp = run(k)
        print(f"{k} label(s): patterns {p}, placements {q}, feasible {f}, "
              f"min uncovered {min(best)}")
        ok &= f == 0
    print("RESULT:", "as stated" if ok else "FAILED")
