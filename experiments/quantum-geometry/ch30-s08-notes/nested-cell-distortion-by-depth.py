#!/usr/bin/env python3
"""Largest coordinate distortion of a nested cell, depth by depth (exact integers).

Standard library only.  See nested-cell-distortion-by-depth.md.
"""
from itertools import combinations

checks = 0


def check(name, ok):
    global checks
    if not ok:
        raise SystemExit("FAIL " + name)
    checks += 1
    print("ok  ", name)


def children(rows):
    """Left multiplication by the four symmetric-order cell matrices."""
    s = tuple(map(sum, zip(*rows)))
    for i in range(3):          # transpose of "keep column i, add it to the others"
        yield tuple(s if j == i else r for j, r in enumerate(rows))
    yield tuple(tuple(t - v for t, v in zip(s, r)) for r in rows)   # J - I


def minors(B):
    a, b, c = B
    return (b[0]*c[1]-b[1]*c[0], c[0]*a[1]-c[1]*a[0], a[0]*b[1]-a[1]*b[0])


def trace_det(B):
    return sum(v*v for r in B for v in r), sum(m*m for m in minors(B))


# U[k] >= cond(P)^2 for every product P of k cell matrices.
PAIRS = list(combinations(range(3), 2))
U = [1]
level = [((1, 0, 0), (0, 1, 0), (0, 0, 1))]
for k in range(1, 8):
    level = [P for Q in level for P in children(Q)]
    top = 0
    for P in level:
        f = sum(v*v for r in P for v in r)
        m = [[P[i][u]*P[j][v]-P[i][v]*P[j][u] for u, v in PAIRS] for i, j in PAIRS]
        adj = sum(x*x for r in m for x in r)
        det = P[0][0]*m[2][2] - P[0][1]*m[2][1] + P[0][2]*m[2][0]
        top = max(top, -(-f*adj // (det*det)))
    U.append(top)
for k in range(8, 21):
    U.append(min(U[j]*U[k-j] for j in range(1, 8)))

t = [2, 3]                       # t[L] = phi^(2L) + phi^(-2L)
while len(t) < 60:
    t.append(3*t[-1] - t[-2])


def largest(L, num, den):
    """Maximum of trace^2/det over 4^L addresses for the end columns (1,2),
    given that some address reaches at least num/den.  Returns (trace^2, det,
    multiplicity, addresses accounted for, nodes)."""
    best = [num, den, 0]
    mass = nodes = 0
    stack = [(((1, 0), (0, 1), (0, 0)), L)]
    while stack:
        B, k = stack.pop()
        nodes += 1
        tr, d = trace_det(B)
        n = tr*tr
        if n*U[k]*best[1] < best[0]*d:
            mass += 4**k
            continue
        if k == 0:
            mass += 1
            c = n*best[1] - best[0]*d
            if c > 0:
                best = [n, d, 1]
            elif c == 0:
                best[2] += 1
            continue
        stack.extend((C, k-1) for C in children(B))
    return best[0], best[1], best[2], mass, nodes


good = []
for L in range(21):
    n, d, mult, mass, nodes = largest(L, t[L]**2, 1)
    assert mass == 4**L
    if n == t[L]**2*d:
        good.append(L)
        check(f"depth {L}: all 4^{L} addresses covered, maximum is t_L, "
              f"{3*mult} column pairs attain it ({nodes} nodes)", mult >= 1)
    else:
        check(f"depth {L}: maximum^2 = {n}/{d} exceeds t_L^2, {3*mult} column pairs attain it "
              f"({nodes} nodes)", n > t[L]**2*d)
        if L == 15:
            check("depth 15: maximum is 38639080/sqrt(419), attained by twelve column pairs",
                  n*419 == 38639080**2*d and 3*mult == 12)
check("depths up to 20 at which t_L is the maximum: 0..14, 16, 17, 18, 20",
      good == [*range(15), 16, 17, 18, 20])

# Explicit addresses.  The central step lists its columns as (b+c, c+a, a+b);
# the vertex list (a+b, b+c, c+a) is a cyclic relabelling of the same cell.


def cell(address):
    a, b, c = (1, 0, 0), (0, 1, 0), (0, 0, 1)

    def add(u, v):
        return tuple(x+y for x, y in zip(u, v))
    for g in address:
        if g == "1":
            a, b, c = a, add(a, b), add(a, c)
        elif g == "2":
            a, b, c = add(a, b), b, add(b, c)
        elif g == "3":
            a, b, c = add(a, c), add(b, c), c
        else:
            a, b, c = add(b, c), add(c, a), add(a, b)
    return a, b, c


def pair(u, v):
    cr = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
    return sum(x*x for x in u+v), cr


w = "2321"*3 + "21C"
a, b, c = cell(w)
tr, cr = pair(a, b)
check("(2321)^3 21 C has length 15, columns 1 and 2 have squared norms summing to 38639080",
      len(w) == 15 and tr == 38639080)
check("their cross product is (17,3,-11), of squared length 419",
      cr == (17, 3, -11) and sum(x*x for x in cr) == 419)
check("t_15 = 1860498 and 38639080/sqrt(419) > t_15",
      t[15] == 1860498 and tr*tr > 419*t[15]**2)

w = "23" + "2321"*4 + "21C"
check("23(2321)^4 21 C has length 21", len(w) == 21)
tail = "12"*10
T = {}
for L in range(21, 42):
    a, b, _ = cell(w + tail[:L-21])
    T[L], cr = pair(a, b)
    assert sum(x*x for x in cr) == 3005
check("columns 1 and 2 keep Gram determinant 3005 (depths 21..41)", True)
check("traces 34873400111 and 89559855327 at depths 21 and 22",
      (T[21], T[22]) == (34873400111, 89559855327))
E = {L: T[L] - 55*t[L] for L in T}
check(f"0 < E_21 = {E[21]} < E_22 = {E[22]} and 55^2 > 3005", 0 < E[21] < E[22] and 55**2 > 3005)
check("E_(L+2) = 3E_(L+1) - E_L (depths 21..41)",
      all(E[L+2] == 3*E[L+1] - E[L] for L in range(21, 40)))
check("alternating address 1212... attains t_L (depths 0..40)",
      all(pair(*cell(("12"*20)[:L])[:2])[0] == t[L]
          and pair(*cell(("12"*20)[:L])[:2])[1] in ((0, 0, 1), (0, 0, -1)) for L in range(41)))
print(f"PASS {checks} checks")
