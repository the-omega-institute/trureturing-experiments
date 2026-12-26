"""z4: over F_p (p = 37, 61) the 32 rays with rank D < 13 outside the three conditions are exactly the reductions of the complex points
     a^2+b^2 = c^2+d^2,   c d = I a b,   c^2 - d^2 = -I (2+s)(a^2-b^2),    I^2 = -1, s^2 = 3   (both signs of I and of s).
Also: these equations have 8 projective solutions for each choice of (I, s)."""
import sys
from itertools import product
from flint import nmod_mat
import mymat as mm

for p in (37, 61):
    Is = [x for x in range(p) if x*x % p == p - 1]
    ss = [x for x in range(p) if x*x % p == 3]

    def rays():
        for a in range(p):
            for b in range(p):
                for c in range(p):
                    yield (1, a, b, c)
        for a in range(p):
            for b in range(p):
                yield (0, 1, a, b)
        for a in range(p):
            yield (0, 0, 1, a)
        yield (0, 0, 0, 1)
    sol = {}
    for g in rays():
        a, b, c, d = g
        if (a*a + b*b - c*c - d*d) % p or sum(x*x for x in g) % p == 0:
            continue
        for I, s in product(Is, ss):
            if (c*d - I*a*b) % p == 0 and (c*c - d*d + I*(2 + s)*(a*a - b*b)) % p == 0:
                sol.setdefault((I, s), set()).add(g)
    allpts = set().union(*sol.values())
    ranks = set()
    outside = 0
    for g in allpts:
        z = sum(1 for x in g if x % p == 0)
        plane = any((g[0] + s1*g[1] + s2*g[2] + s3*g[3]) % p == 0 for s1, s2, s3 in product((1, -1), repeat=3))
        outside += (not plane) and z == 0
        for mp in (mm.MAPS[0], mm.MAPS[3]):
            M = mm.D_mine(g, mm.h_of(mp, g))
            ranks.add(nmod_mat(27, 13, [int(M[i, j]) % p for i in range(27) for j in range(13)], p).rank())
    # Delta = 0 and s not all equal, rank < 13, outside the conditions: list found by the scan with my matrix
    extra = set()
    for g in rays():
        if sum(x*x for x in g) % p == 0:
            continue
        a2, b2, c2, d2 = [x*x % p for x in g]
        s = [(a2 + b2 - c2 - d2)**2 % p, (a2 - b2 + c2 - d2)**2 % p, (a2 - b2 - c2 + d2)**2 % p]
        if ((s[2] - s[0])*(s[1] - s[0]) + (s[1] - s[2])**2) % p or s[0] == s[1] == s[2]:
            continue
        if any((g[0] + s1*g[1] + s2*g[2] + s3*g[3]) % p == 0 for s1, s2, s3 in product((1, -1), repeat=3)) or sum(1 for x in g if x == 0) >= 2:
            continue
        M = mm.D_mine(g, mm.h_of(mm.MAPS[0], g))
        if nmod_mat(27, 13, [int(M[i, j]) % p for i in range(27) for j in range(13)], p).rank() < 13:
            extra.add(g)
    print(f'p = {p}: solutions per (I, s) {sorted(len(v) for v in sol.values())}, together {len(allpts)}, outside the three conditions {outside}, ranks {ranks}; '
          f'extra rays of the scan {len(extra)}; the two sets are equal: {extra == allpts}', flush=True)
