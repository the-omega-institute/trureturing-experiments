"""Third reader: the counting statement of 4.2 (48 rational points), recomputed with my own code, exact.
 For every ordered triple of different points z1,z2,z3: rank of (E1),(E2) (three real equations for
 lambda_21, lambda_32, lambda_13), and of (E1),(E2),(E3')."""
import sys
from itertools import product

from own_base import *

PO = sorted({cs((a, b)) for a in range(-6, 7) for b in range(-6, 7) if (a, b) != (0, 0)})
pt = lambda u, v: (u[0] - v[1], u[1] + v[0])            # u + i v
dot = lambda u, v: u[0] * v[0] + u[1] * v[1]
det = lambda A, B, C: (A[0] * (B[1] * C[2] - B[2] * C[1]) - A[1] * (B[0] * C[2] - B[2] * C[0]) + A[2] * (B[0] * C[1] - B[1] * C[0]))
n = dep = exc = other = 0
ratios = set()
for z1, z2, z3 in product(PO, repeat=3):
    if len({z1, z2, z3}) < 3:
        continue
    n += 1
    p, q, r = pt(z2, z1), pt(z3, z2), pt(z1, z3)
    one = (1, 1, 1)
    re, im = (p[0], q[0], r[0]), (p[1], q[1], r[1])
    if det(one, re, im) != 0:
        continue
    dep += 1
    e3 = (dot(z1, z3), 1, dot(z1, z2))
    if det(one, re, e3) == 0 and det(one, im, e3) == 0 and det(re, im, e3) == 0:
        if z2 == (z1[1], -z1[0]) and z3 == (-z1[1], z1[0]):
            exc += 1
        else:
            other += 1
print(len(PO), "points,", n, "ordered triples; (E1),(E2) dependent for", dep, "; still a non-zero solution with (E3'):", exc,
      "of the shape z2=-i z1, z3=i z1 and", other, "others")
ok = (len(PO), n, dep, other) == (48, 103776, 180, 0) and exc > 0
print("RESULT: as stated" if ok else "RESULT: FAILED")
sys.exit(0 if ok else 1)
