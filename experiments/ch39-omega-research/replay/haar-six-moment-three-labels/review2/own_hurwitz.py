"""Third reader: the boundary of Theorem 3': one of the three labels is one of the rays 1, i, j, k.

Theorem 3 / 3' only speaks about labels with sin 2phi_x != 0.  A label g h^e k with phi = 0 (mod 180) is
an old label (e != 0) or one of 1, i, j, k (e = 0).  In the second case the label is new and does add
addresses.  Right multiplication by K keeps the eight old labels and moves that label to 1.
Exact rank test over Z of "is there a law (signed weights allowed)" for
  {1, y, y'}   with y, y' among (a+bi) k h^e, 14 angles, e = 0,1,2, k in {1,i,j,k},
  {1, i, y}, {1, j, y}, {1, k, y}   and   {1, i, j}, {1, i, k}, {1, j, k}.
This is a finite computation, not a proof for all angles.
No file access, no network, no child processes.
"""
import sys
import time
from itertools import combinations

from own_base import *

BREAK = [a.split("=")[1] for a in sys.argv[1:] if a.startswith("--break=")]
t0 = time.time()
A = [(2, 1), (1, 3), (1, -2), (3, -1), (4, 3), (4, -3), (3, 4), (12, 5), (12, -5), (7, 24), (2, 11), (3, 2), (4, 7), (8, 1)]
L = sorted(set(label(g, e, k) for g in A for e in range(3) for k in K4))
print("labels off the Hurwitz rays:", len(L))
sets = [("1, y, y'", [ONE, y, z]) for y, z in combinations(L, 2)]
sets += [("1, q, y", [ONE, q, y]) for q in (QI, QJ, QK) for y in L]
sets += [("1, q, q'", [ONE, q, q2]) for q, q2 in combinations((QI, QJ, QK), 2)]
if "control" in BREAK:                       # a triple of Theorem 3 mixed in: must be noticed
    sets.append(("1, y, y'", [label((4, 3), 0), label((4, -3), 1), label((12, 5), 2)]))
stat = {}
with_law = []
least = 99
for nm, ys in sets:
    d = sorted(addresses(ys))
    assert (len(d) > len(TET)) == (nm != "1, q, q'")          # three labels in K add nothing to T
    ok, r = law_exists(d, exact=True)
    stat[nm, ok] = stat.get((nm, ok), 0) + 1
    least = min(least, len(d))
    if ok:
        with_law.append(ys)
print(stat, "| fewest addresses", least, "|", round(time.time() - t0), "s")
for ys in with_law[:10]:
    print("  law:", ys)
good = not with_law
print("RESULT: as stated" if good else "RESULT: FAILED")
sys.exit(0 if good else 1)
