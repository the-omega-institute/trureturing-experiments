"""Exact census over ALL unordered pairs of small integer rays (g, h), no relation between g and h assumed:
which pairs admit real address weights realising the Haar sixth moment on the ten labels U + {g, h}?
The twelve Hurwitz rays are left out.  Only the definitions of census.py are executed (everything before its first control).
usage: python3 pairs.py bound [first ray index] [last ray index]     bound 2: 33670 pairs, about 80 s;  bound 3: 613278 pairs, about 30 min
Found in both runs: exactly 48 pairs with a law, all among the twelve rays of squared norm 2.  A finite census, not a general statement."""
import sys, time
from itertools import product
import os
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'census.py'), encoding='utf-8').read().split('# 1. controls')[0]
exec(src)
bound = int(sys.argv[1]); lo = int(sys.argv[2]) if len(sys.argv) > 2 else 0; hi = int(sys.argv[3]) if len(sys.argv) > 3 else None
R = rays_upto(bound)
HUR = {ray(p) for p in OLD} | {ray(p) for p in [ONE, I, J, K]}
R = [r for r in R if r not in HUR]
print('rays', len(R), flush=True)
t0 = time.time(); n = 0; found = []
for a in range(lo, len(R) if hi is None else min(hi, len(R))):
    g = R[a]
    for b in range(a + 1, len(R)):
        h = R[b]; n += 1
        if feasible(g, h)[0]:
            found.append((g, h)); print('LAW', g, h, '| norms', sum(x*x for x in g), sum(x*x for x in h), '| g conj(h) ray', ray(mul(g, conj(h))), flush=True)
print('pairs tested', n, '| with a law', len(found), '| secs', int(time.time() - t0))
if lo == 0 and hi is None and bound in (2, 3):
    good = len(found) == 48 and all(sum(x*x for x in g) == 2 and sum(x*x for x in h) == 2 for g, h in found)
    print('RESULT:', 'as stated' if good else 'FAILED'); sys.exit(0 if good else 1)
