"""The pairs with a law among the twelve rays of squared norm 2 are exactly the pairs produced by the twelve maps.
Decides all 66 unordered pairs of the twelve rays (+-1, +-1, 0, 0) and their coordinate permutations with the exact
rank test of census.py, and compares the pairs that admit a law with the set of pairs {g, sigma(g)}, where sigma runs
over the twelve maps g -> e g conj(e) u and g over the eight rays e*c, c one of the eight labels.
Together with pairs.py (all laws found lie among these twelve rays) this identifies the 48 pairs of the census.
Only the definitions of census.py are executed (everything before its first control).
usage: python3 twelve_pairs.py        about 1 s"""
import os, sys
from itertools import product
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'census.py'), encoding='utf-8').read().split('# 1. controls')[0]
exec(src)
N2 = sorted({ray(p) for p in product((-1, 0, 1), repeat=4) if sum(x*x for x in p) == 2})
law = {frozenset((g, h)) for a, g in enumerate(N2) for h in N2[a + 1:] if feasible(g, h)[0]}
maps = set(); fixed = 0
for e, w in ES:
    for u in (ONE, w):
        for c in OLD:
            g = ray(mul(e, c)); h = ray(mul(mul(mul(e, g), conj(e)), u))
            back = ray(mul(mul(mul(e, h), conj(e)), u))
            if back != g: print('not an involution on rays:', e, u, g); sys.exit(1)
            if g == h: fixed += 1
            else: maps.add(frozenset((g, h)))
print('rays of squared norm 2:', len(N2), '| pairs decided:', len(N2)*(len(N2) - 1)//2, '| with a law:', len(law))
print('pairs from the twelve maps:', len(maps), '| rays e*c fixed by their map:', fixed, '| the two sets are equal:', law == maps)
# control: dropping one of the twelve maps must break the equality
short = set()
for e, w in ES:
    for u in (ONE, w):
        if (e, u) == (ES[0][0], ONE): continue
        for c in OLD:
            g = ray(mul(e, c)); short.add(frozenset((g, ray(mul(mul(mul(e, g), conj(e)), u)))))
print('control, eleven maps only:', len(short), 'pairs, equal to the law set:', short == law)
good = len(N2) == 12 and len(law) == 48 and law == maps and fixed == 0 and short != law
print('RESULT:', 'as stated' if good else 'FAILED'); sys.exit(0 if good else 1)
