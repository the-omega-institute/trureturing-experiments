"""Exact samples behind conjecture D of haar-six-moment-three-labels-nonnegative.md (two rational unit labels never carry a law).   This is a sample, not a proof.
For a set of added labels let N be the lattice of symmetric sextic forms with coefficients in Z_(2) (rational numbers with odd denominator) that vanish on every address.
m = least 2-adic valuation of 192 x (Haar mean of F) over F in N;  m = None means that every such F has mean zero, i.e. there is a law (signed or not).
Every form that vanishes on T has 96 x mean in Z_(2), so m >= 1, and m = 1 is the strongest obstruction.
 1. random pairs of rational unit labels: m = 1 every time;   2. the same with the label 1 added;
 3. controls: pairs of octahedral labels with a law and the four labels of the book give None; three labels on one axis give None; random triples are not all of the kind m = 1.
Reads no file, writes no file.     About one and a half minutes."""
import itertools, random, sys, time
from fractions import Fraction as Fr
from math import isqrt
from quat import *

OK = True
def report(name, cond, extra=''):
    global OK
    OK = OK and bool(cond); print(('ok   ' if cond else 'FAIL ') + name, extra, flush=True)
HAAR = [int(192*moment(x)) for x in MON]
def v2(x):
    """2-adic valuation of a nonzero integer"""
    return (x & -x).bit_length()-1
def val(x): return v2(x.numerator)-v2(x.denominator)
def addresses(ls):
    return sorted({key(t) for t in T} | {key(mul(y, conj(u))) for y in ls for u in OLD} | {key(mul(a, conj(b))) for a, b in itertools.combinations(ls, 2)})
def obstruction(ls):
    """complete pivoting by least valuation keeps the reduced form [I | B] over Z_(2), so [-B ; I] is a basis of N"""
    A = [[Fr(x) for x in ev(q)] for q in addresses(ls)]; rows = list(range(len(A))); piv = {}
    while True:
        best = None
        for i in rows:
            for c, x in enumerate(A[i]):
                if x and (best is None or val(x) < best[0]): best = (val(x), i, c)
                if best and best[0] == 0: break
            if best and best[0] == 0: break
        if best is None: break
        _, i, c = best; rows.remove(i); f = 1/A[i][c]; A[i] = [x*f for x in A[i]]; piv[c] = i
        for k in range(len(A)):
            if k != i and A[k][c]:
                g = A[k][c]; A[k] = [x-g*y if y else x for x, y in zip(A[k], A[i])]
    m = None
    for c in range(50):
        if c in piv: continue
        t = Fr(HAAR[c])-sum((HAAR[p]*A[i][c] for p, i in piv.items() if HAAR[p] and A[i][c]), Fr(0))
        if t: m = val(t) if m is None else min(m, val(t))
    return m
def unit_rays(N):
    out = []
    for n in range(3, N+1, 2):
        for a in range(0, n+1):
            for b in range(-n, n+1):
                for c in range(-n, n+1):
                    r = n*n-a*a-b*b-c*c
                    if r >= 0 and isqrt(r)**2 == r:
                        for q in {(a, b, c, isqrt(r)), (a, b, c, -isqrt(r))}:
                            if prim(q) == q: out.append(q)
    return out
if __name__ == '__main__':
    t0 = time.time(); R = unit_rays(25); rng = random.Random(11); cnt = {}; cnt1 = {}; cnt3 = {}
    R = R+[prim(mul(q, H)) for q in R]                                                      # both kinds of denominators, n and 2n
    for _ in range(250): m = obstruction(rng.sample(R, 2)); cnt[m] = cnt.get(m, 0)+1
    report('250 random pairs of rational unit labels (odd part of the denominators <= 25): m = 1 every time', cnt == {1: 250}, cnt)
    for _ in range(150): m = obstruction(rng.sample(R, 2)+[E[0]]); cnt1[m] = cnt1.get(m, 0)+1
    report('150 random pairs together with the label 1: m = 1 every time', cnt1 == {1: 150}, cnt1)
    laws = [p for p in itertools.combinations(OT, 2) if obstruction(list(p)) is None]
    report('control: among the 66 pairs of octahedral labels outside T exactly 48 carry a law', len(laws) == 48, len(laws))
    g = (4, 3, 0, 0); gi = conj(g)
    report('control: the four labels g, g^-1, gh, g^-1 h of the book carry a law; g, g^-1, gh, (gh)^-1 do not', obstruction([g, gi, mul(g, H), mul(gi, H)]) is None and obstruction([g, gi, mul(g, H), conj(mul(g, H))]) == 1)
    report('control: three labels of the one-axis family carry a signed law', obstruction([(12, 5, 0, 0), (1, 7, 1, 7), (1, -7, -7, -1)]) is None)
    for _ in range(60): m = obstruction(rng.sample(R, 3)); cnt3[m] = cnt3.get(m, 0)+1
    report('control: 60 random triples are not all of the kind m = 1', None not in cnt3 and len(cnt3) > 1, cnt3)
    print(f'[{time.time()-t0:.0f} s]'); print('RESULT: as stated' if OK else 'RESULT: FAILED'); sys.exit(0 if OK else 1)
