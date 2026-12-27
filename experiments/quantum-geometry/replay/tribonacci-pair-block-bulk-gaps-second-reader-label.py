#!/usr/bin/env python3
"""Second reader: independent checks of the gap label (Sections 8, 9 and 11 of the note tribonacci-pair-block-bulk-gaps.md).
1. Half turns per 6-block, exact fractions, own code: number of bonds crossed with z>E, started in the cone, for points of the whole window.
2. Exact Sturm counts with integers only (determinants D_j = det(E - H_j), no rounding): number of levels below E, compared with
   N (beta^-3+beta^-5) and with #C+#BAB.
3. All factors of length <= 300 at several (rho,E): the largest |n_F - n_1| (n_F = levels below e(rho)); the note claims at most 32 for >= 40 bonds.
4. Arithmetic of section 11.
"""
import sys, time, math
from fractions import Fraction as F
SUB = {'A': 'AB', 'B': 'AC', 'C': 'A'}
def sub_word(a, n):
    for _ in range(n): a = ''.join(SUB[c] for c in a)
    return a
W = sub_word('A', 16); assert len(W) > 19000
ok = True; t0 = time.time()
def report(n, c, x=''):
    global ok; ok &= bool(c); print(('PASS ' if c else 'FAIL ')+n+(' '+x if x else ''), flush=True)
e = lambda r: F(1556, 10000) - F(1557, 1000)*r
# beta to 60 digits by exact bisection
lo, hi = F(1), F(2)
for _ in range(220):
    m = (lo+hi)/2
    if m**3 - m*m - m - 1 > 0: hi = m
    else: lo = m
beta = lo; IDS = 1/beta**3 + 1/beta**5
print('beta = %.15f   beta^-3+beta^-5 = %.12f' % (float(beta), float(IDS)))
# 1 ------------------------------------------------------------------------------------------------
A_OWN = lambda r, h: F(-345, 10000) - F(45, 100)*r
B_OWN = lambda r, h: F(-2975, 100000) - F(695, 1000)*r + F(12, 10)*h
blocks = {a: sub_word(a, 6) for a in 'ABC'}
def crossings(word, z, r, E):
    """z -> t^2/(E-z); returns (number of z>E, final z or None for infinity).  z=None means infinity."""
    t2 = {'A': r**4, 'B': r**2, 'C': F(1)}; k = 0
    for c in word:
        if z is None: z = F(0); k += 1; continue       # infinity is the end of the half turn: counted when leaving it
        if z == E: z = None; continue
        k += z > E; z = t2[c]/(E - z)
    return k, z
got = set(); pts = 0
for i in range(0, 13):
    for j in range(0, 9):
        r = F(47, 100) + F(3, 100)*F(i, 12); h = F(-1, 100) + F(2, 100)*F(j, 8); a, b = A_OWN(r, h), B_OWN(r, h)
        for s in (0, 1):                                 # start at the two ends of the cone [a -> oo -> b]; lift: a in half turn 0, b in half turn 1
            res = []
            for x in 'ABC':
                k, z = crossings(blocks[x], (a, b)[s], r, e(r)+h)
                assert z is not None and (z > a or z < b)
                res.append(k + s - (1 if z < b else 0))
            got.add(tuple(res)); pts += 1
report('half turns of the blocks A_6,B_6,C_6 on a 13x9 grid of the window (both ends of the cone, %d evaluations): %s' % (pts, sorted(got)), got == {(35, 29, 19)},
       '-> levels below per block 44-35, 37-29, 24-19 = 9, 8, 5')
f = [1/beta, 1/beta**2, 1/beta**3]
report('beta^-6 (9 beta^-1 + 8 beta^-2 + 5 beta^-3) = beta^-3 + beta^-5 (to 1e-50)', abs((9*f[0]+8*f[1]+5*f[2])/beta**6 - IDS) < F(1, 10**50))
# 2 ------------------------------------------------------------------------------------------------
def levels_below_exact(word, r, E):
    """number of eigenvalues of the open chain (len(word)+1 sites) below E; integers only.
    D_0=1, D_1=E, D_{j+1} = E D_j - t_j^2 D_{j-1}; the number of eigenvalues < E is the number of sign agreements (Sturm)."""
    q = math.lcm(E.denominator, (r**2).denominator)
    Ei = int(E*q); t2 = {'A': int(r**4*q*q), 'B': int(r**2*q*q), 'C': q*q}
    assert F(t2['A'], q*q) == r**4 and F(t2['B'], q*q) == r**2 and F(Ei, q) == E
    a, b = 1, Ei; cnt = int(b > 0)
    for c in word:
        a, b = b, Ei*b - t2[c]*a
        assert b != 0
        cnt += (a > 0) == (b > 0)
    return cnt
bab = lambda w: sum(w[i:i+3] == 'BAB' for i in range(len(w)-2))
worst = 0; worst1 = 0; rows = 0
for r in (F(47, 100), F(19, 40), F(12, 25), F(49, 100), F(1, 2)):
    for h in (F(-99, 10000), F(0), F(99, 10000)):
        for start, L in ((0, 3000), (1234, 2500), (5000, 2000), (7777, 1000), (12001, 400)):
            w = W[start:start+L]; c = levels_below_exact(w, r, e(r)+h); N = L+1
            d = c - float(IDS)*N; d1 = c - w.count('C') - bab(w); rows += 1
            worst = max(worst, abs(d)); worst1 = max(worst1, abs(d1))
report('exact Sturm counts at 15 points of the window, 5 chains each (400..3000 bonds): |count - N(beta^-3+beta^-5)| <= %.3f, |count - (#C+#BAB)| <= %d' % (worst, worst1), worst < 4 and worst1 <= 32)
for r, h in ((F(1, 2), F(0)), (F(47, 100), F(1, 200))):
    out = []
    for n in (8, 9, 10, 11, 12, 13):
        w = sub_word('A', n); c = levels_below_exact(w, r, e(r)+h); out.append((len(w)+1, c, round(c-float(IDS)*(len(w)+1), 3)))
    print('      rho=%s eta=%s chains sigma^n(A), n=8..13: (sites, levels below, count - N ids) %s' % (r, h, out))
# 3 ------------------------------------------------------------------------------------------------
P = 160; Q = 1 << P
def tree(r, E, Lmax):
    """pivots d(u) along all factors u of length <= Lmax, outward-rounded fixed point; returns max |n_F-n_1| for lengths >= 40 and overall"""
    fl = lambda x: (x.numerator*Q)//x.denominator
    Ea, Eb = fl(E), fl(E)+1; t2 = {'A': (fl(r**4), fl(r**4)+1), 'B': (fl(r**2), fl(r**2)+1), 'C': (Q, Q)}
    src = W[:6*Lmax+200]
    level = {'': (-Eb, -Ea, 0, 0)}                       # factor -> (pivot interval, negative pivots so far incl. this one, n_1)
    d0 = level['']; level = {'': (d0[0], d0[1], int(d0[1] < 0), 0)}
    maxdev = {}
    starts = range(0, len(src)-Lmax-1)
    for L in range(0, Lmax):
        new = {}
        for i in starts:
            u = src[i:i+L]; c = src[i+L]; key = u+c
            if key in new: continue
            a, b, k, n1 = level[u]; ta, tb = t2[c]
            assert a > 0 or b < 0, 'pivot interval contains 0'
            # d' = -E - t^2/d : t^2/d for d>0 lies in [ta/b, tb/a], for d<0 in [tb/b.., ta/a]
            if a > 0: x0, x1 = (ta*Q)//b, -((-tb*Q)//a)
            else: x0, x1 = (tb*Q)//b, -((-ta*Q)//a)
            na, nb = -Eb - x1, -Ea - x0
            n1b = n1 + (c == 'C') + (key.endswith('BAB'))
            new[key] = (na, nb, k + int(nb < 0), n1b)
        level = new
        assert len(level) == 2*(L+1)+1
        for key, (a, b, k, n1) in level.items(): assert a > 0 or b < 0
        maxdev[L+1] = (min(k-n1 for a, b, k, n1 in level.values()), max(k-n1 for a, b, k, n1 in level.values()))
    return maxdev
for r in (F(6068251, 12800000), F(12, 25), F(49, 100), F(1, 2)):
    md = tree(r, e(r), 300)
    rng = (min(v[0] for k, v in md.items() if k >= 40), max(v[1] for k, v in md.items() if k >= 40))
    rng0 = (min(v[0] for v in md.values()), max(v[1] for v in md.values()))
    report('rho=%.6f: n_F - n_1 over all %d factors of length 40..300 lies in %s; over all lengths 1..300 in %s' % (float(r), sum(2*k+1 for k in md if k >= 40), rng, rng0), max(map(abs, rng)) <= 32)
# 4 ------------------------------------------------------------------------------------------------
rho1 = F(6068251, 12800000); d = F(5557, 1000)*(F(1, 2)-rho1)
report('5.557 (1/2 - rho_1) = %.6f < 0.1441, so ceil(100*that) = %d steps' % (float(d), math.ceil(100*d)), d < F(1441, 10000) and math.ceil(100*d) == 15)
report('1200 + 34 log 2 = %.4f < 1224' % (1200+34*math.log(2)), 1200+34*math.log(2) < 1223.6)
print('time %.0f s' % (time.time()-t0)); print('RESULT: ' + ('as claimed' if ok else 'DEVIATION'))
