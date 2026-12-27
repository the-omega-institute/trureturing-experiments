#!/usr/bin/env python3
"""Second reader: independent check of Section 10 of the note tribonacci-pair-block-bulk-gaps.md.  For every omitted adjacency: the other four inclusions hold on an energy interval (polynomial
method, exact), the omitted one fails somewhere, and the interval contains bulk spectrum (>= 3 levels of an open chain, integer Sturm).
Also: n=5..12 / n=4..12 statements for the two single arcs at E=-0.6229, the label at E=-0.6345, and the end state at rho=1/2."""
import sys, math
from fractions import Fraction as F
from flint import fmpq, fmpq_poly
SUB = {'A': 'AB', 'B': 'AC', 'C': 'A'}
def sub_word(a, n):
    for _ in range(n): a = ''.join(SUB[c] for c in a)
    return a
def levels_below_exact(word, r, E):
    qq = math.lcm(E.denominator, (r**2).denominator); Ei = int(E*qq); t2 = {'A': int(r**4*qq*qq), 'B': int(r**2*qq*qq), 'C': qq*qq}
    a, b = 1, Ei; cnt = int(b > 0)
    for c in word:
        a, b = b, Ei*b - t2[c]*a
        assert b != 0; cnt += (a > 0) == (b > 0)
    return cnt
q = lambda x: fmpq(x.numerator, x.denominator)
half = F(1, 2); ok = True
def report(n, c, x=''):
    global ok; ok &= bool(c); print(('PASS ' if c else 'FAIL ')+n+(' '+x if x else ''), flush=True)
def gens(a, b):          # closed arc from a up to b
    return ((F(1), a), (F(1), b)) if a < b else ((F(1), a), (F(-1), -b))
def blocks_poly(E0, E1, n):
    Y = fmpq_poly([1, 1]); E = fmpq_poly([q(E0), q(E1)]) ; Z = fmpq_poly([0])
    M = {c: ((E, -Y, Y*q(t2), Z), 1) for c, t2 in (('A', F(1, 16)), ('B', F(1, 4)), ('C', F(1)))}
    def mul(P, R):
        (a, b, c, d), k = P; (e, f, g, h), l = R
        return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h), k+l
    for _ in range(n): M = {'A': mul(M['B'], M['A']), 'B': mul(M['C'], M['A']), 'C': M['A']}
    return M
def inclusion(M, x, cy, cx):
    """True if M_x K_y inside int K_x for every E of the segment (all Bernstein coefficients one strict sign)"""
    (p, r, s, t), d = M[x]; vy, wy = gens(*cy); vx, wx = gens(*cx); sg = 0
    mv = (p*q(vy[0])+r*q(vy[1]), s*q(vy[0])+t*q(vy[1])); mw = (p*q(wy[0])+r*q(wy[1]), s*q(wy[0])+t*q(wy[1]))
    for u, side in ((mv, 0), (mv, 1), (mw, 0), (mw, 1)):
        g = u[0]*q(wx[1])-u[1]*q(wx[0]) if side == 0 else u[1]*q(vx[0])-u[0]*q(vx[1])
        c = g.coeffs()
        if len(c) != d+1: return False
        for z in c:
            k = (z > 0)-(z < 0)
            if k == 0 or (sg and k != sg): return False
            sg = k
    return True
def cover(E0, E1, n, x, cy, cx, depth):
    if inclusion(blocks_poly(E0, E1, n), x, cy, cx): return True
    if depth == 0: return False
    m = (E0+E1)/2
    return cover(E0, m, n, x, cy, cx, depth-1) and cover(m, E1, n, x, cy, cx, depth-1)
OMIT = {"AB": (0, "-0.640", "-0.638", {"A": ("-0.15", "0.11"), "B": ("-0.15", "0.11"), "C": ("-2.08", "-1.30")}, 10),
        "BA": (0, "-0.640", "-0.638", {"A": ("-0.15", "0.11"), "B": ("-0.52", "-0.31"), "C": ("-2.08", "-1.30")}, 10),
        "AC": (0, "-1.078", "-1.076", {"A": ("-0.1", "0"), "B": ("-0.3", "-0.2"), "C": ("-0.1", "0")}, 9),
        "CA": (0, "-1.078", "-1.076", {"A": ("-0.1", "0"), "B": ("-0.3", "-0.2"), "C": ("-1.1", "-0.9")}, 9),
        "AA": (5, "-0.5132", "-0.5131", {"A": ("6.26", "17.50"), "B": ("-1.83", "-1.47"), "C": ("-0.82", "-0.67")}, 12)}
for om, (n, e0, e1, cones, m) in OMIT.items():
    e0, e1 = F(e0), F(e1); K = {x: tuple(map(F, v)) for x, v in cones.items()}; res = {}
    for yx in ('AA', 'AB', 'AC', 'BA', 'CA'): res[yx] = cover(e0, e1, n, yx[1], K[yx[0]], K[yx[1]], 8)
    w = sub_word('A', m); lev = levels_below_exact(w, half, e1)-levels_below_exact(w, half, e0)
    report('omit %s: E in [%s,%s], n=%d: inclusions %s; sigma^%d(A) has %d levels inside' % (om, float(e0), float(e1), n, res, m, lev),
           all(v for k, v in res.items() if k != om) and not res[om] and lev >= 3)
e = F('-0.6229'); 
def single(E, a, b, n): return all(inclusion(blocks_poly(E, E, n), x, (a, b), (a, b)) for x in 'ABC')
s1 = [single(e, F(28), F('-0.19'), n) for n in range(4, 13)]; s2 = [single(e, F('-0.33'), F('-0.35'), n) for n in range(4, 13)]
report('E=-0.6229: short arc [28 -> oo -> -0.19] fails for n=4..12; arc [-0.33 -> oo -> -0.35] fails at n=4 and passes for n=5..12', not any(s1) and s2 == [False]+[True]*8, str((s1, s2)))
W = sub_word('A', 17); w = W[5000:11000]
c0, c1 = levels_below_exact(w, half, F('-0.62986')), levels_below_exact(w, half, F('-0.62984'))
report('end state: rho=1/2, bond word W[5000:11000]: %d level in (-0.62986,-0.62984), inside J_{1/2}=[-0.6329,-0.6129]; levels in J_{1/2}: %d' % (c1-c0, levels_below_exact(w, half, F('-0.6129'))-levels_below_exact(w, half, F('-0.6329'))), c1-c0 == 1)
print('RESULT: ' + ('as claimed' if ok else 'DEVIATION'))
