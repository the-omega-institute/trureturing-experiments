#!/usr/bin/env python3
"""One exact certificate for the first pair-block gap on the whole range 0 < rho <= 1/2, independent of the older certificate
tribonacci-pair-block-gaps-certificate.py and of the hand derivation for small rho.  Written by a second reader of the note
tribonacci-pair-block-bulk-gaps.md; no theorem of the note uses it.

Strip: E = -rho + rho^2 (-1/4 - 29/50 rho + 19/100 rho^2 + h), |h| <= 1/25, 0 < rho <= 1/2.
Cone (one arc for the three block types, n = 6): K = [a -> infinity -> b],
    a = -rho + rho^2 (16/5 - 7 rho + 5 rho^2),   b = -rho + rho^2 (17/20 - 11/10 rho + 19/25 rho^2 + 6/5 h).
Claim: M(sigma^n(X)) K in int K for X = A, B, C at every point of the strip.  By Theorem A of the note no bulk operator has spectrum in the strip.

Method: t_a M_a has polynomial entries; det(Mv,w), det(v,Mv), det(Mw,w), det(v,Mw) (v=(1,a), w=(-1,-b), a>b)
are polynomials in (rho,h).  On a rectangle [r0,r1]x[h0,h1] they are written as forms in (X,X'),(Y,Y'), rho = r0 X'+r1 X, h = h0 Y'+h1 Y,
X+X' = Y+Y' = 1.  If all coefficients have one strict sign the determinant has this sign on the closed rectangle.  When r0 = 0, the
coefficients of X^i X'^(d-i) with i < i0 may vanish identically (a factor rho^i0); if all coefficients with i >= i0 have one strict sign the
determinant has this sign for 0 < rho <= r1.  Everything is exact rational arithmetic."""
import sys, time
from fractions import Fraction as F
from flint import fmpq, fmpq_poly
S = 1024
q = lambda x: fmpq(x.numerator, x.denominator)
# polynomials in (rho,h) as dict {(i,j): coefficient}
E_ = {(1, 0): F(-1), (2, 0): F(-1, 4), (3, 0): F(-29, 50), (4, 0): F(19, 100), (2, 1): F(1)}
A_ = {(1, 0): F(-1), (2, 0): F(16, 5), (3, 0): F(-7), (4, 0): F(5)}
B_ = {(1, 0): F(-1), (2, 0): F(17, 20), (3, 0): F(-11, 10), (4, 0): F(19, 25), (2, 1): F(6, 5)}
H = F(1, 25)
def ev(P, r, h): return sum(c*r**i*h**j for (i, j), c in P.items())
ONEX = fmpq_poly([1, 1]); ONEY = fmpq_poly([1]+[0]*(S-1)+[1])
def form(P, box, d=4):                    # form of bidegree (d,1)
    r0, r1, h0, h1 = box; R = fmpq_poly([q(r0), q(r1)]); T = fmpq_poly([q(h0)]+[0]*(S-1)+[q(h1)]); s = fmpq_poly([0])
    for (i, j), c in P.items(): s += q(c)*R**i*ONEX**(d-i)*(T if j else ONEY)
    return s
def mul(P, Q):
    (a, b, c, d), k = P; (e, f, g, h), l = Q
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h), k+l
def blocks(box, n, En):                   # k = number of letters; bidegree (4k, k)
    e = form(En, box); one = ONEX**4*ONEY; Z = fmpq_poly([0]); r2 = form({(2, 0): F(1)}, box); r4 = form({(4, 0): F(1)}, box)
    M = {'A': ((e, -one, r4, Z), 1), 'B': ((e, -one, r2, Z), 1), 'C': ((e, -one, one, Z), 1)}
    for _ in range(n): M = {'A': mul(M['B'], M['A']), 'B': mul(M['C'], M['A']), 'C': M['A']}
    return M
def strict_sign(p, dx, dy, zero_ok):
    """(sign, i0): one strict sign of all coefficients with X-degree >= i0; i0 > 0 only when zero_ok"""
    assert dx < S
    c = p.coeffs(); assert len(c) <= dx+S*dy+1
    c = c+[fmpq(0)]*(dx+S*dy+1-len(c)); i0 = 0
    while zero_ok and i0 <= dx and all(c[i0+S*j] == 0 for j in range(dy+1)): i0 += 1
    s = 0
    for j in range(dy+1):
        for i in range(i0, dx+1):
            x = c[i+S*j]; t = 1 if x > 0 else (-1 if x < 0 else 0)
            if t == 0 or (s and s != t): return 0, i0
            s = t
    return s, i0
def cone_ok(box, n, En, An, Bn, info=None):
    r0, r1, h0, h1 = box; z = r0 == 0
    a, b = form(An, box), form(Bn, box); U = ONEX**4*ONEY
    if strict_sign(a-b, 4, 1, z)[0] != 1: return False            # b < a, so det(v,w) = a-b > 0
    v, w = (U, a), (-U, -b); M = blocks(box, n, En)
    for x in 'CBA':
        (p, q_, r, s), k = M[x]
        mv = (p*v[0]+q_*v[1], r*v[0]+s*v[1]); mw = (p*w[0]+q_*w[1], r*w[0]+s*w[1])
        sg = []
        for d in (mv[0]*w[1]-mv[1]*w[0], v[0]*mv[1]-v[1]*mv[0], mw[0]*w[1]-mw[1]*w[0], v[0]*mw[1]-v[1]*mw[0]):
            t, i0 = strict_sign(d, 4*(k+2), k+2, z)
            if t == 0: return False
            sg.append(t)
            if info is not None: info.append((x, t, i0))
        if len(set(sg)) > 1: return False
    return True
def cover(box, n, En, An, Bn, depth):
    good, bad, st = [], [], [(box, 0)]
    while st:
        bx, d = st.pop()
        if cone_ok(bx, n, En, An, Bn): good.append((bx, d)); continue
        if d >= depth: bad.append((bx, d)); continue
        r0, r1, h0, h1 = bx; m = (r0+r1)/2; st += [((r0, m, h0, h1), d+1), ((m, r1, h0, h1), d+1)]
    return good, bad
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 6; t0 = time.time(); ok = True
    def report(s, c, x=''):
        global ok; ok &= bool(c); print(('PASS ' if c else 'FAIL ')+s+(' '+x if x else '')+'  (%.0f s)' % (time.time()-t0), flush=True)
    # which part of the range works in one piece?
    cuts = [F(0), F(1, 8), F(1, 4), F(3, 8), F(7, 16), F(1, 2)]; total = F(0)
    for r0, r1 in zip(cuts, cuts[1:]):
        good, bad = cover((r0, r1, -H, H), n, E_, A_, B_, 5); total += sum(b[1]-b[0] for b, _ in good)
        report('%s <= rho <= %s, |h| <= 1/25, n=%d' % (r0, r1, n) if r0 else '0 < rho <= %s, |h| <= 1/25, n=%d' % (r1, n), not bad,
               '[%d rectangle(s), max depth %d; not certified: %s]' % (len(good), max([d for _, d in good], default=-1), [(float(b[0]), float(b[1])) for b, _ in bad][:6]))
    report('the certified rectangles add up exactly to 0 < rho <= 1/2', total == F(1, 2))
    print('RESULT: '+('whole range certified' if ok else 'NOT certified'))
