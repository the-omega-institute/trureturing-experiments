#!/usr/bin/env python3
"""Second reader: independent check of Theorem 2 (gap edges at rho = 1/2, Section 7 of tribonacci-pair-block-bulk-gaps.md).
1. The 11 energy segments with the arcs of the note, by another method: the four determinants as polynomials in E in Bernstein form on the segment,
   exact rationals, all coefficients of one strict sign.
2. The two counts '7 eigenvalues' by integer Sturm sequences (no rounding).
3. Spectrum in the two small intervals by explicit witnesses: a finitely supported vector psi on sites of a factor of W, integer entries, with
   |(H-Em)psi|^2 < g^2 |psi|^2, Em the midpoint and g half the length.  No eigenvalue count and no Lemma 5 is used.
   numpy/scipy only propose the vector; the inequality is checked in integers.
4. Controls: the same arcs with the energy segment pushed across the edge are not certified.
"""
import sys, time, math
from fractions import Fraction as F
from flint import fmpq, fmpq_poly
import numpy as np
from scipy.linalg import eigh_tridiagonal
SUB = {'A': 'AB', 'B': 'AC', 'C': 'A'}
def sub_word(a, n):
    for _ in range(n): a = ''.join(SUB[c] for c in a)
    return a
ok = True; t0 = time.time()
def report(n, c, x=''):
    global ok; ok &= bool(c); print(('PASS ' if c else 'FAIL ')+n+(' '+x if x else ''), flush=True)
q = lambda x: fmpq(x.numerator, x.denominator)
def dec(s): return F(s)
def certified(E0, E1, a, b, n):
    """single arc [a -> oo -> b], b<a, for all E in [E0,E1], rho=1/2"""
    if not b < a: return False
    Y = fmpq_poly([1, 1]); E = fmpq_poly([q(E0), q(E1)]); Z = fmpq_poly([0])
    M = {c: (E, -Y, Y*q(t2), Z) for c, t2 in (('A', F(1, 16)), ('B', F(1, 4)), ('C', F(1)))}
    D = {c: 1 for c in 'ABC'}
    def mul(P, Q_): return (P[0]*Q_[0]+P[1]*Q_[2], P[0]*Q_[1]+P[1]*Q_[3], P[2]*Q_[0]+P[3]*Q_[2], P[2]*Q_[1]+P[3]*Q_[3])
    for _ in range(n):
        M = {'A': mul(M['B'], M['A']), 'B': mul(M['C'], M['A']), 'C': M['A']}
        D = {'A': D['B']+D['A'], 'B': D['C']+D['A'], 'C': D['A']}
    a, b = q(a), q(b)
    for x in 'ABC':
        m = M[x]; mv = (m[0]+m[1]*a, m[2]+m[3]*a); mw = (-(m[0]+m[1]*b), -(m[2]+m[3]*b))
        dets = (mv[0]*(-b)+mv[1], mv[1]-mv[0]*a, mw[0]*(-b)+mw[1], mw[1]-mw[0]*a)      # det(Mv,w), det(v,Mv), det(Mw,w), det(v,Mw); v=(1,a), w=(-1,-b)
        s = 0
        for d in dets:
            c = d.coeffs()
            if len(c) != D[x]+1: return False
            for z in c:
                t = (z > 0) - (z < 0)
                if t == 0 or (s and t != s): return False
                s = t
    return True
def cover(E0, E1, a, b, n, depth):
    if certified(E0, E1, a, b, n): return 1
    if depth == 0: return 0
    m = (E0+E1)/2; l = cover(E0, m, a, b, n, depth-1)
    if not l: return 0
    r = cover(m, E1, a, b, n, depth-1)
    return l+r if r else 0
SEG = [("-0.6341575", "-0.6340", "0.5", "-0.392", 10), ("-0.6340", "-0.6335", "0.182", "-0.392", 8), ("-0.6335", "-0.632", "-0.17", "-0.39", 8),
       ("-0.632", "-0.628", "-0.25", "-0.39", 8), ("-0.628", "-0.62", "-0.27", "-0.38", 8), ("-0.62", "-0.615", "-0.26", "-0.37", 8),
       ("-0.615", "-0.6125", "-0.26", "-0.37", 8), ("-0.6125", "-0.6119", "-0.255", "-0.365", 8), ("-0.6119", "-0.6117", "-0.253", "-0.367", 8),
       ("-0.6117", "-0.61165", "-0.252", "-0.371", 9), ("-0.61165", "-0.611646", "-0.252", "-0.371", 9)]
report('the 11 segments are contiguous from -0.6341575 to -0.611646', all(p[1] == r[0] or F(p[1]) == F(r[0]) for p, r in zip(SEG, SEG[1:])) and F(SEG[0][0]) == F('-0.6341575') and F(SEG[-1][1]) == F('-0.611646'))
for s in SEG:
    k = cover(F(s[0]), F(s[1]), F(s[2]), F(s[3]), s[4], 6)
    report('E in [%s, %s], arc [%s -> oo -> %s], n = %d' % s, k > 0, '[%d piece(s)]' % k)
half = F(1, 2)
def levels_below_exact(word, r, E):
    qq = math.lcm(E.denominator, (r**2).denominator); Ei = int(E*qq); t2 = {'A': int(r**4*qq*qq), 'B': int(r**2*qq*qq), 'C': qq*qq}
    a, b = 1, Ei; cnt = int(b > 0)
    for c in word:
        a, b = b, Ei*b - t2[c]*a
        assert b != 0; cnt += (a > 0) == (b > 0)
    return cnt
for Ea, Eb, n in ((F('-0.634158'), F('-0.6341575'), 14), (F('-0.611646'), F('-0.611645'), 13)):
    w = sub_word('A', n); c0, c1 = levels_below_exact(w, half, Ea), levels_below_exact(w, half, Eb)
    report('integer Sturm: sigma^%d(A), %d sites: %d levels below %s and %d below %s, difference 7' % (n, len(w)+1, c0, float(Ea), c1, float(Eb)), c1-c0 == 7)
    # witness
    t = np.array([{'A': .25, 'B': .5, 'C': 1.}[c] for c in w]); Em = (Ea+Eb)/2; g = (Eb-Ea)/2
    lam, V = eigh_tridiagonal(np.zeros(len(w)+1), t, select='v', select_range=(float(Ea), float(Eb)))
    ends = V[[0, -1], :]; U, S_, Vt = np.linalg.svd(ends); Nul = Vt[2:].T                # combinations vanishing at both end sites
    R = np.diag(lam-float(Em)) @ Nul; w2, C = np.linalg.eigh(R.T @ R); psi = V @ (Nul @ C[:, 0])
    psi[0] = psi[-1] = 0.0; D = 10**15; v = [int(round(x*D)) for x in psi.tolist()]; v[0] = v[-1] = 0
    # exact: (H-Em)psi with t in units 1/4 and Em = num/den ; rows 0..N-1 (the rows outside vanish because psi is zero at the ends)
    ti = [{'A': 1, 'B': 2, 'C': 4}[c] for c in w]; den = Em.denominator; num = Em.numerator; N = len(v); res = 0
    for j in range(N):
        s = (ti[j-1]*v[j-1] if j else 0) + (ti[j]*v[j+1] if j < N-1 else 0)            # 4*(H v)_j
        res += (s*den - 4*num*v[j])**2                                                 # (4 den ((H-Em)v)_j)^2
    nrm = sum(x*x for x in v)
    good = nrm > 0 and F(res) < (4*den*g)**2*nrm
    report('witness vector on the same chain: |(H-Em)psi| = %.4e |psi| < g = %.1e, so the spectrum meets (%s, %s)' % (math.sqrt(F(res, nrm))/(4*den), float(g), float(Ea), float(Eb)), good)
report('widths: -0.611646+0.6341575 = 0.0225115 and -0.611645+0.634158 = 0.022513', F('-0.611646')+F('0.6341575') == F('0.0225115') and F('-0.611645')+F('0.634158') == F('0.022513'))
report('J_{1/2} = [-0.6329,-0.6129] lies in the interval', F('-0.6341575') < F('-0.6329') and F('-0.6129') < F('-0.611646'))
report('control: last arc on [-0.61165,-0.611645] (contains the claimed bracket of the edge) is not certified', cover(F('-0.61165'), F('-0.611645'), F('-0.252'), F('-0.371'), 9, 5) == 0)
report('control: first arc on [-0.634158,-0.6340] is not certified', cover(F('-0.634158'), F('-0.6340'), F('0.5'), F('-0.392'), 10, 5) == 0)
print('time %.0f s' % (time.time()-t0)); print('RESULT: ' + ('as claimed' if ok else 'DEVIATION'))
