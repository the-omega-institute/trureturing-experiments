#!/usr/bin/env python3
"""Second reader, part 8b (exact): the limit law of the graphs of class H that approach q_s, and the facts needed to reach the tables exactly.

Six points: hidden h_a,h_b,h_c and terminals a,b,c; edges h_t t = (2,1,0); one factor 1 + s [h_a = h_b = h_c]; for every terminal t one factor
1 + p [t = h_u = h_v], u, v the other two.  (These are the limits of the four cliques, see review.md 2.3.)
All ray assignments with h_a = 0 (symmetry) are summed in integers, sorted by which of the four events hold; this gives Z, Lambda, M, q as
polynomials in s, p.
Checked, all exactly:
  1. the four polynomials of the archived note (Lemma 2);
  2. elimination of s from Lambda = 1/25, M = 1/100: the cubic 288p^3-2255p^2+7625p-2250, irreducible, one real root p*, and s* > 0;
  3. at (s*, p*) the reading is q_s in Q(p*), and its minimal polynomial is the cubic of the archived note;
  4. the Jacobian of (s,p) -> (Lambda, M) at (s*, p*) is a nonzero element of Q(p*);
  5. the numbers and identities used for one clique: sums of squares 1/12 < 37/44 at the two kinds of maxima, the limit factors F_1, F_2, F_3.
Control that must fail: --break=kernel ((2,1,1) in place of (2,1,0) edges).
Last line: RESULT: as stated / RESULT: FAILED
"""
import sys, time
from fractions import Fraction as Fr
from sympy import Poly, Rational, factor_list, resultant, symbols, invert
BREAK = next((a[8:] for a in sys.argv[1:] if a.startswith('--break=')), ''); OK = True; T0 = time.time()
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)
co = [r // 4 for r in range(12)]
K = [[2 if r == t else (1 if co[r] != co[t] else (1 if BREAK == 'kernel' else 0)) for t in range(12)] for r in range(12)]
NB = [[t for t in range(12) if K[r][t]] for r in range(12)]
s, p, q = symbols('s p q')
# ---- 1. sum over the rays; h_a = 0 fixed (the symmetry group of the kernels is transitive on the rays)
cnt = {}
for hb in range(12):
    for hc in range(12):
        eS = int(hb == 0 and hc == 0)
        for a in NB[0]:
            wa = K[0][a]; pa = int(a == hb == hc)
            for b in NB[hb]:
                wb = wa * K[hb][b]; pb = pa + int(b == 0 == hc); same_ab = a == b; coset_ab = co[a] == co[b]
                for c in NB[hc]:
                    w = wb * K[hc][c]; e = (eS, pb + int(c == 0 == hb))
                    d = cnt.setdefault(e, [0] * 8); d[0] += w
                    for i, (x, y) in enumerate(((a, b), (a, c), (b, c))):
                        if x == y: d[1 + i] += w
                        elif co[x] == co[y]: d[4 + i] += w
                    if co[a] == co[b] == co[c] and a != b and a != c and b != c: d[7] += w
def poly(i): return Poly(sum(d[i] * (1 + s) ** e[0] * (1 + p) ** e[1] for e, d in cnt.items()), s, p)
Z = poly(0); S0 = [poly(1 + i) for i in range(3)]; S2 = [poly(4 + i) for i in range(3)]; Q = poly(7)
check('the three pairs of terminals have the same law', S0[0] == S0[1] == S0[2] and S2[0] == S2[1] == S2[2], '%.0f s' % (time.time() - T0))
L3 = 3 * S0[0] - S2[0]; M2 = 3 * (S0[0] + S2[0]) - Z                                         # 3 Z Lambda, 2 Z M
Zn = Poly(18000 + 125 * s + 375 * p + 75 * s * p + (15 * p ** 2 + p ** 3) * (1 + s), s, p)
NL = Poly(5 * s + 55 * p + 11 * s * p + (7 * p ** 2 + p ** 3) * (1 + s), s, p); NM = Poly(5 * s - 45 * p - 9 * s * p + (3 * p ** 2 + p ** 3) * (1 + s), s, p); NQ = Poly(750 + 6 * s, s, p)
check('1. Z, Lambda, M, q are the four polynomials of Lemma 2 (up to one common constant)', L3 * Zn == 3 * NL * Z and M2 * Zn == 2 * NM * Z and Q * Zn == NQ * Z)
# ---- 2. elimination
eL = 25 * L3 - 3 * Z; eM = 50 * M2 - Z                                                       # Lambda = 1/25 ; M = 1/100
R = resultant(eL.as_expr(), eM.as_expr(), s); fac = factor_list(R, p)[1]
C = Poly(288 * p ** 3 - 2255 * p ** 2 + 7625 * p - 2250, p)
check('2. resultant in s: factors', True, ', '.join('(%s)^%d' % (f, k) for f, k in fac))
check('   the only factor with a root in p > 0 is the cubic', any(Poly(f, p) == C for f, _ in fac) and all(Poly(f, p) == C or (Poly(f, p).count_roots(0, None) == 0) for f, _ in fac))
check('   the cubic is irreducible and has exactly one real root, in (0,1)', C.is_irreducible and C.count_roots() == 1 and C.count_roots(0, 1) == 1)
ns, ds = Poly(2250 - 100 * p, p), Poly(p * (3 * p + 5) * (p + 5), p)
S = ((ns - ds) * Poly(invert(ds, C), p)).rem(C)                                              # s* as an element of Q(p*)
def at(P):                                                                                   # value of a polynomial in s, p at (s*, p*)
    out = Poly(0, p); P = Poly(P, s, p)
    for (i, j), c in P.terms(): out = (out + Poly(c, p) * S ** i * Poly(p, p) ** j).rem(C)
    return out
check('   both tables hold exactly at (s*, p*)', at(eL).is_zero and at(eM).is_zero)
lo, hi = C.refine_root(*C.intervals()[0][0], eps=Rational(1, 10 ** 40))
check('   s* > 0', (2250 - 100 * hi) / (hi * (3 * hi + 5) * (hi + 5)) > 1, 'p* = %.15f  s* = %.12f' % (float(lo), float((2250 - 100 * lo) / (lo * (3 * lo + 5) * (lo + 5)) - 1)))
# ---- 3. reading
qs = (at(Q) * Poly(invert(at(Z), C), p)).rem(C); QS = Poly(Rational(91932, 554415625) * p ** 2 - Rational(141839, 106447800) * p + Rational(14457173, 354826000), p)
check('3. the reading at (s*, p*) is the element q_s of Q(p*) used in the cubic certificate', qs == QS, 'q_s = %.18f' % float(qs.eval(lo)))
mp = Poly(resultant(C.as_expr(), q - QS.as_expr(), p), q).primitive()[1]; mp = mp if mp.LC() > 0 else -mp
check('   its minimal polynomial is the cubic of the archived note', [int(x) for x in mp.all_coeffs()] == [266119500000000, -30120889000000, 1135087723625, -14242857588], str(mp.as_expr()))
# ---- 4. Jacobian of (Lambda, M), as an element of Q(p*); (N/Z)' = (N' Z - N Z')/Z^2
def dq(N, v): return N.diff(v) * Z - N * Z.diff(v)
J = at(dq(L3, s) * dq(M2, p) - dq(L3, p) * dq(M2, s)); Zv = at(Z)
check('4. Jacobian at (s*, p*) is not zero', not J.is_zero, 'value %.4e' % float(J.eval(lo) / (6 * Zv.eval(lo) ** 4)))
# ---- 5. numbers for one clique
o = [Fr(11, 12)] + [Fr(1, 132)] * 11
check('5. ordered maxima: coordinates 11/12 and 1/132, sum 1, sum of squares 37/44 > 1/12, difference 10/11', sum(o) == 1 and sum(x * x for x in o) == Fr(37, 44) > Fr(1, 12) and o[0] - o[1] == Fr(10, 11))
# one clique in the limit: x_j outer points, E = e^{10c/11}, A = (mass of the ordered phase)/(mass of the uniform phase) times a constant.
# F_1 = 1 + A(3E+9), F_2 = 1 + A(E^2+E+10), F_3 = 1 + A(E^3+11): sum over the 12 ordered maxima of E^(number of outer points on its ray)
E, A = symbols('E A', positive=True)
def F(rays): return 1 + A * sum(E ** sum(x == r for x in rays) for r in range(12))
F1, F2, F3 = F((0, 4, 8)), F((0, 0, 4)), F((0, 0, 0))
check('   limit factors of one clique', (F1 - 1 - A * (3 * E + 9)).expand() == 0 and (F2 - 1 - A * (E ** 2 + E + 10)).expand() == 0 and (F3 - 1 - A * (E ** 3 + 11)).expand() == 0)
# d/dA of F_3/F_1 has the sign of (E^3+11)-(3E+9) = (E-1)^2 (E+2) > 0 ; F_3 <= T F_1 forces A (E^3+11-T(3E+9)) <= T-1, so A E^2 -> 0 and F_2/F_1 -> 1
check('   F_3/F_1 increases with A: (E^3+11)-(3E+9) = (E-1)^2 (E+2)', ((E ** 3 + 11) - (3 * E + 9) - (E - 1) ** 2 * (E + 2)).expand() == 0)
check('   F_2 >= F_1: (E^2+E+10)-(3E+9) = (E-1)^2', ((E ** 2 + E + 10) - (3 * E + 9) - (E - 1) ** 2).expand() == 0)
print('       %.0f s' % (time.time() - T0)); print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
