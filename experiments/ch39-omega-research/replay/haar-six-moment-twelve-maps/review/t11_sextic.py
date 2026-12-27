"""The second proof of non-existence in theorem B, stated without averaging and without any table.
For h = sigma(g) there are three families of sextic forms F(q) whose coefficients are integer polynomials in g:
  F1_g  (every g)          F1_g(x ybar) = 0 for all 100 ordered pairs of labels in U + {g, sigma g}, mean over the sphere  C1 N^4 (p1^2+p2^2+p3^2+p4^2)^2, C1 > 0
  F2_g  (g = (s,x,x,0))    same vanishing,                                                                mean  C2 N,  C2 != 0
  F3    (g in U)           same vanishing,                                                                mean  C2
A law p gives  mean F = sum p(x,y) F(x ybar)/|x ybar|^6 = 0, so F1 forces p1 = ... = p4 = 0, F2 and F3 exclude the line and U.
Used from other files: quaternion multiplication and Haar moments (q190), the coefficients in cert190.txt and their symmetrised expansion (t1_lib).  Everything is re-verified here from the definition of a law."""
import os, sys, random
from q190 import *
import t1_lib
R = Report(); HERE = os.path.dirname(os.path.abspath(__file__)); N = NN; a, b, c, d = G
# ---- quartic forms in q, from the table of section 9.3 (functions), written with A = |q|^2 R_q
def funcs(q):
    A = [[lift(x) for x in r] for r in Mmat(q)]; m = lift(norm(q)); Pi = lambda i, j: A[UP1[i]][UP2[j]]*A[UP2[i]][UP1[j]]; s = lambda i, j: A[i][j]*A[i][j]
    return {'a1': m*(A[0][0] + A[1][1]), 'a4': m*(A[0][2] + A[2][0] - A[1][2] - A[2][1]), 'c1': Pi(0, 0) + Pi(1, 1), 'c2': Pi(2, 2), 'c3': Pi(0, 1) + Pi(1, 0), 'c4': Pi(0, 2) + Pi(2, 0) - Pi(1, 2) - Pi(2, 1),
            'f1': s(2, 2) + m*A[2][2], 'f2': s(0, 0) + s(1, 1) - 2*s(2, 2), 'f3': m*(A[0][1] + A[1][0]) + s(2, 2) - m*m, 'e1': A[2][0]*A[2][1], 'e2': A[0][1]*A[0][2] - A[1][2]*A[1][0], 'e3': A[1][1]*A[1][2] - A[0][2]*A[0][0]}
KEYS = ['a1', 'a4', 'c1', 'c2', 'c3', 'c4', 'f1', 'f2', 'f3', 'e1', 'e2', 'e3']
def fsym(q):
    """(q1+q2)^2 times the sum of the functions over q, qbar, sigma q, sigma qbar"""
    q = tuple(lift(x) for x in q); w = (q[1] + q[2])**2
    if w == 0: return dict.fromkeys(KEYS, PZ)
    T_ = [funcs(x) for x in (q, conj(q), sigma(q), sigma(conj(q)))]; return {k: w*(T_[0][k] + T_[1][k] + T_[2][k] + T_[3][k]) for k in KEYS}
mean = {k: sum((Fraction(v)*haar_mono(m) for m, v in pdict(e).items()), Fraction(0)) for k, e in fsym(G).items()}      # here a,b,c,d play the role of q
C0 = mean['c2']; R('means of the twelve sextic forms: c2: %s, c3: %s, all others 0' % (C0, mean['c3']), C0 != 0 and mean['c3'] == -2*C0 and all(mean[k] == 0 for k in KEYS if k not in ('c2', 'c3')))
def addresses(g, h):
    lab = [tuple(lift(z) for z in x) for x in U] + [tuple(lift(z) for z in g), tuple(lift(z) for z in h)]; return [tuple(lift(z) for z in mul(x, conj(y))) for x in lab for y in lab]
def vanish(coef, g, h):
    seen = {}; ok = True
    for q in addresses(g, h):
        k = tuple(str(z) for z in q)
        if k not in seen:
            f = fsym(q); t = PZ
            for r, y in coef.items():
                if f[r] != 0: t = t + y*f[r]
            seen[k] = t == 0
        ok = ok and seen[k]
    return ok, len(seen)
# ---- F1
unpack = lambda q: (q & 255, q >> 8 & 255, q >> 16 & 255, q >> 24)
lines = [l.split() for l in open(os.path.join(HERE, 'cert190.txt')) if l.strip() and l[0] != '#']; mult = int(lines[0][1]); Y = t1_lib.expand([(l[0], tuple(int(x) for x in l[1:5]), int(l[5])) for l in lines[1:]])
y = {k: CTX.from_dict({unpack(q): v for q, v in Y[k].items() if v}) for k in KEYS}; coef = {k: (y[k] if k in ('a1', 'a4') else N*y[k])*(2 if k[0] == 'e' else 1) for k in KEYS}      # a row is 1/4 of the orbit sum, for e1, e2, e3 it is 1/2 (b3_quartic.py)
p1 = a*d*(a*a - d*d) + b*c*(b*b - c*c); p2 = b*c*(b*b - c*c) - a*d*(a*a - d*d); p3 = a**3*(b - c) - a*(b**3 - c**3) + d*(b**3 + c**3) - d**3*(b + c); p4 = a*(b*c + d*d)*(b - c) + d*(b*c - a*a)*(b + c)
R('F1: coefficients are homogeneous of degree 24 in g', all(len({sum(m) for m in pdict(e)} - {24}) == 0 for e in coef.values()))
ok, n1 = vanish(coef, G, sigma(G)); R('F1_g vanishes identically in g at all 100 addresses of U + {g, sigma(g)} (%d different)' % n1, ok)
ok, n2 = vanish(coef, G, mul(sigma(G), K)); R('F1_g vanishes identically in g at all 100 addresses of U + {g, sigma(g)k} (%d different): the second type needs no transport' % n2, ok)
R('mean of F1_g = C1 N^4 (p1^2+p2^2+p3^2+p4^2)^2 with C1 = m * %s' % C0, coef['c2'] - 2*coef['c3'] == mult*N**4*(p1**2 + p2**2 + p3**2 + p4**2)**2 and mult*C0 != 0)
# ---- the same with p1^4, ..., p4^4 separately: no sum of squares, so valid for complex g with N != 0 as well
info, sols = t1_lib.solve_targets(22, [N**3*q**4 for q in (p1, p2, p3, p4)]); oks = []
for (m_, ent), q in zip(sols, (p1, p2, p3, p4)):
    Yi = t1_lib.expand(ent); ci = {k: CTX.from_dict({unpack(u_): v for u_, v in Yi[k].items() if v})*(1 if k in ('a1', 'a4') else N)*(2 if k[0] == 'e' else 1) for k in KEYS}
    oks.append(m_ != 0 and vanish(ci, G, sigma(G))[0] and vanish(ci, G, mul(sigma(G), K))[0] and ci['c2'] - 2*ci['c3'] == m_*N**4*q**4)
R('four more families, one for each p_i: they vanish at all addresses (both types), means C N^4 p_i^4 with C != 0', all(oks), oks)
# ---- F2
s, x = a, b; g2 = (s, x, x, PZ); n = s*s + 2*x*x; co2 = {'c2': n, 'f1': 4*x*x - s*s, 'f2': -2*s*s, 'e1': -4*n}
ok, _ = vanish(co2, g2, sigma(g2)); ok2, _ = vanish(co2, g2, mul(sigma(g2), K)); R('F2 = (q1+q2)^2 [N c2 + (4x^2-s^2) f1 - 2 s^2 f2 - 4 N e1] vanishes at all addresses for g = (s,x,x,0), identically in s, x (both types); mean = %s N' % C0, ok and ok2)
# ---- F3
R('F3 = (q1+q2)^2 c2 vanishes at all addresses for the eight g in U (both types); mean = %s' % C0, all(vanish({'c2': PO}, g, h)[0] for g in U for h in (sigma(g), mul(sigma(g), K))))
# ---- transport between the four lines: tau, rho, kappa, sigma act on the label set by unit maps
lab = lambda g: {canon(z) for z in U} | {canon(g), canon(sigma(g))}
rnd = random.Random(3); okt = True
for _ in range(200):
    g = tuple(rnd.randint(-9, 9) for _ in range(4))
    if not any(g): continue
    okt &= lab(sigma(g)) == lab(g)                                                       # the same set
    t = lambda q: mul(mul(K, q), conj(K)); okt &= {canon(t(z)) for z in lab(g)} == lab(mul(mul(K, g), conj(K)))      # conjugation by k: tau = k g k^-1 up to sign
    okt &= {canon(mul(z, K)) for z in lab(g)} == {canon(z) for z in U} | {canon(mul(g, K)), canon(mul(sigma(g), K))}
R('sigma preserves the label set, conjugation by k carries it to that of tau(g)', okt and tuple(mul(mul(K, G), conj(K))) == (a, -b, -c, d))
gk = mul(G, K); gi = mul(G, I); R('right factors: sigma(gk) = -sigma(g)k, sigma(gi) = -sigma(g)k i (as rays), so g -> gk keeps the type and g -> gi exchanges the two types',
    all(all(u_ == -v_ for u_, v_ in zip(sigma(gk), mul(sigma(G), K))) for _ in (0,)) and all(all(u_ == s_*v_ for u_, v_ in zip(sigma(gi), mul(mul(sigma(G), K), I))) for s_ in ((-1,) if sigma(gi)[0] == -mul(mul(sigma(G), K), I)[0] else (1,))))
# ---- the zero set is the one of t9_proof.py; at eU the forms F1 give nothing, and a law exists there
R('at the eight rays of eU: p1 = ... = p4 = 0', all(subst(p, mul(E, z)) == 0 for z in U for p in (p1, p2, p3, p4)))
# ---- controls
R('control: F1 does not vanish at the addresses of U + {g, i g i^-1} (one of the nine maps of the archived theorem)', not vanish(coef, G, mul(mul(I, G), conj(I)))[0])
R('control: F1 does not vanish at the addresses of U + {g, sigma(g)i} (not an involution)', not vanish(coef, G, mul(sigma(G), I))[0])
R('control: F2 does not vanish for g = (s,x,-x,0)', not vanish(co2, (s, x, -x, PZ), sigma((s, x, -x, PZ)))[0])
R('control: F1 with one coefficient changed', not vanish({**coef, 'e1': coef['e1'] + a**24}, G, sigma(G))[0]); R('control: F2 with 4x^2+s^2 instead of 4x^2-s^2', not vanish({**co2, 'f1': 4*x*x + s*s}, g2, sigma(g2))[0])
R.end()
