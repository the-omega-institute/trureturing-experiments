"""Second reading, part D: exact checks of the reduction step of theorem 3 in the review.
 1. For random symmetric p on the 121 pairs (weight 0 on the new-new pairs with e_x != e_x') the block functionals of the
    84 equations equal the expressions in b_{x,m}, b'_x, t stated in the review.
 2. For random symmetric LAWS the numbers hat b_{x,m} solve (1)-(4) of the note.
 3. For every law (symmetric or not) the total weight of g_x h^m K and its inverse (m != 0) and of {g_x j, g_x k} is fixed:
    2 b_{x,m} and b_{x,0} with b the closed form.  Shown by exact sextic forms with values 0 and 1 on the address rays.
 With --write the form for the coset g_1 h^2 K of example 1 is stored in f_01_13_10_10.json (nothing else is written).
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, os, json, random
from fractions import Fraction as Fr
from itertools import product, permutations
from base import *
from harm import *
from closed_form import W, om, qs, coset_weights, ISQRT3
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
random.seed(1961)
Q4 = lambda g: (g[0], g[1], 0, 0)
lab = lambda g, e: ray(qmul(Q4(g), HP[e]))
_c = {}
def blocks(r):
    """anti-linear part of E -> E (element of Q(omega)), E -> f as (value on E1, on E2), v -> v, v -> w, R11, P, f -> f"""
    if r in _c: return _c[r]
    D2 = Dmat(2, r); D3 = Dmat(3, r); R = rot(r)
    # E1 -> 1, E2 -> (1+2w)/3 = i/sqrt3 (scale sqrt3): images of 1 and of i/sqrt3
    im1 = W(D2[0][0]) + ISQRT3 * (D2[1][0] / 3); im2 = W(D2[0][1]) + ISQRT3 * (D2[1][1] / 3)
    # map z -> A z + B conj z: im1 = A + B, im2 = (A - B) i/sqrt3 -> A - B = im2 * (-i sqrt3) ; i sqrt3 = 1+2w
    amb = im2 * ISQRT3 * Fr(-1); B = (im1 - amb) * Fr(1, 2); A = (im1 + amb) * Fr(1, 2)
    v = dict(A=A, B=B, Ef=(D2[2][0], D2[2][1]), vv=D3[0][0], vw=D3[1][0], R11=R[0][0], P=R[1][1]*R[2][2] + R[1][2]*R[2][1], ff=D2[2][2])
    _c[r] = v; return v
ANG = [(2, 1), (3, 1), (1, 2), (3, 2), (4, 1), (4, 3), (12, 5), (2, -1), (3, -2)]
check('f -> f coefficient is P = R22 R33 + R23 R32', all(blocks(lab(g, e))['P'] == blocks(lab(g, e))['ff'] for g in ANG for e in range(3)) and all(blocks(ray(q))['P'] == blocks(ray(q))['ff'] for q in ((1, 2, 3, 4), (2, -1, 0, 5), (1, 1, 3, -2))))
sig = blocks(lab((2, 1), 0)); SW = 1 if sig['vw'] == qs((2, 1))[1] else -1        # sign sigma'
# the table of section 4.3 of the review, ray by ray (sigma = +1 in this orientation, sigma' = SW)
def table_ok(r, B, two_q, c, vw, r11p):
    v = blocks(r); return v['B'] == B and 1 - v['vv'] == two_q and v['Ef'] == (Fr(3, 2) * c.b, c.re()) and v['vw'] == vw and v['R11'] - v['P'] == r11p
tab = True
for g in ANG:
    q, s_ = qs(g)
    for m in range(3):
        for k, eta in ((ONE, 1), (I, 1), (J, -1), (K_, -1)):
            a = ray(qmul(qmul(Q4(g), HP[m]), k)); r11p = 2 * eta * q if m == 0 else 0
            tab &= table_ok(a, om(-m) * q, 2 * q, om(m) * s_, SW * s_, r11p)
            tab &= table_ok(ray(qbar(a)), om(-m) * q, 2 * q, W(-eta * s_) if m == 0 else W(0), -SW * eta * s_ if m == 0 else 0, r11p)
    tab &= table_ok(ray(Q4(g)), W(q), 2 * q, W(s_), SW * s_, 2 * q)                          # rotation about i
for m in range(3):
    for k in KLEIN: tab &= table_ok(ray(qmul(HP[m], k)), W(0), 0, W(0), 0, 0)                  # T
check('table of section 4.3 ray by ray: g h^m k and inverses, rotations about i, T (nine angles)', tab)
def expressions(gs, es, p, labels):
    """b_{x,m}, b'_x, t from p"""
    b = [dict() for _ in range(3)]; bp = [Fr(0)] * 3; t = Fr(0); S = Fr(0)
    for x in range(3):
        for u in range(8):
            r = address(labels[8 + x], labels[u])
            for m in range(3):
                for k, eta in ((ONE, 1), (I, 1), (J, -1), (K_, -1)):
                    if ray(qmul(qmul(Q4(gs[x]), HP[m]), k)) == r:
                        assert m != es[x]
                        b[x][m] = b[x].get(m, Fr(0)) + p[(8 + x, u)]
                        if m == 0: bp[x] += eta * p[(8 + x, u)]
        for y in range(3):
            if y != x and es[x] == es[y]:
                g = qmul(Q4(gs[x]), qbar(Q4(gs[y])))[:2]; t += p[(8 + x, 8 + y)] * qs(g)[0]; S += p[(8 + x, 8 + y)]
    return b, bp, t, S
good = {k: True for k in ('A', 'E', 'M', 'F', 'W', 'R')}
trials = 0
for es in list(product(range(3), repeat=3)):
    for _ in range(3):
        gs = [random.choice(ANG) for _ in range(3)]; labels = list(OLD) + [lab(g, e) for g, e in zip(gs, es)]
        p = {}
        for x in range(11):
            for y in range(x, 11):
                w = Fr(random.randint(-9, 9), random.randint(1, 5))
                if x >= 8 and y > x and es[x - 8] != es[y - 8]: w = Fr(0)
                p[(x, y)] = p[(y, x)] = w
        tot = {}; EE = [Fr(0), Fr(0)]; B = W(0); mass = Fr(0); vv = vw = r11 = P = Fr(0)
        for (x, y), w in p.items():
            v = blocks(address(labels[x], labels[y])); mass += w; B = B + v['B'] * w; EE[0] += w * v['Ef'][0]; EE[1] += w * v['Ef'][1]
            vv += w * v['vv']; vw += w * v['vw']; r11 += w * v['R11']; P += w * v['P']
        b, bp, t, S = expressions(gs, es, p, labels); q, s = zip(*(qs(g) for g in gs))
        beta = [sum((om(m) * w for m, w in b[x].items()), W(0)) for x in range(3)]; Bx = [sum(b[x].values()) for x in range(3)]
        want = W(t)
        for x in range(3): want = want + beta[x].conj() * (2 * q[x])
        good['A'] &= (B == want)
        good['M'] &= (mass - vv == 4 * sum(q[x] * Bx[x] for x in range(3)) + 2 * t)
        # E -> f: value on zeta is sigma * sum s_x Im((beta_x - b'_x) zeta); stored scale sqrt3: E1 = sqrt3, E2 = i  -> Im(c sqrt3) and Im(c i) = Re c
        c = W(0)
        for x in range(3): c = c + (beta[x] - W(bp[x])) * s[x]
        # E1: sqrt3 * Im c = sqrt3 * (sqrt3/2) c.b = 3/2 c.b ; E2: Re c
        good['E'] &= (EE[0] == Fr(3, 2) * c.b and EE[1] == c.re())
        good['W'] &= (vw == SW * sum(s[x] * (Bx[x] - bp[x]) for x in range(3)))
        good['R'] &= (r11 - P == 4 * sum(q[x] * bp[x] for x in range(3)) + 2 * t)
        trials += 1
check('E -> E antilinear part = sum 2 q_x conj(beta_x) + t', good['A'], '%d random symmetric p, all 27 patterns e' % trials)
check('mass - (v,v) entry = 4 sum q_x B_x + 2 t', good['M'])
check("E -> f = sigma sum s_x Im((beta_x - b'_x) zeta)", good['E'])
check("v -> w = sigma' sum s_x (B_x - b'_x)", good['W'])
check("R11 - P = 4 sum q_x b'_x + 2 t", good['R'])
# 2, 3 ----------------------------------------------------------------------------------------------------------------
def coset(x, m, gs): return [ray(qmul(qmul(Q4(gs[x]), HP[m]), k)) for k in KLEIN]
def sextic_with_values(A, val):
    """exact sextic form (84 rational coefficients) with prescribed values on the address rays, or None"""
    M = [moment_vector(r) for r in A]
    cons, rk, w, free = solve_exact([[M[i][t] for i in range(len(A))] for t in range(84)], val)
    return w if cons else None
sets = [([(12, 5), (4, 3), (4, -3)], (0, 1, 2)), ([(4, 3), (4, -3), (12, 5)], (0, 1, 2)), ([(2, 1), (3, 1), (3, 2)], (2, 0, 1)), ([(21, 20), (21, -20), (4, 3)], (1, 2, 0)),
        ([(-5, 12), (4, 3), (3, 4)], (0, 1, 2))]                                 # the last one: representatives not covered by the scan of the note
allg = True; neg = True; store = None
for gs, es in sets:
    labels = list(OLD) + [lab(g, e) for g, e in zip(gs, es)]; A = address_rays(labels); cf = coset_weights(gs, es)
    for x in range(3):
        for m, val in cf['b'][x].items():
            if m == 0: S = {ray(qmul(Q4(gs[x]), J)), ray(qmul(Q4(gs[x]), K_))}; target = val
            else: C = coset(x, m, gs); S = set(C) | {ray(qbar(r)) for r in C}; target = 2 * val
            F = sextic_with_values(A, [Fr(1) if r in S else Fr(0) for r in A])
            g = F is not None and sum(c * h for c, h in zip(F, HAAR)) == target and all(sum(c * v for c, v in zip(F, moment_vector(r))) == (1 if r in S else 0) for r in A)
            allg &= g
            if (gs, es) == sets[0] and (x, m) == (0, 2): store = (F, target, len(S))
    neg &= min(v for x in range(3) for v in cf['b'][x].values()) < 0
check('for each of the six cosets of %d label sets: an exact sextic form equal to 1 on its 8 (or 2) rays, 0 on all other address rays, Haar mean 2 b (or b)' % len(sets), allg)
check('so every law gives these rays the total weight 2 b (or b); some b is negative, hence no nonnegative law', neg)
F, target, nS = store
print('         example 1: every law puts total weight %s on the %d rays of g_1 h^2 K and its inverse' % (target, nS))
check('         the value is 2 * (-28561/414720)', target == Fr(-28561, 207360))
if '--write' in sys.argv:
    json.dump({'monomial order': [list(m) for m in MON], 'coefficients': [str(c) for c in F], 'value 1 on': [list(r) for r in sorted(set(coset(0, 2, sets[0][0])) | {ray(qbar(r)) for r in coset(0, 2, sets[0][0])})], 'value 0 on': 'all other address rays of (12+5i)/13, (1+7i+j+7k)/10, (1-7i-7j-k)/10', 'Haar mean': str(target)}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'f_01_13_10_10.json'), 'w'), indent=0)
    print('wrote f_01_13_10_10.json')
# random symmetric laws: particular solution + random kernel, hat b solves (1)-(4)
g2 = True; nlaws = 0
for gs, es in sets[:3]:
    labels = list(OLD) + [lab(g, e) for g, e in zip(gs, es)]; A = address_rays(labels); q, s = zip(*(qs(g) for g in gs))
    cols = [moment_vector(r) for r in A]; cons, rk, w0, free = solve_exact(cols, HAAR)
    ker = []
    for f in free:
        rhs = [-v for v in cols[f]]; idx = [i for i in range(len(A)) if i not in free]
        cc, rr, w, ff = solve_exact([cols[i] for i in idx], rhs); vec = [Fr(0)] * len(A); vec[f] = Fr(1)
        for i, v in zip(idx, w): vec[i] = v
        ker.append(vec)
    for _ in range(4):
        w = list(w0)
        for v in ker:
            c = Fr(random.randint(-5, 5), 7); w = [a + c * b for a, b in zip(w, v)]
        mu = {r: a for r, a in zip(A, w)}
        mom = [sum(mu[r] * moment_vector(r)[t] for r in A) for t in (0, 5, 40, 83)]; assert mom == [HAAR[t] for t in (0, 5, 40, 83)]
        us = []; Us = []
        for x in range(3):
            u = W(0); U = Fr(0)
            for m in range(3):
                if m == es[x]: continue
                if m == 0: bh = 2 * (mu[ray(qmul(Q4(gs[x]), J))] + mu[ray(qmul(Q4(gs[x]), K_))])
                else: C = coset(x, m, gs); bh = sum(mu[r] + mu[ray(qbar(r))] for r in C)
                u = u + om(m) * bh; U += bh
            us.append(u); Us.append(U)
        e1 = W(0); e2 = W(0)
        for x in range(3): e1 = e1 + us[x] * q[x]; e2 = e2 + us[x] * s[x]
        g2 &= e1 == W(0) and e2 == W(0) and sum(s[x] * Us[x] for x in range(3)) == 0 and sum(q[x] * Us[x] for x in range(3)) == Fr(1, 2)
        nlaws += 1
check('hat b computed from %d random laws (not symmetric, not coset-uniform) solves (1)-(4)' % nlaws, g2)
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
