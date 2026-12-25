#!/usr/bin/env python3
"""Exact certificate: a five-point radial cone graph whose readout q is below the triangle value.

Python standard library only.  All decisive steps use exact rational arithmetic (fractions.Fraction);
floating point is used only to choose box centres and the preconditioner, which does not affect rigour.

Model (appendix D.8.2): 12 rays = 3 cosets x 4 labels.  Relation of two rays: 0 same ray,
1 different coset, 2 same coset other ray.  An edge carries weights (x, y, z) on (0, 1, 2) and lies in
the radial cone when x >= y >= z >= 0 and x + z >= 2y; we normalise y = 1.  Targets for every terminal
pair: P(same ray) = 23/200, P(same coset other ray) = 9/40.  q = P(three terminals in one coset,
pairwise different rays).

Usage:  python3 radial-cone-five-point-certificate.py [--mutate h12|cone]
Each check prints one line; the last line is 'RESULT: as stated' or 'RESULT: FAILED' (exit code 1).
"""
import sys
import itertools
from fractions import Fraction as Fr

RAYS = [(c, l) for c in range(3) for l in range(4)]
T23, T9 = Fr(23, 200), Fr(9, 40)
PAIRS = ((0, 1), (0, 2), (1, 2))          # AB, AC, BC as positions in the terminal triple


def rel(a, b):
    if a == b:
        return 0
    return 1 if a[0] != b[0] else 2


# ---------------------------------------------------------------- classes of terminal triples
CNT, REP = {}, {}
for t in itertools.product(RAYS, repeat=3):
    k = tuple(rel(t[i], t[j]) for i, j in PAIRS)
    CNT[k] = CNT.get(k, 0) + 1
    REP.setdefault(k, t)
CLS = sorted(CNT)
O_CLASS = (2, 2, 2)

ok_all = True


def check(name, cond, detail=''):
    global ok_all
    ok_all = ok_all and bool(cond)
    print('%-58s %s  %s' % (name, 'ok' if cond else 'FAIL', detail))


def in_cone(e):
    x, y, z = e
    return x >= y >= z >= 0 and x + z >= 2 * y


# ---------------------------------------------------------------- hidden sums
def hidden_sums(edges, nh):
    """edges: dict {(u, v): (x, y, z)}, vertices 'A','B','C','h1'..; returns {class: s(class)}"""
    out = {}
    for k in CLS:
        t = dict(zip('ABC', REP[k]))
        tot = Fr(0)
        for hs in itertools.product(RAYS, repeat=nh):
            lab = dict(t)
            lab.update({'h%d' % (i + 1): hs[i] for i in range(nh)})
            w = Fr(1)
            for (u, v), e in edges.items():
                w *= e[rel(lab[u], lab[v])]
                if w == 0:
                    break
            tot += w
        out[k] = tot
    return out


def brute_force_class_masses(edges, nh):
    """independent: enumerate all 12^(3+nh) assignments, bucket by terminal relation triple"""
    names = ['A', 'B', 'C'] + ['h%d' % (i + 1) for i in range(nh)]
    idx = {n: i for i, n in enumerate(names)}
    tabs = []
    for (u, v), e in edges.items():
        tab = [[e[rel(a, b)] for b in RAYS] for a in RAYS]
        tabs.append((idx[u], idx[v], tab))
    mass = {}
    R = range(12)
    for lab in itertools.product(R, repeat=3 + nh):
        w = Fr(1)
        for i, j, tab in tabs:
            w *= tab[lab[i]][lab[j]]
            if w == 0:
                break
        if w == 0:
            continue
        k = tuple(rel(RAYS[lab[i]], RAYS[lab[j]]) for i, j in PAIRS)
        mass[k] = mass.get(k, 0) + w
    return mass


def fan_sums(path, hub):
    """fan graph: path A-h1-...-hm-B with edges path[0..m], every h_i joined to C by hub[i-1].
    exact transfer-matrix elimination of the hidden points; returns {class: s(class)}"""
    m = len(hub)
    K = [[[e[rel(a, b)] for b in RAYS] for a in RAYS] for e in path]
    out = {}
    for k in CLS:
        tA, tB, tC = REP[k]
        row = [Fr(1) if r == tA else Fr(0) for r in RAYS]
        for i in range(m):
            row = [sum(row[a] * K[i][a][b] for a in range(12)) for b in range(12)]
            row = [row[b] * hub[i][rel(tC, RAYS[b])] for b in range(12)]
        out[k] = sum(row[a] * K[m][a][RAYS.index(tB)] for a in range(12))
    return out


# ---------------------------------------------------------------- polynomial system in the six terminal-edge unknowns
# unknown vector v = (X_AB, Z_AB, X_AC, Z_AC, X_BC, Z_BC); class k uses X_p if k_p = 0, Z_p if k_p = 2
def vars_of(k):
    out = []
    for p in range(3):
        if k[p] == 0:
            out.append(2 * p)
        elif k[p] == 2:
            out.append(2 * p + 1)
    return out


def system(s):
    """returns list of 6 polynomials, each a list of (coef, varlist); and numerator/denominator of q"""
    polys = []
    for p in range(3):
        for rr, tg in ((0, T23), (2, T9)):
            polys.append([(CNT[k] * s[k] * ((1 if k[p] == rr else 0) - tg), vars_of(k)) for k in CLS])
    num = [(CNT[O_CLASS] * s[O_CLASS], vars_of(O_CLASS))]
    den = [(CNT[k] * s[k], vars_of(k)) for k in CLS]
    return polys, num, den


def ev_point(poly, v):
    tot = Fr(0)
    for c, vs in poly:
        m = c
        for i in vs:
            m *= v[i]
        tot += m
    return tot


def mono_range(vs, lo, hi, skip=None):
    a, b = Fr(1), Fr(1)
    for i in vs:
        if i == skip:
            continue
        a *= lo[i]
        b *= hi[i]
    return a, b


def ev_range(poly, lo, hi):
    """exact range enclosure of a multilinear polynomial on a positive box"""
    L, U = Fr(0), Fr(0)
    for c, vs in poly:
        a, b = mono_range(vs, lo, hi)
        if c >= 0:
            L += c * a; U += c * b
        else:
            L += c * b; U += c * a
    return L, U


def jac_range(poly, j, lo, hi):
    L, U = Fr(0), Fr(0)
    for c, vs in poly:
        if j not in vs:
            continue
        a, b = mono_range(vs, lo, hi, skip=j)
        if c >= 0:
            L += c * a; U += c * b
        else:
            L += c * b; U += c * a
    return L, U


def float_solve(polys, v0, iters=60):
    v = [float(t) for t in v0]
    fp = [[(float(c), vs) for c, vs in P] for P in polys]
    for _ in range(iters):
        f = []
        J = [[0.0] * 6 for _ in range(6)]
        for i, P in enumerate(fp):
            tot = 0.0
            for c, vs in P:
                m = c
                for t in vs:
                    m *= v[t]
                tot += m
                for j in vs:
                    d = c
                    for t in vs:
                        if t != j:
                            d *= v[t]
                    J[i][j] += d
            f.append(tot)
        dv = gauss(J, f)
        v = [a - b for a, b in zip(v, dv)]
    return v, J


def gauss(M, b):
    n = len(b)
    A = [list(map(float, M[i])) + [float(b[i])] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c:
                f = A[r][c] / A[c][c]
                for k in range(c, n + 1):
                    A[r][k] -= f * A[c][k]
    return [A[i][n] / A[i][i] for i in range(n)]


def inverse(M):
    n = len(M)
    cols = []
    for j in range(n):
        e = [0.0] * n
        e[j] = 1.0
        cols.append(gauss(M, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def rnd(x, D=10 ** 40):
    return Fr(round(x * D), D)


def krawczyk(polys, centre, rad):
    """exact Krawczyk test on the box centre +- rad; returns (contained, lo, hi, image width)"""
    m = [Fr(c) for c in centre]
    # preconditioner Y: float inverse of the exact Jacobian at the centre (any Y is rigorous)
    Jc = [[float(jac_range(P, j, m, m)[0]) for j in range(6)] for P in polys]
    Y = [[Fr(y) for y in row] for row in inverse(Jc)]
    # sharpen the centre with two exact simplified-Newton steps (only moves the centre; rigour is unaffected)
    for _ in range(2):
        fm = [ev_point(P, m) for P in polys]
        m = [rnd(m[i] - sum(Y[i][k] * fm[k] for k in range(6))) for i in range(6)]
    lo = [c - rad for c in m]
    hi = [c + rad for c in m]
    fm = [ev_point(P, m) for P in polys]
    JB = [[jac_range(P, j, lo, hi) for j in range(6)] for P in polys]
    K_lo, K_hi = [], []
    for i in range(6):
        cen = m[i] - sum(Y[i][k] * fm[k] for k in range(6))
        # (I - Y J(B)) row i, times [-rad, rad]
        acc = Fr(0)
        for j in range(6):
            a = (1 if i == j else 0)
            L, U = Fr(a), Fr(a)
            for k in range(6):
                y = Y[i][k]
                jl, ju = JB[k][j]
                if y >= 0:
                    L -= y * ju; U -= y * jl
                else:
                    L -= y * jl; U -= y * ju
            acc += max(abs(L), abs(U)) * rad
        K_lo.append(cen - acc)
        K_hi.append(cen + acc)
    inside = all(lo[i] < K_lo[i] and K_hi[i] < hi[i] for i in range(6))
    return inside, lo, hi, max(K_hi[i] - K_lo[i] for i in range(6))


def certify_fit(name, s, guess, rad):
    polys, num, den = system(s)
    v, _ = float_solve(polys, guess)
    inside, lo, hi, wid = krawczyk(polys, v, rad)
    check(name + ': Krawczyk box contains a unique exact fit', inside, 'box half-width %s, image width %.1e' % (rad, float(wid)))
    nl, nu = ev_range(num, lo, hi)
    dl, du = ev_range(den, lo, hi)
    return lo, hi, nl / du, nu / dl, v


def cone_box(name, lo, hi):
    ok = True
    sl = []
    for p in range(3):
        Xl, Xh, Zl, Zh = lo[2 * p], hi[2 * p], lo[2 * p + 1], hi[2 * p + 1]
        ok = ok and Xl >= 1 and Zh <= 1 and Zl >= 0 and Xl + Zl >= 2
        sl.append(min(Xl - 1, 1 - Zh, Zl, Xl + Zl - 2))
    check(name + ': fitted terminal edges in the cone on the box', ok, 'min slack %.3e' % float(min(sl)))


def main():
    mut = sys.argv[sys.argv.index('--mutate') + 1] if '--mutate' in sys.argv else None
    # 1. classes
    nu = [CNT[k] for k in CLS]
    check('12 relation classes, counts sum to 1728', len(CLS) == 12 and sum(nu) == 1728,
          'counts ' + ','.join(str(n) for n in nu))
    # 2. triangle value (no hidden points: every hidden sum equals 1)
    s0 = {k: Fr(1) for k in CLS}
    rad = Fr(1, 10 ** 28)
    lo, hi, qtl, qth, v = certify_fit('triangle', s0, [1.37, 0.91] * 3, rad)
    sym = all(abs(v[2 * p] - v[0]) < 1e-12 and abs(v[2 * p + 1] - v[1]) < 1e-12 for p in range(3))
    check('triangle: the fit is the symmetric edge (X, 1, Z)', sym, 'X=%.12f Z=%.12f' % (v[0], v[1]))
    cone_box('triangle', lo, hi)
    book_lo, book_hi = Fr(30791813311668, 10 ** 15), Fr(30791813311670, 10 ** 15)
    check('triangle: q_tri enclosure inside the appendix bracket', book_lo < qtl and qth < book_hi,
          '%.17f < q_tri < %.17f' % (float(qtl), float(qth)))
    # 3. witnesses
    ONE = (Fr(1), Fr(1), Fr(1))
    witnesses = []
    for zc, tag in ((Fr(0), 'W0'), (Fr(1, 100), 'W1')):
        hard = (Fr(10), Fr(1), zc)
        eq = (Fr(3, 2), Fr(1), Fr(1))
        h12 = (Fr(9, 5), Fr(1), Fr(1))
        if mut == 'h12':
            h12 = ONE
        if mut == 'cone':
            eq = (Fr(3, 2), Fr(1), Fr(11, 10))
        E = {('C', 'h1'): hard, ('B', 'h1'): eq, ('C', 'h2'): hard, ('A', 'h2'): eq, ('h1', 'h2'): h12}
        witnesses.append((tag, E))
    for tag, E in witnesses:
        check('%s: every hidden edge in the cone (absent edges are (1,1,1))' % tag, all(in_cone(e) for e in E.values()),
              ' '.join('%s%s=(%s,%s,%s)' % (u, v, *e) for (u, v), e in E.items()))
        s = hidden_sums(E, 2)
        check('%s: all hidden sums positive' % tag, all(s[k] > 0 for k in CLS), '')
        if tag == 'W0':
            mass = brute_force_class_masses(E, 2)
            same = all(mass.get(k, 0) == CNT[k] * s[k] for k in CLS)
            check('%s: brute force over 12^5 labelings equals count*class sum' % tag, same, '')
        lo, hi, ql, qh, v = certify_fit(tag, s, [1.37, 0.91, 1.06, 0.94, 1.06, 0.94], rad)
        cone_box(tag, lo, hi)
        print('    %s fitted edges: AB=(%.10f,1,%.10f) AC=(%.10f,1,%.10f) BC=(%.10f,1,%.10f)' % (tag, *v))
        print('    %s: %.15f < q < %.15f ; q - q_tri < %.6e' % (tag, float(ql), float(qh), float(qh - qtl)))
        check('%s: q < q_tri (upper end of q below lower end of q_tri)' % tag, qh < qtl,
              'q_tri - q > %.6e' % float(qtl - qh))
    # 4. more hidden points: fan graphs (path A-h1-...-hm-B of equality edges, every h_i joined to C)
    F = lambda t: Fr(t)
    eqe = lambda x: (F(x), Fr(1), Fr(1))
    hard = lambda x: (F(x), Fr(1), Fr(0))
    fans = (('F3', [eqe('2267/1000'), eqe('2753/1000'), eqe('2753/1000'), eqe('2267/1000')],
             [hard('1551/500'), eqe('1961/250'), hard('1551/500')]),
            ('F6', [eqe('2267/1000'), eqe('2451/250'), eqe('2719/250'), eqe('5439/500'), eqe('2719/250'), eqe('2451/250'), eqe('2267/1000')],
             [hard(2), eqe('443/200'), eqe('443/200'), eqe('443/200'), eqe('443/200'), hard(2)]))
    for tag, path, hub in fans:
        m = len(hub)
        check('%s: %d hidden points, every hidden edge in the cone' % (tag, m), all(in_cone(e) for e in path + hub),
              'path ' + ' '.join('(%s,1,%s)' % (e[0], e[2]) for e in path) + ' hub ' + ' '.join('(%s,1,%s)' % (e[0], e[2]) for e in hub))
        s = fan_sums(path, hub)
        if m == 3:
            E = {}
            names = ['A'] + ['h%d' % (i + 1) for i in range(m)] + ['B']
            for i, e in enumerate(path):
                E[(names[i], names[i + 1])] = e
            for i, e in enumerate(hub):
                E[('C', 'h%d' % (i + 1))] = e
            s2 = hidden_sums(E, m)
            check('%s: transfer matrices equal direct sum over 12^3 hidden labelings' % tag, all(s[k] == s2[k] for k in CLS), '')
        check('%s: all hidden sums positive' % tag, all(s[k] > 0 for k in CLS), '')
        lo, hi, ql, qh, v = certify_fit(tag, s, [1.37, 0.91, 1.0005, 0.9998, 1.0005, 0.9998], rad)
        cone_box(tag, lo, hi)
        print('    %s fitted edges: AB=(%.10f,1,%.10f) AC=(%.10f,1,%.10f) BC=(%.10f,1,%.10f)' % (tag, *v))
        print('    %s: %.15f < q < %.15f' % (tag, float(ql), float(qh)))
        check('%s: q < q_tri' % tag, qh < qtl, 'q_tri - q > %.6e' % float(qtl - qh))
    # 5. lower end: a mixture of three finite-graph laws meets the tables exactly with q = 7/240
    def pair_law(w):
        """law over classes when only the terminal edge AB carries weights w (no hidden points)"""
        tot = {k: CNT[k] * w[k[0]] for k in CLS}
        Z = sum(tot.values())
        return {k: v / Z for k, v in tot.items()}
    def symmetrise(law):
        perms = list(itertools.permutations(range(3)))
        out = {k: Fr(0) for k in CLS}
        # act on ordered triples: class of the permuted triple
        for k in CLS:
            for pm in perms:
                t = REP[k]
                tt = tuple(t[pm[i]] for i in range(3))
                kk = tuple(rel(tt[i], tt[j]) for i, j in PAIRS)
                out[kk] += law[k] / 6
        return out
    U = pair_law((Fr(1), Fr(1), Fr(1)))
    Mg = symmetrise(pair_law((Fr(1), Fr(0), Fr(0))))
    Hg = symmetrise(pair_law((Fr(2), Fr(1), Fr(0))))
    mix = {k: Fr(7, 10) * U[k] + Fr(3, 40) * Mg[k] + Fr(9, 40) * Hg[k] for k in CLS}
    tab_ok = all(sum(mix[k] for k in CLS if k[p] == 0) == T23 and sum(mix[k] for k in CLS if k[p] == 2) == T9 for p in range(3))
    check('mixture 7/10 U + 3/40 M + 9/40 H meets the three tables', tab_ok, 'U: no edges, M: one edge (1,0,0), H: one edge (2,1,0), M,H symmetrised')
    check('mixture reading q = 7/240', mix[O_CLASS] == Fr(7, 240), 'q = %s' % mix[O_CLASS])
    def lin(law):   # p_E - 3 p_F + p_G + 7 p_O - p_H + p_J  (class groups by relation pattern)
        c = 0
        for k in CLS:
            z = k.count(0); tw = k.count(2)
            if k == (0, 0, 0): c += law[k]
            elif z == 1 and tw == 2: c -= 3 * law[k]
            elif z == 1: c += law[k]
            elif k == O_CLASS: c += 7 * law[k]
            elif tw == 1: c -= law[k]
            else: c += law[k]
        return c
    check('p_E-3p_F+p_G+7p_O-p_H+p_J vanishes on U, M, H', lin(U) == 0 and lin(Mg) == 0 and lin(Hg) == 0, '')
    print('RESULT: as stated' if ok_all else 'RESULT: FAILED')
    sys.exit(0 if ok_all else 1)


if __name__ == '__main__':
    main()
