#!/usr/bin/env python3
"""Exact computations behind sections 9 and 10 (obstacles, open questions) of radial-cone-lower-end-gluing.md.

    python3 radial-cone-lower-end-gluing-obstacles.py
    python3 radial-cone-lower-end-gluing-obstacles.py --mutate      wrong coefficient in the separating form; has to end with RESULT: FAILED

  1  a linear form on four-terminal functions that is nonnegative on every product of pair factors and three-legged
     factors R and negative on the four-legged star
  2  how many of the 108 inequalities of the cone follow from the inequalities known for every finite graph, and two
     vectors that satisfy all known inequalities: one with a negative lower form, one with Xi > 0 outside the cone
  3  partial sums of Xi with some variables fixed, on all simple graphs with four and five vertices
  4  the number of cosets as a variable: the class values as products of set functions, Xi as a sum over edge sets that
     connect the three terminals, Xi with three cosets as a nonnegative combination of values of Xi with two cosets, the
     elimination table with n cosets for every real n >= 2, and the 108 inequalities with two cosets on small pieces

Python standard library and a C compiler, integers and fractions only.  The double description routine and the 19 generators
are taken from radial-cone-lower-end-gluing-certificate.py.  Last line 'RESULT: as stated' or 'RESULT: FAILED'.
"""
import importlib.util
import os
import subprocess
import sys
import tempfile
from itertools import combinations, permutations, product

sys.dont_write_bytecode = True
_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'radial-cone-lower-end-gluing-certificate.py')
_s = importlib.util.spec_from_file_location('gluing_certificate', _p)
cert = importlib.util.module_from_spec(_s)
_s.loader.exec_module(cert)
W, RAYS = cert.W, cert.RAYS
BAD = []


def say(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        BAD.append(text)


# ------------------------------------------------------------------ 1  four terminals
def rename(t):
    """canonical representative: cosets and labels numbered by first appearance"""
    cos, out = {}, []
    for r in t:
        c, l = divmod(r, 4)
        k, lab = cos.setdefault(c, (len(cos), {}))
        out.append(4 * k + lab.setdefault(l, len(lab)))
    return tuple(out)


def four(mutate):
    cls = sorted({rename(t) for t in product(RAYS, repeat=4)})
    kind = {t: min(rename(tuple(t[i] for i in s)) for s in permutations(range(4))) for t in cls}
    coef = {(0, 0, 0, 1): 9, (0, 0, 1, 2): -18, (0, 0, 1, 4): 4, (0, 1, 4, 8): 5 if mutate else 4}
    form = [coef.get(kind[t], 0) for t in cls]
    size = {k: sum(kind[t] == k for t in cls) for k in coef}
    pairs, triples = list(combinations(range(4), 2)), list(combinations(range(4), 3))
    dl = lambda a, b: int(a == b)
    pv = [[[1] * len(cls), [W(t[i], t[j]) for t in cls], [dl(t[i], t[j]) for t in cls]] for i, j in pairs]
    rv = [[cert.r_value(t[i], t[j], t[k]) for t in cls] for i, j, k in triples]
    low, n, seen = None, 0, set()
    for q in product((0, 1), repeat=4):
        base = [1] * len(cls)
        for a, v in zip(q, rv):
            if a:
                base = [x * y for x, y in zip(base, v)]
        for p in product(range(3), repeat=6):
            v = base
            for c, w in zip(p, pv):
                if c:
                    v = [x * y for x, y in zip(v, w[c])]
            n += 1
            seen.add(tuple(v))
            s = sum(a * b for a, b in zip(form, v))
            low = s if low is None else min(low, s)
    star = [sum(W(h, a) * W(h, b) * W(h, c) * W(h, d) for h in RAYS) for a, b, c, d in cls]
    val = sum(a * b for a, b in zip(form, star))
    say(len(cls) == 59 and size == {(0, 0, 0, 1): 4, (0, 0, 1, 2): 6, (0, 0, 1, 4): 12, (0, 1, 4, 8): 6}, '%d classes of four rays; sizes of the four families %s' % (len(cls), sorted(size.values())))
    say(low == 0 and val == -192, 'separating form: least value %d on %d products (%d different functions), %d on the four-legged star' % (low, n, len(seen), val))


# ------------------------------------------------------------------ 2  inequalities known for every finite graph
def known():
    ix = {c: i for i, c in enumerate(cert.CLASSES)}
    pats = ['all', 'AB', 'AC', 'BC', 'none']

    def cls(s, p):
        side = {'AB': s[0] == s[1], 'AC': s[0] == s[2], 'BC': s[1] == s[2]}
        if all(side.values()):
            return {'all': 'E', 'none': 'O'}.get(p, 'F' + p)
        k = next(x for x in side if side[x])
        return ('G' if p in ('all', k) else 'H') + k

    base = [(1, 0, 0, 0, 0), (1, 1, 0, 0, 0), (1, 0, 0, -1, 0), (1, 0, -1, 0, 0), (1, 1, -1, -1, -1), (1, 1, -1, -1, 1)]   # S = AB
    swap = {'AB': pats, 'AC': ['all', 'AC', 'AB', 'BC', 'none'], 'BC': ['all', 'BC', 'AC', 'AB', 'none']}
    six = {S: [tuple(f[pats.index(q)] for q in m) for f in base] for S, m in swap.items()}
    six[''] = [(1, 0, 0, 0, 0), (1, 0, 0, 1, 0), (1, 0, 1, 0, 0), (1, 1, 0, 0, 0), (1, 1, 1, 1, 1), (1, 1, 1, 1, -1)]
    rows = set()
    for S, fs in six.items():
        for lam in cert.extreme_rays(fs):
            v = [0] * 12
            for sa, sb in product((0, 1), repeat=2):
                s = (sa, sb, 0)
                sg = (-1) ** sum(s['ABC'.index(t)] for t in S)
                for c, p in zip(lam, pats):
                    v[ix[cls(s, p)]] += sg * c
            if any(v):
                rows.add(cert.prim(v))

    def row(**kw):
        v = [0] * 12
        for k, c in kw.items():
            v[ix[k]] += c
        rows.add(tuple(v))

    row(E=1, FAB=-1, FAC=-1, FBC=-1, O=2)
    row(O=1)
    row(J=1)
    for p in ('AB', 'AC', 'BC'):
        row(**{'F' + p: 1, 'O': -1})
        row(**{'G' + p: 1, 'H' + p: -1})
        row(**{'H' + p: 1})
        row(**{'J': 1, 'H' + p: -1})
        row(**{'G' + p: 1, 'H' + p: 1, 'J': -2})
    return sorted(rows)


def implied():
    F, _ = cert.facets()
    K = known()
    xi = tuple(int(x) for x in cert.XI)
    on_gen = min(sum(a * b for a, b in zip(k, cert.GEN[g])) for k in K for g in cert.NAMES)

    def count(rows):
        rays = cert.extreme_rays(rows)
        return sum(all(sum(a * b for a, b in zip(f, r)) >= 0 for r in rays) for f in F), min(sum(a * b for a, b in zip(xi, r)) for r in rays)

    a, m = count(K)
    b, _ = count(K + [xi])
    orb = lambda f: min(tuple([f[0]] + [f[1 + s[i]] for i in range(3)] + [f[4]] + [f[5 + s[i]] for i in range(3)] + [f[8 + s[i]] for i in range(3)] + [f[11]]) for s in permutations(range(3)))
    say(len(F) == 108 and on_gen >= 0 and xi in F and (len(K), a, b) == (45, 19, 20) and m < 0,
        '%d inequalities known for every finite graph imply %d of the %d inequalities of the cone, with Xi >= 0 added %d; %d types up to the names of the terminals' % (len(K), a, len(F), b, len({orb(f) for f in F})))
    dot = lambda f, r: sum(int(x) * y for x, y in zip(f, r))
    rays = cert.extreme_rays(K)
    low = [r for r in rays if dot(cert.LOWER, r) < 0]
    v = (3, 1, 1, 1, 0, 2, 2, 2, 1, 1, 1, 1)
    say(len(rays) == 148 and low == [v] and dot(cert.T, v) == 0 and all(dot(x, v) == 0 for x in cert.BS) and dot(xi, v) == -1 and dot(cert.LOWER, v) == -192,
        'the known inequalities have %d extreme rays, %d of them with a negative lower form: %s, T = 0, B = 0, Xi = %d, lower form %d' % (len(rays), len(low), ' '.join(map(str, low[0])), dot(xi, v), dot(cert.LOWER, v)))
    u = (16, 0, 0, 0, 0, 4, 4, 4, 0, 0, 0, 1)
    out = [f for f in F if dot(f, u) < 0]
    say(min(dot(k, u) for k in K) >= 0 and dot(xi, u) == 2 and out == [(1, 3, 3, 3, -2, -2, -2, -2, 2, 2, 2, 4)] and dot(out[0], u) == -4,
        'the vector %s satisfies them and has Xi = 2, but violates one inequality of the cone: %s, value %d' % (' '.join(map(str, u)), ' '.join('%+d' % x for x in out[0]), dot(out[0], u)))


# ------------------------------------------------------------------ 3  partial sums
def component(v, E, c):
    """vertices joined to v by edges with both ends in one coset"""
    got, new = {v}, [v]
    while new:
        x = new.pop()
        for a, b in E:
            if x in (a, b) and c[a] == c[b] and a + b - x not in got:
                got.add(a + b - x)
                new.append(a + b - x)
    return frozenset(got)


def partial(N):
    """6 Xi = sum over the 27 coset triples of the terminals (labels 0, 1, 2) of the weight times 2 if the three cosets are all
    equal or all different and times -1 otherwise.  Partial sums with one of four groups of variables fixed."""
    P = list(combinations(range(N), 2))
    m = N - 3
    cnt = {k: [0, 0] for k in GROUPS}
    for g in range(1 << len(P)):
        E = [e for i, e in enumerate(P) if g >> i & 1]
        acc = {k: {} for k in cnt}
        for hc in product(range(3), repeat=m):
            comp = {t: component(2, E, t + hc) for t in product(range(3), repeat=3)}
            for hl in product(range(4), repeat=m):
                lab, s = (0, 1, 2) + hl, 0
                for t in product(range(3), repeat=3):
                    c, w = t + hc, 1
                    for u, v in E:
                        if c[u] == c[v]:
                            w = 2 * w if lab[u] == lab[v] else 0
                            if not w:
                                break
                    if w:
                        x = w * (2 if sum(t) % 3 == 0 else -1)
                        s += x
                        acc[GROUPS[3]][comp[t]] = acc[GROUPS[3]].get(comp[t], 0) + x
                for k, key in zip(GROUPS, (hc, hl, tuple(x & 1 for x in hl))):
                    acc[k][key] = acc[k].get(key, 0) + s
        for k in cnt:
            cnt[k][0] += len(acc[k])
            cnt[k][1] += sum(x < 0 for x in acc[k].values())
    return cnt


GROUPS = ('hidden cosets', 'hidden labels', 'first label bits of the hidden vertices', 'component of C inside its coset')
PARTIAL = {4: [[192, 0], [256, 19], [128, 4], [96, 7]], 5: [[9216, 354], [16384, 2245], [4096, 200], [2560, 260]]}


# ------------------------------------------------------------------ 4  the number of cosets as a variable
def times(f, g, full):
    """product of set functions: sum over X in S of f(X) g(S - X)"""
    out = []
    for S in range(full + 1):
        X, s = S, 0
        while True:
            s += f[X] * g[S & ~X]
            if X == 0:
                break
            X = (X - 1) & S
        out.append(s)
    return out


def one_coset(m, E, terms):
    """for every set S of hidden vertices: weight of S together with the terminals terms, all in one coset, terminals on
    pairwise different rays, summed over the rays of S"""
    out = []
    for S in range(1 << m):
        on = [('h', i) for i in range(m) if S >> i & 1]
        s = 0
        for labels in product(range(4), repeat=len(on)):
            at = dict(zip(on, labels))
            at.update({('t', t): k for k, t in enumerate(terms)})
            w = 1
            for u, v in E:
                if u in at and v in at:
                    w = 2 * w if at[u] == at[v] else 0
                    if not w:
                        break
            s += w
        out.append(s)
    return out


def connecting_sum(m, E, n):
    """sum over the edge sets that connect the three terminals of n^(components without terminal) times the sum over hidden
    labels of the product of H = 2 [equal labels] - 1; the terminals have three different labels"""
    V = [('t', t) for t in range(3)] + [('h', i) for i in range(m)]
    tot = 0
    for g in range(1 << len(E)):
        F = [e for i, e in enumerate(E) if g >> i & 1]
        lab = {v: v for v in V}
        for u, v in F:
            a, b = lab[u], lab[v]
            if a != b:
                lab = {k: a if x == b else x for k, x in lab.items()}
        if not lab[V[0]] == lab[V[1]] == lab[V[2]]:
            continue
        s = 0
        for l in product(range(4), repeat=m):
            at = dict(zip(V, (0, 1, 2) + l))
            s += (-1) ** sum(at[u] != at[v] for u, v in F)
        tot += n ** (len(set(lab.values())) - 1) * s
    return tot


def eliminate(pr, wt, t, n):
    """sum over a hidden ray h of the R factors at (h, t_i, t_j) and the W factors at (h, t_i), with n cosets: the cosets of
    t one by one, every other coset contributes 4 equal terms"""
    def term(h):
        x = 1
        for i, j in pr:
            x *= cert.r_value(h, t[i], t[j])
        for i in wt:
            x *= W(h, t[i])
        return x
    own = sorted({r // 4 for r in t})
    s = sum(term(4 * c + l) for c in own for l in range(4))
    return s + 4 * (n - len(own)) * term(1000)


def elimination(F):
    bad = 0
    for rf, wf in cert.ELIM:
        pr = [tuple('xyz'.index(ch) for ch in p) for p in rf.split()]
        wt = ['xyz'.index(ch) for ch in wf]
        two, three = ([eliminate(pr, wt, t, n) for t in cert.REPS] for n in (2, 3))
        bad += three != cert.combo(cert.ELIM[rf, wf])
        for v in (two, [y - x for x, y in zip(two, three)]):
            bad += min(sum(a * b for a, b in zip(f, v)) for f in F) < 0
    say(bad == 0, 'elimination table with n cosets: value at n = 2 and slope in n lie in the cone for all %d rows, so also for every n >= 2' % len(cert.ELIM))


def cosets_as_variable():
    n = bad = 0
    for m in (1, 2):
        V = [('h', i) for i in range(m)]
        slots = [(('t', t), v) for t in range(3) for v in V] + list(combinations(V, 2))
        full = (1 << m) - 1
        for g in range(1 << len(slots)):
            E = [e for i, e in enumerate(slots) if g >> i & 1]
            z = one_coset(m, E, ())
            a = [one_coset(m, E, (t,)) for t in range(3)]
            h = {p: one_coset(m, E, p) for p in ((0, 1), (0, 2), (1, 2))}
            o = one_coset(m, E, (0, 1, 2))
            inv = [1] + [0] * full
            for S in range(1, full + 1):
                inv[S] = -sum(z[X] * inv[S & ~X] for X in range(1, S + 1) if X & ~S == 0)
            mul = lambda *fs: fs[0] if len(fs) == 1 else times(fs[0], mul(*fs[1:]), full)
            abc = mul(*a)
            xi = {}
            for k in (2, 3):
                O = mul(o, z) if k == 2 else mul(o, z, z)
                J = mul(abc, inv) if k == 2 else abc
                H = [mul(h[p], a[3 - sum(p)]) if k == 2 else mul(h[p], a[3 - sum(p)], z) for p in h]
                xi[k] = [O[S] + 2 * J[S] - sum(x[S] for x in H) for S in range(full + 1)]
                if k == 3:
                    direct = []
                    for t in ((0, 1, 2), (0, 1, 4), (0, 4, 1), (4, 0, 1), (0, 4, 8)):
                        s = 0
                        for r in product(RAYS, repeat=m):
                            at = {('t', i): x for i, x in enumerate(t)}
                            at.update(zip(V, r))
                            w = 1
                            for u, v in E:
                                w *= W(at[u], at[v])
                            s += w
                        direct.append(s)
                    bad += direct != [O[full], H[0][full], H[1][full], H[2][full], J[full]]
            bad += xi[3] != mul(xi[2], z) or any(xi[k][full] != connecting_sum(m, E, k) for k in (2, 3))
            n += 1
    say(bad == 0, 'class values as products of set functions, Xi as a sum over connecting edge sets, Xi with three cosets = (Xi with two cosets) times z: %d graphs, %d mismatches' % (n, bad))
    F, _ = cert.facets()
    elimination(F)
    with tempfile.TemporaryDirectory() as tmp:
        exe, rows = os.path.join(tmp, 'pieces'), os.path.join(tmp, 'rows.txt')
        subprocess.run([os.environ.get('CC', 'cc'), '-O2', '-o', exe, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'radial-cone-lower-end-gluing-pieces.c')], check=True)
        with open(rows, 'w') as f:
            f.write('%d\n' % len(F) + '\n'.join(' '.join(map(str, v)) for v in F) + '\n')
        for m in range(1, 7):
            r, code = cert.run_pieces(exe, m, rows, (0, 10 ** 6, 2))
            say(code == 0 and int(r['negative']) == 0 and int(r['labelled']) == cert.connected_labelled(m),
                'two cosets, connected pieces, hidden vertices: %d; %s pieces, %s negative values of the 108 inequalities' % (m, r['pieces'], r['negative']))


def main():
    mutate = '--mutate' in sys.argv
    if mutate:
        print('deliberately broken input: wrong coefficient')
    four(mutate)
    implied()
    for N in (4, 5):
        c = partial(N)
        say([c[k] for k in GROUPS] == PARTIAL[N], 'partial sums of Xi on all simple graphs with %d vertices, negative ones: ' % N + '; '.join('%s fixed %d of %d' % (k, v[1], v[0]) for k, v in c.items()))
    cosets_as_variable()
    if BAD:
        print('failed checks: %d' % len(BAD))
    print('RESULT: ' + ('FAILED' if BAD else 'as stated'))
    sys.exit(1 if BAD else 0)


if __name__ == '__main__':
    main()
