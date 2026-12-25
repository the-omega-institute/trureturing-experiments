#!/usr/bin/env python3
"""Finite toy version of sections 3-4 of rh-sentence-choice-elimination.md (typed hierarchy + condensation, Theorem 4.2), second version.

Layers: 0 = numbers 0..m-1; 1, 2 = sets of layer 0 / 1; omega = copies iota(k,x), k=0,1,2; omega+1 = sets of layer omega.
Non-top layers: 0, 1, omega.  Indices 0..M-1 play the well-order Y, M plays infinity.
"Definable" = defined by one of finitely many formulas phi(x) or phi(x,p) of a list Gamma (quantifier depth <= 2) over
the language {triangle, level, in, prec, Born, Iota}, interpreted in S_w exactly as in section 3.

H is admissible if (this is all the proof of Theorem 4.2 uses about "closed"):
  (h1) numbers in H; closed under iota and its inverse, birth index, parameter of the least definition (F3)
  (h2) closed under def_{S_w}(phi,lambda,p) for w in H, p in H_w (F4)
  (h3) phi^{S_w}(x,p) <-> phi^{S_w|H_w}(x,p) for w,x,p in H (Lemma 4.1(1) for Gamma)
  (h4) distinct sets of one layer among H_w and the def_{S_w}(phi,lambda,p), p in H_w, differ at an element of H_w
       (Lemma 4.1(1) for the equality formula of step 2)
Conclusion tested for every z in (H cap Y)+{M}: pi maps H_z onto D_{pi(z)}, preserves prec, births, least definitions, in.
Controls: build H without (h4), or without F3, and count violations of the conclusion.
Only the Python standard library is used.
"""
import random
import sys
import time

W0, W1 = 10, 11
UP = {0: 1, 1: 2, W0: W1}
NONTOP = [W0, 0, 1]
CODE = {W1: 1, 1: 3, 2: 4}


def comp(f):
    op = f[0]
    if op == 'T':
        return 'True'
    if op == 'lev':
        return '(lev[%s]==%d)' % (f[1], f[2])
    if op == 'in':
        return '(%s in el[%s])' % (f[1], f[2])
    if op == 'eq':
        return '(%s==%s)' % (f[1], f[2])
    if op == 'prec':
        return '(lev[%s]>=0 and lev[%s]>=0 and %s<%s)' % (f[1], f[2], f[1], f[2])
    if op == 'tri':
        return '(lev[%s]<0 and lev[%s]<0 and %s<%s)' % (f[1], f[2], f[1], f[2])
    if op == 'born':
        return '(birth[%s]==%s)' % (f[1], f[2])
    if op == 'iota':
        return '(io.get(%s,-5)==%s)' % (f[1], f[2])
    if op == 'not':
        return '(not %s)' % comp(f[1])
    if op in ('and', 'or'):
        return '(%s %s %s)' % (comp(f[1]), op, comp(f[2]))
    if op == 'ex':
        return 'any(%s for %s in dom)' % (comp(f[2]), f[1])
    raise ValueError(op)


VARS = ('x', 'p', 'y', 'z')


class Phi:
    def __init__(self, f, param):
        self.f, self.param = f, param
        self.fn = eval('lambda x,p,dom,lev,el,birth,io: ' + comp(f))
        self.sub = {}

    def subfn(self, f):
        if f not in self.sub:
            self.sub[f] = eval('lambda x,p,y,z,dom,lev,el,birth,io: ' + comp(f))
        return self.sub[f]


class Hier:
    """ids: 0..M-1 = indices; ids >= M = objects, increasing in the order prec"""
    def __init__(self, m, M, gamma, cap):
        self.m, self.M, self.gamma = m, M, gamma
        self.lev = [-1] * M
        self.el = [frozenset()] * M
        self.birth = [None] * M
        self.io = {}
        self.base = {}
        self.name = {}
        self.key = {}
        self.start = []
        self.nums = []
        for i in range(m):
            a = self.add(('a', i), 0, frozenset(), None)
            self.nums.append(a)
            self.addiota(a, None)
        self.ok = True
        for w in range(M):
            self.start.append(len(self.lev))
            new = {}
            for lam in NONTOP:
                for fi, phi in enumerate(gamma):
                    for r, p in enumerate(self.dom(w) if phi.param else [None]):
                        X = self.define(w, fi, lam, p)
                        nm = ('s', UP[lam], X)
                        if nm in self.name or nm in new:
                            continue
                        new[nm] = (CODE[UP[lam]], fi, r, p)
            for nm, (_, fi, _, p) in sorted(new.items(), key=lambda kv: kv[1][:3]):
                a = self.add(nm, nm[1], nm[2], w)
                self.key[a] = (fi, p)
                if nm[1] in (1, 2):
                    self.addiota(a, w)
            if len(self.lev) > cap + M:
                self.ok = False
                return
        self.start.append(len(self.lev))

    def add(self, nm, lev, el, b):
        i = len(self.lev)
        self.lev.append(lev)
        self.el.append(el)
        self.birth.append(b)
        self.name[nm] = i
        return i

    def addiota(self, a, b):
        i = self.add(('i', a), W0, frozenset(), b)
        self.io[a] = i
        self.base[i] = a

    def dom(self, z):
        return list(range(z)) + list(range(self.M, self.start[z]))

    def define(self, w, fi, lam, p):
        d = self.dom(w)
        fn = self.gamma[fi].fn
        return frozenset(x for x in range(self.M, self.start[w])
                         if self.lev[x] == lam and fn(x, p, d, self.lev, self.el, self.birth, self.io))


def fix(h, phi, f, env, S, SH, Hset, rng):
    """f has different truth values in S and S|H at an assignment inside H: return an element to add"""
    def tv(g, e, dom):
        return phi.subfn(g)(e.get('x'), e.get('p'), e.get('y'), e.get('z'), dom, h.lev, h.el, h.birth, h.io)
    op = f[0]
    if op == 'not':
        return fix(h, phi, f[1], env, S, SH, Hset, rng)
    if op in ('and', 'or'):
        for g in f[1:]:
            if tv(g, env, S) != tv(g, env, SH):
                return fix(h, phi, g, env, S, SH, Hset, rng)
        raise AssertionError
    if op == 'ex':
        v, g = f[1], f[2]
        if tv(f, env, S):
            wit = [d for d in S if tv(g, {**env, v: d}, S)]
            inside = [d for d in wit if d in Hset]
            if not inside:
                return rng.choice(wit)
            return fix(h, phi, g, {**env, v: inside[0]}, S, SH, Hset, rng)
        for d in SH:
            if tv(g, {**env, v: d}, SH):
                return fix(h, phi, g, {**env, v: d}, S, SH, Hset, rng)
    raise AssertionError(op)


def close(h, seeds, rng, use_h4=True, use_f3=True):
    H = set(seeds) | set(h.nums)
    M = h.M
    while True:
        todo = list(H)
        while todo:
            o = todo.pop()
            add = []
            if o in h.base:
                add.append(h.base[o])
            if o in h.io:
                add.append(h.io[o])
            if use_f3 and o >= M and h.birth[o] is not None:
                add.append(h.birth[o])
                p = h.key[h.base.get(o, o)][1]
                if p is not None:
                    add.append(p)
            for q in add:
                if q not in H:
                    H.add(q)
                    todo.append(q)
        new = None
        for w in sorted(o for o in H if o < M):
            S = h.dom(w)
            SH = [d for d in S if d in H]
            for lam in NONTOP:
                fam = {}
                xs = [x for x in SH if h.lev[x] == lam]
                for fi, phi in enumerate(h.gamma):
                    for p in (SH if phi.param else [None]):
                        for x in xs:
                            if phi.fn(x, p, S, h.lev, h.el, h.birth, h.io) != \
                                    phi.fn(x, p, SH, h.lev, h.el, h.birth, h.io):
                                env = {'x': x}
                                if p is not None:
                                    env['p'] = p
                                new = fix(h, phi, phi.f, env, S, SH, H, rng)
                                break
                        if new is not None:
                            break
                        X = h.name[('s', UP[lam], h.define(w, fi, lam, p))]
                        if X not in H:
                            new = X
                            break
                        fam[X] = 1
                    if new is not None:
                        break
                if new is not None:
                    break
                if use_h4:
                    for o in SH:
                        if h.lev[o] == UP[lam]:
                            fam[o] = 1
                    seen = {}
                    sh = set(SH)
                    for X in fam:
                        r = h.el[X] & sh
                        if r in seen:
                            new = rng.choice(sorted(h.el[X] ^ h.el[seen[r]]))
                            break
                        seen[r] = X
                    if new is not None:
                        break
            if new is not None:
                break
        if new is None:
            return H
        H.add(new)


def check(h, H):
    M = h.M
    idx = sorted(o for o in H if o < M)
    pi = {w: i for i, w in enumerate(idx)}
    fails = []
    for o in sorted(o for o in H if o >= M):        # increasing: elements come before the sets containing them
        if o in h.nums:
            pi[o] = o
        elif o in h.base:
            b = h.base[o]
            pi[o] = h.io.get(pi.get(b, -1), -1)
        else:
            nm = ('s', h.lev[o], frozenset(pi.get(e, -1) for e in h.el[o] if e in H))
            pi[o] = h.name.get(nm, -1)
        if pi[o] < 0:
            return ['image not in the hierarchy'], idx, pi
    for zz, z in list(enumerate(idx)) + [(len(idx), M)]:
        Hz = [o for o in range(M, h.start[z]) if o in H]
        img = [pi[o] for o in Hz]
        if img != list(range(M, h.start[zz])):
            fails.append('image/order at %d' % z)
            continue
        for o in Hz:
            b, b2 = h.birth[o], h.birth[pi[o]]
            if (b is None) != (b2 is None) or (b is not None and pi.get(b) != b2):
                fails.append('birth')
            if b is not None and o not in h.base:
                (f1, p1), (f2, p2) = h.key[o], h.key[pi[o]]
                if f1 != f2 or (p1 is None) != (p2 is None) or (p1 is not None and pi.get(p1) != p2):
                    fails.append('key')
        for X in Hz:
            for x in Hz:
                if (x in h.el[X]) != (pi[x] in h.el[pi[X]]):
                    fails.append('in')
    return fails, idx, pi


def rand_atom(rng, vs):
    a = rng.choice(['in', 'in', 'in', 'in', 'prec', 'prec', 'prec', 'eq', 'born', 'tri', 'iota', 'lev', 'lev'])
    if a == 'lev' or len(vs) < 2:
        return ('lev', rng.choice(vs), rng.choice([0, 1, 1, 2, 2, W0, W1]))
    u, v = rng.sample(vs, 2)
    return (a, u, v)


def rand_qf(rng, vs, d):
    if d == 0 or rng.random() < 0.2:
        return rand_atom(rng, vs)
    op = rng.choice(['and', 'and', 'or', 'not'])
    if op == 'not':
        return ('not', rand_qf(rng, vs, d - 1))
    return (op, rand_qf(rng, vs, d - 1), rand_qf(rng, vs, d - 1))


def rand_q(rng):
    if rng.random() < 0.35:
        f = ('ex', 'y', rand_qf(rng, ['x', 'y'], 2))
    else:
        inner = ('ex', 'z', rand_qf(rng, ['x', 'y', 'z'], 2))
        if rng.random() < 0.6:
            inner = ('not', inner)
        f = ('ex', 'y', ('and', rand_qf(rng, ['x', 'y'], 1), inner))
    return ('not', f) if rng.random() < 0.4 else f


def rand_gamma(rng):
    g = [Phi(('not', ('T',)), False)]
    if rng.random() < 0.6:
        g.append(Phi(('T',), False))                           # {x : x has been born}: a set that grows with w
    if rng.random() < 0.35:
        g.append(Phi(('eq', 'x', 'p'), True))
    if rng.random() < 0.2:
        g.append(Phi(('not', ('in', 'x', 'p')), True))
    if rng.random() < 0.2:
        g.append(Phi(('and', ('in', 'x', 'p'), rand_qf(rng, ['x', 'p'], 1)), True))
    for _ in range(rng.randint(1, 3)):
        g.append(Phi(rand_q(rng), False))
    return g


def main():
    tmax = float(sys.argv[1])
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = random.Random(seed)
    t0 = time.time()
    st = dict(gammas_tried=0, gammas_used=0, tested=0, H_index_set_not_initial=0, some_set_moved=0,
              some_birth_moved=0, failures=0)
    ctl = {'no_h4': [0, 0], 'no_F3': [0, 0]}
    example = moved_example = None
    while time.time() - t0 < tmax:
        m = rng.choice([2, 3, 3, 4])
        M = rng.choice([8, 10, 12])
        g = rand_gamma(rng)
        st['gammas_tried'] += 1
        h = Hier(m, M, g, cap=60)
        if not h.ok:
            continue
        late1 = len({h.birth[o] for o in range(M, len(h.lev)) if h.lev[o] == 1 and h.birth[o]})
        late = len({h.birth[o] for o in range(M, len(h.lev)) if h.birth[o] is not None and h.birth[o] >= 3})
        if late1 < 2 or late < 2:
            continue
        st['gammas_used'] += 1
        for _ in range(5):
            seeds = {rng.randrange(M) if rng.random() < 0.7 else rng.randrange(M, len(h.lev))
                     for _ in range(rng.randint(1, 2))}
            H = close(h, seeds, rng)
            fails, idx, pi = check(h, H)
            st['tested'] += 1
            st['failures'] += bool(fails)
            if fails and example is None:
                example = ([p.f for p in g], m, M, sorted(H), fails[:3])
            st['H_index_set_not_initial'] += idx != list(range(len(idx)))
            mv = [o for o in H if o >= M and pi[o] != o]
            st['some_set_moved'] += bool(mv)
            bm = any(h.birth[o] is not None and pi[h.birth[o]] != h.birth[o] for o in H if o >= M)
            st['some_birth_moved'] += bm
            if mv and moved_example is None and not fails:
                moved_example = (m, M, [p.f for p in g], 'H indices', idx, 'moved', len(mv), 'of', len(H) - len(idx))
            for name, kw in (('no_h4', dict(use_h4=False)), ('no_F3', dict(use_f3=False))):
                H2 = close(h, seeds, rng, **kw)
                f2, _, _ = check(h, H2)
                ctl[name][0] += 1
                ctl[name][1] += bool(f2)
    print('seed', seed, st)
    print('  controls [cases, conclusion fails]:', ctl)
    if moved_example:
        print('  example with moved sets:', moved_example)
    if example:
        print('  FAILURE EXAMPLE', example)


if __name__ == '__main__':
    main()
