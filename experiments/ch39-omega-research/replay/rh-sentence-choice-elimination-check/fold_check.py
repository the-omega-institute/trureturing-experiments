#!/usr/bin/env python3
"""Finite analogue of rh-sentence-choice-elimination.md section 1 (folding + translation lemma 1.3).

What is modelled
----------------
A  : a finite tower of layers 0..K.  Layer j is a finite set; `mem` relates layer j to j+1,
     `prec` is an arbitrary binary relation inside a layer, `iota` maps some numbers into layer 0.
     The core is the set of numbers 0..B with <=, successor and parity.
A' : the folded tower with layers 0..B, layer k = copy of layer h*(k) of A.
"standard" is replaced by "small": |m| <= W is 'close to a seam'.
The windows around K1 and K2 are identical for C < |m| <= W+Z; for |m| <= C (m<0) they are allowed to
DIFFER (blocks of indiscernibles of different size), so they only have the same local sentences of small
quantifier rank.  This is what lemma 1.2(3) is about.

What is tested
--------------
The translation algorithm of lemma 1.3 is implemented literally (modes, clusters, near/far split, h* -> h in the
far case) and its value in A is compared with brute-force truth in A' on random formulas and random tuples.
Negative controls: (i) formulas of too large rank, (ii) near radius R instead of 2R, (iii) windows with different
local sentences.
What is NOT tested: the passage to nonstandard K1, K2 (compactness), comprehension, induction, well-ordering.
Only the Python standard library is used.
"""
import itertools
import random
import sys
import time

T, F = ('true',), ('false',)


# ---------------------------------------------------------------- structures
class Tower:
    def __init__(self, rng, C=2, W=9, Z=9, small=3, big=4, same_local=True):
        self.C, self.W, self.Z = C, W, Z
        self.K1 = W + Z + 6
        self.p = 2 * (W + Z) + 5
        self.K2 = self.K1 + self.p
        self.K = self.K2 + W + Z + 3
        self.B = self.K2 + self.p + W + 6            # contains the seams K2 and K2+p
        K = self.K
        size = [rng.choice([1, 2, 2]) for _ in range(K + 1)]
        mem = [None] * (K + 1)      # mem[j] subset of L_j x L_{j+1}
        prec = [None] * (K + 1)
        # special (indiscernible) layers at K1+m, K2+m, for m in special (negative m: these are the ones
        # where h* and h differ)
        self.special = [m for m in range(-C, 0)]
        for m in self.special:
            size[self.K1 + m] = small
            size[self.K2 + m] = big
        # identical sizes elsewhere in the windows
        for m in range(-W - Z, W + Z + 1):
            if m not in self.special:
                size[self.K2 + m] = size[self.K1 + m]
        spec_layers = {self.K1 + m for m in self.special} | {self.K2 + m for m in self.special}
        unif = {}
        for j in range(K + 1):
            nxt = size[j + 1] if j < K else 0
            mem[j] = {(a, b) for a in range(size[j]) for b in range(nxt) if rng.random() < 0.5}
            prec[j] = {(a, b) for a in range(size[j]) for b in range(size[j]) if rng.random() < 0.5}
        # relations touching special layers: depend only on the non-special coordinate (indiscernibility)
        for m in self.special:
            key_prec = rng.choice([0, 1, 2])  # empty / equality-free full / identity-type relation
            for base in (self.K1, self.K2):
                j = base + m
                n = size[j]
                prec[j] = {(a, b) for a in range(n) for b in range(n)
                           if (key_prec == 1 and a != b) or (key_prec == 2 and a == b)}
        for m in range(-W - Z, W + Z):
            j1, j2 = self.K1 + m, self.K2 + m
            lo_spec, up_spec = m in self.special, (m + 1) in self.special
            if lo_spec and up_spec:
                c = rng.random() < 0.5
                for j in (j1, j2):
                    mem[j] = {(a, b) for a in range(size[j]) for b in range(size[j + 1])} if c else set()
            elif lo_spec:
                col = {b: rng.random() < 0.5 for b in range(size[j1 + 1])}
                for j in (j1, j2):
                    mem[j] = {(a, b) for a in range(size[j]) for b in range(size[j + 1]) if col[b]}
            elif up_spec:
                row = {a: rng.random() < 0.5 for a in range(size[j1])}
                for j in (j1, j2):
                    mem[j] = {(a, b) for a in range(size[j]) for b in range(size[j + 1]) if row[a]}
            else:
                mem[j2] = set(mem[j1])
            if not lo_spec:
                prec[j2] = set(prec[j1])
        j1, j2 = self.K1 + W + Z, self.K2 + W + Z
        prec[j2] = set(prec[j1])
        if not same_local:          # negative control (iii): make a visible difference at K2-1
            prec[self.K2 - 1] = {(a, b) for a in range(size[self.K2 - 1]) for b in range(size[self.K2 - 1])}
            prec[self.K1 - 1] = set()
        self.size, self.mem, self.prec = size, mem, prec
        self.iota = {u: rng.randrange(size[0]) for u in range(0, 6)}
        self.spec_layers = spec_layers

    def h(self, k):
        return k if k < self.K2 else self.K1 + (k - self.K1) % self.p

    def seam_offset(self, k):
        """m with k = s+m, s a seam K1+a*p (a>=1), |m| <= W; None if not close."""
        q, r = divmod(k - self.K1, self.p)
        if q >= 1 and r <= self.W:
            return r
        if q >= 0 and self.p - r <= self.W:
            return r - self.p
        return None

    def hs(self, k):
        m = self.seam_offset(k)
        return self.K1 + m if m is not None else self.h(k)

    # folded structure
    def layer_size(self, k):
        return self.size[self.hs(k)]

    def fmem(self, v, w):
        (k, a), (l, b) = v, w
        if l != k + 1:
            return False
        j = self.hs(k)
        # h*(k+1) = h*(k)+1 except at the junction s-W-1 -> s-W, where the identical windows are identified
        return (a, b) in self.mem[j]

    def fprec(self, v, w):
        return v[0] == w[0] and (v[1], w[1]) in self.prec[self.hs(v[0])]


# ---------------------------------------------------------------- source formulas
# terms: int or core variable name (str)
# ('le',s,t) ('eqn',s,t) ('succ',s,t) ('even',s) ('eq',v,w) ('in',v,w) ('prec',v,w) ('lv',v,t) ('iota',t,v)
# ('not',f) ('and',f,g) ('or',f,g) ('exn',u,f) ('ext',v,f)

def tval(t, core):
    return core[t] if isinstance(t, str) else t


def brute(f, A, core, tow, elems):
    op = f[0]
    if op == 'true':
        return True
    if op == 'false':
        return False
    if op == 'le':
        return tval(f[1], core) <= tval(f[2], core)
    if op == 'eqn':
        return tval(f[1], core) == tval(f[2], core)
    if op == 'succ':
        return tval(f[1], core) + 1 == tval(f[2], core)
    if op == 'even':
        return tval(f[1], core) % 2 == 0
    if op == 'eq':
        return tow[f[1]] == tow[f[2]]
    if op == 'in':
        return A.fmem(tow[f[1]], tow[f[2]])
    if op == 'prec':
        return A.fprec(tow[f[1]], tow[f[2]])
    if op == 'lv':
        return tow[f[1]][0] == tval(f[2], core)
    if op == 'iota':
        u = tval(f[1], core)
        return tow[f[2]][0] == 0 and A.iota.get(u, -1) == tow[f[2]][1]
    if op == 'not':
        return not brute(f[1], A, core, tow, elems)
    if op == 'and':
        return brute(f[1], A, core, tow, elems) and brute(f[2], A, core, tow, elems)
    if op == 'or':
        return brute(f[1], A, core, tow, elems) or brute(f[2], A, core, tow, elems)
    if op == 'exn':
        c = dict(core)
        for u in range(A.B + 1):
            c[f[1]] = u
            if brute(f[2], A, c, tow, elems):
                return True
        return False
    if op == 'ext':
        t = dict(tow)
        for e in elems:
            t[f[1]] = e
            if brute(f[2], A, core, t, elems):
                return True
        return False
    raise ValueError(op)


def compile_brute(f):
    """same truth definition as brute(), compiled to nested generator expressions"""
    def t(x):
        return "c_%s" % x if isinstance(x, str) else str(x)

    def g(f):
        op = f[0]
        if op == 'true':
            return 'True'
        if op == 'false':
            return 'False'
        if op == 'le':
            return '(%s<=%s)' % (t(f[1]), t(f[2]))
        if op == 'eqn':
            return '(%s==%s)' % (t(f[1]), t(f[2]))
        if op == 'succ':
            return '(%s+1==%s)' % (t(f[1]), t(f[2]))
        if op == 'even':
            return '(%s%%2==0)' % t(f[1])
        if op == 'eq':
            return '(%s==%s)' % (f[1], f[2])
        if op == 'in':
            return '(%s[0]+1==%s[0] and (%s[1],%s[1]) in MEM[%s[0]])' % (f[1], f[2], f[1], f[2], f[1])
        if op == 'prec':
            return '(%s[0]==%s[0] and (%s[1],%s[1]) in PREC[%s[0]])' % (f[1], f[2], f[1], f[2], f[1])
        if op == 'lv':
            return '(%s[0]==%s)' % (f[1], t(f[2]))
        if op == 'iota':
            return '(%s[0]==0 and IOTA.get(%s,-1)==%s[1])' % (f[2], t(f[1]), f[2])
        if op == 'not':
            return '(not %s)' % g(f[1])
        if op in ('and', 'or'):
            return '(%s %s %s)' % (g(f[1]), op, g(f[2]))
        if op == 'exn':
            return 'any(%s for c_%s in NUM)' % (g(f[2]), f[1])
        if op == 'ext':
            return 'any(%s for %s in EL)' % (g(f[2]), f[1])
        raise ValueError(op)
    return g(f)


def fast_brute(f, A, core, tow, elems):
    if not hasattr(A, 'MEM'):
        A.MEM = [A.mem[A.hs(k)] for k in range(A.B + 1)]
        A.PREC = [A.prec[A.hs(k)] for k in range(A.B + 1)]
    env = {'MEM': A.MEM, 'PREC': A.PREC, 'IOTA': A.iota, 'NUM': range(A.B + 1), 'EL': elems}
    env.update({'c_' + k: v for k, v in core.items()})
    env.update(tow)
    return bool(eval(compile_brute(f), env))


# ---------------------------------------------------------------- translation (lemma 1.3)
# separated formula = DNF: list of (gamma, thetas) ; thetas: dict base -> local formula
# gamma language: numeric atoms over terms int | core name | ('k',v,d) meaning k_v + d,
#   ('loc', j, theta)  : local formula at the fixed small layer j, free variables from cluster c0
#   ('locs', t, theta) : local SENTENCE evaluated at layer h(t)
#   ('Aiota', t, v), connectives, ('Aexn',u,g), ('Aext',v,j,g), ('Aexk',v,g)
# local formulas: ('eq',v,w) ('in',v,w) ('prec',v,w) connectives ('Lex',v,label,theta)

def neg(f):
    if f == T:
        return F
    if f == F:
        return T
    if f[0] == 'not':
        return f[1]
    return ('not', f)


def conj(f, g):
    if f == F or g == F:
        return F
    if f == T:
        return g
    if g == T:
        return f
    return ('and', f, g)


def disj(f, g):
    if f == T or g == T:
        return T
    if f == F:
        return g
    if g == F:
        return f
    return ('or', f, g)


class TooBig(Exception):
    pass


LIMIT = 4000


def clean(dnf):
    out, seen = [], set()
    for g, th in dnf:
        if g == F or any(x == F for x in th.values()):
            continue
        th = {b: x for b, x in th.items() if x != T}
        key = (g, tuple(sorted(th.items(), key=lambda z: str(z[0]))))
        if key in seen:
            continue
        seen.add(key)
        out.append((g, th))
    if len(out) > LIMIT:
        raise TooBig
    return out


def dnf_or(a, b):
    return clean(a + b)


def dnf_and(a, b):
    out = []
    if len(a) * len(b) > LIMIT:
        raise TooBig
    for (g1, t1), (g2, t2) in itertools.product(a, b):
        th = dict(t1)
        for c, x in t2.items():
            th[c] = conj(th.get(c, T), x)
        out.append((conj(g1, g2), th))
    return clean(out)


def dnf_not(a):
    res = [(T, {})]
    for g, th in a:
        lits = []
        if g != T:
            lits.append((neg(g), {}))
        for c, x in th.items():
            lits.append((T, {c: neg(x)}))
        res = dnf_and(res, clean(lits))
    return res


def radius(f, near_factor=2):
    op = f[0]
    if op in ('not',):
        return radius(f[1], near_factor)
    if op in ('and', 'or'):
        return max(radius(f[1], near_factor), radius(f[2], near_factor))
    if op == 'exn':
        return radius(f[2], near_factor)
    if op == 'ext':
        return near_factor * radius(f[2], near_factor)
    return 1


ZERO = '0'


def clusters(names, D):
    """names: ordered list with ZERO first. D: dict (a,b)->k_b-k_a for |diff|<=R. returns base[], off[]"""
    base, off = {}, {}
    order = {n: i for i, n in enumerate(names)}
    adj = {n: [] for n in names}
    for (a, b), d in D.items():
        adj[a].append((b, d))
        adj[b].append((a, -d))
    for n in names:                      # increasing index -> base is the least index, ZERO is the least
        if n in base:
            continue
        base[n], off[n] = n, 0
        todo = [n]
        while todo:
            a = todo.pop()
            for b, d in adj[a]:
                if b not in base:
                    base[b], off[b] = n, off[a] + d
                    todo.append(b)
    return base, off


def restrict(D, R):
    return {ab: d for ab, d in D.items() if abs(d) <= R}


def shift(th, e):
    """theta^{(e)}: add e to the labels of bound variables"""
    op = th[0]
    if op in ('true', 'false', 'eq', 'in', 'prec'):
        return th
    if op == 'not':
        return ('not', shift(th[1], e))
    if op in ('and', 'or'):
        return (op, shift(th[1], e), shift(th[2], e))
    if op == 'Lex':
        return ('Lex', th[1], th[2] + e, shift(th[3], e))
    raise ValueError(op)


def regroup(dnf, base_new, off_new):
    """step (0): move local formulas to the coarser clusters"""
    out = []
    for g, th in dnf:
        nth = {}
        for b, x in th.items():
            nb, e = base_new[b], off_new[b]
            if nb == ZERO:
                g = conj(g, ('loc', 0, shift(x, e)))      # base layer 0, labels = absolute small layers
            else:
                nth[nb] = conj(nth.get(nb, T), shift(x, e))
        out.append((g, nth))
    return clean(out)


def subst_k(g, v, repl):
    """replace the layer number of v (terms ('k',v,d)) in an (a)-formula; repl = int or ('k',b,o)"""
    def st(t):
        if isinstance(t, tuple) and t[0] == 'k' and t[1] == v:
            if isinstance(repl, int):
                return repl + t[2]
            return ('k', repl[1], repl[2] + t[2])
        return t
    op = g[0]
    if op in ('true', 'false', 'loc'):
        return g
    if op in ('le', 'eqn', 'succ'):
        return (op, st(g[1]), st(g[2]))
    if op == 'even':
        return (op, st(g[1]))
    if op == 'locs':
        return (op, st(g[1]), g[2])
    if op == 'Aiota':
        return (op, st(g[1]), g[2])
    if op == 'not':
        return ('not', subst_k(g[1], v, repl))
    if op in ('and', 'or'):
        return (op, subst_k(g[1], v, repl), subst_k(g[2], v, repl))
    if op == 'Aexn':
        return (op, g[1], subst_k(g[2], v, repl))
    if op == 'Aext':
        return (op, g[1], g[2], subst_k(g[3], v, repl))
    if op == 'Aexk':
        return (op, g[1], subst_k(g[2], v, repl))
    raise ValueError(op)


def translate(f, tv, D, B, nf=2):
    """tv: ordered list of free tower variables; D: mode at radius radius(f). DNF over the R-clusters."""
    R = radius(f, nf)
    names = [ZERO] + tv
    base, off = clusters(names, D)
    op = f[0]

    def lit_same(v, w, want, atom):
        """atom requires k_w - k_v = want"""
        if (v, w) in D:
            d = D[(v, w)]
        elif (w, v) in D:
            d = -D[(w, v)]
        elif v == w:
            d = 0
        else:
            return []
        if d != want:
            return []
        b = base[v]
        if b == ZERO:
            return [(('loc', 0, atom), {})]
        return [(T, {b: atom})]

    if op == 'true':
        return [(T, {})]
    if op == 'false':
        return []
    if op in ('le', 'eqn', 'succ', 'even'):
        return [(f, {})]
    if op in ('eq', 'prec'):
        return lit_same(f[1], f[2], 0, f)
    if op == 'in':
        return lit_same(f[1], f[2], 1, f)
    if op == 'lv':
        return [(('eqn', ('k', f[1], 0), f[2]), {})]
    if op == 'iota':
        v = f[2]
        if base[v] == ZERO and off[v] == 0:
            return [(('Aiota', f[1], v), {})]
        return []

    def sub(g):                       # translation of a subformula with the same variables, regrouped
        Dg = restrict(D, radius(g, nf))
        return regroup(translate(g, tv, Dg, B, nf), base, off)

    if op == 'not':
        return dnf_not(sub(f[1]))
    if op == 'and':
        return dnf_and(sub(f[1]), sub(f[2]))
    if op == 'or':
        return dnf_or(sub(f[1]), sub(f[2]))
    if op == 'exn':
        return clean([(('Aexn', f[1], g) if g != T else T, th) for g, th in sub(f[2])])
    if op == 'ext':
        v, chi = f[1], f[2]
        Rc = radius(chi, nf)
        out = []
        groups = {}
        for n in names:
            groups.setdefault(base[n], []).append(n)
        # near
        for b, members in groups.items():
            offsets = sorted({off[i] + d for i in members for d in range(-Rc, Rc + 1)})
            for o in offsets:
                if b == ZERO and not (0 <= o <= B):
                    continue
                Dn = restrict(D, Rc)
                for j in members:
                    e = o - off[j]
                    if abs(e) <= Rc:
                        Dn[(j, v)] = e
                sub_dnf = translate(chi, tv + [v], Dn, B, nf)
                bn, on = dict(base), dict(off)
                bn[v], on[v] = b, o
                for g, th in regroup(sub_dnf, bn, on):
                    if b == ZERO:
                        g = subst_k(g, v, o)
                        out.append((('Aext', v, o, g), th))
                    else:
                        g = subst_k(g, v, ('k', b, o))
                        g = conj(('le', ('k', b, o), B), g)
                        th = dict(th)
                        th[b] = ('Lex', v, o, th.get(b, T))
                        out.append((g, th))
        # far
        Df = restrict(D, Rc)
        sub_dnf = translate(chi, tv + [v], Df, B, nf)
        bn, on = dict(base), dict(off)
        bn[v], on[v] = v, 0
        far = T
        for n in names:
            if n == ZERO:
                far = conj(far, ('not', ('le', ('k', v, 0), Rc)))
            else:
                far = conj(far, ('or', ('not', ('le', ('k', v, -Rc), ('k', n, 0))),
                                 ('not', ('le', ('k', n, -Rc), ('k', v, 0)))))
        for g, th in regroup(sub_dnf, bn, on):
            th = dict(th)
            tv_ = th.pop(v, T)
            g = conj(far, conj(g, ('locs', ('k', v, 0), ('Lex', v, 0, tv_))))
            out.append((('Aexk', v, g), th))
        return clean(out)
    raise ValueError(op)


# ---------------------------------------------------------------- evaluation of the translation in A
def eval_local(A, th, ell, env):
    op = th[0]
    if op == 'true':
        return True
    if op == 'false':
        return False
    if op == 'eq':
        return env[th[1]] == env[th[2]]
    if op == 'in':
        (j, a), (l, b) = env[th[1]], env[th[2]]
        return l == j + 1 and (a, b) in A.mem[j]
    if op == 'prec':
        (j, a), (l, b) = env[th[1]], env[th[2]]
        return l == j and (a, b) in A.prec[j]
    if op == 'not':
        return not eval_local(A, th[1], ell, env)
    if op == 'and':
        return eval_local(A, th[1], ell, env) and eval_local(A, th[2], ell, env)
    if op == 'or':
        return eval_local(A, th[1], ell, env) or eval_local(A, th[2], ell, env)
    if op == 'Lex':
        j = ell + th[2]
        if j < 0 or j > A.K:
            return False
        e = dict(env)
        for a in range(A.size[j]):
            e[th[1]] = (j, a)
            if eval_local(A, th[3], ell, e):
                return True
        return False
    raise ValueError(op)


def eval_a(A, g, core, ks, env):
    """ks: layer numbers k_v ; env: elements of A for the variables of cluster c0"""
    def tv(t):
        if isinstance(t, tuple):
            return ks[t[1]] + t[2]
        return core[t] if isinstance(t, str) else t
    op = g[0]
    if op == 'true':
        return True
    if op == 'false':
        return False
    if op == 'le':
        return tv(g[1]) <= tv(g[2])
    if op == 'eqn':
        return tv(g[1]) == tv(g[2])
    if op == 'succ':
        return tv(g[1]) + 1 == tv(g[2])
    if op == 'even':
        return tv(g[1]) % 2 == 0
    if op == 'loc':
        return eval_local(A, g[2], g[1], env)
    if op == 'locs':
        return eval_local(A, g[2], A.h(tv(g[1])), {})
    if op == 'Aiota':
        return env[g[2]][0] == 0 and A.iota.get(tv(g[1]), -1) == env[g[2]][1]
    if op == 'not':
        return not eval_a(A, g[1], core, ks, env)
    if op == 'and':
        return eval_a(A, g[1], core, ks, env) and eval_a(A, g[2], core, ks, env)
    if op == 'or':
        return eval_a(A, g[1], core, ks, env) or eval_a(A, g[2], core, ks, env)
    if op == 'Aexn':
        c = dict(core)
        for u in range(A.B + 1):
            c[g[1]] = u
            if eval_a(A, g[2], c, ks, env):
                return True
        return False
    if op == 'Aext':
        j = g[2]
        e = dict(env)
        k2 = dict(ks)
        k2[g[1]] = j
        for a in range(A.size[j]):
            e[g[1]] = (j, a)
            if eval_a(A, g[3], core, k2, e):
                return True
        return False
    if op == 'Aexk':
        k2 = dict(ks)
        for k in range(A.B + 1):
            k2[g[1]] = k
            if eval_a(A, g[2], core, k2, env):
                return True
        return False
    raise ValueError(op)


def eval_translation(A, f, tv, core, tow, nf=2):
    R = radius(f, nf)
    names = [ZERO] + tv
    kk = {ZERO: 0}
    kk.update({v: tow[v][0] for v in tv})
    D = {}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            d = kk[b] - kk[a]
            if abs(d) <= R:
                D[(a, b)] = d
    base, off = clusters(names, D)
    dnf = translate(f, tv, D, A.B, nf)
    ks = {v: tow[v][0] for v in tv}
    envs = {}
    for v in tv:
        b = base[v]
        ell = 0 if b == ZERO else A.hs(kk[b])
        envs.setdefault(b, {})[v] = (ell + off[v], tow[v][1])
    for g, th in dnf:
        if all(eval_local(A, x, A.hs(kk[b]), envs[b]) for b, x in th.items()) \
                and eval_a(A, g, core, ks, envs.get(ZERO, {})):
            return True
    return False


# ---------------------------------------------------------------- random formulas
def rand_formula(rng, depth_t, depth_n, tv, cv, size, cnt):
    """depth_t: number of tower quantifiers still allowed on this branch"""
    choices = ['atom'] * 3 + ['not', 'and', 'or', 'and', 'or'] * (size > 0)
    if depth_t > 0:
        choices += ['ext'] * 5
    if depth_n > 0:
        choices += ['exn']
    c = rng.choice(choices)
    if c == 'atom' or (size <= 0 and c in ('and', 'or', 'not')):
        kinds = []
        if len(tv) >= 1:
            kinds += ['lv', 'iota', 'prec1']
        if len(tv) >= 2:
            kinds += ['eq', 'in', 'in', 'in', 'prec', 'in', 'eq']
        if cv:
            kinds += ['le', 'even']
        if len(cv) >= 2:
            kinds += ['succ', 'eqn']
        if not kinds:
            return T
        k = rng.choice(kinds)

        def term():
            return rng.choice(cv) if cv and rng.random() < 0.7 else rng.choice([0, 1, 2, 3, 5, 24, 60, 65, 100])
        if k == 'lv':
            return ('lv', rng.choice(tv), term())
        if k == 'iota':
            return ('iota', term() if cv else rng.randrange(6), rng.choice(tv))
        if k == 'prec1':
            v = rng.choice(tv)
            return ('prec', v, v)
        if k in ('eq', 'in', 'prec'):
            v, w = rng.sample(tv, 2)
            return (k, v, w)
        if k == 'even':
            return ('even', rng.choice(cv))
        return (k, term(), term())
    if c == 'not':
        return ('not', rand_formula(rng, depth_t, depth_n, tv, cv, size - 1, cnt))
    if c in ('and', 'or'):
        return (c, rand_formula(rng, depth_t, depth_n, tv, cv, size - 1, cnt),
                rand_formula(rng, depth_t, depth_n, tv, cv, size - 1, cnt))
    if c == 'ext':
        cnt[0] += 1
        v = 'v%d' % cnt[0]
        return ('ext', v, rand_formula(rng, depth_t - 1, depth_n, tv + [v], cv, size, cnt))
    cnt[0] += 1
    u = 'u%d' % cnt[0]
    return ('exn', u, rand_formula(rng, depth_t, depth_n - 1, tv, cv + [u], size, cnt))


def depth_ext(f):
    if f[0] == 'ext':
        return 1 + depth_ext(f[2])
    if f[0] in ('and', 'or'):
        return max(depth_ext(f[1]), depth_ext(f[2]))
    if f[0] == 'not':
        return depth_ext(f[1])
    if f[0] == 'exn':
        return depth_ext(f[2])
    return 0


def rand_tuple(rng, A, n):
    """tuples biased towards the seams, the junction, 0 and towards being close to each other"""
    anchors = [0, 1, 2, A.K1, A.K1 - 1, A.K2, A.K2 - 1, A.K2 - 2, A.K2 - A.W, A.K2 - A.W - 1, A.K2 + A.W,
               A.K2 + A.p, A.K2 + A.p - 1, A.K2 + A.p - A.W, A.K2 + 7, A.K1 + 15]
    ks = []
    for _ in range(n):
        if ks and rng.random() < 0.6:
            k = rng.choice(ks) + rng.randint(-3, 3)
        else:
            k = rng.choice(anchors) + rng.randint(-2, 2)
        k = max(0, min(A.B, k))
        ks.append(k)
    return [(k, rng.randrange(A.layer_size(k))) for k in ks]


def run(seed, cases, depth_t, free_t, depth_n, size, nf=2, same_local=True, tmax=240, small=3, big=4, want_ext=0):
    rng = random.Random(seed)
    t0 = time.time()
    n = bad = trues = skipped = 0
    first = None
    per = 0
    while n < cases and time.time() - t0 < tmax:
        if per % 5 == 0:
            A = Tower(rng, same_local=same_local, small=small, big=big)
            elems = [(k, a) for k in range(A.B + 1) for a in range(A.layer_size(k))]
        per += 1
        fv = ['f%d' % i for i in range(rng.randint(0, free_t))]
        cv = ['c0'] if rng.random() < 0.6 else []
        f = rand_formula(rng, depth_t, depth_n, fv, cv, size, [0])
        if depth_ext(f) < want_ext:
            continue
        core = {'c0': rng.choice([0, 1, 2, 5, A.K1, A.K2, A.K2 - 1, rng.randint(0, A.B)])} if cv else {}
        tup = rand_tuple(rng, A, len(fv))
        tow = dict(zip(fv, tup))
        try:
            b = eval_translation(A, f, fv, core, tow, nf)
        except TooBig:
            skipped += 1
            continue
        a = fast_brute(f, A, core, tow, elems)
        n += 1
        trues += a
        if a != b:
            bad += 1
            if first is None:
                first = (f, core, tow, a, b)
    return n, trues, bad, skipped, first, time.time() - t0


def exactly_many(r):
    """sentence: some layer contains r distinct elements v1..vr with v_i not prec v_i, inside one layer"""
    vs = ['v%d' % i for i in range(1, r + 1)]
    body = T
    for i, j in itertools.combinations(range(r), 2):
        body = conj(body, ('not', ('eq', vs[i], vs[j])))
        body = conj(body, ('exn', 'u', ('and', ('lv', vs[i], 'u'), ('lv', vs[j], 'u'))))
    f = body
    for v in reversed(vs):
        f = ('ext', v, f)
    return f


def main():
    out = []

    def log(*a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        out.append(s)

    rng = random.Random(0)
    A = Tower(rng)
    log('parameters: K1=%d p=%d K2=%d K=%d B=%d W=%d Z=%d; elements of A\': %d' % (
        A.K1, A.p, A.K2, A.K, A.B, A.W, A.Z, sum(A.layer_size(k) for k in range(A.B + 1))))
    # lemma 1.2 in the finite analogue
    ok1 = all(A.hs(k + 1) == A.hs(k) + 1 for k in range(A.B)
              if not (A.seam_offset(k + 1) == -A.W))
    junction = [k for k in range(A.B) if A.hs(k + 1) != A.hs(k) + 1]
    ok3 = all((A.seam_offset(k) is None and A.hs(k) == A.h(k)) or
              (A.seam_offset(k) is not None and
               A.h(k) == (A.K1 if A.seam_offset(k) >= 0 else A.K2) + A.seam_offset(k)) for k in range(A.B + 1))
    log('lemma 1.2 bookkeeping: h*(k+1)=h*(k)+1 off the junction:', ok1, '; junctions:', junction,
        '; h(s+m)=K1+m (m>=0), K2+m (m<0):', ok3)
    t = dict(tmax=float(sys.argv[1]) if len(sys.argv) > 1 else 150)
    for name, kw in [
        ('A. free<=2, tower quantifier depth<=1', dict(seed=1, cases=4000, depth_t=1, free_t=2, depth_n=1, size=3)),
        ('B. free<=1, tower quantifier depth 2', dict(seed=2, cases=600, depth_t=2, free_t=1, depth_n=1, size=2,
                                                      want_ext=2)),
        ('C. free<=2, tower quantifier depth 2', dict(seed=3, cases=400, depth_t=2, free_t=2, depth_n=0, size=2,
                                                      want_ext=2)),
        ('D. sentences, tower quantifier depth 3', dict(seed=4, cases=60, depth_t=3, free_t=0, depth_n=0, size=2,
                                                        want_ext=3)),
    ]:
        n, tr, bad, sk, first, dt = run(**kw, **t)
        log('%s: %d cases, %d true, %d mismatches, %d skipped (DNF too big), %.0fs' % (name, n, tr, bad, sk, dt))
        if first:
            log('   first mismatch:', first)
    log('-- negative controls (mismatches are expected) --')
    n, tr, bad, sk, first, dt = run(seed=5, cases=3000, depth_t=1, free_t=2, depth_n=0, size=3, nf=1, **t)
    log('(ii) near radius R instead of 2R: %d cases, %d mismatches, %.0fs' % (n, bad, dt))
    n, tr, bad, sk, first, dt = run(seed=6, cases=4000, depth_t=1, free_t=1, depth_n=1, size=3, same_local=False, **t)
    log('(iii) windows with different local sentences: %d cases, %d mismatches, %.0fs' % (n, bad, dt))
    if first:
        log('   example:', first)


if __name__ == '__main__':
    main()
