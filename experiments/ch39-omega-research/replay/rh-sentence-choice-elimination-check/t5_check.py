#!/usr/bin/env python3
"""Section 5.2 (T5) of rh-sentence-choice-elimination.md on the finite toy hierarchies of cond_design.py.

For a non-top layer lambda, a parameter p (often a set of the top layer omega+1 or of layer 2) and a formula phi whose
quantifiers run over the WHOLE structure S_inf, take H containing all objects of layer <= lambda and p, closed as in
Theorem 4.2 and in addition phi-elementary at infinity.  Tested:
  (i)   pi is the identity on objects of layer <= lambda (lemma 4.3);
  (ii)  layer lambda of S_beta = layer lambda of S_inf (item 3);
  (iii) {x in layer lambda : phi^{S_inf}(x,p)} = def_{S_beta}(phi, lambda, pi(p)) (items 2 and 4).
Control (naive): replace pi(p) by p itself, or S_beta by S_inf cut at beta without collapsing; count how often (iii) fails.
"""
import collections
import random
import sys
import time
import cond_check2 as c
import cond_design as d

L0, L1, L2, W0, W1 = 0, 1, 2, c.W0, c.W1
BELOW = {0: (0,), 1: (0, 1), W0: (0, 1, 2, W0)}          # layers <= lambda


def close_inf(h, seeds, phi, p, lam, pick):
    """closure of cond_check2.close plus elementarity of phi (parameter p) at infinity"""
    H = set(seeds)
    dom = h.dom(h.M)
    while True:
        H = c.close(h, H, pick)
        SH = [x for x in dom if x in H]
        new = None
        for x in SH:
            if h.lev[x] != lam:
                continue
            if phi.fn(x, p, dom, h.lev, h.el, h.birth, h.io) != phi.fn(x, p, SH, h.lev, h.el, h.birth, h.io):
                new = c.fix(h, phi, phi.f, {'x': x, 'p': p}, dom, SH, H, pick)
                break
        if new is None:
            return H
        H.add(new)


def rand_phi(rng):
    """phi(x,p) with quantifiers over everything"""
    def atom(vs):
        return c.rand_atom(rng, vs)
    k = rng.randrange(9)
    if k == 0:
        f = ('in', 'x', 'p')
    elif k == 1:
        f = ('ex', 'y', d.AND(('in', 'x', 'y'), ('lev', 'y', rng.choice([1, 2, W1])), d.NOT(('eq', 'y', 'p'))))
    elif k == 2:
        f = ('ex', 'y', d.AND(('in', 'y', 'p'), rng.choice([('in', 'x', 'y'), ('iota', 'x', 'y'), ('prec', 'x', 'y')])))
    elif k == 3:
        f = ('ex', 'y', d.AND(('in', 'y', 'p'), ('ex', 'z', d.AND(('iota', 'z', 'y'), atom(['x', 'z'])))))
    elif k == 6:                       # objects born before / not before p
        f = ('ex', 'y', d.AND(('in', 'x', 'y'), ('lev', 'y', rng.choice([1, 2, W1])), ('prec', 'y', 'p')))
    elif k == 7:
        f = ('ex', 'y', d.AND(('in', 'x', 'y'), ('lev', 'y', rng.choice([1, 2, W1])), ('prec', 'p', 'y')))
    elif k == 8:                       # compares the birth index of p with other indices
        f = ('ex', 'y', d.AND(('born', 'p', 'y'), ('ex', 'z', d.AND(('in', 'x', 'z'), ('prec', 'z', 'p'), d.NOT(('born', 'z', 'y'))))))
    elif k == 4:
        f = ('ex', 'y', d.AND(atom(['x', 'y']), atom(['y', 'p']), d.NOT(('ex', 'z', d.AND(('prec', 'y', 'z'), atom(['x', 'z']))))))
    else:
        f = ('ex', 'y', d.AND(c.rand_qf(rng, ['x', 'y', 'p'], 2), ('ex', 'z', c.rand_qf(rng, ['x', 'y', 'z'], 1))))
    if rng.random() < 0.3:
        f = ('not', f)
    return c.Phi(f, True)


def main():
    tmax, seed = float(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    t0 = time.time()
    st = collections.Counter()
    exmp = None
    while time.time() - t0 < tmax:
        m, M = rng.choice([3, 4, 5]), rng.choice([12, 14, 16])
        g = d.gamma(rng)
        h = c.Hier(m, M, g, 110)
        if not h.ok:
            continue
        st['hierarchies'] += 1
        tops = [o for o in range(M, len(h.lev)) if h.lev[o] in (L2, W1)]
        for _ in range(8):
            lam = rng.choice([L0, L0, L1, L1, W0])
            p = rng.choice(tops)
            if lam == W0 and h.lev[p] == L2:
                p = rng.choice([o for o in tops if h.lev[o] == W1] or [p])
            phi = rand_phi(rng)
            P = {o for o in range(M, len(h.lev)) if h.lev[o] in BELOW[lam]} | {p}
            pick = d.Least if rng.random() < 0.7 else rng
            H = close_inf(h, P, phi, p, lam, pick)
            fails, idx, pi = c.check(h, H)
            st['cases'] += 1
            if fails:
                st['condensation fails'] += 1
                continue
            beta = len(idx)
            low = [o for o in H if o >= M and h.lev[o] in BELOW[lam]]
            ok1 = all(pi[o] == o for o in low)
            ok2 = {o for o in range(M, h.start[beta]) if h.lev[o] == lam} == \
                  {o for o in range(M, len(h.lev)) if h.lev[o] == lam}
            dom = h.dom(M)
            A = frozenset(x for x in range(M, len(h.lev)) if h.lev[x] == lam
                          and phi.fn(x, p, dom, h.lev, h.el, h.birth, h.io))
            db = h.dom(beta)
            Bset = frozenset(x for x in range(M, h.start[beta]) if h.lev[x] == lam
                             and phi.fn(x, pi[p], db, h.lev, h.el, h.birth, h.io))
            st['(i) fails'] += not ok1
            st['(ii) fails'] += not ok2
            st['(iii) fails'] += A != Bset
            moved = pi[p] != p
            st['beta < infinity'] += beta < M
            st['parameter moved by pi'] += moved
            st['A nonempty and not everything'] += 0 < len(A) < sum(1 for o in range(M, len(h.lev)) if h.lev[o] == lam)
            if moved:
                naive = frozenset(x for x in range(M, h.start[beta]) if h.lev[x] == lam
                                  and phi.fn(x, p, db, h.lev, h.el, h.birth, h.io))
                st['control: p not collapsed, moved cases where (iii) then fails'] += naive != A
                if exmp is None and naive != A:
                    exmp = dict(m=m, M=M, lam=lam, phi=phi.f, beta=beta, birth_of_p=h.birth[p], birth_of_pi_p=h.birth[pi[p]])
    print('seed', seed, dict(st))
    if exmp:
        print('  example (moved parameter matters):', exmp)


if __name__ == '__main__':
    main()
