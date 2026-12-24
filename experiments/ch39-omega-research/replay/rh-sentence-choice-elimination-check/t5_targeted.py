#!/usr/bin/env python3
"""Targeted version of t5_check.py: parameters that the collapse really moves, formulas that notice it.

For every toy hierarchy all sets p of layer 2 and of layer omega+1 are used as parameter, lambda = 0, with formulas that
compare p with later sets, e.g. phi(x,p) = 'x lies in a layer-1 set that comes after p'.  The tested identity is
{x : phi^{S_inf}(x,p)} = def_{S_beta}(phi, 0, pi(p)).  The control uses p in place of pi(p) in S_beta.
"""
import collections
import random
import sys
import time
import cond_check2 as c
import cond_design as d
import t5_check as t

L1, L2, W1 = 1, 2, c.W1


def formulas():
    AND, NOT, ex = d.AND, d.NOT, d.ex
    out = []
    for lay in (1, 2, W1):
        out.append(ex('y', AND(('in', 'x', 'y'), ('lev', 'y', 1), ('prec', 'p', 'y'))))
        out.append(ex('y', AND(('in', 'x', 'y'), ('lev', 'y', 1), NOT(('in', 'y', 'p')), ('prec', 'y', 'p'))))
        out.append(ex('y', AND(('in', 'x', 'y'), ('lev', 'y', 1),
                               ex('z', AND(('lev', 'z', lay), ('prec', 'p', 'z'), ('prec', 'z', 'y'))))))
        out.append(ex('y', AND(('in', 'x', 'y'), ('lev', 'y', 1), NOT(('in', 'y', 'p')),
                               ex('z', AND(('lev', 'z', lay), ('in', 'y', 'z'))))))
        out.append(ex('y', AND(('born', 'p', 'y'), ex('z', AND(('in', 'x', 'z'), ('lev', 'z', 1), NOT(('born', 'z', 'y')))))))
    return [c.Phi(f, True) for f in dict.fromkeys(out)]


def main():
    tmax, seed = float(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    t0 = time.time()
    st = collections.Counter()
    example = None
    forms = formulas()
    while time.time() - t0 < tmax:
        m, M = rng.choice([4, 5, 6]), rng.choice([10, 12, 14, 16])
        g = d.gamma(rng)
        h = c.Hier(m, M, g, 110)
        if not h.ok:
            continue
        st['hierarchies'] += 1
        tops = [o for o in range(M, len(h.lev)) if h.lev[o] in (L2, W1)]
        for p in rng.sample(tops, min(8, len(tops))):
            if time.time() - t0 > tmax:
                break
            for phi in rng.sample(forms, 3):
                H = t.close_inf(h, {p} | set(h.nums), phi, p, 0, d.Least)
                fails, idx, pi = c.check(h, H)
                st['cases'] += 1
                if fails:
                    st['condensation fails'] += 1
                    continue
                beta, dom = len(idx), h.dom(M)
                db = h.dom(beta)
                args = (h.lev, h.el, h.birth, h.io)
                A = {x for x in h.nums if phi.fn(x, p, dom, *args)}
                B = {x for x in h.nums if phi.fn(x, pi[p], db, *args)}
                st['identity fails'] += A != B
                if pi[p] != p:
                    st['parameter moved'] += 1
                    st['parameter moved and A nonempty'] += bool(A)
                    naive = {x for x in h.nums if phi.fn(x, p, db, *args)}
                    st['control fails (p instead of pi(p))'] += naive != A
                    if naive != A and example is None:
                        example = dict(m=m, M=M, phi=phi.f, stage_of_p=h.birth[p], stage_of_pi_p=h.birth[pi[p]], beta=beta,
                                       A=[h.nums.index(x) for x in sorted(A)], naive=[h.nums.index(x) for x in sorted(naive)])
    print('seed', seed, dict(st))
    print('  example:', example)


if __name__ == '__main__':
    main()
