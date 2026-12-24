#!/usr/bin/env python3
"""Hand-designed toy hierarchies for the comprehension step (T5) of section 5.2, with parameters moved by the collapse.

Gamma = {EMPTY, ALL, GROW} (see cond_design.py) for all three clock layers and both polarities, m = 4..7 numbers,
M = 10..18 stages.  Every set p of layer 2 and omega+1 is used as parameter, lambda = 0, all formulas of t5_targeted.py
plus five that compare p with sets of the same or a higher layer (these can be moved themselves).
Prints one worked example in full.
"""
import collections
import itertools
import sys
import cond_check2 as c
import cond_design as d
import t5_check as t
import t5_targeted as tt

L0, L1, L2, W1 = 0, 1, 2, c.W1


def show(h, o):
    """readable name of an object"""
    if o in h.nums:
        return str(h.nums.index(o))
    if o in h.base:
        return 'i(%s)' % show(h, h.base[o])
    return '{%s}' % ','.join(show(h, e) for e in sorted(h.el[o]))


def main():
    st = collections.Counter()
    worked = None
    AND, NOT, ex = d.AND, d.NOT, d.ex
    forms = tt.formulas()
    # x lies in an element of a layer-2 set that comes after p / that is not after p and differs from p
    for lit in (('prec', 'p', 'y'), AND(NOT(('eq', 'y', 'p')), NOT(('prec', 'p', 'y')))):
        forms.append(c.Phi(ex('y', AND(('lev', 'y', L2), lit, ex('z', AND(('in', 'z', 'y'), ('in', 'x', 'z'))))), True))
        forms.append(c.Phi(ex('y', AND(('lev', 'y', W1), lit, ex('z', AND(('in', 'z', 'y'), ('iota', 'x', 'z'))))), True))
    # x lies in a layer-1 set that is not born at the stage of p, while p has a stage
    forms.append(c.Phi(AND(ex('y', ('born', 'p', 'y')), ex('z', AND(('lev', 'z', L1), ('in', 'x', 'z')))), True))
    for clock, pol, m, M in itertools.product((L1, L2, W1), (False, True), (4, 5, 6), (10, 13, 16)):
        g = [c.Phi(('not', ('T',)), False), c.Phi(d.NOT(('lev', 'x', L0)), False), c.Phi(d.grow(clock, pol), False)]
        h = c.Hier(m, M, g, 200)
        if not h.ok:
            continue
        st['hierarchies'] += 1
        dom = h.dom(M)
        args = (h.lev, h.el, h.birth, h.io)
        for p in [o for o in range(M, len(h.lev)) if h.lev[o] in (L2, W1)]:
            H0 = c.close(h, {p} | set(h.nums), d.Least)
            f0, idx0, pi0 = c.check(h, H0)
            st['hulls'] += 1
            st['condensation fails'] += bool(f0)
            if f0 or pi0[p] == p:
                continue
            st['parameters moved by the collapse'] += 1
            for phi in forms:
                H = t.close_inf(h, H0, phi, p, 0, d.Least)
                fails, idx, pi = c.check(h, H)
                st['(T5) cases'] += 1
                if fails:
                    st['condensation fails'] += 1
                    continue
                db = h.dom(len(idx))
                A = {x for x in h.nums if phi.fn(x, p, dom, *args)}
                B = {x for x in h.nums if phi.fn(x, pi[p], db, *args)}
                st['identity fails'] += A != B
                st['p still moved'] += pi[p] != p
                if pi[p] != p:
                    st['p still moved, A nonempty'] += bool(A)
                    naive = {x for x in h.nums if phi.fn(x, p, db, *args)}
                    st['control fails (p itself instead of pi(p))'] += naive != A
                    if naive != A and worked is None:
                        worked = [
                            'worked example: m=%d numbers, M=%d stages, clock layer %s, polarity %s' % (m, M, clock, pol),
                            '  layer-1 sets with stage of birth: ' + ', '.join(
                                '%s@%s' % (show(h, o), h.birth[o]) for o in range(M, len(h.lev)) if h.lev[o] == 1),
                            '  p = %s, born at stage %d' % (show(h, p), h.birth[p]),
                            '  index set of H = %s, so beta = %d' % (idx, len(idx)),
                            '  pi(p) = %s, born at stage %d' % (show(h, pi[p]), h.birth[pi[p]]),
                            '  formula phi(x,p) = %s' % (phi.f,),
                            '  {x : phi in S_inf} = %s ; def_{S_beta}(phi,pi(p)) = %s ; with p instead of pi(p): %s' % tuple(
                                sorted(h.nums.index(x) for x in s) for s in (A, B, naive))]
    print(dict(st))
    print('\n'.join(worked or ['no worked example found']))


if __name__ == '__main__':
    main()
