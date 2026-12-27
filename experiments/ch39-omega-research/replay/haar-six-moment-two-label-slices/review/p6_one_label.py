"""Second reader, p6: one added label (Proposition 1) without using the archived Proposition 3, and Proposition 2 (i), (ii).

Certificate found by the second reader (linear algebra over invariants, then rounded to a short form):  F(g;q) is bihomogeneous of degree 4 in
g = (a,b,c,d) and 6 in q = (x0,x1,x2,x3).  It is the sum over the list ORB of  coefficient * (signed orbit sum of one monomial)
under the 96 substitutions (g,q) -> (o g obar v, o q obar), o in O (24 rays, conjugation normalised to a signed permutation),
v in V.  The group is only used to write F down.  Every property is then checked on the fully expanded polynomial:
  F(g;t) = 0 for the 12 rays t of T,  F(g; g cbar) = 0 and F(g; c gbar) = 0 for the 8 labels c,  as polynomials in g,
  Haar mean over q = |g|^4 / 32.
Hence for every real g != 0 the form F(g;.) vanishes at all addresses of U + {g} but has positive mean: no law.
"""
from itertools import product
from fractions import Fraction
import random
from lawlib import *

R = Report('p6  one added label')
ORB = [   # coefficient, exponents in g, exponents in q
    (1, (4, 0, 0, 0), (2, 4, 0, 0)), (-1, (4, 0, 0, 0), (2, 2, 2, 0)),
    (1, (3, 1, 0, 0), (0, 0, 5, 1)), (1, (3, 1, 0, 0), (0, 2, 3, 1)), (1, (3, 1, 0, 0), (2, 0, 3, 1)),
    (4, (2, 2, 0, 0), (0, 0, 4, 2)), (-8, (2, 2, 0, 0), (0, 2, 4, 0)), (-8, (2, 2, 0, 0), (0, 2, 2, 2)), (8, (2, 2, 0, 0), (0, 4, 2, 0)),
    (-2, (2, 2, 0, 0), (2, 0, 4, 0)), (-2, (2, 2, 0, 0), (2, 0, 2, 2)), (2, (2, 2, 0, 0), (2, 2, 2, 0)), (2, (2, 2, 0, 0), (2, 4, 0, 0)),
    (-6, (2, 1, 1, 0), (0, 1, 1, 4)), (-5, (2, 1, 1, 0), (0, 3, 1, 2)), (-3, (2, 1, 1, 0), (0, 5, 1, 0)), (22, (2, 1, 1, 0), (0, 3, 3, 0)),
    (-2, (2, 1, 1, 0), (2, 1, 1, 2)), (1, (2, 1, 1, 0), (2, 3, 1, 0)), (-24, (1, 1, 1, 1), (0, 4, 2, 0))]


def signed_permutation(f):
    out = []
    for e in V:
        w = f(e)
        nz = [i for i in range(4) if w[i]]
        assert len(nz) == 1
        out.append((nz[0], 1 if w[nz[0]] > 0 else -1))
    return out


def pull(sp, m):
    e, s = [0] * 4, 1
    for i, (k, sg) in enumerate(sp):
        e[i] = m[k]
        if sg < 0 and m[k] % 2:
            s = -s
    return tuple(e), s


GROUP = [(signed_permutation(lambda q: mul(mul(mul(o, q), bar(o)), v)), signed_permutation(lambda q: mul(mul(o, q), bar(o)))) for o in O24 for v in V]
F = {}
for co, a, m in ORB:
    orb = {}
    for gm, qm in GROUP:
        a2, s1 = pull(gm, a)
        m2, s2 = pull(qm, m)
        s = s1 * s2
        assert orb.get((a2, m2), s) == s
        orb[a2, m2] = s
    for k, s in orb.items():
        assert k not in F
        F[k] = co * s
R.ok('F has bidegree (4,6)', all(sum(a) == 4 and sum(m) == 6 for a, m in F), '%d monomials' % len(F))


# polynomials in g as dictionaries exponent -> integer
def pmul(P, Q):
    out = {}
    for a, x in P.items():
        for b, y in Q.items():
            k = (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])
            out[k] = out.get(k, 0) + x * y
    return {k: v for k, v in out.items() if v}


def substitute(form, coords):
    """form(g; q) with q_k replaced by the polynomial coords[k] in g"""
    pw = [[{(0, 0, 0, 0): 1}] for _ in range(4)]
    for k in range(4):
        for _ in range(6):
            pw[k].append(pmul(pw[k][-1], coords[k]))
    cache, out = {}, {}
    for (a, m), co in form.items():
        if m not in cache:
            P = pw[0][m[0]]
            for t in (1, 2, 3):
                P = pmul(P, pw[t][m[t]])
            cache[m] = P
        for b, x in cache[m].items():
            k = (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])
            out[k] = out.get(k, 0) + co * x
    return {k: v for k, v in out.items() if v}


def linear(f):
    """coordinates of a linear map f(g) as linear polynomials in g"""
    return [{V[i]: f(V[i])[k] for i in range(4) if f(V[i])[k]} for k in range(4)]


const = lambda t: [({(0, 0, 0, 0): t[k]} if t[k] else {}) for k in range(4)]
R.ok('F(g;t) = 0 identically in g for the twelve rays of T', all(substitute(F, const(t)) == {} for t in T))
R.ok('F(g; g cbar) = 0 identically in g for the eight labels c', all(substitute(F, linear(lambda q, c=c: mul(q, bar(c)))) == {} for c in U))
R.ok('F(g; c gbar) = 0 identically in g for the eight labels c', all(substitute(F, linear(lambda q, c=c: mul(c, bar(q)))) == {} for c in U))
mean = {}
for (a, m), co in F.items():
    mean[a] = mean.get(a, 0) + co * haar(m)
mean = {k: v for k, v in mean.items() if v}
n2 = {(2, 0, 0, 0): 1, (0, 2, 0, 0): 1, (0, 0, 2, 0): 1, (0, 0, 0, 2): 1}
R.ok('Haar mean of F(g;.) is |g|^4 / 32', mean == {k: Fraction(v, 32) for k, v in pmul(n2, n2).items()})
G = dict(F)
k0 = next(iter(G))
G[k0] += 1
R.ok('control: with one coefficient changed the vanishing fails',
     not (all(substitute(G, const(t)) == {} for t in T) and all(substitute(G, linear(lambda q, c=c: mul(q, bar(c)))) == {} for c in U)))
R.note('consequence: for every real g != 0 there is no law on U + {g}; the archived Proposition 3 is not needed')

R.head('how the note uses the archived Proposition 3')
rnd = random.Random(6)
sub = True
for _ in range(100):
    g = tuple(rnd.randint(-9, 9) for _ in range(4))
    if any(g):
        sub &= set(address_set(U + (g,))) <= set(address_set(U + (g, mul(V[1], g))))
R.ok('addresses of U+{g} are contained in those of U+{g, i g} (100 random g)', sub)

R.head('Proposition 2 (i), (ii): address sets')
same1 = same2 = True
for _ in range(100):
    h = tuple(rnd.randint(-9, 9) for _ in range(4))
    if not any(h):
        continue
    for u in U:
        same1 &= address_set(U + (u, h)) == address_set(U + (h,))
    k = rnd.choice([-3, -1, 1, 2, 5])
    same2 &= address_set(U + (h, tuple(k * x for x in h))) == address_set(U + (h,))
R.ok('g in U: the address set is that of U+{h}', same1)
R.ok('h = t g: the address set is that of U+{g}', same2)

R.head('direct search: one label')
seen, reps, B = set(), [], 6
for h in product(range(0, B + 1), range(-B, B + 1), range(-B, B + 1), range(-B, B + 1)):
    if not any(h):
        continue
    r = ray(h)
    if r in seen:
        continue
    for o in O24:
        for v in V:
            seen.add(ray(mul(mul(mul(o, r), bar(o)), v)))
    reps.append(r)
kinds = {}
for h in reps:
    A = address_set(U + (h,))
    kinds[h] = 'none' if no_law_fast(A) else decide_rays(A)[0]
R.ok('integer rays with |coordinates| <= %d: no law with one added label' % B, set(kinds.values()) == {'none'}, '%d classes under the 96 maps' % len(reps))
val = lambda g, q: sum(co * value(a, g) * value(m, q) for (a, m), co in F.items())
okd = True
for h in reps:
    okd &= all(val(h, a) == 0 for a in address_set(U + (h,)))
R.ok('direct evaluation of F at all addresses of U+{g} gives zero on these %d integer rays g' % len(reps), okd)
R.done()
