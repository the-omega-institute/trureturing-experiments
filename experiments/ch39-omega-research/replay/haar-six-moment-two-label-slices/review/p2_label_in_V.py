"""Second reader, p2: one added label in V, the other arbitrary (Proposition 2 (iii) of the reviewed note), recomputed from scratch.

Hand derivation checked here:
 span{k_u : u in U} has the explicit basis  x1x2x3,  phi_m = x_m (3 x0^2 - x_m^2 + 3 sum_{n != m} x_n^2), m = 1,2,3,
 and phi_m(e_n) = -delta_mn, so the forms of this span vanishing at i, j, k are the multiples of x1x2x3.
 The nine conditions x1x2x3(h) = 0, x1x2x3(h cbar) = 0 (c in U) have exactly the twelve norm-2 rays as solutions.
"""
from itertools import product, combinations
from fractions import Fraction
import random
from lawlib import *

R = Report('p2  g in V, h arbitrary')
C = CUBIC_ODD
ev = lambda q: [value(m, q) for m in C]
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
G13 = [[int(192 * haar(add(a, b))) for b in C] for a in C]          # 192 * Haar pairing on the odd cubics
form = lambda d: [d.get(m, 0) for m in C]
pair = lambda A, B: sum(A[i] * G13[i][j] * B[j] for i in range(13) for j in range(13))
at = lambda A, q: sum(a * v for a, v in zip(A, ev(q)))

R.head('reduction to g = 1')
R.ok('U vbar = U and vbar U = U as sets of rays for v in V',
     all({ray(mul(u, bar(v))) for u in U} == set(map(ray, U)) == {ray(mul(bar(v), u)) for u in U} for v in V))
rnd = random.Random(203)
same = True
for _ in range(40):
    h = tuple(rnd.randint(-9, 9) for _ in range(4))
    if not any(h):
        continue
    for v in V:
        same &= address_set(U + (v, h)) == address_set(U + ((1, 0, 0, 0), mul(h, bar(v))))
R.ok('address sets of U+{v,h} and U+{1,h vbar} agree (40 random h, all v)', same)

R.head('odd cubics and the span of the kernels k_u')
R.ok('13 odd cubics', len(C) == 13)
R.ok('evaluation at U has rank 4 on the odd cubics', rank_int([ev(u) for u in U]) == 4)
x123 = form({(0, 1, 1, 1): 1})
E = lambda *p: tuple(sum(1 for z in p if z == k) for k in range(4))
phi = []
for m in (1, 2, 3):
    d = {E(0, 0, m): 3, E(m, m, m): -1}
    for n in (1, 2, 3):
        if n != m:
            d[E(m, n, n)] = 3
    phi.append(form(d))
# <x1x2x3, A> = (1/192) A_{123} and sum_u s1 s2 s3 A(u) = 8 A_{123};  <phi_m, A> * 192 / 12 = sum_u s_m A(u) / 8
unitv = [[int(i == j) for j in range(13)] for i in range(13)]
R.ok('192 <x1x2x3, A> = (1/8) sum_u s1s2s3 A(u) for all 13 basis forms A',
     all(8 * pair(x123, A) == sum(u[1] * u[2] * u[3] * at(A, u) for u in U) for A in unitv))
R.ok('192 <phi_m, A> = (12/8) sum_u s_m A(u) for all 13 basis forms A and m = 1,2,3',
     all(8 * pair(phi[m - 1], A) == 12 * sum(u[m] * at(A, u) for u in U) for A in unitv for m in (1, 2, 3)))
R.ok('so x1x2x3, phi_1, phi_2, phi_3 lie in span{k_u}; they are independent, hence a basis (rank 4)', rank_int([x123] + phi) == 4)
R.ok('values at i, j, k: x1x2x3 -> 0, phi_m(e_n) = -delta_mn',
     all(at(x123, V[n]) == 0 for n in (1, 2, 3)) and all(at(phi[m - 1], V[n]) == -int(m == n) for m in (1, 2, 3) for n in (1, 2, 3)))
# the same space S by brute linear algebra, not using the explicit basis:
# B in S iff  B is orthogonal to every A vanishing on U, and B(i)=B(j)=B(k)=0
A1 = null_int([ev(u) for u in U], 13)
R.ok('dim of the odd cubics vanishing on U is 9', len(A1) == 9)
S = null_int([[sum(A[i] * G13[i][j] for i in range(13)) for j in range(13)] for A in A1] + [ev(V[n]) for n in (1, 2, 3)], 13)
R.ok('S computed by linear algebra alone is one-dimensional and spanned by x1x2x3', len(S) == 1 and rank_int([S[0], x123]) == 1)
R.ok('H is positive definite (all leading minors positive)',
     all(int(fmpz_mat(k, k, [G13[i][j] for i in range(k) for j in range(k)]).det()) > 0 for k in range(1, 14)))
bad = null_int([[sum(A[i] * G13[i][j] for i in range(13)) for j in range(13)] for A in null_int([ev(u) for u in U[1:] + ((1, 1, 1, 2),)], 13)]
               + [ev(V[n]) for n in (1, 2, 3)], 13)
R.ok('control: with one label of U changed, S is no longer the line of x1x2x3', not (len(bad) == 1 and rank_int([bad[0], x123]) == 1), len(bad))

R.head('the space W at ordinary and special h')
def A_space(x):
    return null_int([ev(mul(x, bar(c))) for c in U], 13)
def W_space(h):
    return null_int([ev(mul(h, bar(c))) for c in U] + [ev(V[1]), ev(V[2]), ev(V[3]), ev(h)], 13)
samples = {'random': [tuple(rnd.randint(-9, 9) for _ in range(4)) for _ in range(30)],
           'h in V': list(V), 'h in U': list(U), 'h of norm 2': list(N2),
           'two coordinates zero': [(3, 4, 0, 0), (0, 5, 0, 12), (1, 0, 7, 0)],
           'three equal imaginary parts': [(1, 4, 4, 4), (3, 1, 1, 1), (0, 1, 1, 1), (5, -1, 1, 1)],
           'one coordinate zero': [(0, 1, 2, 3), (2, 0, 1, 1), (1, 1, 2, 0)]}
for name, L in samples.items():
    L = [h for h in L if any(h)]
    dA = [len(A_space(h)) for h in L]
    dW = [len(W_space(h)) for h in L]
    inS = [len(w) == 1 and rank_int([w[0], x123]) == 1 for w in (W_space(h) for h in L)]
    R.ok('%s: dim A_h >= 5 and dim W >= 1' % name, min(dA) >= 5 and min(dW) >= 1,
         'dim A_h in %s, dim W in %s, W = R x1x2x3 for %d of %d' % (sorted(set(dA)), sorted(set(dW)), sum(inS), len(L)))

R.head('the nine conditions on h: all 3^9 choices of a linear factor')
def factors(cb):
    """rows r_m with r_m . h = m-th imaginary coordinate of h * cb"""
    cols = [mul(e, cb) for e in V]
    return [[cols[k][m] for k in range(4)] for m in (1, 2, 3)]
def solve_all(labels):
    conds = [[[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]] + [factors(bar(c)) for c in labels]
    dims, rays_, n = {}, set(), 0
    big = []
    for ch in product(*conds):
        n += 1
        k = null_int(list(ch), 4)
        dims[len(k)] = dims.get(len(k), 0) + 1
        if len(k) == 1:
            rays_.add(ray(k[0]))
        elif len(k) > 1:
            big.append(k)
    return n, dims, rays_, big
n, dims, sol, big = solve_all(U)
R.ok('3^9 = 19683 choices; the null space is never of dimension 2 or more', n == 3 ** 9 and not big, dims)
R.ok('the solution rays are exactly the twelve norm-2 rays', sol == set(N2), len(sol))
n2, dims2, sol2, big2 = solve_all(((1, 1, 1, 2),) + U[1:])
R.ok('control: one label changed to 1+i+j+2k changes the solution set', sol2 != set(N2), (len(sol2), dims2))
def nine(h):
    p = lambda q: q[1] * q[2] * q[3]
    return p(h) == 0 and all(p(mul(h, bar(c))) == 0 for c in U)
R.ok('direct check: all integer rays with |coordinates| <= 9 satisfying the nine conditions are the twelve',
     {ray(h) for h in product(range(-9, 10), repeat=4) if any(h) and h[1] * h[2] * h[3] == 0 and nine(h)} == set(N2))
# the same nine conditions over prime fields: solutions in P^3(F_p) are the 12 reductions
for p in (5, 7, 11, 13, 17, 19, 23, 29, 31):
    red = set()
    for h in N2:
        x = next(v for v in h if v % p)
        i = pow(x, -1, p)
        red.add(tuple(v * i % p for v in h))
    found = set()
    for a in range(4):
        for rest in product(range(p), repeat=3 - a):
            h = (0,) * a + (1,) + rest
            if h[1] * h[2] * h[3] % p:
                continue
            ok = True
            for c in U:
                q = mul(h, bar(c))
                if q[1] * q[2] * q[3] % p:
                    ok = False
                    break
            if ok:
                found.add(h)
    R.ok('F_%d: the nine conditions have exactly the 12 reduced rays as solutions' % p, found == red, len(found))

R.head('hand proof of the last step, case b = 0 (the other cases by the cyclic symmetry)')
# h = (a,0,c,d), signs s1, p = s1 s2, q = s1 s3: one of a = d p - c q, a = s1 c p - d p, a = s1 d q + c q must hold
okf = True
for h in [tuple(rnd.randint(-9, 9) for _ in range(4)) for _ in range(200)]:
    a, b, c, d = h[0], 0, h[2], h[3]
    for s in product((1, -1), repeat=3):
        q_ = mul((a, 0, c, d), (1, -s[0], -s[1], -s[2]))
        p, q = s[0] * s[1], s[0] * s[2]
        okf &= (q_[1] == -s[0] * (a - (d * p - c * q))) and (q_[2] == -s[1] * (a - (s[0] * c * p - d * p))) and (q_[3] == -s[2] * (a - (s[0] * d * q + c * q)))
R.ok('the three factors for b = 0 are the stated linear conditions (200 random points, 8 sign choices)', okf)
R.ok('sign table: for every (e,f) the choice p=f, q=e, s1=-ef makes none of the three pairs (-q,p),(s1p,-p),(q,s1q) equal (e,f)',
     all((e, f) not in {(-q, p), (s * p, -p), (q, s * q)} for e in (1, -1) for f in (1, -1) for p, q, s in [(f, e, -e * f)]))
R.ok('cyclic symmetry: conjugation by 1+i+j+k permutes x1,x2,x3 cyclically and keeps U',
     mul(mul((1, 1, 1, 1), (5, 1, 2, 3)), (1, -1, -1, -1)) == (20, 12, 4, 8) and {ray(mul(mul((1, 1, 1, 1), u), (1, -1, -1, -1))) for u in U} == set(map(ray, U)))

R.head('h of norm 2: exact decision and address sets')
O_rays = set(map(ray, O24))
kinds, missing = set(), {}
for v in V:
    for h in N2:
        kinds.add(decide(U + (v, h))[0])
        A = set(address_set(U + (v, h)))
        hv = ray(mul(h, bar(v)))
        cos = {ray(mul(h, w)) for w in V}
        missing.setdefault((len(O_rays - A), hv[0] != 0), 0)
        missing[len(O_rays - A), hv[0] != 0] += 1
        if not (A <= O_rays and O_rays - A <= cos):
            kinds.add('address set not as stated')
R.ok('no law for U+{v,h}, all 48 pairs v in V, h of norm 2 (certificates verified)', kinds == {'none'}, kinds)
R.ok('they miss 2 rays of hK when h vbar has nonzero real part, 3 when it is imaginary', set(missing) == {(2, True), (3, False)}, missing)

R.head('direct search for a counterexample with g = 1')
def orbit_reps(B):
    """integer rays with |coordinates| <= B up to conjugation by O (rotations of the cube acting on (x1,x2,x3)) and conjugation"""
    seen, reps = set(), []
    rots = [(lambda o: (lambda q: ray(mul(mul(o, q), bar(o)))))(o) for o in O24]
    for h in product(range(0, B + 1), range(-B, B + 1), range(-B, B + 1), range(-B, B + 1)):
        if not any(h):
            continue
        r = ray(h)
        if r in seen:
            continue
        for f in rots:
            s = f(r)
            seen.add(s)
            seen.add(ray(bar(s)))
        reps.append(r)
    return reps, len(seen)
reps, tot = orbit_reps(7)
fast = slow = 0
found = []
for h in reps:
    A = address_set(U + ((1, 0, 0, 0), h))
    if no_law_fast(A):
        fast += 1
    else:
        slow += 1
        if decide_rays(A)[0] == 'law':
            found.append(h)
R.ok('integer rays h with |coordinates| <= 7: none has a law with g = 1', not found,
     '%d rays in %d classes; %d settled by the modular rank criterion, %d by exact certificates' % (tot, len(reps), fast, slow))
R.done()
