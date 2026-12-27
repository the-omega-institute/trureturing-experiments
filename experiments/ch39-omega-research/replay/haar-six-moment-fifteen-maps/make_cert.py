"""compute an exact global certificate for one type and write it to cert_<type>.json.

F_g(q) = delta(g) (1 - perm R_q) - sum_i y_i(g) f_i(q),   delta(g) = 1 - perm R_g,
f_i: 23 functions of R_q that vanish on T and have Haar mean zero, averaged over q -> conj(q), q -> i q conj(i);
y_i: polynomials of degree <= K in the entries of R_g.  Condition: F_g = 0 on g conj(c) (c old) and on g conj(h).
The unknown coefficients of the y_i are found by exact linear algebra over Q at small integral points g.
Then N^K F_g(q) |q|^6 is expanded into  sum_m Phi_m(a,b,c,d) q^m  over the 30 invariant monomials q^m.

This program only PRODUCES the certificate.  check_cert.py verifies it from the definitions of the book alone.
usage: python3 make_cert.py I 6 ;  python3 make_cert.py II 5
"""
import json
import random
import sys
import time
from math import gcd
from flint import fmpq, fmpz, fmpz_mat, fmpq_mat, nmod_mat, fmpq_mpoly_ctx, Ordering
from book_defs import mul, conj, n2, OLD
from reduced import partner, EXP30
from cert_search import P, exponents, independent, rot, eval_monos, points
from sparse_search import tests, perm, sym_tests

T0 = time.time()
EVT = ['P00', 'P11', 'P22', 'C00', 'C11', 'C22', 'L00', 'L11', 'L22', 'H00', 'H11', 'H22', 'O0', 'O1']
ODT = ['P12', 'C12', 'L12', 'H12', 'H21', 'W0', 'W1', 'pi', 'al']


def log(*a):
    print(*a, f'[{time.time()-T0:.0f}s]', flush=True)


def small_points(n, seed):
    """integral points, no two in the same orbit of V x V (left and right multiplication by i, j, k)"""
    from book_defs import ONE, QI, QJ, QK, primitive
    rnd = random.Random(seed)
    seen, out = set(), []
    B = 7
    while len(out) < n:
        g = tuple(rnd.randint(-B, B) for _ in range(4))
        if not any(g) or primitive(g) in seen:
            if rnd.random() < 0.01:
                B += 1
            continue
        for s in (ONE, QI, QJ, QK):
            for t in (ONE, QI, QJ, QK):
                seen.add(primitive(mul(mul(s, g), t)))
        out.append(g)
    return out


# rank of the system at random points of the 31-bit prime field (cert_search.py, saturated); the sample points must
# reach the same rank, otherwise the solution is only an interpolation and not an identity
EXPECTED_RANK = {('II', 5): 410, ('I', 6): 685, ('II', 6): 675}


def rows_exact(typ, g, bev, bod):
    """three equations at the integral point g, over Q: list of (row, rhs)"""
    N = n2(g)
    R = [[fmpq(x, N) for x in r] for r in rot(g)]
    fl = [x for r in R for x in r]

    def mon(e):
        z = fmpq(1)
        for i in range(9):
            for _ in range(e[i]):
                z *= fl[i]
        return z
    ve, vo = [mon(e) for e in bev], [mon(e) for e in bod]
    d = 1 - perm(R)
    h = partner(g, typ)
    out = []
    for c in (OLD[0], OLD[7], None):
        q = mul(g, conj(c)) if c else mul(g, conj(h))
        t, k = sym_tests(q, False)
        out.append(([t[a] * v for a in EVT for v in ve] + [t[a] * v for a in ODT for v in vo], k * d))
    return out


def main(typ, K):
    ev, od = exponents(K)
    key = lambda e: (sum(e), max(e), e)
    bev, bod = independent(sorted(ev, key=key)), independent(sorted(od, key=key))
    names = [(t, e) for t in EVT for e in bev] + [(t, e) for t in ODT for e in bod]
    n = len(names)
    log('unknowns', n)
    pts = small_points(int(n / 1.9) + 60, 1840 + K)
    rows, rhs = [], []
    for g in pts:
        for r, z in rows_exact(typ, g, bev, bod):
            den = 1
            for x in r + [z]:
                q = int(x.q)
                den = den * q // gcd(den, q)
            rows.append([int(x * den) for x in r])
            rhs.append(int(z * den))
    log('equations', len(rows))
    M = nmod_mat(len(rows), n, [x % P for r in rows for x in r], P)
    # pivot columns, late columns are left out (set to zero)
    R, rk = M.rref()
    piv = []
    for i in range(rk):
        j = piv[-1] + 1 if piv else 0
        while int(R[i, j]) == 0:
            j += 1
        piv.append(j)
    # independent rows for these columns
    Mt = nmod_mat(rk, len(rows), [rows[i][j] % P for j in piv for i in range(len(rows))], P)
    Rt, rkt = Mt.rref()
    assert rkt == rk
    pr = []
    for i in range(rk):
        j = pr[-1] + 1 if pr else 0
        while int(Rt[i, j]) == 0:
            j += 1
        pr.append(j)
    log('rank', rk)
    assert rk == EXPECTED_RANK[typ, K], 'sample points are not saturated'
    A = fmpz_mat(rk, rk, [rows[i][j] for i in pr for j in piv])
    b = fmpz_mat(rk, 1, [rhs[i] for i in pr])
    X = A.solve(b)
    sol = {names[j]: X[i, 0] for i, j in enumerate(piv) if X[i, 0] != 0}
    big = max(max(abs(int(v.p)), int(v.q)) for v in sol.values())
    log('solved; nonzero coefficients', len(sol), 'largest numerator/denominator has', len(str(big)), 'digits')
    bad = sum(1 for r, z in zip(rows, rhs) if sum((sol.get(nm, 0) * x for nm, x in zip(names, r) if nm in sol), fmpq(0)) != z)
    log('equations violated at the sample points:', bad)
    assert bad == 0
    # expansion into polynomials in g and q:  variables a,b,c,d (g) and w,x,y,z (q)
    ctx = fmpq_mpoly_ctx.get(('a', 'b', 'c', 'd', 'w', 'x', 'y', 'z'), Ordering.lex)
    v = ctx.gens()
    gv, qv = v[:4], v[4:]
    N, Nq = n2(gv), n2(qv)
    r = [x for row in rot(gv) for x in row]
    # multipliers, homogenised with N
    Npow = [ctx.constant(1)]
    for _ in range(K):
        Npow.append(Npow[-1] * N)
    cache = {}

    def mono_g(e):
        if e not in cache:
            z = ctx.constant(1)
            for i in range(9):
                for _ in range(e[i]):
                    z *= r[i]
            cache[e] = z * Npow[K - sum(e)]
        return cache[e]
    # tests as sextic forms in q: evaluate with homogenising variable: each test is a polynomial of degree <= 3 in the
    # entries of R_q; use the exact interpolation-free route: treat entries as r_ip(q) and homogenise by degree
    E = (1, -1, -1)
    rq = rot(qv)

    class H:      # polynomial in entries graded by degree: dict degree -> form
        def __init__(self, d):
            self.d = d

        def __add__(self, o):
            o = o if isinstance(o, H) else H({0: ctx.constant(o)})
            d = dict(self.d)
            for k, x in o.d.items():
                d[k] = d[k] + x if k in d else x
            return H(d)
        __radd__ = __add__

        def __neg__(self):
            return H({k: -x for k, x in self.d.items()})

        def __sub__(self, o):
            return self + (-o if isinstance(o, H) else H({0: ctx.constant(-o)}))

        def __rsub__(self, o):
            return (-self) + o

        def __mul__(self, o):
            if not isinstance(o, H):
                return H({k: x * o for k, x in self.d.items()})
            d = {}
            for k, x in self.d.items():
                for l, y in o.d.items():
                    d[k + l] = d[k + l] + x * y if k + l in d else x * y
            return H(d)
        __rmul__ = __mul__

        def form(self):
            z = ctx.constant(0)
            for k, x in self.d.items():
                assert k <= 3
                z += x * Nq**(3 - k)
            return z
    tot, kap = None, None
    for tr in (0, 1):
        for sg in (0, 1):
            Y = [[H({1: (rq[j][i] if tr else rq[i][j]) * (E[i] * E[j] if sg else 1)}) for j in range(3)] for i in range(3)]
            t = tests(Y)
            k1 = 1 - perm(Y)
            tot = t if tot is None else {a: tot[a] + t[a] for a in t}
            kap = k1 if kap is None else kap + k1
    forms = {a: x.form() for a, x in tot.items() if a in EVT + ODT}
    rG = [[H({1: x}) for x in row] for row in rot(gv)]
    # delta(g) * N^K
    permg = perm(rot(gv))
    F = kap.form() * (Npow[3] - permg) * Npow[K - 3]
    log('expanding')
    for a in EVT + ODT:
        y = ctx.constant(0)
        for (t, e), c in sol.items():
            if t == a:
                y += mono_g(e) * c
        F -= y * forms[a]
    den = 1
    for c in F.coeffs():
        den = den * int(c.q) // gcd(den, int(c.q))
    Phi = {}
    for mon, c in zip(F.monoms(), F.coeffs()):
        Phi.setdefault(tuple(int(z) for z in mon[4:]), []).append((int(c * den), [int(z) for z in mon[:4]]))
    cont = 0
    for l in Phi.values():
        for c, _ in l:
            cont = gcd(cont, c)
    Phi = {m: [(c // cont, e) for c, e in l] for m, l in Phi.items()}
    assert set(Phi) <= set(EXP30), 'non-invariant monomials'
    out = dict(type=typ, K=K, degree_in_g=2 * K, exponents_order='q = q0 + q1 i + q2 j + q3 k; g = a + b i + c j + d k',
               phi=[dict(m=list(m), terms=[[str(c)] + e for c, e in Phi[m]]) for m in sorted(Phi)])
    fn = f'cert_{typ}.json'
    json.dump(out, open(fn, 'w'))
    mx = max(abs(c) for l in Phi.values() for c, _ in l)
    log('written', fn, '; monomials in q', len(Phi), '; terms', sum(len(l) for l in Phi.values()), '; largest coefficient', mx)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]))
