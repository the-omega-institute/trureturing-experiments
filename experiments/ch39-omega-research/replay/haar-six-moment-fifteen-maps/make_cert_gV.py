"""exact certificate for the twelve labels  old + {g, g i, g j, g k}; writes cert_gV.json.

F_g(q) = (1 - perm R_g)(1 - perm R_q) - sum_i y_i(g) f_i(q), multipliers of degree <= 3 in the entries of R_g (cert_gv.py explains the
set-up).  Conditions: F_g(g conj c) = 0 for the two classes of old labels and F_g(g v conj g) = 0 for v = i, j, k.  The solution is
unique.  This program only PRODUCES the certificate; check_cert_gV.py verifies it from the definitions."""
import json
import random
import sys
from math import gcd
from flint import nmod_mat, fmpq, fmpz_mat, fmpq_mpoly_ctx, Ordering
from book_defs import EXP, OLD, QI, QJ, QK, mul, conj, n2
from cert_search import P, rot, independent
from cert_gv import BAS as BAS_INDEX, CLASSES, exps
from sparse_search import perm

K = 3
BAS = {cl: [{EXP[k]: c for k, c in f.items()} for f in l] for cl, l in BAS_INDEX.items()}
ex = {k: independent(sorted(v, key=lambda e: (sum(e), max(e), e))) for k, v in exps(K).items()}
names = [(cl, i, e) for cl in CLASSES for i in range(len(BAS[cl])) for e in ex[CLASSES[cl]]]
n = len(names)


def mono(q):
    return {m: q[0]**m[0] * q[1]**m[1] * q[2]**m[2] * q[3]**m[3] for m in EXP}


def rows_at(g):
    N = n2(g)
    R = [[fmpq(x, N) for x in r] for r in rot(g)]
    fl = [x for r in R for x in r]
    val = {}
    for k, l in ex.items():
        val[k] = []
        for e in l:
            z = fmpq(1)
            for i in range(9):
                for _ in range(e[i]):
                    z *= fl[i]
            val[k].append(z)
    d = 1 - perm(R)
    out = []
    for q in [mul(g, conj(OLD[0])), mul(g, conj(OLD[7]))] + [mul(mul(g, v), conj(g)) for v in (QI, QJ, QK)]:
        nq = n2(q)
        mo = mono(q)
        row = []
        for cl in CLASSES:
            for f in BAS[cl]:
                z = sum((c * mo[m] for m, c in f.items()), fmpq(0)) / nq**3
                row += [z * v for v in val[CLASSES[cl]]]
        Rq = [[fmpq(x, nq) for x in r] for r in rot(q)]
        out.append(row + [d * (1 - perm(Rq))])
    return out


rnd = random.Random(1845)
rows = []
while len(rows) < 2 * n:
    g = tuple(rnd.randint(-6, 6) for _ in range(4))
    if any(g):
        for r in rows_at(g):
            den = 1
            for x in r:
                den = den * int(x.q) // gcd(den, int(x.q))
            rows.append([int(x * den) for x in r])
M = nmod_mat(len(rows), n, [x % P for r in rows for x in r[:-1]], P)
assert M.rank() == n == 192, 'the sample points must determine the solution'
Mt = nmod_mat(n, len(rows), [rows[i][j] % P for j in range(n) for i in range(len(rows))], P)
Rt, rk = Mt.rref()
pr = []
for i in range(rk):
    j = pr[-1] + 1 if pr else 0
    while int(Rt[i, j]) == 0:
        j += 1
    pr.append(j)
X = fmpz_mat(n, n, [rows[i][j] for i in pr for j in range(n)]).solve(fmpz_mat(n, 1, [rows[i][n] for i in pr]))
sol = {names[j]: X[j, 0] for j in range(n) if X[j, 0] != 0}
bad = sum(1 for r in rows if sum((X[j, 0] * r[j] for j in range(n)), fmpq(0)) != r[n])
print('unknowns', n, 'nonzero', len(sol), 'violated sample equations', bad)
assert bad == 0
ctx = fmpq_mpoly_ctx.get(('a', 'b', 'c', 'd', 'w', 'x', 'y', 'z'), Ordering.lex)
v = ctx.gens()
gv, qv = v[:4], v[4:]
N, Nq = n2(gv), n2(qv)
r = [x for row in rot(gv) for x in row]
F = (N**3 - perm(rot(gv))) * (Nq**3 - perm(rot(qv)))
for (cl, i, e), c in sol.items():
    y = ctx.constant(c) * N**(K - sum(e))
    for k in range(9):
        for _ in range(e[k]):
            y *= r[k]
    f = ctx.constant(0)
    for m, x in BAS[cl][i].items():
        f += ctx.constant(x) * qv[0]**m[0] * qv[1]**m[1] * qv[2]**m[2] * qv[3]**m[3]
    F -= y * f
den = 1
for c in F.coeffs():
    den = den * int(c.q) // gcd(den, int(c.q))
Phi, cont = {}, 0
for mon, c in zip(F.monoms(), F.coeffs()):
    x = int(c * den)
    cont = gcd(cont, x)
    Phi.setdefault(tuple(int(z) for z in mon[4:]), []).append((x, [int(z) for z in mon[:4]]))
Phi = {m: [(c // cont, e) for c, e in l] for m, l in Phi.items()}
json.dump(dict(type='gV', K=K, degree_in_g=2 * K, exponents_order='q = q0 + q1 i + q2 j + q3 k; g = a + b i + c j + d k',
               phi=[dict(m=list(m), terms=[[str(c)] + e for c, e in Phi[m]]) for m in sorted(Phi)]), open('cert_gV.json', 'w'))
print('written cert_gV.json; monomials in q', len(Phi), 'terms', sum(map(len, Phi.values())), 'largest coefficient', max(abs(c) for l in Phi.values() for c, _ in l))
