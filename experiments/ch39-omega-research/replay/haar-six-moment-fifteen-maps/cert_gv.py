"""does a global certificate exist for h = g i (the map h = g v)?   Linear algebra modulo a 31-bit prime.

F_g(q) = (1 - perm R_g) (1 - perm R_q) - sum_i y_i(g) f_i(q);  f_i: the 41 sextic forms with even degree in (q1,q2,q3) that vanish on T
and have Haar mean 0, chosen with a definite character under q -> s q conj(s), s in V;  y_i: polynomials of degree <= K in the entries of R_g
with the same left character and trivial right character.  Then F_(s g s')(s q conj s) = F_g(q), so the conditions are
F_g(g conj c) = 0 for one c in each of the two classes of old labels, and F_g(g i conj g) = 0.
usage: python3 cert_gv.py Kmin Kmax"""
import sys, time
from flint import nmod_mat, fmpq, fmpq_mat
from cert_search import P, rot, points, eval_monos, independent
from book_defs import EXP, HAAR, OLD, ONE, QI, QJ, QK, mul, conj, n2
from sparse_search import perm
T0 = time.time()


def class_of(m):
    return (m[1] % 2, m[2] % 2, m[3] % 2)


CLASSES = {(0, 0, 0): None, (0, 1, 1): 0, (1, 0, 1): 1, (1, 1, 0): 2}      # value: which row character chi_i


def basis():
    """{class: list of dicts monomial -> integer}, zero mean, zero on T"""
    out = {}
    for cl in CLASSES:
        ms = [k for k, m in enumerate(EXP) if class_of(m) == cl and m[0] % 2 == 0]
        cond = []
        for q in [ONE, QI, QJ, QK] + OLD:
            cond.append([fmpq(q[0]**EXP[k][0] * q[1]**EXP[k][1] * q[2]**EXP[k][2] * q[3]**EXP[k][3]) for k in ms])
        cond.append([HAAR[k] for k in ms])
        M = fmpq_mat(len(cond), len(ms), [x for r in cond for x in r])
        R, r = M.rref()
        piv = []
        for i in range(r):
            piv.append(next(j for j in range(len(ms)) if R[i, j] != 0))
        vec = []
        for f in range(len(ms)):
            if f in piv:
                continue
            v = [fmpq(0)] * len(ms)
            v[f] = fmpq(1)
            for i, p in enumerate(piv):
                v[p] = -R[i, f]
            vec.append({ms[k]: x for k, x in enumerate(v) if x != 0})
        out[cl] = vec
    return out


BAS = basis()
assert [len(BAS[c]) for c in CLASSES] == [14, 9, 9, 9]


def exps(K):
    """monomials in the nine entries, right character trivial, sorted by left character: None or 0, 1, 2"""
    out = {None: [], 0: [], 1: [], 2: []}

    def rec(i, left, cur):
        if i == 9:
            n = [cur[0:3], cur[3:6], cur[6:9]]
            rs = [sum(x) % 2 for x in n]
            cs = [(n[0][p] + n[1][p] + n[2][p]) % 2 for p in range(3)]
            if cs[0] == cs[1] == cs[2]:
                if rs[0] == rs[1] == rs[2]:
                    out[None].append(tuple(cur))
                else:
                    k = next(i for i in range(3) if rs[(i + 1) % 3] == rs[(i + 2) % 3])
                    out[k].append(tuple(cur))
            return
        for e in range(left + 1):
            rec(i + 1, left - e, cur + [e])
    rec(0, K, [])
    return out


def rows_at(g, N, vals, partner):
    """equations at g modulo P"""
    iN = pow(N, -1, P)
    R = [[x * iN % P for x in r] for r in rot(g)]
    d = (1 - perm(R)) % P
    h = partner(g)
    out = []
    for q in (mul(g, conj(OLD[0])), mul(g, conj(OLD[7])), mul(g, conj(h))):
        q = tuple(x % P for x in q)
        nq = pow(n2(q) % P, -1, P)
        s = pow(nq, 3, P)
        pw = []
        for x in q:
            l = [1]
            for _ in range(6):
                l.append(l[-1] * x % P)
            pw.append(l)
        mon = [pw[0][m[0]] * pw[1][m[1]] % P * (pw[2][m[2]] * pw[3][m[3]] % P) % P * s % P for m in EXP]
        row = []
        for cl, vec in BAS.items():
            v = vals[CLASSES[cl]]
            for f in vec:
                z = sum(int(c.p) * pow(int(c.q), -1, P) * mon[k] for k, c in f.items()) % P
                row += [z * x % P for x in v]
        Rq = [[x * nq % P for x in r] for r in rot(q)]
        out.append(row + [d * (1 - perm(Rq)) % P])
    return out


def attempt(K, partner, seed=11, ratio=2.0, extra=40):
    ex = {k: independent(sorted(v, key=lambda e: (sum(e), max(e), e))) for k, v in exps(K).items()}
    n = 14 * len(ex[None]) + 9 * (len(ex[0]) + len(ex[1]) + len(ex[2]))
    pts = points(int(n / ratio) + extra, seed)
    ev = {k: eval_monos(v, pts) for k, v in ex.items()}
    rows = []
    for t, (g, N) in enumerate(pts):
        rows += rows_at(g, N, {k: ev[k][t] for k in ev}, partner)
    A = nmod_mat(len(rows), n, [x for r in rows for x in r[:-1]], P)
    B = nmod_mat(len(rows), n + 1, [x for r in rows for x in r], P)
    cut = 3 * int(len(rows) // 3 * .85)
    S = nmod_mat(cut, n + 1, [x for r in rows[:cut] for x in r], P)
    ra, rb = A.rank(), B.rank()
    print(f'K={K}: multipliers {[len(ex[k]) for k in ex]}, unknowns {n}, equations {len(rows)}, rank {ra}, with right side {rb}, saturated {S.rank() == rb}'
          f' -> {"EXISTS" if ra == rb else "none"} [{time.time()-T0:.0f}s]', flush=True)
    return ra == rb


if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    for K in range(lo, hi + 1):
        if attempt(K, lambda g: mul(g, QI)):
            break
