"""does a global dual certificate exist?

Look for F_g(q) = F_0(q) - sum_{i=1..23} y_i(g) F_i(q), y_i polynomials of degree <= k in the entries of the rotation
matrix R_g, with F_g = 0 on all nine mixed addresses, identically in g.  F_g vanishes on T and int F_g = 1 by
construction, so such an F_g excludes every law, for every g with |g|^2 != 0, at once.

Linear algebra modulo a 31-bit prime at random points g.  This only finds out whether and in which degree the
certificate exists; the certificate itself is checked elsewhere over Q.
usage: python3 cert_search.py TYPE kmax
"""
import random
import sys
import time
from itertools import product
from flint import nmod_mat
from reduced import BASIS_INT, DEN0, EXP30, mixed_addresses, inv_mono
from book_defs import mul, conj, n2

P = 2147483629
T0 = time.time()


def is_prime(n):
    from flint import fmpz
    return fmpz(n).is_prime()


assert is_prime(P)


def split_basis():
    """F_i of definite parity in m3 (sign under q -> j q conj(j)); F_0 is made even by averaging"""
    from flint import fmpq, fmpq_mat
    par = [m[3] % 2 for m in EXP30]
    ev, od = [], []
    for v in BASIS_INT[1:]:
        ev.append([x if p == 0 else 0 for x, p in zip(v, par)])
        od.append([x if p == 1 else 0 for x, p in zip(v, par)])

    def indep(vs):
        out = []
        for v in vs:
            M = fmpq_mat(len(out) + 1, 30, [fmpq(x) for w in out + [v] for x in w])
            if M.rank() == len(out) + 1:
                out.append(v)
        return out
    f0 = [x if p == 0 else 0 for x, p in zip(BASIS_INT[0], par)]
    return f0, indep(ev), indep(od)


F0, EV, OD = split_basis()
assert (len(EV), len(OD)) == (14, 9), (len(EV), len(OD))


def rot(g):
    """N * R_g, integral polynomials in g; columns are g i conj(g), g j conj(g), g k conj(g)"""
    a, b, c, d = g
    return [[a*a + b*b - c*c - d*d, 2*(b*c - a*d), 2*(b*d + a*c)],
            [2*(b*c + a*d), a*a - b*b + c*c - d*d, 2*(c*d - a*b)],
            [2*(b*d - a*c), 2*(c*d + a*b), a*a - b*b - c*c + d*d]]


def exponents(k):
    """exponent vectors of monomials of degree <= k in the nine entries, split by behaviour under V x V"""
    ev, od = [], []

    def rec(i, left, cur):
        if i == 9:
            n = [cur[0:3], cur[3:6], cur[6:9]]
            rs = [sum(x) % 2 for x in n]
            cs = [(n[0][p] + n[1][p] + n[2][p]) % 2 for p in range(3)]
            if cs[0] == cs[1] == cs[2]:
                if rs[0] == rs[1] == rs[2]:
                    ev.append(tuple(cur))
                elif rs[1] == rs[2]:
                    od.append(tuple(cur))
            return
        for e in range(left + 1):
            rec(i + 1, left - e, cur + [e])
    rec(0, k, [])
    return ev, od


def points(n, seed=1):
    rnd = random.Random(seed)
    out = []
    while len(out) < n:
        g = tuple(rnd.randrange(P) for _ in range(4))
        N = n2(g) % P
        if N:
            out.append((g, N))
    return out


def eval_monos(exps, pts):
    vals = []
    for g, N in pts:
        inv = pow(N, -1, P)
        R = [x * inv % P for row in rot(g) for x in row]
        kmax = max((max(e) for e in exps), default=0)
        pw = []
        for x in R:
            l = [1]
            for _ in range(kmax):
                l.append(l[-1] * x % P)
            pw.append(l)
        row = []
        for e in exps:
            z = 1
            for i in range(9):
                if e[i]:
                    z = z * pw[i][e[i]] % P
            row.append(z)
        vals.append(row)
    return vals


def independent(exps, seed=5):
    """a subset of the monomials that is a basis of the functions they span on SO(3)"""
    if not exps:
        return []
    pts = points(min(len(exps), 4000) + 20, seed)
    V = eval_monos(exps, pts)
    M = nmod_mat(len(V), len(exps), [x for r in V for x in r], P)
    R, r = M.rref()
    piv = []
    for i in range(r):
        j = piv[-1] + 1 if piv else 0
        while int(R[i, j]) == 0:
            j += 1
        piv.append(j)
    return [exps[j] for j in piv]


def system(typ, k, bev, bod, seed=9, extra=30, ratio=2.0):
    """enough points that the equations are saturated (checked by the caller: a second, larger set of points has the
    same rank).  A first version used nun/3 points; that was too few and gave a false positive."""
    nun = 14 * len(bev) + 9 * len(bod)
    npt = int(nun / ratio) + extra
    pts = points(npt, seed)
    Ve, Vo = eval_monos(bev, pts), eval_monos(bod, pts)
    inv4 = pow(64, -1, P)
    rows = []
    reps = [0, 7]                                # old labels (1,1,1,1) and (1,-1,-1,-1): the two right V-classes
    for (g, N), ve, vo in zip(pts, Ve, Vo):
        adr = mixed_addresses(g, typ)
        iN = pow(N, -1, P)
        for j in reps + [8]:
            m = [int(x) % P for x in inv_mono(tuple(x % P for x in adr[j]))]
            sc = pow(iN, 3, P) * inv4 % P if j < 8 else pow(iN, 6, P)
            m = [x * sc % P for x in m]
            row = []
            for F in EV:
                f = sum(c * x for c, x in zip(F, m)) % P
                row += [f * v % P for v in ve]
            for F in OD:
                f = sum(c * x for c, x in zip(F, m)) % P
                row += [f * v % P for v in vo]
            rhs = sum(c * x for c, x in zip(F0, m)) % P
            rows.append(row + [rhs])
    return rows, nun


if __name__ == '__main__':
    typ = sys.argv[1]
    kmax = int(sys.argv[2])
    for k in range(kmax + 1):
        ev, od = exponents(k)
        bev, bod = independent(ev), independent(od)
        rows, nun = system(typ, k, bev, bod)
        A = nmod_mat(len(rows), nun, [x for r in rows for x in r[:-1]], P) if nun else None
        Ab = nmod_mat(len(rows), nun + 1, [x for r in rows for x in r], P)
        ra, rb = (A.rank() if nun else 0), Ab.rank()
        # saturation: fewer points already give the same ranks
        cut = 3 * int(len(rows) // 3 * 0.85)
        sat = nmod_mat(cut, nun + 1, [x for r in rows[:cut] for x in r], P).rank() == rb
        print(f'type {typ} k={k}: basis even {len(bev)} odd {len(bod)}, unknowns {nun}, equations {len(rows)}, '
              f'rank {ra}, with right side {rb} saturated {sat} -> certificate {"EXISTS" if ra == rb else "none"}  [{time.time()-T0:.0f}s]', flush=True)
        if ra == rb and sat:
            break
