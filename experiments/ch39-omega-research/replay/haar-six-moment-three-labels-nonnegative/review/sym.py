"""Symbolic part.  Labels as polynomials in half-angle tangents.

y_x = (1 + t_x e_n) h^e kappa,   phi_x = 2 arctan t_x.
Non degenerate (label not in O):  t_x not in {0, 1, -1} (and t = infinity is
phi = 180 deg, excluded as well).
Every positive normalisation factor (1+t^2)^k is dropped.
"""
from tk import *
from flint import fmpz_mpoly_ctx, Ordering, fmpz, fmpq

CTX = fmpz_mpoly_ctx.get(('t0', 't1', 't2'), Ordering.lex)
TV = CTX.gens()
ZERO = CTX.constant(0)
ONEP = CTX.constant(1)


def P(c):
    return CTX.constant(int(c))


def label(x, n, m, kap):
    """polynomial quaternion of label x"""
    e = (n - m) % 3
    v = [ONEP, ZERO, ZERO, ZERO]
    v[n + 1] = TV[x]
    h = hpow(e)
    return qmul(qmul(tuple(v), tuple(P(t) for t in h)),
                tuple(P(t) for t in kap))


def pol_ev(form, q):
    """value of a form (dict monomial->int) at a polynomial quaternion"""
    pw = []
    for c in q:
        l = [ONEP]
        for _ in range(6):
            l.append(l[-1] * c)
        pw.append(l)
    s = ZERO
    for m, co in form.items():
        s += int(co) * pw[0][m[0]] * pw[1][m[1]] * pw[2][m[2]] * pw[3][m[3]]
    return s


# --------------------------------------------------------------- circles
def _reps():
    R = {}
    for j in range(3):
        R['u', j] = (j, ONE)
        R['w', j] = (j, E[(j + 1) % 3])
    for j in range(3):
        n = (j - 1) % 3
        for kap in K4:
            p0 = qmul(H, kap)
            pts = [tuple(p0[i] + s * qmul(E[n], p0)[i] for i in range(4))
                   for s in (1, -1)]
            cls = {rayc(p) for p in pts}
            for s in (1, -1):
                v = [0, 0, 0, 0]
                v[(j + 1) % 3 + 1] = 1
                v[(j + 2) % 3 + 1] = s
                if cls == {rayc(gn(j, 1, 1)), rayc(tuple(v))}:
                    R.setdefault(('c+' if s == 1 else 'c-', j), (n, p0))
    return R


REP = _reps()
NAMES = list(REP)


def loc_sym(q):
    """circle class and (A,B) with q or conj q  = (A + B e_n) p0, up to a
    positive factor; q has polynomial entries.  None if on no circle
    identically."""
    out = []
    for name, (n, p0) in REP.items():
        for qq in (q, conj(q)):
            v = qmul(qq, tuple(P(t) for t in conj(p0)))
            if all(v[i + 1] == 0 for i in range(3) if i != n):
                out.append((name, v[0], v[n + 1]))
                break
    return out


# --------------------------------------------------------- the dual forms
def _dual():
    pts = []
    for name, (n, p0) in REP.items():
        for (s, t) in [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1),
                       (1, -2), (2, -1)]:
            ep = qmul(E[n], p0)
            q = tuple(s * p0[i] + t * ep[i] for i in range(4))
            N = s * s + t * t
            pts.append((name, Fr(s * s - t * t, N), Fr(2 * s * t, N), q))
    A = [[Fr(v, nrm(q) ** 3) for v in ev(q)] for (_, _, _, q) in pts]
    want = []
    keys = []
    for name in NAMES:
        ks = ['s'] if name[0] == 'u' else ['1', 'c', 's']
        for k in ks:
            keys.append((name, k))
            col = []
            for (nm, ca, sa, q) in pts:
                if nm != name:
                    col.append(Fr(0))
                else:
                    f = 2 * sa * ca
                    col.append(f if k == '1' else f * (ca if k == 'c' else sa))
            want.append(col)
    M = flint.fmpq_mat([[fmpq(x.numerator, x.denominator) for x in row]
                        + [fmpq(want[j][i].numerator, want[j][i].denominator)
                           for j in range(len(want))]
                        for i, row in enumerate(A)])
    R, r = M.rref()
    # pivots
    piv = []
    for i in range(r):
        j = next(j for j in range(M.ncols()) if R[i, j] != 0)
        piv.append(j)
    assert r == 47 and max(piv) < 50, (r, piv)
    forms = {}
    for j, key in enumerate(keys):
        co = [Fr(0)] * 50
        for i, pj in enumerate(piv):
            x = R[i, 50 + j]
            co[pj] = Fr(int(x.p), int(x.q))
        forms[key] = co
    return forms


DUAL = _dual()          # exact values on unit quaternions
PHI = []


def _phi():
    out = []
    for p in range(3):
        a, b = [t for t in range(3) if t != p]
        d = {}
        for c1, w1, x1 in [(1, 2, []), (-1, 0, [(p, 2)])]:
            for c2, w2, x2 in [(1, 2, []), (1, 0, [(p, 2)]), (-1, 0, [(a, 2)]),
                               (-1, 0, [(b, 2)])]:
                m = [w1 + w2, 0, 0, 0]
                for i, e in [(a, 1), (b, 1)] + x1 + x2:
                    m[i + 1] += e
                d[tuple(m)] = d.get(tuple(m), 0) + c1 * c2
        out.append({k: v for k, v in d.items() if v})
    return out


PHI = _phi()


def as_dict(co, scale=None):
    """integer dict (common denominator cleared) and the denominator"""
    den = 1
    for x in co:
        den = den * x.denominator // gcd(den, x.denominator)
    return {m: int(x * den) for m, x in zip(MON50, co) if x}, den


DUALI = {k: as_dict(v) for k, v in DUAL.items()}

# --------------------------------------------------------------- even forms
# squares W0..W3; p = sum_{i<j} a_ij W_i W_j (W_i - W_j)
#                   + sum b_k  W0W1W2W3 / W_k,     sum b_k = 0.
PAIRS = list(combinations(range(4), 2))


def even_forms(blocked):
    """basis (list of dicts) of the even forms that vanish on O and on the
    blocked circle classes ('u',j), ('w',j), ('c',j)."""
    # unknowns: 6 a's then 4 b's
    cons = [[0] * 6 + [1] * 4]
    for typ, j in blocked:
        row = [0] * 10
        if typ == 'u':
            row[PAIRS.index((0, j + 1))] = 1
        elif typ == 'w':
            pr = tuple(sorted(((j + 1) % 3 + 1, (j + 2) % 3 + 1)))
            row[PAIRS.index(pr)] = 1
        else:
            S = (0, j + 1)
            R = [t for t in range(4) if t not in S]
            # restriction to W_S = A, W_R = B is AB(A-B) * linear
            for (i, k) in PAIRS:
                if i in S and k in R:
                    row[PAIRS.index((i, k))] = 1
                elif i in R and k in S:
                    row[PAIRS.index((i, k))] = -1
            for k in range(4):          # monomial omitting W_k
                if k in R:              # has A^2 B
                    row[6 + k] = 1
        cons.append(row)
    M = flint.fmpz_mat(cons)
    X, nul = M.nullspace()
    out = []
    for c in range(nul):
        v = [int(X[r, c]) for r in range(10)]
        g = 0
        for t in v:
            g = gcd(g, t)
        v = [t // g for t in v]
        d = {}
        for (i, j), co in zip(PAIRS, v[:6]):
            if co:
                m = [0] * 4
                m[i] = 4
                m[j] = 2
                d[tuple(m)] = d.get(tuple(m), 0) + co
                m = [0] * 4
                m[i] = 2
                m[j] = 4
                d[tuple(m)] = d.get(tuple(m), 0) - co
        for k, co in enumerate(v[6:]):
            if co:
                m = [2] * 4
                m[k] = 0
                d[tuple(m)] = d.get(tuple(m), 0) + co
        out.append(d)
    return out


def coarse(name):
    return (name[0][0], name[1])


# ----------------------------------------------------------- safe factors
def safe_kind(f):
    """is the irreducible polynomial f free of zeros at non degenerate
    real angles?  Returns a short name or None."""
    s = str(f)
    t = TV
    for i in range(3):
        for g, nm in [(t[i], 'deg'), (t[i] - 1, 'deg'), (t[i] + 1, 'deg'),
                      (t[i] ** 2 + 1, 'pos')]:
            if f == g or f == -g:
                return nm
        for j in range(3):
            if i == j:
                continue
            C1, S1 = 1 - t[i] ** 2, 2 * t[i]
            C2, S2 = 1 - t[j] ** 2, 2 * t[j]
            N = (1 + t[i] ** 2) * (1 + t[j] ** 2)
            for a, b, nm in [(C1, C2, 'cc'), (S1, S2, 'ss'), (C1, S2, 'cs')]:
                for sgn in (1, -1):
                    g = N + sgn * a * b
                    if f == g or f == -g:
                        return '1+-' + nm
                    # content / square-free companions
                    for (h, e) in g.factor()[1]:
                        if f == h or f == -h:
                            return '1+-' + nm
    return None


if __name__ == "__main__":
    # self test: dual forms have the prescribed restriction at fresh points
    bad = 0
    for (name, k), co in DUAL.items():
        for nm, (n, p0) in REP.items():
            for (s, t) in [(3, 1), (1, 4), (-2, 3), (5, 2)]:
                ep = qmul(E[n], p0)
                q = tuple(s * p0[i] + t * ep[i] for i in range(4))
                N = s * s + t * t
                ca, sa = Fr(s * s - t * t, N), Fr(2 * s * t, N)
                val = sum(Fr(a) * b for a, b in zip(co, ev(q))) / nrm(q) ** 3
                w = Fr(0)
                if nm == name:
                    w = 2 * sa * ca * {'1': 1, 'c': ca, 's': sa}[k]
                if val != w:
                    bad += 1
        # vanish on O and mean zero
        for o in O24:
            if sum(a * b for a, b in zip(co, ev(o))) != 0:
                bad += 1
        if sum(a * b for a, b in zip(co, HAAR50)) != 0:
            bad += 1
    print("dual forms:", len(DUAL), "bad", bad)
    # even forms: dimension 9, vanish on O; blocking all circles leaves 0
    ef = even_forms([])
    ok = len(ef) == 9
    for d in ef:
        for o in O24:
            if sum(c * ev(o, [m])[0] for m, c in d.items()):
                ok = False
    allc = [(a, j) for a in 'uwc' for j in range(3)]
    print("even forms vanishing on O:", len(ef), ok,
          " vanishing on all circles:", len(even_forms(allc)))
    # the even forms really vanish on the blocked circles
    bad = 0
    for blk in combinations(allc, 4):
        for d in even_forms(list(blk)):
            for nm, (n, p0) in REP.items():
                if coarse(nm) in blk:
                    ep = qmul(E[n], p0)
                    for (s, t) in [(3, 1), (1, 4)]:
                        q = tuple(s * p0[i] + t * ep[i] for i in range(4))
                        if sum(c * ev(q, [m])[0] for m, c in d.items()):
                            bad += 1
    print("blocked circles violated:", bad)
    for g in [TV[0] ** 2 + TV[1] ** 2, TV[0] * TV[1] + 1, TV[0] - TV[1]]:
        print(g, safe_kind(g))
