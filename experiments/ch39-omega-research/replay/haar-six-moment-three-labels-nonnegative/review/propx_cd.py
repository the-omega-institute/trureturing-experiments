"""Classes 4c, 4d, 4e of proposition X, own implementation.

General device: "admissible forms" for a type are forms that vanish on O and
at every address except the off-circle crossings.  They are assembled from
the 30 dual forms (sym.DUAL), one circle at a time:
   circle without address                -> all 3 (u: 1) forms
   circle whose addresses are alpha0 and alpha0+180 only
                                         -> sin2a*sin(alpha-alpha0)
   otherwise                             -> none
plus Phi_0, Phi_1, Phi_2.  The coefficients are polynomials in the
half-angle parameters.
"""
import sys
from sym import *

ok = True


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra)
    sys.stdout.flush()


def lab(ab, n, m, kap):
    """label (a + b e_n) h^e kappa, a,b polynomials"""
    e = (n - m) % 3
    v = [ab[0], ZERO, ZERO, ZERO]
    v[n + 1] = ab[1]
    return qmul(qmul(tuple(v), tuple(P(t) for t in hpow(e))),
                tuple(P(t) for t in kap))


def pc(q):
    return tuple(P(t) for t in q)


def admissible(Y, points=()):
    """Y: polynomial labels; points: further addresses that must be avoided.
    returns list of forms, each a list of (poly coeff, integer dict, den)"""
    occ = {}
    addr = [qmul(y, pc(conj(u))) for y in Y for u in U8] + list(points)
    for q in addr:
        L = loc_sym(q)
        assert L, "address not on a circle"
        for (nm, A, B) in L:
            occ.setdefault(nm, []).append((A * A - B * B, 2 * A * B, A, B))
    forms = [[(ONEP, PHI[p], 1)] for p in range(3)]
    for nm in NAMES:
        D = occ.get(nm, [])
        if nm[0] == 'u':
            if not D:
                f, den = DUALI[nm, 's']
                forms.append([(ONEP, f, den)])
            continue
        if not D:
            for k in '1cs':
                f, den = DUALI[nm, k]
                forms.append([(ONEP, f, den)])
            continue
        c0, s0 = D[0][0], D[0][1]
        if all(c0 * s1 - s0 * c1 == 0 for (c1, s1, _, _) in D):
            fs, ds = DUALI[nm, 's']
            fc, dc = DUALI[nm, 'c']
            forms.append([(c0, fs, ds), (-s0, fc, dc)])
    return forms


def value(form, q, cache):
    """value at q times a positive integer common to the row"""
    den = 1
    for _, _, d in form:
        den = den * d // gcd(den, d)
    s = ZERO
    for co, f, d in form:
        key = (id(f), id(q))
        if key not in cache:
            cache[key] = pol_ev(f, q)
        s += co * cache[key] * (den // d)
    return s


def strip(f):
    """remove the safe factors"""
    if f == 0:
        return f
    g = ONEP
    for h, m in f.factor()[1]:
        if safe_kind(h) is None:
            g *= h ** m
    return g


def nonzero_ok(f):
    return f != 0 and strip(f) == 1


def const_kernel(vecs):
    """constant (rational) row vectors v with sum v_i * vecs[i] == 0, where
    vecs[i] is a tuple of polynomials"""
    mons = {}
    for i, tup in enumerate(vecs):
        for j, f in enumerate(tup):
            for m, c in f.to_dict().items():
                mons.setdefault((j, m), {})[i] = int(c)
    if not mons:
        return [[1 if a == b else 0 for a in range(len(vecs))]
                for b in range(len(vecs))]
    M = flint.fmpz_mat([[r.get(i, 0) for i in range(len(vecs))]
                        for r in mons.values()])
    X, nul = M.nullspace()
    out = []
    for c in range(nul):
        v = [int(X[r, c]) for r in range(len(vecs))]
        g = 0
        for t in v:
            g = gcd(g, t)
        out.append([t // g for t in v])
    return out


def blocked(Y, points=()):
    occ = set()
    for q in [qmul(y, pc(conj(u))) for y in Y for u in U8] + list(points):
        for (nm, A, B) in loc_sym(q):
            occ.add(coarse(nm))
    return sorted(occ)


def kill_one(forms, target, others):
    """is there an even form (constant coefficients) that is identically zero
    at the crossings 'others' and nonzero at 'target' for all non degenerate
    angles?"""
    V = [tuple(pol_ev(f, q) for q in others) for f in forms]
    ker = const_kernel(V)
    vt = [pol_ev(f, target) for f in forms]
    vals = []
    for v in ker:
        s = ZERO
        for a, b in zip(v, vt):
            s += a * b
        vals.append(s)
    return any(nonzero_ok(v) for v in vals)


T0, T1, T2 = TV
if __name__ == "__main__":
    # ======================================================== 4c, first half
    cnt = bad = 0
    types4c = []
    for r in range(3):
        p, q = [x for x in range(3) if x != r]
        for A, B in permutations(range(3), 2):
            n = [0] * 3
            n[r] = B
            n[p] = n[q] = A
            for k1 in K4:
                for k2 in K4:
                    kap = [ONE, k1, k2]
                    types4c.append((r, p, q, tuple(n), kap))
                    Y = [lab((ONEP, TV[x]), n[x], x, kap[x]) for x in range(3)]
                    forms = even_forms(blocked(Y))
                    qq = qmul(Y[p], conj(Y[q]))
                    others = [qmul(Y[p], conj(Y[r])), qmul(Y[q], conj(Y[r]))]
                    cnt += 1
                    if not kill_one(forms, qq, others):
                        bad += 1
    say(f"4c: {cnt} types, an even form kills C_pq", bad == 0, f"bad {bad}")

    # ======================================================== 4c, the curves
    # t_r = t (variable t0); t_p, t_q in {t,-t,-1/t,1/t}
    CUR = [(ONEP, T0), (ONEP, -T0), (T0, -ONEP), (T0, ONEP)]
    cnt = bad = 0
    leftovers = {}
    for (r, p, q, n, kap) in types4c:
        for cp in CUR:
            for cq in CUR:
                ab = [None] * 3
                ab[r] = CUR[0]
                ab[p] = cp
                ab[q] = cq
                Y = [lab(ab[x], n[x], x, kap[x]) for x in range(3)]
                forms = admissible(Y)
                q1 = qmul(Y[p], conj(Y[r]))
                q2 = qmul(Y[q], conj(Y[r]))
                cache = {}
                rows = [(value(f, q1, cache), value(f, q2, cache))
                        for f in forms]
                rows = [w for w in rows if w[0] != 0 or w[1] != 0]
                g = ZERO
                done = False
                for w1, w2 in combinations(rows, 2):
                    d = w1[0] * w2[1] - w1[1] * w2[0]
                    if d == 0:
                        continue
                    g = d if g == 0 else g.gcd(d)
                    if strip(g) == 1:
                        done = True
                        break
                cnt += 1
                if not done:
                    bad += 1
                    leftovers.setdefault(str(strip(g)) if g != 0 else '0',
                                         []).append((n, kap))
    say(f"4c: {cnt} curves (288 types x 16), rank 2 at all non degenerate "
        "angles", bad == 0, f"bad {bad} {list(leftovers)[:5]}")

    # ======================================================== 4d (i), (iv)
    cnt = bad = 0
    for a, b in permutations(range(3), 2):
        for n in product(range(3), repeat=3):
            if n[0] == n[1] or n[2] not in (n[0], n[1]):
                continue
            x = 0 if n[0] == n[2] else 1
            for k1 in K4:
                for k2 in K4:
                    kap = [ONE, k1, k2]
                    m = (a, a, b)
                    Y = [lab((ONEP, TV[i]), n[i], m[i], kap[i])
                         for i in range(3)]
                    c01 = qmul(Y[0], conj(Y[1]))
                    forms = even_forms(blocked(Y, [c01]))
                    tgt = qmul(Y[x], conj(Y[2]))
                    oth = [qmul(Y[1 - x], conj(Y[2]))]
                    cnt += 1
                    if not kill_one(forms, tgt, oth):
                        bad += 1
    say(f"4d(i): {cnt} types, an even form kills C_x2 (n_x = n_2)", bad == 0,
        f"bad {bad}")

    cnt = bad = 0
    for a, b in permutations(range(3), 2):
        for n in range(3):
            for k1 in K4:
                for k2 in K4:
                    kap = [ONE, k1, k2]
                    m = (a, a, b)
                    Y = [lab((ONEP, TV[i]), n, m[i], kap[i])
                         for i in range(3)]
                    c01 = qmul(Y[0], conj(Y[1]))
                    forms = even_forms(blocked(Y, [c01]))
                    # S = cos phi sin phi = 2t(1-t^2)/(1+t^2)^2; unit value of
                    # the form = value/( (1+t^2)^3 (1+t2^2)^3 * 4^k )
                    def Sn(i):          # S_i (1+t^2)^3
                        t = TV[i]
                        return 2 * t * (1 - t ** 2) * (1 + t ** 2)
                    q0 = qmul(Y[0], conj(Y[2]))
                    q1 = qmul(Y[1], conj(Y[2]))
                    # |h^e| factor: hpow has norm 4 (e=1), hpow(2) is reduced
                    # to a primitive ray of norm 4 as well
                    e0, e2 = (n - a) % 3, (n - b) % 3
                    Nh = (4 if e0 else 1) * (4 if e2 else 1)
                    good = False
                    V = [(pol_ev(f, q0), pol_ev(f, q1)) for f in forms]
                    # look for constant combination with values
                    # (S0 S2, S1 S2)*c, same constant c != 0
                    tgt0 = Sn(0) * Sn(2)
                    tgt1 = Sn(1) * Sn(2)
                    # solve: sum v_i V_i = lam * (tgt0, tgt1)
                    ker = const_kernel(V + [(-tgt0, -tgt1)])
                    lam = [Fr(v[-1]) for v in ker if v[-1]]
                    good = bool(lam)
                    cnt += 1
                    bad += not good
    say(f"4d(iv): {cnt} types, an even form has values c*S0*S2, c*S1*S2 with "
        "the same constant c", bad == 0, f"bad {bad}")

    # ======================================================== 4e
    # n0=n1=n != n2, m=(a,a,b), y1 in y0 K, y1 != y0
    cnt = bad = 0
    left = []
    for n in range(3):
        for n2 in range(3):
            if n2 == n:
                continue
            for a, b in permutations(range(3), 2):
                for k1 in K4[1:]:
                    for k2 in K4:
                        Y = [lab((ONEP, T0), n, a, ONE),
                             lab((ONEP, T0), n, a, k1),
                             lab((ONEP, T1), n2, b, k2)]
                        c01 = qmul(Y[0], conj(Y[1]))
                        forms = admissible(Y, [c01])
                        q0 = qmul(Y[0], conj(Y[2]))
                        q1 = qmul(Y[1], conj(Y[2]))
                        cache = {}
                        R = [(value(f, q0, cache), value(f, q1, cache))
                             for f in forms]
                        for s in (1, -1):
                            cnt += 1
                            pol = [strip(u + s * v) for u, v in R
                                   if u + s * v != 0]
                            if any(f == 1 for f in pol):
                                continue
                            left.append(((n, n2, a, b, k1, k2, s), pol))
    print(f"4e: {cnt} cases (432 types x 2 signs), {cnt-len(left)} have a "
          f"form that is nonzero at every non degenerate pair of angles; "
          f"{len(left)} need elimination")
    ok &= not left
    for key, pol in left:
        print("   left:", repr((key, sorted({str(f) for f in pol}))))
    print("RESULT:", "as stated" if ok else "FAILED")
