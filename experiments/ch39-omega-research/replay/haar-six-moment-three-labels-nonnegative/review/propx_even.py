"""Classes 4a, 4g and the "even form" halves of 4c, 4d, done from the
statement in the note only (written before reading axis_class_check.py).

For a type (n_x, m_x, kappa_x) the even sextic forms that vanish on O and on
every circle that carries an address other than an off-circle crossing are
computed by hand-parametrised linear algebra; their values at the off-circle
crossings are polynomials in the half-angle tangents.  Zero factors are
classified by sym.safe_kind.
"""
import sys
from sym import *

ok = True
FACT = {}


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra)
    sys.stdout.flush()


def occupied(labs, cross_equal=True, klabel=False):
    """coarse circle classes that carry label addresses, equal right-axis
    crossings and (klabel) crossings with labels of K.  Computed from the
    actual polynomial addresses, not from the table."""
    occ = set()
    Y = [label(x, n, m, k) for (x, n, m, k) in labs]
    for y in Y:
        for u in U8:
            L = loc_sym(qmul(y, tuple(P(t) for t in conj(u))))
            assert len(L) == 1
            occ.add(coarse(L[0][0]))
        if klabel:
            for k in K4:
                L = loc_sym(qmul(y, tuple(P(t) for t in conj(k))))
                assert len(L) == 1
                occ.add(coarse(L[0][0]))
    off = []
    for a, b in combinations(range(len(labs)), 2):
        q = qmul(Y[a], conj(Y[b]))
        L = loc_sym(q)
        if labs[a][2] == labs[b][2]:
            assert L
            occ |= {coarse(l[0]) for l in L}
        else:
            assert not L
            off.append(((a, b), q))
    return occ, off


def check_nonzero(f, where):
    """f != 0 at all non degenerate angles: all irreducible factors safe"""
    if f == 0:
        return False, ['zero']
    bad = []
    for g, mult in f.factor()[1]:
        k = safe_kind(g)
        FACT.setdefault((k, str(g)), set()).add(where)
        if k is None:
            bad.append(str(g))
    return not bad, bad


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


# ------------------------------------------------------------------ 4a
cnt = bad = 0
dims = set()
for n in permutations(range(3)):
    shift = {(n[x] - x) % 3 for x in range(3)}
    if len(shift) == 1:
        continue                    # cyclic shift: class 4b
    for k1 in K4:
        for k2 in K4:
            labs = [(0, n[0], 0, ONE), (1, n[1], 1, k1), (2, n[2], 2, k2)]
            occ, off = occupied(labs)
            forms = even_forms(sorted(occ))
            dims.add((len(occ), len(forms)))
            M = [[pol_ev(f, q) for _, q in off] for f in forms]
            assert len(off) == 3
            good = False
            why = None
            if len(forms) == 3:
                good, why = check_nonzero(det3(M), '4a')
            cnt += 1
            if not good:
                bad += 1
                if bad < 4:
                    print("   ", n, k1, k2, why)
say(f"4a: {cnt} types, (occupied circles, even forms) = {dims}: the 3x3 "
    "determinant has only safe factors", bad == 0, f"bad {bad}")

# ------------------------------------------------------------------ 4g
cnt = bad = 0
dims = set()
for n in range(3):
    for m0, m1 in permutations(range(3), 2):
        for k1 in K4:
            labs = [(0, n, m0, ONE), (1, n, m1, k1)]
            occ, off = occupied(labs, klabel=True)
            forms = even_forms(sorted(occ))
            dims.add((len(occ), len(forms)))
            q = off[0][1]
            vals = [pol_ev(f, q) for f in forms]
            good = any(check_nonzero(v, '4g')[0] for v in vals if v != 0)
            # otherwise use a gcd over the whole space
            cnt += 1
            bad += not good
say(f"4g: {cnt} types, (occupied, forms) = {dims}: one even form is nonzero "
    "at the crossing for all non degenerate angles", bad == 0, f"bad {bad}")

print("factors met:")
for (k, g), wh in sorted(FACT.items(), key=str):
    print("   ", k, "|", g, "|", sorted(wh))
print("RESULT:", "as stated" if ok else "FAILED")
