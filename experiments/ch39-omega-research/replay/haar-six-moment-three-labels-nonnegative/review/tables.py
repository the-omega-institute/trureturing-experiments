"""The two position tables of section 2, recomputed from scratch."""
from tk import *

ok = True


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra)


# representatives of the 12 circle classes: (axis n, base point p0 in T)
# u_j = A_j, w_j = A_j e_{j+1}, c_{j+-} = A_{j-1} h kappa where the sign is
# fixed by the O\T class iota_{j+-} = e_{j+1} +- e_{j+2} that it contains.
REP = {}
for j in range(3):
    REP['u', j] = (j, ONE)
    REP['w', j] = (j, E[(j + 1) % 3])
for j in range(3):
    n = (j - 1) % 3
    for kap in K4:
        p0 = qmul(H, kap)
        pts = [tuple(p0[i] + s * qmul(E[n], p0)[i] for i in range(4))
               for s in (1, -1)]
        cls = {rayc(p) for p in pts}
        rho = rayc(gn(j, 1, 1))
        for s in (1, -1):
            v = [0, 0, 0, 0]
            v[(j + 1) % 3 + 1] = 1
            v[(j + 2) % 3 + 1] = s
            if cls == {rho, rayc(tuple(v))}:
                REP.setdefault(('c+' if s == 1 else 'c-', j), (n, p0))
say("12 circle classes, c_{j+-} contain rho_j and iota_{j+-}", len(REP) == 12)


def locate(q):
    """circle classes containing the ray q (mod inversion) with
    (cos alpha, sin alpha), exact"""
    res = []
    for name, (n, p0) in REP.items():
        for qq in (q, conj(q)):
            v = qmul(qq, conj(p0))
            if all(v[i + 1] == 0 for i in range(3) if i != n):
                a, b = v[0], v[n + 1]
                N = a * a + b * b
                res.append((name, Fr(a * a - b * b, N), Fr(2 * a * b, N)))
                break
    return res


# is the coordinate independent of the choice q / conj q ?  (only for u it
# changes alpha -> -alpha; for w a point is its own inverse)
half = [(3, 1), (5, 1), (3, -1), (7, 2), (4, 3), (2, 3), (1, 4), (-2, 5)]


def cs(a, b):
    N = a * a + b * b
    return Fr(a * a - b * b, N), Fr(2 * a * b, N)


def sg(x):
    return (x > 0) - (x < 0)


# ---- table 1: label addresses
bad = 0
cnt = 0
for n in range(3):
    for e in range(3):
        for kap in K4:
            for (a, b) in half:
                c, s = cs(a, b)
                sig = sg(c * s)
                assert sig
                y = qmul(qmul(gn(n, a, b), hpow(e)), kap)
                got = {}
                for u in U8:
                    L = locate(qmul(y, conj(u)))
                    assert len(L) == 1, (n, e, kap, L)
                    nm, ca, sa = L[0]
                    got.setdefault(nm, []).append((ca, sa))
                exp = {}
                if e != 0:
                    exp['u', n] = 0
                    exp['w', n] = sig
                if e != 1:
                    exp['c+', (n + 1) % 3] = sig
                    exp['c-', (n + 1) % 3] = sig
                if e != 2:
                    exp['c+', (n - 1) % 3] = -sig
                    exp['c-', (n - 1) % 3] = sig
                cnt += 1
                if set(got) != set(exp):
                    bad += 1
                    continue
                for nm, pts in got.items():
                    if len(pts) != 2 or len(set(pts)) != 2:
                        bad += 1
                    # the two points are alpha and alpha+180
                    if (pts[0][0], pts[0][1]) != (-pts[1][0], -pts[1][1]):
                        bad += 1
                    # and |cos alpha| = |cos phi|
                    if abs(pts[0][0]) != abs(c):
                        bad += 1
                    if exp[nm] and any(sg(x * z) != exp[nm] for x, z in pts):
                        bad += 1
say(f"table of label addresses ({cnt} labels, all n,e,kappa)", bad == 0, bad)

# ---- table 2: crossings with equal right axis, and with K labels
bad = 0
cnt = 0
seen = {}
for n in range(3):
    for n2 in range(3):
        for m in range(3):
            e, e2 = (n - m) % 3, (n2 - m) % 3
            for kap in K4:
                for kap2 in K4:
                    for (a, b) in half[:5]:
                        for (a2, b2) in half[2:]:
                            y = qmul(qmul(gn(n, a, b), hpow(e)), kap)
                            z = qmul(qmul(gn(n2, a2, b2), hpow(e2)), kap2)
                            L = locate(qmul(y, conj(z)))
                            names = {t[0] for t in L}
                            cnt += 1
                            if n == n2:
                                allowed = {('u', n), ('w', n)}
                            else:
                                j = 3 - n - n2
                                allowed = {('c+', j), ('c-', j)}
                            if not (names & allowed):
                                bad += 1
                            if len(L) == 1:
                                seen.setdefault((n == n2), set()).add(
                                    (L[0][0][0], sg(L[0][1] * L[0][2])))
say(f"table of crossings with equal right axis ({cnt} pairs)", bad == 0, bad)
print("     signs that occur (circle type, sign sin 2alpha):",
      {k: sorted(v) for k, v in seen.items()})

bad = 0
cnt = 0
for n in range(3):
    for e in range(3):
        for kap in K4:
            for (a, b) in half:
                c, s = cs(a, b)
                sig = sg(c * s)
                y = qmul(qmul(gn(n, a, b), hpow(e)), kap)
                names = []
                for k2 in K4:
                    L = locate(qmul(y, conj(k2)))
                    assert len(L) == 1
                    nm, ca, sa = L[0]
                    cnt += 1
                    names.append(nm)
                    if e == 0:
                        want = {('u', n): 0, ('w', n): sig}
                    elif e == 1:
                        want = {('c+', (n + 1) % 3): sig,
                                ('c-', (n + 1) % 3): sig}
                    else:
                        want = {('c+', (n - 1) % 3): -sig,
                                ('c-', (n - 1) % 3): sig}
                    if nm not in want or (want[nm] and
                                          sg(ca * sa) != want[nm]):
                        bad += 1
                if len(set(names)) != 2:
                    bad += 1
say(f"crossings with labels of K lie on the missing coset ({cnt})", bad == 0)

# off-circle crossings: different right axis
bad = 0
cnt = 0
for n in range(3):
    for n2 in range(3):
        for m in range(3):
            for m2 in range(3):
                if m == m2:
                    continue
                e, e2 = (n - m) % 3, (n2 - m2) % 3
                for kap in K4:
                    for kap2 in K4:
                        for (a, b) in half[:4]:
                            for (a2, b2) in half[3:7]:
                                y = qmul(qmul(gn(n, a, b), hpow(e)), kap)
                                z = qmul(qmul(gn(n2, a2, b2), hpow(e2)), kap2)
                                cnt += 1
                                if locate(qmul(y, conj(z))):
                                    bad += 1
print(f"info: crossings with different right axes lying on a circle: {bad}"
      f" of {cnt}")
print("RESULT:", "as stated" if ok else "FAILED")
