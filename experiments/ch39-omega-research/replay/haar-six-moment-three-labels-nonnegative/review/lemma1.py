"""Lemma 1 of the note, from scratch, exact arithmetic."""
from tk import *

ok = True


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra)


# ---------------------------------------------------------------- 18 circles
def plane(p, q):
    """canonical form (rref) of the 2-plane spanned by p,q"""
    M = flint.fmpq_mat([[flint.fmpq(int(t)) for t in p],
                        [flint.fmpq(int(t)) for t in q]])
    R, r = M.rref()
    assert r == 2
    return tuple((int(R[i, j].p), int(R[i, j].q)) for i in range(2)
                 for j in range(4))


circ = {}
for n in range(3):
    for t in T12:
        key = plane(t, qmul(E[n], t))
        circ.setdefault(key, []).append((n, t))
say("number of circles A_n t is 18", len(circ) == 18, len(circ))

# coordinate description in the note: 6 coordinate planes + 12 planes
desc = set()
for a, b in combinations(range(4), 2):
    p = [0] * 4
    q = [0] * 4
    p[a] = 1
    q[b] = 1
    desc.add(plane(p, q))
for (a, b, c, d) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
    for s1 in (1, -1):
        for s2 in (1, -1):
            p = [0] * 4
            q = [0] * 4
            p[a] = 1
            p[b] = s1
            q[c] = 1
            q[d] = s2
            desc.add(plane(p, q))
say("they are the 6 coordinate planes and 12 planes |.|=(a,a,b,b)",
    desc == set(circ))

# pairwise intersections: a common line must be a ray of O  (geometric proof)
P = list(circ)


def vecs(key):
    (n, t) = circ[key][0]
    return t, qmul(E[n], t)


meet = 0
badmeet = 0
for k1, k2 in combinations(P, 2):
    a, b = vecs(k1)
    c, d = vecs(k2)
    M = flint.fmpz_mat([list(a), list(b), list(c), list(d)])
    r = M.rank()
    assert r >= 3
    if r == 3:
        meet += 1
        X, nul = M.transpose().nullspace()
        co = [int(X[i, 0]) for i in range(4)]
        v = tuple(co[0] * a[i] + co[1] * b[i] for i in range(4))
        if ray(v) not in O24:
            badmeet += 1
say("two different circles meet only in rays of O (153 pairs, exact)",
    badmeet == 0, f"pairs that meet: {meet}")
# four O points on each circle, two in T
say("each circle contains exactly 4 rays of O, 2 of them in T",
    all(sum(1 for o in O24 if flint.fmpz_mat([list(vecs(k)[0]),
                                             list(vecs(k)[1]),
                                             list(o)]).rank() == 2) == 4
        and sum(1 for o in T12 if flint.fmpz_mat([list(vecs(k)[0]),
                                                 list(vecs(k)[1]),
                                                 list(o)]).rank() == 2) == 2
        for k in P))

# ---------------------------------------- restriction to all circles
rows = []
params = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2), (2, -1),
          (1, 3), (3, 1)]
for k in P:
    a, b = vecs(k)
    for s, t in params:
        rows.append(ev(tuple(s * a[i] + t * b[i] for i in range(4))))
rk = rankZ(rows)
say("rank of restriction of the 50-dim space to the 18 circles is 47",
    rk == 47, rk)
rowsO = [ev(o) for o in O24]
say("values at O: rank 17", rankZ(rowsO) == 17, rankZ(rowsO))


# compatible data:  O classes (17) + per circle class mod inversion
def circ_inv(key):
    a, b = vecs(key)
    return plane(conj(a), conj(b))


cl = {}
for k in P:
    cl.setdefault(min(k, circ_inv(k)), set()).add(k)
say("12 circles modulo inversion", len(cl) == 12)
fixed_pointwise = 0
reflected = 0
pairs = 0
for rep, S in cl.items():
    if len(S) == 2:
        pairs += 1
        continue
    a, b = vecs(rep)
    if ray(conj(a)) == ray(a) and ray(conj(b)) == ray(b) and a[0] == b[0] == 0:
        fixed_pointwise += 1
    else:
        reflected += 1
say("6 pairs, 3 pointwise fixed (w_j), 3 reflected (u_j)",
    (pairs, fixed_pointwise, reflected) == (6, 3, 3),
    (pairs, fixed_pointwise, reflected))
say("dimension of compatible data 17 + 9*3 + 3*1 = 47 = rank, so the "
    "restriction is onto the compatible data", 17 + 27 + 3 == rk)

# classes of O modulo inversion
say("17 classes of O modulo inversion, 8 of them in T",
    len({rayc(o) for o in O24}) == 17 and len({rayc(o) for o in T12}) == 8)


# ---------------------------------------- the kernel
def phi_poly(p):
    """Phi_p as coefficient vector on MON50"""
    a, b = [t for t in range(3) if t != p]
    c = dict()

    def add(coef, w, xs):
        m = [w, 0, 0, 0]
        for i, e in xs:
            m[i + 1] += e
        c[tuple(m)] = c.get(tuple(m), 0) + coef
    # x_a x_b (w^2 - x_p^2)(w^2 + x_p^2 - x_a^2 - x_b^2)
    base = [(a, 1), (b, 1)]
    for c1, w1, x1 in [(1, 2, []), (-1, 0, [(p, 2)])]:
        for c2, w2, x2 in [(1, 2, []), (1, 0, [(p, 2)]), (-1, 0, [(a, 2)]),
                           (-1, 0, [(b, 2)])]:
            add(c1 * c2, w1 + w2, base + x1 + x2)
    return [c.get(m, 0) for m in MON50]


PHI = [phi_poly(p) for p in range(3)]
van = all(sum(x * y for x, y in zip(f, r)) == 0 for f in PHI for r in rows)
say("Phi_0,Phi_1,Phi_2 vanish on all circles", van)
say("Phi_0,Phi_1,Phi_2 independent", rankZ(PHI) == 3)
say("hence they span the kernel (dimension 50-47=3)", 50 - rk == 3 and van)
# control: change a sign in Phi
f = PHI[0][:]
i = next(i for i, t in enumerate(f) if t)
f[i] = -f[i]
say("control: a changed sign no longer vanishes",
    any(sum(x * y for x, y in zip(f, r)) for r in rows))
print("RESULT:", "as stated" if ok else "FAILED")
