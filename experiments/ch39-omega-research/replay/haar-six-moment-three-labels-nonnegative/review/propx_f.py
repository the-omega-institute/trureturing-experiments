"""Class 4f (coaxial, m = 0,1,2) and class 4b, own implementation."""
from sym import *
from fractions import Fraction as Fr

ok = True


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra)


def pc(q):
    return tuple(P(t) for t in q)


# ----- complex numbers as pairs (re, im) of polynomials
def cm(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cpow(a, k):
    r = (ONEP, ZERO)
    for _ in range(k):
        r = cm(r, a)
    return r


def E3(q):
    al, be = (q[0], q[1]), (q[2], q[3])
    A4, B4 = cpow(al, 4)[0], cpow(be, 4)[0]
    na = q[0] ** 2 + q[1] ** 2
    nb = q[2] ** 2 + q[3] ** 2
    return [4 * (na * B4 - nb * A4), 8 * q[1] * q[3] * (A4 - B4),
            8 * q[1] * q[2] * (B4 - A4)]


def norm(q):
    return sum((c ** 2 for c in q), ZERO)


C = [1 - t ** 2 for t in TV]          # (1+t^2) cos phi
S = [2 * t for t in TV]               # (1+t^2) sin phi
N = [1 + t ** 2 for t in TV]


def lab(x, m, kap):
    # The crossing formula of 4f holds for the numbering e_x = x (that is
    # m_x = n - x), not for m_x = x.
    e = m % 3
    return qmul(qmul((ONEP, TV[x], ZERO, ZERO), pc(hpow(e))), pc(kap))


# E's vanish on O and on the six circles A_0 t
bad = 0
for o in O24:
    if any(v != 0 for v in E3(pc(o))):
        bad += 1
for t in T12:
    q = qmul((ONEP, TV[0], ZERO, ZERO), pc(t))
    if any(v != 0 for v in E3(q)):
        bad += 1
say("4f: E_1, E_X, E_Y vanish on O and on A_0 t for all t in T", bad == 0)

# they are even in w and of degree 6
wm = [(q0 := (TV[0], TV[1], TV[2], P(3))), (-TV[0], TV[1], TV[2], P(3))]
say("4f: E's are even in w", all(a == b for a, b in zip(E3(wm[0]), E3(wm[1]))))

# values at the crossings
sig = {}
bad = 0
for k1 in K4:
    for k2 in K4:
        Y = [lab(0, 0, ONE), lab(1, 1, k1), lab(2, 2, k2)]
        st = []
        for x in range(3):
            y = (x + 1) % 3
            q = qmul(Y[y], conj(Y[x]))
            v = E3(q)
            # unit value * N_x^3 N_y^3 = v / const,   const = (|h^e|^2...)^3
            sc = norm(q)            # = c * N_x N_y
            r = [sc.coefficient(0)]
            c0 = int(sc.leading_coefficient())
            assert sc == c0 * N[x] * N[y]
            const = c0 ** 3
            # s_x = sin 2 phi_x = 2 S C / N^2
            sx = 2 * S[x] * C[x]
            sy = 2 * S[y] * C[y]
            base = sx * sy          # s_x s_y N_x^2 N_y^2
            found = None
            for s1 in (1, -1):
                for t1 in (1, -1):
                    # X + iY = i s1 E_{x+1} - t1 E_x, times N_x N_y
                    X = -s1 * S[y] * N[x] - t1 * C[x] * N[y]
                    Yv = s1 * C[y] * N[x] - t1 * S[x] * N[y]
                    if v[0] == const * base * N[x] * N[y] and \
                       v[1] == const * base * X and v[2] == const * base * Yv:
                        found = (s1, t1)
            if found is None:
                bad += 1
            st.append(found)
        if None in st:
            continue
        # normalisation: flipping phi_x flips sigma_{x-1} and tau_x
        prod_ = [st[(x - 1) % 3][0] * st[x][1] for x in range(3)]
        sig[(k1, k2)] = (st, prod_)
        if len(set(prod_)) != 1:
            bad += 1
say("4f: crossing values s_x s_{x+1}(1, X_x, Y_x), and sigma_{x-1} tau_x "
    "does not depend on x (16 classes)", bad == 0, f"bad {bad}")
print("     sigma values:", sorted({v[1][0] for v in sig.values()}))


# ------------------------------------------------------------ F_w
def Fw(q):
    """F_w * N_1 N_2, with S = phi_1+phi_2, D = cos(phi_1-phi_2)"""
    e1, e2 = (C[1], S[1]), (C[2], S[2])
    eS = cm(e1, e2)                    # e^{iS} N1 N2
    eSm = (eS[0], -eS[1])
    D = C[1] * C[2] + S[1] * S[2]      # D N1 N2
    NN = N[1] * N[2]
    al, be = (q[0], q[1]), (q[2], q[3])
    A4 = cpow(al, 4)[0]
    na = q[0] ** 2 + q[1] ** 2
    nb = q[2] ** 2 + q[3] ** 2
    b2 = cpow(be, 2)
    b6 = cpow(be, 6)
    i1 = cm(b2, eSm)[1]
    i2 = cm(b2, eS)[1]
    i6 = cm(b6, eSm)[1]
    return (-4 * A4 * i1 + 2 * i6 - nb ** 2 * (2 * i1 + 4 * D * b2[1])
            + na * (na + nb) * (i1 - i2 + 2 * D * b2[1]))


bad = 0
for t in T12:
    if Fw(pc(t)) != 0:
        bad += 1
say("F_w vanishes on T", bad == 0)
bad = 0
for t in T12:
    q = qmul((ONEP, TV[0], ZERO, ZERO), pc(t))
    v = Fw(q)
    if t in (E[1], E[2]):              # the circle w_0
        # base point e_1 = j : angle p = phi_0 (or +180 for base k)
        sp = [S[0], C[0]]
        # -8 sin p sin(p-phi1) sin(p-phi2)
        s1 = S[0] * C[1] - C[0] * S[1]
        s2 = S[0] * C[2] - C[0] * S[2]
        want = -8 * S[0] * s1 * s2     # times N0^3 N1 N2
        w2 = want if t == E[1] else -want  # p -> p+180 flips three sines
        if v != w2:
            bad += 1
    else:
        if v != 0:
            bad += 1
say("F_w vanishes on u_0 and on the four circles r=1,2; on w_0 it is "
    "-8 sin p sin(p-phi1) sin(p-phi2)", bad == 0, f"bad {bad}")
# Haar mean: expand F_w as a polynomial in the coordinates by sampling the
# average over O (exact, (1.1))
s = ZERO
for o in O24:
    s += Fw(pc(o)) * (64 // nrm(o) ** 3)
say("F_w has Haar mean zero (mean over O)", s == 0)
wm = [(TV[0], P(5), P(2), P(3)), (-TV[0], P(5), P(2), P(3))]
say("F_w is even in w", Fw(wm[0]) == Fw(wm[1]))

# value at crossings for the normalised kappas (tau = 1, sigma_x = sigma)
bad = 0
cntn = 0
for (k1, k2), (st, pr) in sig.items():
    if not all(t == 1 for _, t in st) or len({s for s, _ in st}) != 1:
        continue
    cntn += 1
    sg = st[0][0]
    Y = [lab(0, 0, ONE), lab(1, 1, k1), lab(2, 2, k2)]
    for x in range(3):
        y = (x + 1) % 3
        q = qmul(Y[y], conj(Y[x]))
        sc = norm(q)
        c0 = int(sc.leading_coefficient())
        v = Fw(q)                      # = value * N1 N2 * c0^3 N_x^3 N_y^3
        # sigma s_x s_y cos(phi_x+phi_y-phi_1-phi_2)
        ex, ey = (C[x], S[x]), (C[y], S[y])
        e1, e2 = (C[1], -S[1]), (C[2], -S[2])
        cs = cm(cm(ex, ey), cm(e1, e2))[0]     # * Nx Ny N1 N2
        want = sg * (2 * S[x] * C[x]) * (2 * S[y] * C[y]) * cs * c0 ** 3
        # degrees: s_x s_y = ./(Nx^2 Ny^2); total Nx^3 Ny^3 N1 N2  ok
        if v != want:
            bad += 1
say(f"F_w at the crossings = sigma s_x s_y cos(phi_x+phi_y-phi_1-phi_2) "
    f"({cntn} normalised classes)", bad == 0 and cntn > 0, f"bad {bad}")
# which kappa classes can be normalised by phi -> phi+180, i.e.
# kappa_x -> kappa_x e_{m_x}(up to sign)?
reach = set()
for (k1, k2), (st, pr) in sig.items():
    if all(t == 1 for _, t in st) and len({s for s, _ in st}) == 1:
        # flip any subset: y_x -> g_0(180) y_x = i y_x = +- y_x * e_{m_x}
        for f in product((0, 1), repeat=3):
            k = []
            for x, kap in enumerate([ONE, k1, k2]):
                kk = qmul(kap, E[(-x) % 3]) if f[x] else kap
                # e_{m_x} conjugated through kappa only changes the sign
                k.append(kk)
            # right multiply all by k[0]^-1
            inv = conj(k[0])
            k = [ray(qmul(t, inv)) for t in k]
            reach.add((k[1], k[2]))
say("every kappa class is reached from a normalised one", len(reach) == 16,
    len(reach))

# ------------------------------------------------------------ 4b
# (3.2) for n_x = x+a: columns S-weighted W vectors; determinant after the
# sign normalisation
print("--- 4b")
bad = 0
seen = set()


def eps(kap, j):
    v = qmul(qmul(kap, E[j]), conj(kap))
    return 1 if v[j + 1] > 0 else -1


import sympy as sp
c = sp.symbols('c0:3')
s = sp.symbols('s0:3')
for a in range(3):
    for k1 in K4:
        for k2 in K4:
            kap = [ONE, k1, k2]
            cols = []
            sg = 1
            for x in range(3):
                sg *= eps(kap[x], x)
            for x in range(3):
                y = (x + 1) % 3
                ks = qmul(kap[x], kap[y])
                n, n2 = (x + a) % 3, (y + a) % 3
                W = [0, 0, 0]
                W[(n - 1) % 3] += eps(ks, y) * c[x]
                W[(n + 1) % 3] += eps(ks, y) * s[x]
                W[(n2 + 1) % 3] += eps(ks, x) * c[y]
                W[(n2 - 1) % 3] -= eps(ks, x) * s[y]
                cols.append(W)
            D = sp.Matrix(3, 3, lambda i, j: cols[j][i]).det()
            D = sp.expand(D).subs({s[i] ** 2: 1 - c[i] ** 2 for i in range(3)})
            D = sp.expand(D)
            # expected: sigma=-1: +-2 s0 s1 s2;  sigma=+1:
            # +-2(d0c0+d1c1+d2c2 + d0d1d2 c0c1c2) with signs d_x
            if sg == -1:
                good = sp.expand(D ** 2 - 4 * s[0]**2 * s[1]**2 * s[2]**2) == 0
            else:
                good = False
                for d in product((1, -1), repeat=3):
                    w = 2 * (d[0]*c[0] + d[1]*c[1] + d[2]*c[2]
                             + d[0]*d[1]*d[2]*c[0]*c[1]*c[2])
                    if sp.expand(D - w) == 0 or sp.expand(D + w) == 0:
                        good = True
            seen.add(sg)
            bad += not good
say("4b: 48 types; determinant is +-2 s0 s1 s2 (sigma=-1) or, after "
    "phi->phi+180 flips, +-2(c0+c1+c2+c0c1c2) (sigma=+1); sigma = product "
    "of eps_{kappa_x}(x)", bad == 0 and seen == {1, -1}, f"bad {bad}")
print("RESULT:", "as stated" if ok else "FAILED")
