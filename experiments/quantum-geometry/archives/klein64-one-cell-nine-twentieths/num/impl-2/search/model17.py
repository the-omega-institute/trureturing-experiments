"""r17: own 5x5 model of one step  S -> (c S^2 + eps diag_F S^2)/nu  (first sheet = coordinates 0..3, f5 = coordinate 4),
the potential U = L + b(x) Q - k c^2 x min(y^2, l^2 x^2), the window hypotheses, and Lemma E's right-hand side.
Written from the text of PROOF.md section 1-2 and J.5.23 (definitions only); float64 (numpy) and mpmath versions."""
import numpy as np
import mpmath as mp

DES = {
    1: dict(k=14241 / 625, kn=(14241, 625), knots=[(0, 3741 / 4000), (0.1, 97189 / 100000), (0.2, 47129 / 50000), (0.3, 10977 / 10000),
                                                  (0.4, 93213 / 100000), (0.46, 89923 / 100000), (0.6, 53869 / 50000)],
            kq=[((0, 1), (3741, 4000)), ((1, 10), (97189, 100000)), ((1, 5), (47129, 50000)), ((3, 10), (10977, 10000)),
                ((2, 5), (93213, 100000)), ((23, 50), (89923, 100000)), ((3, 5), (53869, 50000))]),
    2: dict(k=200259 / 10000, kn=(200259, 10000), knots=[(0, 23209 / 25000), (0.1, 51639 / 50000), (0.2, 48239 / 50000), (0.3, 44499 / 50000),
                                                        (0.4, 86893 / 100000), (0.46, 85787 / 100000), (0.6, 102643 / 100000)],
            kq=[((0, 1), (23209, 25000)), ((1, 10), (51639, 50000)), ((1, 5), (48239, 50000)), ((3, 10), (44499, 50000)),
                ((2, 5), (86893, 100000)), ((23, 50), (85787, 100000)), ((3, 5), (102643, 100000))]),
}
G = 513 / 512
ELL = 4.0


def design_for(c):
    return 1 if c <= 0.44 else 2


def bfun(knots, x):
    if x >= knots[-1][0]:
        return knots[-1][1]
    for (x0, v0), (x1, v1) in zip(knots, knots[1:]):
        if x0 <= x <= x1:
            return v0 + (v1 - v0) * (x - x0) / (x1 - x0)
    return knots[0][1]


def LQ(c):
    A = 12 - 21 * c * c; B = 48 - 30 * c * c
    return (B + np.sqrt(B * B + 36 * c * c * A)) / (2 * A) - 4


def xplus(c):
    d = 9 * c * c - 16 * (1 - 2 * c)
    return (3 * c + np.sqrt(d)) / 8 if d >= 0 else np.nan


# ---------------- float64 model ----------------
def coords(S):
    A = S[:4, :4]; beta = S[:4, 4]
    z = np.trace(A); w = z / 4; L = z - 4
    X = A - w * np.eye(4)
    nb = np.linalg.norm(beta); x = nb / 2; nu = 1 + nb * nb
    e = beta / nb
    m = e @ X @ e / 3
    P = np.eye(4) - np.outer(e, e)
    r = P @ X @ e
    Rp = P @ X @ P + m * P
    rho = r @ r
    y2 = 2 * rho + np.sum(Rp * Rp)
    y = np.sqrt(max(y2, 0.0))
    th = np.sqrt(np.sum(Rp * Rp)) / y if y > 0 else 0.0
    Q = 12 * (m * m - x * x) + y2
    return dict(A=A, beta=beta, z=z, w=w, L=L, X=X, x=x, nu=nu, e=e, m=m, r=r, Rp=Rp, rho=rho, y2=y2, y=y, th=th, Q=Q)


def st_of(d, c, k):
    return k * c * c * d['x'] * min(d['y2'], ELL * ELL * d['x'] ** 2)


def U_of(d, c, des):
    return d['L'] + bfun(DES[des]['knots'], d['x']) * d['Q'] - st_of(d, c, DES[des]['k'])


def diagF(M, O):
    """diag of the 4x4 block M in the orthonormal basis given by the columns of O"""
    dd = np.einsum('ij,ik,kj->j', O, M, O)
    return (O * dd) @ O.T


def step(S, c, O):
    A = S[:4, :4]; beta = S[:4, 4]
    nu = 1 + beta @ beta
    M = A @ A + np.outer(beta, beta)
    Sn = np.zeros((5, 5))
    Sn[:4, :4] = (c * M + (1 - c) * diagF(M, O)) / nu
    bn = c * (A + np.eye(4)) @ beta / nu
    Sn[:4, 4] = bn; Sn[4, :4] = bn; Sn[4, 4] = 1.0
    return Sn


def hyp(S, c, d=None, tol=0.0):
    """window hypotheses of Lemma 6X (memory inequality, beta != 0, W1-W4) and U > 0; returns (ok, reasons)"""
    if d is None:
        d = coords(S)
    bad = []
    A = d['A']; beta = d['beta']
    if np.linalg.eigvalsh(A - np.outer(beta, beta) / c)[0] < -tol: bad.append('mem')
    if d['x'] <= 0: bad.append('beta')
    lq = LQ(c)
    if d['L'] < -tol or d['L'] > lq + tol: bad.append('W1')
    if d['Q'] > lq * d['nu'] - 2 * d['L'] - d['L'] ** 2 / 4 + tol: bad.append('W4')
    if d['x'] ** 2 > c * c * d['w'] + tol: bad.append('W2')
    if d['w'] + 3 * d['m'] - 4 * d['x'] ** 2 / c < -tol: bad.append('W3')
    if np.linalg.eigvalsh(S)[0] < -tol: bad.append('psd')
    return (len(bad) == 0), bad


def region(d):
    if d['y'] >= ELL * d['x']:
        return 2
    return 1 if abs(d['m']) <= d['x'] else 3


def scale(d, c):
    return c * c * d['x'] * d['y2'] if region(d) == 1 else d['y2']


def margin(S, c, des, O, d=None):
    """E = nu (U' - g U) and the scaled E/Sc"""
    if d is None:
        d = coords(S)
    U = U_of(d, c, des)
    Sn = step(S, c, O)
    dn = coords(Sn)
    Un = U_of(dn, c, des)
    E = d['nu'] * (Un - G * U)
    return E, U, Un


# ---------------- Lemma E right-hand side (float) ----------------
def lemmaE_rhs(S, c, des, O):
    d = coords(S); k = DES[des]['k']; kn = DES[des]['knots']
    A, beta, X, w, L, x, nu, m, rho, Q = d['A'], d['beta'], d['X'], d['w'], d['L'], d['x'], d['nu'], d['m'], d['rho'], d['Q']
    Z = 2 * w * X + X @ X + np.outer(beta, beta)
    Z = Z - np.trace(Z) / 4 * np.eye(4)
    Gd = np.einsum('ij,ik,kj->j', O, Z, O)
    Gv = Gd @ Gd
    v = (A + np.eye(4)) @ beta
    QS2 = np.sum(Z * Z) - 3 * v @ v
    FQ = (2 * w + 2 * m) ** 2 - x * x
    Pm = 3 * L * x * x * (3 * w + 1 + 6 * m)
    K = QS2 - FQ * Q - Pm
    vp = w + 1 + 3 * m; p = np.sqrt(vp * vp + rho)
    xp = c * x * p / nu
    b = bfun(kn, x); b1 = bfun(kn, xp)
    AL = 2 + L / 4 - G * nu + 3 * b1 * c * c * x * x * (3 * w + 1 + 6 * m) / nu
    C = 1 - G * nu * b + b1 * c * c * FQ / nu
    aG = b1 * (1 - c * c) * nu
    st = st_of(d, c, k)
    dn = coords(step(S, c, O))
    stn = st_of(dn, c, k)
    dam = b1 * c * c * K / nu + aG * Gv / nu ** 2 - nu * stn
    return L * AL + C * Q + G * nu * st + dam, dict(xp=xp, xp_direct=dn['x'], K=K, Gv=Gv, dam=dam)


# ---------------- mpmath versions (high precision recomputation from the matrices) ----------------
def mpq(a):
    return mp.mpf(a)


def mp_bfun(kq, x):
    kn = [(mp.mpf(a) / b, mp.mpf(p) / q) for (a, b), (p, q) in kq]
    if x >= kn[-1][0]:
        return kn[-1][1]
    for (x0, v0), (x1, v1) in zip(kn, kn[1:]):
        if x0 <= x <= x1:
            return v0 + (v1 - v0) * (x - x0) / (x1 - x0)
    return kn[0][1]


def mp_LQ(c):
    A = 12 - 21 * c * c; B = 48 - 30 * c * c
    return (B + mp.sqrt(B * B + 36 * c * c * A)) / (2 * A) - 4


def mp_coords(S):
    A = S[0:4, 0:4]; beta = S[0:4, 4]
    z = sum(A[i, i] for i in range(4)); w = z / 4; L = z - 4
    X = A - w * mp.eye(4)
    nb2 = sum(beta[i] ** 2 for i in range(4)); nb = mp.sqrt(nb2); x = nb / 2; nu = 1 + nb2
    e = beta / nb
    Xe = X * e
    m = sum(e[i] * Xe[i] for i in range(4)) / 3
    P = mp.eye(4) - e * e.T
    r = P * Xe
    Rp = P * X * P + m * P
    rho = sum(r[i] ** 2 for i in range(4))
    nR2 = sum(Rp[i, j] ** 2 for i in range(4) for j in range(4))
    y2 = 2 * rho + nR2
    Q = 12 * (m * m - x * x) + y2
    return dict(A=A, beta=beta, w=w, L=L, X=X, x=x, nu=nu, m=m, rho=rho, y2=y2, Q=Q, nR2=nR2)


def mp_U(d, c, des):
    kn, kd = DES[des]['kn']
    k = mp.mpf(kn) / kd
    st = k * c * c * d['x'] * min(d['y2'], 16 * d['x'] ** 2)
    return d['L'] + mp_bfun(DES[des]['kq'], d['x']) * d['Q'] - st


def mp_step(S, c, O):
    A = S[0:4, 0:4]; beta = S[0:4, 4]
    nu = 1 + sum(beta[i] ** 2 for i in range(4))
    M = A * A + beta * beta.T
    OM = O.T * M * O
    Dg = mp.zeros(4, 4)
    for j in range(4):
        Dg[j, j] = OM[j, j]
    dM = O * Dg * O.T
    Sn = mp.zeros(5, 5)
    Sn[0:4, 0:4] = (c * M + (1 - c) * dM) / nu
    bn = c * (A + mp.eye(4)) * beta / nu
    for i in range(4):
        Sn[i, 4] = bn[i]; Sn[4, i] = bn[i]
    Sn[4, 4] = 1
    return Sn


def mp_from(a):
    a = np.asarray(a, dtype=float)
    M = mp.matrix(a.shape[0], a.shape[1])
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            M[i, j] = mp.mpf(float(a[i, j]))
    return M


def mp_orth(O):
    """exactly orthonormalize (Gram-Schmidt at working precision) a float basis"""
    M = mp_from(O)
    cols = []
    for j in range(4):
        v = M[:, j]
        for u in cols:
            v = v - (u.T * v)[0] * u
        v = v / mp.sqrt((v.T * v)[0])
        cols.append(v)
    R = mp.matrix(4, 4)
    for j in range(4):
        for i in range(4):
            R[i, j] = cols[j][i]
    return R


def mp_margin(S, c, des, O, g=None):
    if g is None:
        g = mp.mpf(513) / 512
    d = mp_coords(S); U = mp_U(d, c, des)
    dn = mp_coords(mp_step(S, c, O)); Un = mp_U(dn, c, des)
    return d['nu'] * (Un - g * U), U, Un, d, dn
