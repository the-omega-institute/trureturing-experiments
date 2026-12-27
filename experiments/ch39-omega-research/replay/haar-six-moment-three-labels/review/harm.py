"""Second reading: harmonic polynomials in x, y, z of degree 1, 2, 3 and the rotation action, exact.
Polynomials are dicts exponent -> Fraction.  D(R) f = f o R^{-1}; R is a rational rotation matrix (rows of Fractions).
Basis vectors are kept unnormalised (rational); the invariant inner product is the Gaussian one, E x^2 = 1, E x^4 = 3, ...
Nothing is read or written."""
from fractions import Fraction as Fr
from base import qmul, qbar, n2, KLEIN, I, J, K_
def padd(p, q, c=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + c * v
        if r[k] == 0: del r[k]
    return r
def pmul(p, q):
    r = {}
    for (a, b, c), u in p.items():
        for (d, e, f), v in q.items():
            k = (a + d, b + e, c + f); r[k] = r.get(k, 0) + u * v
    return {k: v for k, v in r.items() if v != 0}
def pscal(p, c): return {k: v * c for k, v in p.items() if v * c != 0}
X, Y, Z = {(1, 0, 0): Fr(1)}, {(0, 1, 0): Fr(1)}, {(0, 0, 1): Fr(1)}
def dfac(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def inner(p, q):
    t = Fr(0)
    for k, v in pmul(p, q).items():
        if all(e % 2 == 0 for e in k): t += v * dfac(k[0]-1) * dfac(k[1]-1) * dfac(k[2]-1)
    return t
def rot(q):
    """matrix of v -> q v q^{-1} on span(i, j, k): columns are the images of i, j, k"""
    N = n2(q); cols = []
    for u in (I, J, K_):
        w = qmul(qmul(q, u), qbar(q)); assert w[0] == 0
        cols.append([Fr(w[1], N), Fr(w[2], N), Fr(w[3], N)])
    return [[cols[c][r] for c in range(3)] for r in range(3)]
def act(R, f):
    """f o R^{-1} = f o R^T : substitute x_c -> sum_r R[r][c] x_r"""
    sub = []
    for c in range(3):
        p = {}
        for r, v in enumerate((X, Y, Z)): p = padd(p, v, R[r][c]) if R[r][c] != 0 else p
        sub.append(p)
    out = {}
    for (a, b, c), v in f.items():
        t = {(0, 0, 0): v}
        for idx, e in ((0, a), (1, b), (2, c)):
            for _ in range(e): t = pmul(t, sub[idx])
        out = padd(out, t)
    return out
def laplace(f):
    out = {}
    for k, v in f.items():
        for i in range(3):
            if k[i] >= 2:
                kk = list(k); kk[i] -= 2; out = padd(out, {tuple(kk): v * k[i] * (k[i] - 1)})
    return out
x2, y2, z2 = pmul(X, X), pmul(Y, Y), pmul(Z, Z)
E1 = padd(padd(pscal(x2, 2), y2, -1), z2, -1)              # sqrt3 * eps_1
E2 = padd(y2, z2, -1)                                      # eps_2
F_ = pscal(pmul(Y, Z), 2)                                  # f
XZ, XY = pscal(pmul(X, Z), 2), pscal(pmul(X, Y), 2)
V_ = pmul(pmul(X, Y), Z)                                   # v = xyz
WX = pscal(pmul(X, padd(y2, z2, -1)), Fr(1, 2))            # w
WY = pscal(pmul(Y, padd(z2, x2, -1)), Fr(1, 2))
WZ = pscal(pmul(Z, padd(x2, y2, -1)), Fr(1, 2))
UX = pmul(X, padd(padd(pscal(x2, 2), y2, -3), z2, -3))      # x (2 x^2 - 3 y^2 - 3 z^2)
UY = pmul(Y, padd(padd(pscal(y2, 2), z2, -3), x2, -3))
UZ = pmul(Z, padd(padd(pscal(z2, 2), x2, -3), y2, -3))
BASIS = {1: [X, Y, Z], 2: [E1, E2, F_, XZ, XY], 3: [V_, WX, WY, WZ, UX, UY, UZ]}
NORM = {l: [inner(b, b) for b in BASIS[l]] for l in BASIS}
def Dmat(l, q):
    """matrix M[i][j] = <b_i, D(q) b_j>/<b_i, b_i>: D(q) b_j = sum_i M[i][j] b_i"""
    R = rot(q); out = [[None] * (2*l+1) for _ in range(2*l+1)]
    for j, b in enumerate(BASIS[l]):
        im = act(R, b)
        for i, c in enumerate(BASIS[l]): out[i][j] = inner(c, im) / NORM[l][i]
    return out
