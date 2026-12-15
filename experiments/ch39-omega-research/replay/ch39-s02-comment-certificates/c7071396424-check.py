# Independent replay for note 7071396424 (five-vertex local Schur model with fixed hidden block P).
# The model's full definition (issue #860) is not in the note; we check the algebra as stated:
# boundary vertices A,B,C; two hidden vertices with inverse block P=[[1,1/2],[1/2,1]];
# boundary->hidden rows (a, b z), (d, 0), (e, f) with real a..f; effective matrix Y = D - X P X^*,
# where D has real diagonal, a real direct edge on AB, a (real)*z direct edge on BC, nothing on AC.
import numpy as np
import sympy as sp

# symbolic: entries of X P X^* reproduce the four scalar equations
a, b, d, e, f, t = sp.symbols('a b d e f t', real=True)
zr, zi = sp.symbols('zr zi', real=True)
z = zr + sp.I * zi
Xs = sp.Matrix([[a, b * z], [d, 0], [e, f]])
Ps = sp.Matrix([[1, t], [t, 1]])
XPX = (Xs * Ps * Xs.H).applyfunc(sp.expand)
h, k = e + t * f, t * e + f
# AB: -(ad + b d t z): real-basis coefficients (1, z)
assert sp.expand(XPX[0, 1] - (a * d + b * d * t * z)) == 0
assert sp.expand(XPX[1, 2] - d * h) == 0
assert sp.expand(XPX[0, 2] - (a * h + b * k * z)) == 0
print("(XPX^*)_AB = ad + bdt z, (XPX^*)_BC = d h, (XPX^*)_AC = a h + b k z  (so beta=-bdt, gamma=-dh, eps=-ah, zeta=-bk)")
assert sp.Matrix([[1, t], [t, 1]]).subs(t, sp.Rational(1, 2)).det() == sp.Rational(3, 4)
print("(e,f) -> (h,k) map has determinant 1 - t^2 = 3/4, invertible")

rng = np.random.default_rng(2024)
t = 0.5
P = np.array([[1, t], [t, 1]])

def coords(wv, zc):
    """write complex number w = alpha + beta z with real alpha, beta."""
    beta = wv.imag / zc.imag
    return wv.real - beta * zc.real, beta

def construct(Y, zc):
    alpha, beta = coords(Y[0, 1], zc)
    gamma, delta = coords(Y[1, 2], zc)
    eps_, zeta = coords(Y[0, 2], zc)
    assert abs(beta) > 1e-9 and abs(gamma) > 1e-9
    d_ = 1.0; b_ = -beta / t; h_ = -gamma; a_ = -eps_ / h_; k_ = -zeta / b_
    e_, f_ = np.linalg.solve(np.array([[1, t], [t, 1]]), [h_, k_])
    X = np.array([[a_, b_ * zc], [d_, 0], [e_, f_]])
    D = Y + X @ P @ X.conj().T
    return D, X

def rand_pd_nonscalar():
    B = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    return B @ B.conj().T + 0.1 * np.eye(3)

def haar_U():
    M = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Q, Rr = np.linalg.qr(M)
    return Q @ np.diag(np.diag(Rr) / abs(np.diag(Rr)))

ok = 0
for trial in range(200):
    zc = np.exp(1j * rng.uniform(0.05, np.pi - 0.05)) * rng.uniform(0.5, 2)
    if trial % 2:
        zc = np.conj(zc)
    R = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    Ri = np.linalg.inv(R)
    sectors = [rand_pd_nonscalar() for _ in range(int(rng.integers(1, 5)))]
    U = haar_U()                      # a single random U works for all sectors generically
    for A in sectors:
        Y = Ri @ U @ A @ U.conj().T @ Ri.conj().T
        D, X = construct(Y, zc)
        # D structure: real diagonal, AB real, BC real multiple of z, AC zero
        assert np.allclose(D, D.conj().T)
        assert np.allclose(np.diag(D).imag, 0, atol=1e-9)
        assert abs(D[0, 1].imag) < 1e-9
        assert abs((D[1, 2] / zc).imag) < 1e-9
        assert abs(D[0, 2]) < 1e-9
        M = np.block([[D, X], [X.conj().T, np.linalg.inv(P)]])
        assert np.linalg.eigvalsh(M).min() > 0                 # positive definite five-vertex matrix
        S = D - X @ np.linalg.inv(np.linalg.inv(P)) @ X.conj().T  # Schur complement onto boundary
        assert np.allclose(S, Y)
        ok += 1
print(f"{ok} random (z, R, sector, U) cases: fixed P reproduces the target with D of required shape and PD 5x5 matrix")

# The real functionals beta(Y), gamma(Y) equal tr(K Y') with Hermitian K of inertia (1,1,1) (one +, one -, one 0)
zc = np.exp(0.7j)
for name, idx, which in (("beta(AB)", (0, 1), 1), ("gamma(BC)", (1, 2), 0)):
    K = np.zeros((3, 3), complex)
    # functional Y -> coords(Y_idx)[which]; recover K from tr(K Y) on Hermitian basis
    basis = []
    for i in range(3):
        for j in range(3):
            E = np.zeros((3, 3), complex)
            if i == j: E[i, i] = 1
            elif i < j: E[i, j] = E[j, i] = 1
            else: E[i, j] = 1j; E[j, i] = -1j
            basis.append(E)
    vals = [coords(E[idx], zc)[which] for E in basis]
    # solve for Hermitian K with tr(K E) = vals
    Mlin = np.array([[np.trace(Bk @ E).real for Bk in basis] for E in basis])
    coef = np.linalg.solve(Mlin, vals)
    K = sum(c * Bk for c, Bk in zip(coef, basis))
    ev = np.linalg.eigvalsh(K)
    print(f"{name}: K eigenvalues {np.round(ev, 6)} (one +, one -, one 0)")
    assert ev[0] < -1e-9 and abs(ev[1]) < 1e-12 and ev[2] > 1e-9
    # trace argument: for non-scalar A, U -> tr(K U A U^*) is not identically zero
    A = np.diag([1.0, 1.0, 2.0])
    vals_u = [np.trace(K @ (Uu := haar_U()) @ A @ Uu.conj().T).real for _ in range(50)]
    assert max(abs(v) for v in vals_u) > 1e-3
print("functional tr(K U A U^*) not identically zero for a non-scalar A (degenerate spectrum (1,1,2))")
# for scalar A it is constant tr(K)*a: here tr K
print("ALL CHECKS PASSED")
