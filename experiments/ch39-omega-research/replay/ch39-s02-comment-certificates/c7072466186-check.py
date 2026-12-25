# Independent replay for note 7072466186: Hilbert-space dimension needed for the 15-setting arithmetic table.
from itertools import combinations, product
import numpy as np
from flint import arb, arb_series, ctx
import sympy as sp

ctx.prec = 256
def L(x):
    s = arb_series([arb(1) / 2 + arb(x), 1], 3)
    z = s.zeta(); sz = -1 if z.coeffs()[0] < 0 else 1
    s1 = -1 if (s - 1).coeffs()[0] < 0 else 1
    c = (s.log() + (s1 * (s - 1)).log() - arb(2).log() - s * arb.pi().log() / 2 + (s / 2).lgamma() + (sz * z).log()).coeffs()
    return c[2] if x == 0 else c[1] / (2 * arb(x))
X = [0, 10**3, 10**6, 10**9, 10**12]
Ls = [L(x) for x in X]
pairs = list(combinations(range(5), 2))
H = np.eye(5)
for i, j in pairs:
    H[i, j] = H[j, i] = float(((arb(X[i]) * Ls[i] + arb(X[j]) * Ls[j]) / ((arb(X[i]) + arb(X[j])) * (Ls[i] * Ls[j]).sqrt())).mid())
evH = np.linalg.eigvalsh(H)
print("5x5 arithmetic H eigenvalues:", np.round(evH, 6), "-> positive definite (five independent v_i)")
assert evH.min() > 0.5
c = {p: np.sqrt(2 + 2 * H[p]) for p in pairs}
V = np.linalg.cholesky(H).T
vecs = [V[:, i] for i in range(5)] + [(V[:, i] + V[:, j]) / c[(i, j)] for i, j in pairs]
G = np.array([[a @ b for b in vecs] for a in vecs])
assert np.allclose(np.diag(G), 1) and np.linalg.matrix_rank(G, tol=1e-10) == 5
print("15x15 target Gram: unit diagonal, rank", np.linalg.matrix_rank(G, tol=1e-10))

# Luders sequential measurement: E[ab] = Re Tr(rho A_x A_y)
def luders_corr(rho, Ax, Ay):
    d = Ax.shape[0]
    Px = {s: (np.eye(d) + s * Ax) / 2 for s in (1, -1)}
    Py = {s: (np.eye(d) + s * Ay) / 2 for s in (1, -1)}
    return sum(a * b * np.trace(Py[b] @ Px[a] @ rho @ Px[a]).real for a in (1, -1) for b in (1, -1))
rng = np.random.default_rng(5)
def rand_invol(d):
    M = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)); Q, _ = np.linalg.qr(M)
    k = rng.integers(0, d + 1); S = np.diag([1] * k + [-1] * (d - k))
    return Q @ S @ Q.conj().T
for _ in range(50):
    d = int(rng.integers(2, 6))
    B = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)); rho = B @ B.conj().T; rho /= np.trace(rho)
    Ax, Ay = rand_invol(d), rand_invol(d)
    assert abs(luders_corr(rho, Ax, Ay) - np.trace(rho @ Ax @ Ay).real) < 1e-12
print("Luders sequential E[ab] = Re Tr(rho A_x A_y): confirmed on 50 random cases")

# algebra: ||A_i+A_j-c A_ij||_rho^2 = 2 + c^2 + 2H - 2c*2(1+H)/c = c^2-2-2H = 0
h_ = sp.symbols('H')
cc = sp.sqrt(2 + 2 * h_)
assert sp.simplify(2 + cc**2 + 2 * h_ - 2 * cc * 2 * (1 + h_) / cc) == 0
print("norm identity ||A_i+A_j - c_ij A_ij||^2_rho = 0 for the target readings: symbolic check")

# d=4 realisation with two-qubit anticommuting Paulis
I2 = np.eye(2); Xp = np.array([[0, 1], [1, 0]]); Yp = np.array([[0, -1j], [1j, 0]]); Zp = np.diag([1, -1])
Gam = [np.kron(Xp, I2), np.kron(Yp, I2), np.kron(Zp, Xp), np.kron(Zp, Yp), np.kron(Zp, Zp)]
for a, b in product(range(5), repeat=2):
    assert np.allclose(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], 2 * (a == b) * np.eye(4))
w, Uh = np.linalg.eigh(H); Hh = Uh @ np.diag(np.sqrt(w)) @ Uh.T
Aop = [sum(Hh[i, k] * Gam[k] for k in range(5)) for i in range(5)]
Aop += [(Aop[i] + Aop[j]) / c[(i, j)] for i, j in pairs]
for A in Aop:
    assert np.allclose(A, A.conj().T) and np.allclose(A @ A, np.eye(4))
for i, j in pairs:
    assert np.allclose(Aop[i] @ Aop[j] + Aop[j] @ Aop[i], 2 * H[i, j] * np.eye(4))
for trial in range(3):
    B = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); rho = B @ B.conj().T; rho /= np.trace(rho)
    M = np.array([[luders_corr(rho, Aop[x], Aop[y]) for y in range(15)] for x in range(15)])
    np.fill_diagonal(M, 1.0)
    assert np.abs(M - G).max() < 1e-12
print("d=4: 15 Hermitian involutions from two-qubit Paulis reproduce all 15x15 readings for random full-rank rho")

# lower-bound mechanism: i G1G2, i G3G4 commuting involutions; G1, G3 flip one label each -> equal eigenspaces
J1 = 1j * Gam[0] @ Gam[1]; J2 = 1j * Gam[2] @ Gam[3]
assert np.allclose(J1, J1.conj().T) and np.allclose(J1 @ J1, np.eye(4)) and np.allclose(J1 @ J2, J2 @ J1)
assert np.allclose(Gam[0] @ J1, -J1 @ Gam[0]) and np.allclose(Gam[0] @ J2, J2 @ Gam[0])
assert np.allclose(Gam[2] @ J2, -J2 @ Gam[2]) and np.allclose(Gam[2] @ J1, J1 @ Gam[2])
dims = {}
for s1, s2 in product((1, -1), repeat=2):
    P = (np.eye(4) + s1 * J1) @ (np.eye(4) + s2 * J2) / 4
    dims[(s1, s2)] = round(np.trace(P).real)
print("joint eigenspace dimensions of (iG1G2, iG3G4):", dims)
assert set(dims.values()) == {1}
# random search: no 4 anticommuting Hermitian involutions in d=2 or 3 (Hurwitz) -- illustrate by trace argument
# (an anticommuting partner forces trace 0, so d must be even; 3 mutually anticommuting in d=2 max: Paulis)

# d=3 pure-state realisation via Householder reflections
psi = np.array([1, 0, 0], dtype=complex)
basis = [np.array([1, 0, 0]), np.array([0, 1, 0]), np.array([0, 1j, 0]), np.array([0, 0, 1]), np.array([0, 0, 1j])]
basis = [b.astype(complex) for b in basis]
assert all(abs(np.vdot(psi, b).imag) < 1e-15 for b in basis)
Rb = np.array([[np.vdot(a, b).real for b in basis] for a in basis]); assert np.allclose(Rb, np.eye(5))
us = [sum(v[k] * basis[k] for k in range(5)) for v in vecs]
ops = []
for u in us:
    wv = psi - u
    if np.linalg.norm(wv) < 1e-14:
        A = np.eye(3)
    else:
        A = np.eye(3) - 2 * np.outer(wv, wv.conj()) / np.vdot(wv, wv).real
    assert np.allclose(A, A.conj().T) and np.allclose(A @ A, np.eye(3)) and np.allclose(A @ psi, u)
    ops.append(A)
rho = np.outer(psi, psi.conj())
M = np.array([[luders_corr(rho, ops[x], ops[y]) for y in range(15)] for x in range(15)])
np.fill_diagonal(M, 1.0)
print("d=3 pure state: max |reading - target| =", np.abs(M - G).max())
assert np.abs(M - G).max() < 1e-12
marg = [np.vdot(psi, A @ psi).real for A in ops]
print("first-measurement means <psi|A|psi> for the 15 settings (generally nonzero):", np.round(marg, 3))

# d<=2 excluded for pure states: vectors A psi live in real space of dim 2d-1 = 3 < 5
for d in (1, 2):
    psi_d = np.zeros(d, complex); psi_d[0] = 1
    vs = [rand_invol(d) @ psi_d for _ in range(30)]
    Gr = np.array([[np.vdot(a, b).real for b in vs] for a in vs])
    r = np.linalg.matrix_rank(Gr, tol=1e-9)
    print(f"d={d}: real rank of span{{A psi}} over 30 random involutions = {r} <= 2d-1 = {2*d-1}")
    assert r <= 2 * d - 1
print("ALL CHECKS PASSED")
