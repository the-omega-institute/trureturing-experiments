# Independent replay for note 7072463348 (15 settings minimal for quaternion mixtures; 3-node sign test).
from itertools import combinations, product
from fractions import Fraction
from flint import arb, arb_series, ctx
import mpmath as mp
import numpy as np
from scipy.optimize import linprog

ctx.prec = 256
ctx.cap = 6

def logxi_series(x, n):
    s = arb_series([arb(1) / 2 + arb(x), 1], n)
    zeta = s.zeta()
    sgn_z = -1 if zeta.coeffs()[0] < 0 else 1
    sgn_s1 = -1 if (s - 1).coeffs()[0] < 0 else 1
    lx = (s.log() + (sgn_s1 * (s - 1)).log() - arb(2).log() - s * arb.pi().log() / 2
          + (s / 2).lgamma() + (sgn_z * zeta).log())
    return lx.coeffs()

def L(x):
    if x == 0:
        return logxi_series(0, 3)[2]
    return logxi_series(x, 2)[1] / (2 * arb(x))

def h(x, y, Lx, Ly):
    return (arb(x) * Lx + arb(y) * Ly) / ((arb(x) + arb(y)) * (Lx * Ly).sqrt())

# 1. sign inequality AB+BC-AC <= 1 for all sign triples
assert max(A * B + B * C - A * C for A, B, C in product([-1, 1], repeat=3)) == 1
print("AB+BC-AC <= 1 over all 8 sign triples (max = 1)")

# 2. table rows
claims = {
    (0, 1, 2): (['0.9991983565410', '0.9992105535733', '0.9968262711205'], '0.001582638993799', '0.0002637731656331'),
    (100, 300, 1000): (['0.8774685366117', '0.8502719601168', '0.6004673265797'], '0.1272731701488', '0.02121219502481'),
}
for nodes, (abc_s, e_s, d_s) in claims.items():
    x, y, z = nodes
    Ls = {t: L(t) for t in nodes}
    a, b, c = h(x, y, Ls[x], Ls[y]), h(y, z, Ls[y], Ls[z]), h(x, z, Ls[x], Ls[z])
    e = a + b - c - 1
    def agrees(val, cl):  # quoted decimal must be the correct rounding of the computed value
        ndec = len(cl.split('.')[1])
        return abs(val - arb(cl)) < arb(5) / arb(10) ** (ndec + 1)
    for val, cl in zip((a, b, c), abc_s):
        assert agrees(val, cl), (val, cl)
    assert agrees(e, e_s) and agrees(e / 6, d_s)
    assert e > 0
    if nodes[0] == 100:
        assert e / 6 > arb('0.0212')   # "more than 2.12 percentage points"
    print(f"nodes {nodes}: a={a.str(16)} b={b.str(16)} c={c.str(16)} e={e.str(16)} e/6={(e/6).str(16)}")
    # optimal sign mixture via LP: minimise delta s.t. |(1+m_k)/2 - (1+t_k)/2| <= delta,
    # m = convex combination of the four sign-product triples (AB,BC,AC)
    tri = sorted({(A * B, B * C, A * C) for A, B, C in product([-1, 1], repeat=3)})
    t = [float(a.mid()), float(b.mid()), float(c.mid())]
    # variables: w1..w4, delta
    A_ub, b_ub = [], []
    for k in range(3):
        row = [tr[k] / 2 for tr in tri] + [-1.0]
        A_ub.append(row); b_ub.append(t[k] / 2)
        A_ub.append([-v for v in row[:-1]] + [-1.0]); b_ub.append(-t[k] / 2)
    res = linprog([0, 0, 0, 0, 1], A_ub=A_ub, b_ub=b_ub, A_eq=[[1, 1, 1, 1, 0]], b_eq=[1],
                  bounds=[(0, None)] * 5)
    print(f"   LP optimum of max probability error = {res.fun:.15f}")
    assert abs(res.fun - float((e / 6).mid())) < 1e-12
    # explicit mixture of the note, exact with rationals
    aq, bq, cq = (Fraction(v.mid().str(40, radius=False)) for v in (a, b, c))
    eq = aq + bq - cq - 1
    ap, bp, cp = aq - eq / 3, bq - eq / 3, cq + eq / 3
    wts = {(1, 1, 1): (1 + cp) / 2, (1, -1, -1): (1 - bp) / 2, (-1, 1, -1): (1 - ap) / 2}
    assert all(w >= 0 for w in wts.values()) and sum(wts.values()) == 1
    means = [sum(w * tr[k] for tr, w in wts.items()) for k in range(3)]
    assert means == [ap, bp, cp]
    assert max(abs(ap - aq), abs(bp - bq), abs(cp - cq)) / 2 == eq / 6
    print("   note's explicit three-point mixture reproduces (a',b',c') exactly; max prob error = e/6")

# 3. rank reduction: any m<=14 correlation matrix is a mixture of rank<=4 correlation matrices
rng = np.random.default_rng(7)

def decompose(H, tol=1e-10):
    """Return list of (weight, matrix) with rank<=4 following the note's procedure."""
    w, U = np.linalg.eigh(H)
    keep = w > tol
    V = (U[:, keep] * np.sqrt(w[keep])).T      # r x m, columns v_i
    r, m = V.shape
    if r <= 4:
        return [(1.0, H)]
    # linear map Sym(r) -> R^m, T -> (v_i^T T v_i)
    basis = []
    for i in range(r):
        for j in range(i, r):
            E = np.zeros((r, r)); E[i, j] = E[j, i] = 1.0
            basis.append(E)
    M = np.array([[V[:, k] @ E @ V[:, k] for E in basis] for k in range(m)])
    _, sv, vt = np.linalg.svd(M)
    coef = vt[-1]                                # null vector (exists since r(r+1)/2 > m)
    assert np.linalg.norm(M @ coef) < 1e-8
    T = sum(c * E for c, E in zip(coef, basis))
    ev = np.linalg.eigvalsh(T)
    assert ev.min() < -1e-12 and ev.max() > 1e-12   # indefinite, as the note argues
    tp, tm = -1 / ev.min(), -1 / ev.max()
    Hp = V.T @ (np.eye(r) + tp * T) @ V
    Hm = V.T @ (np.eye(r) + tm * T) @ V
    al = tp / (tp - tm)
    assert np.allclose(al * Hm + (1 - al) * Hp, H, atol=1e-9)
    assert np.allclose(np.diag(Hp), 1) and np.allclose(np.diag(Hm), 1)
    out = []
    for wt, Hs in ((al, Hm), (1 - al, Hp)):
        out += [(wt * w2, M2) for w2, M2 in decompose(Hs, tol)]
    return out

for m in (6, 10, 14):
    G = rng.normal(size=(m, m))
    G = G / np.linalg.norm(G, axis=0)
    H = G.T @ G
    leaves = decompose(H)
    rec = sum(w * M for w, M in leaves)
    ranks = [np.linalg.matrix_rank(M, tol=1e-8) for _, M in leaves]
    assert np.allclose(rec, H, atol=1e-8) and max(ranks) <= 4 and min(w for w, _ in leaves) >= -1e-12
    assert all(np.linalg.eigvalsh(M).min() > -1e-8 for _, M in leaves)
    print(f"m={m}: full-rank correlation matrix = mixture of {len(leaves)} rank<=4 correlation matrices "
          f"(max leaf rank {max(ranks)}, reconstruction err {np.abs(rec-H).max():.1e})")

# 4. for the 15-setting arithmetic table (5 nodes + 10 sums, rank 5) the linear system has only T=0
X = [0, 10**3, 10**6, 10**9, 10**12]
Ls = [L(x) for x in X]
pairs = list(combinations(range(5), 2))
Hm5 = np.eye(5)
for i, j in pairs:
    Hm5[i, j] = Hm5[j, i] = float(h(X[i], X[j], Ls[i], Ls[j]).mid())
V = np.linalg.cholesky(Hm5).T
cols = [V[:, i] for i in range(5)] + [(V[:, i] + V[:, j]) / np.sqrt(2 + 2 * Hm5[i, j]) for i, j in pairs]
basis = []
for i in range(5):
    for j in range(i, 5):
        E = np.zeros((5, 5)); E[i, j] = E[j, i] = 1.0
        basis.append(E)
M = np.array([[v @ E @ v for E in basis] for v in cols])
sv = np.linalg.svd(M, compute_uv=False)
print(f"15-setting table: map Sym(5)->R^15 smallest singular value {sv.min():.3e} (injective, so the reduction step is unavailable)")
assert sv.min() > 1e-8
print("ALL CHECKS PASSED")
