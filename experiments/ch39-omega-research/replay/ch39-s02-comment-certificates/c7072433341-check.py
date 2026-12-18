# Independent replay for note 7072433341: determinantal (Cauchy-Binet) circle-phase mixture for the
# normalised pairing kernel, and its truncation limit for the arithmetic spectrum.
import itertools
import mpmath as mp
import numpy as np
import sympy as sp
from flint import arb, arb_series, ctx

mp.mp.dps = 40

def construct(gam, m):
    n = len(gam)
    gam = [mp.mpf(g) for g in gam]; m = [mp.mpf(x) for x in m]
    tot = sum(m)
    v = mp.matrix([mp.sqrt(x / tot) for x in m])
    # orthonormal basis of v-perp via QR of [v, e_1..e_n]
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, 0] = v[i]
    for j in range(1, n):
        for i in range(n):
            M[i, j] = 1 if i == j - 1 else 0
    Qm, _ = mp.qr(M)
    U = Qm[:, 1:n] if n > 1 else mp.matrix(n, 0)
    D = mp.diag(gam)
    k = n - 1
    if k == 0:
        return gam, m, [], [((), mp.mpf(1))], v, U
    A = U.T * D * U
    C = U.T * D * D * U
    E, W = mp.eigsy(C)
    lam = [mp.sqrt(E[i]) for i in range(k)]
    A2 = W.T * A * W
    # checks: C - A^2 = U^T D v v^T D U >= 0 ; A <= Lambda ; 0 <= R <= I
    CmA2 = C - A * A
    rhs = U.T * D * v * v.T * D * U
    assert mp.mnorm(CmA2 - rhs, 1) < mp.mpf('1e-30')
    Lh = mp.diag([1 / mp.sqrt(l) for l in lam])
    R = Lh * A2 * Lh
    R = (R + R.T) / 2
    ev = mp.eigsy(R)[0]
    evL = mp.eigsy(mp.diag(lam) - A2)[0]
    assert min(ev) > -mp.mpf('1e-30') and max(ev) < 1 + mp.mpf('1e-30') and min(evL) > -mp.mpf('1e-30')
    probs = []
    for sig in itertools.product([-1, 1], repeat=k):
        p = mp.det(mp.eye(k) + mp.diag(list(sig)) * R) / 2**k
        probs.append((sig, p))
    # moment identity E prod_{i in S} sigma_i = det R_SS
    for r in range(k + 1):
        for S in itertools.combinations(range(k), r):
            mom = sum(p * mp.fprod([sig[i] for i in S]) for sig, p in probs)
            detS = mp.det(mp.matrix([[R[i, j] for j in S] for i in S])) if S else mp.mpf(1)
            assert abs(mom - detS) < mp.mpf('1e-30')
    assert min(p for _, p in probs) > -mp.mpf('1e-30')
    return gam, m, lam, probs, v, U, R, ev

def verify(name, gam, m, offsets):
    out = construct(gam, m)
    gam, m, lam, probs = out[:4]
    k = len(lam)
    tot = sum(m)
    Q = lambda z: mp.fprod([z - g for g in gam])
    P = lambda sig, z: mp.fprod([z - s * l for s, l in zip(sig, lam)])
    # identity sum v_j^2 Q(z)Q(w)/((z-g)(w-g)) = det[zwI-(z+w)A+C] = E P(z)P(w)
    for z, w in [(mp.mpc(0.3, 1.7), mp.mpc(-2.1, 0.4)), (mp.mpc(5, -3), mp.mpc(1, 1)), (mp.mpf(2.5), mp.mpf(-7))]:
        lhs = sum((mj / tot) * Q(z) / (z - g) * Q(w) / (w - g) for g, mj in zip(gam, m))
        mid = sum(p * P(s, z) * P(s, w) for s, p in probs)
        assert abs(lhs - mid) < mp.mpf('1e-28') * (1 + abs(lhs))
    if k:
        v, U = out[4], out[5]
        A = U.T * mp.diag(gam) * U; C = U.T * mp.diag(gam) * mp.diag(gam) * U
        z, w = mp.mpf('0.7'), mp.mpf('-1.3')
        lhs = sum((mj / tot) * Q(z) / (z - g) * Q(w) / (w - g) for g, mj in zip(gam, m))
        assert abs(mp.det(z * w * mp.eye(k) - (z + w) * A + C) - lhs) < mp.mpf('1e-28') * (1 + abs(lhs))
    # |P(ix)|^2 independent of sigma, and normalised kernel identity
    errk = 0
    offs = [mp.mpf(o) for o in offsets]
    f = lambda x: [mp.sqrt(mj) / (1j * x - g) for g, mj in zip(gam, m)]
    u = lambda s, x: (lambda t: t / abs(t))(P(s, 1j * x) / Q(1j * x))
    for x in offs:
        mods = [abs(P(s, 1j * x))**2 for s, _ in probs]
        assert max(mods) - min(mods) < mp.mpf('1e-28') * max(mods)
        assert abs(mods[0] - mp.fprod([x**2 + l**2 for l in lam])) < mp.mpf('1e-28') * mods[0]
    for x, y in itertools.product(offs, offs):
        fx, fy = f(x), f(y)
        nx = mp.sqrt(sum(abs(t)**2 for t in fx)); ny = mp.sqrt(sum(abs(t)**2 for t in fy))
        target = sum(a * mp.conj(b) for a, b in zip(fx, fy)) / (nx * ny)
        got = sum(p * u(s, x) * mp.conj(u(s, y)) for s, p in probs)
        errk = max(errk, abs(got - target))
    print(f"{name}: n={len(gam)}, {len(probs)} sign strings, min p = {mp.nstr(min(p for _, p in probs), 6)}, "
          f"max kernel error = {mp.nstr(errk, 3)}")
    assert errk < mp.mpf('1e-28')
    return lam

offsets = ['-19.1', '-4', '-0.25', '0', '0.5', '1.2', '4', '9.7', '17']
verify("n=1", [3], [2], offsets)
lam = verify("freq (1,2,4) m (2,3,5)", [1, 2, 4], [2, 3, 5], offsets)
print("   lambda =", [mp.nstr(l, 10) for l in lam], "(equal to the positive roots of C(X,-X) of note 7072426337)")
assert abs(lam[0] - mp.mpf('1.43282978785373')) < 1e-12 or abs(lam[1] - mp.mpf('1.43282978785373')) < 1e-12
verify("freq (1,2,4,8,16) m (1..5)", [1, 2, 4, 8, 16], [1, 2, 3, 4, 5], offsets)
zs = [mp.zetazero(k).imag for k in range(1, 9)]
verify("first 8 zeta ordinates, m=1", zs, [1] * 8, offsets)

# p_sigma >= 0 via Sylvester: det(I+SR) = det(I + R^1/2 S R^1/2), eigenvalues >= -||R|| >= -1
rng = np.random.default_rng(0)
for _ in range(200):
    k = rng.integers(1, 6)
    B = rng.normal(size=(k, k)); R = B @ B.T; R /= np.linalg.eigvalsh(R).max() * rng.uniform(1, 2)
    for s in itertools.product([-1, 1], repeat=int(k)):
        assert np.linalg.det(np.eye(k) + np.diag(s) @ R) > -1e-12
print("random 0<=R<=I: all det(I+diag(sigma)R) >= 0 (200 trials)")

# Arithmetic spectrum: truncated normalised kernel (real part) converges to h from xi
ctx.prec = 200
def L(x):
    x = abs(x)   # L is even in x
    s = arb_series([arb(1) / 2 + arb(x), 1], 3)
    z = s.zeta(); sz = -1 if z.coeffs()[0] < 0 else 1
    s1 = -1 if (s - 1).coeffs()[0] < 0 else 1
    c = (s.log() + (s1 * (s - 1)).log() - arb(2).log() - s * arb.pi().log() / 2 + (s / 2).lgamma() + (sz * z).log()).coeffs()
    return c[2] if x == 0 else c[1] / (2 * arb(x))
def h(x, y):
    Lx, Ly = L(x), L(y)
    if x == -y:
        raise ValueError
    return (arb(x) * Lx + arb(y) * Ly) / ((arb(x) + arb(y)) * (Lx * Ly).sqrt())
mp.mp.dps = 20
zs = [mp.zetazero(k).imag for k in range(1, 401)]
# (offsets must be << gamma_N for a 400-zero truncation to be informative)
for x, y in [(0, 1), (1, 2), (-3, 5), (0, 10)]:
    diffs = []
    Lt = lambda t, N: sum(1 / (t**2 + g**2) for g in zs[:N])
    for N in (100, 400):
        num = sum((x * y + g**2) / ((x**2 + g**2) * (y**2 + g**2)) for g in zs[:N])
        hN = num / mp.sqrt(Lt(x, N) * Lt(y, N))
        hx = float(h(x, y).mid())
        diffs.append(abs(float(hN) - hx))
        print(f"   h({x},{y}): xi value {hx:.10f}, truncation N={N}: {float(hN):.10f}, diff {float(hN)-hx:.2e}")
    assert diffs[1] < 0.5 * diffs[0]   # truncation error decreasing toward the xi-based h (slow, ~log T/T)
print("ALL CHECKS PASSED")
