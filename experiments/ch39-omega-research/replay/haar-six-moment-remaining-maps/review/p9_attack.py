"""Second reading: a floating-point attempt to refute the theorem (evidence only, no proof).
For a representative map and a unit g let r(g) be the least-squares distance of the Haar functional from the span of the address
vectors x conj y (orthonormal basis of sextic forms on the sphere, so r is rotation invariant).  A law at g means r(g) = 0.
Random starts, Nelder-Mead on the 3-sphere; print where small values are found and how large the weights become there.
usage: python3 p9_attack.py NAME STARTS SEED"""
import sys, time
import numpy as np
from scipy.optimize import minimize
from q195 import MONO6, U, Wset, Tset, ONE, I, J, K, haar192

name, starts, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
REPS = {'C3': ((1, 1, 1, 1), ONE), 'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), J), 'B': ((0, 1, 1, 0), I), 'id': (ONE, ONE)}


def fmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return np.array([a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e])


def fconj(p):
    return np.array([p[0], -p[1], -p[2], -p[3]])


E = np.array(MONO6)
# Gram matrix of the monomials in L^2(S^3): moments of degree 12, product (m_j - 1)!! / (4*6*8*10*12*14)
def df(n):
    r = 1.0
    while n > 1:
        r *= n
        n -= 2
    return r


G = np.zeros((84, 84))
for a in range(84):
    for b in range(84):
        s = E[a] + E[b]
        if not (s % 2).any():
            G[a, b] = np.prod([df(x - 1) for x in s])/(4*6*8*10*12*14)
L = np.linalg.cholesky(G)                 # a form with coefficients c has norm |L^T c|; evaluation functional v -> L^{-1} v
Li = np.linalg.inv(L)
H = Li @ np.array([haar192(m)/192 for m in MONO6])
o, v = [np.array(x, float) for x in REPS[name]]
Uf = [np.array(u, float)/2 for u in U]
TT = [np.array(t, float)/np.linalg.norm(t) for t in sorted(Tset)]


def addr(g):
    g = g/np.linalg.norm(g)
    h = fmul(fmul(fmul(o, g), fconj(o)), v)
    h = h/np.linalg.norm(h)
    A = list(TT)
    for x in ((g, h) if name != 'id' else (g,)):
        for u in Uf:
            q = fmul(x, fconj(u))
            A += [q, fconj(q)]
    if name != 'id':
        q = fmul(g, fconj(h))
        A += [q, fconj(q)]
    return np.array(A)


def matrix(g):
    Q = addr(g)
    P = np.stack([Q**e for e in range(7)])          # P[e, row, coordinate]
    M = P[E[:, 0], :, 0]*P[E[:, 1], :, 1]*P[E[:, 2], :, 2]*P[E[:, 3], :, 3]
    return Li @ M                                    # 84 x 46


def res(g, tol=1e-10):
    M = matrix(g)
    try:
        u, s, vt = np.linalg.svd(M, full_matrices=False)
    except np.linalg.LinAlgError:                       # LAPACK gesdd occasionally fails to converge; use the slower gesvd
        from scipy.linalg import svd
        u, s, vt = svd(M, full_matrices=False, lapack_driver='gesvd')
    k = (s > tol*s[0]).sum()
    c = u[:, :k].T @ H
    r = np.linalg.norm(H - u[:, :k] @ c)
    return r, np.linalg.norm(c/s[:k])


print(name, 'control: r at 1+j', res(np.array([1., 0, 1, 0])), ' r at 1+i', res(np.array([1., 1, 0, 0])), ' r at 1', res(np.array([1., 0, 0, 0])))
rng = np.random.default_rng(seed)
found = []
t0 = time.time()
for s in range(starts):
    x = rng.normal(size=4)
    f = lambda y: res(y)[0]
    z = minimize(f, x, method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-13, 'maxiter': 900, 'maxfev': 1400})
    g = z.x/np.linalg.norm(z.x)
    g = g*np.sign(g[np.argmax(np.abs(g))])
    r, w = res(g)
    d = min(1 - abs(np.dot(g, np.array(t, float)/np.linalg.norm(t))) for t in list(Wset) + list(Tset))
    found.append((r, w, d, g))
found.sort(key=lambda t: t[0])
print('starts', starts, 'secs', int(time.time() - t0))
small = [t for t in found if t[0] < 1e-4]
print('minima with r < 1e-4:', len(small), ' of them within 1e-6 (1 - |cos|) of an octahedral ray:', sum(t[2] < 1e-6 for t in small))
print('smallest local minima away from the octahedral rays (r, norm of weights, 1-|cos| to nearest octahedral ray, squared coordinates):')
seen = []
for r, w, d, g in found:
    if d < 1e-6:
        continue
    key = tuple(np.round(sorted(g**2), 4))
    if key in seen:
        continue
    seen.append(key)
    print('   %.3e  %.2e  %.3e ' % (r, w, d), np.round(g, 6), np.round(g**2, 5))
    if len(seen) >= 12:
        break
# floating-point summary: every start that came below 1e-4 must have ended at an octahedral ray where the theorem allows a law
from q195 import V, mul, map_lin, lin_apply, ray
A = map_lin(*REPS[name])
co = lambda w: {ray(mul(w, x)) for x in V}
law = [w for w in Wset if ray(lin_apply(A, w)) not in co(w)]
bad = [t for t in small if min([1 - abs(np.dot(t[3], np.array(w, float)/np.sqrt(2))) for w in law] + [1.0]) > 1e-6]
print('rays where the theorem allows a law:', len(law), '| starts below 1e-4 that ended elsewhere:', len(bad))
print('RESULT:', 'as stated' if not bad and (small or not law) else 'FAILED')
sys.exit(0 if not bad else 1)
