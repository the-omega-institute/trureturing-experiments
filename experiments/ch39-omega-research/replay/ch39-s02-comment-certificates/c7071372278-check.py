# Independent replay for note 7071372278 (circle selected by two rotors; isotropic SU(2) detector weights).
import numpy as np
import sympy as sp
import mpmath as mp

# --- quaternion facts (symbolic)
a0, a1, a2, a3, b0, b1, b2, b3 = sp.symbols('a0:4 b0:4', real=True)
def qmul(p, q):
    w1, x1, y1, z1 = p; w2, x2, y2, z2 = q
    return (w1*w2 - x1*x2 - y1*y2 - z1*z2, w1*x2 + x1*w2 + y1*z2 - z1*y2,
            w1*y2 - x1*z2 + y1*w2 + z1*x2, w1*z2 + x1*y2 - y1*x2 + z1*w2)
p = (a0, a1, a2, a3); q = (b0, b1, b2, b3)
comm = [sp.expand(u - v) for u, v in zip(qmul(p, q), qmul(q, p))]
cross = sp.Matrix([a1, a2, a3]).cross(sp.Matrix([b1, b2, b3]))
assert comm[0] == 0 and all(sp.expand(comm[k + 1] - 2 * cross[k]) == 0 for k in range(3))
print("pq - qp = (0, 2 Im p x Im q): commute iff cross product of imaginary parts vanishes")

rng = np.random.default_rng(11)
def qn(v): return np.array(v, float)
def qmuln(p, q): return np.array(qmul(tuple(p), tuple(q)), float)
def inv(p): return np.array([p[0], -p[1], -p[2], -p[3]]) / np.dot(p, p)
def rand_unit(): v = rng.normal(size=4); return v / np.linalg.norm(v)
for _ in range(100):
    P, Q, A, B = rand_unit(), rand_unit(), rand_unit(), rand_unit()
    h = qmuln(inv(P), Q)
    h2 = qmuln(inv(qmuln(qmuln(A, P), inv(B))), qmuln(qmuln(A, Q), inv(B)))
    assert np.allclose(h2, qmuln(qmuln(B, h), inv(B)))            # h -> b h b^-1
    assert np.allclose(qmuln(inv(Q), P), inv(h))                   # swap -> h^-1
    ax = h[1:] / np.linalg.norm(h[1:]); ax_inv = inv(h)[1:] / np.linalg.norm(inv(h)[1:])
    assert np.allclose(ax, -ax_inv)                                # same circle (axis line)
    th = rng.uniform(0, 2 * np.pi)
    t = np.array([np.cos(th), *(np.sin(th) * ax)])
    assert np.allclose(qmuln(t, h), qmuln(h, t))                   # circle commutes with h
    # conjugated circle = circle of b h b^-1
    tb = qmuln(qmuln(B, t), inv(B)); hb = qmuln(qmuln(B, h), inv(B))
    assert np.allclose(qmuln(tb, hb), qmuln(hb, tb))
print("h=p^-1 q transforms to b h b^-1 under (p,q)->(a p b^-1, a q b^-1); swap gives h^-1 with same axis; 100 random cases")
# circle length in unit-quaternion (S^3) metric: 2*pi for every axis
for _ in range(3):
    ax = rand_unit()[1:]; ax /= np.linalg.norm(ax)
    f = lambda t: np.array([np.cos(t), *(np.sin(t) * ax)])
    ts = np.linspace(0, 2 * np.pi, 20001)
    pts = np.array([f(t) for t in ts])
    length = np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1))
    assert abs(length - 2 * np.pi) < 1e-6
print("every centraliser circle has length 2*pi")

# --- torus weights of SU(2) irreps: highest weight j (=2*spin) has weights -j,-j+2,...,j once each
for j in range(0, 9):
    spin = sp.Rational(j, 2)
    Jz = sp.diag(*[spin - k for k in range(j + 1)])
    weights = sorted(int(2 * Jz[k, k]) for k in range(j + 1))
    assert weights == list(range(-j, j + 1, 2))
print("irrep j has torus weights -j..j step 2, multiplicity one (j=0..8)")

# --- induced circle weights w_n and difference identity, with a sample summable c_j
from fractions import Fraction
cj = [Fraction(1, (j + 1) ** 3) for j in range(400)]
def w(n):
    n = abs(n)
    return sum(cj[j] for j in range(n, len(cj)) if (j - n) % 2 == 0)
for n in range(0, 30):
    assert w(n) - w(n + 2) == cj[n]
print("w_n - w_{n+2} = c_n verified exactly for n=0..29 (sample c_j=(j+1)^-3, truncated at 400)")
# normalise w_0 = 1 and show sqrt(t) Theta_w(t) -> 0 whereas unit weights give sqrt(pi)
mp.mp.dps = 30
w0 = w(0)
W = [float(w(n) / w0) for n in range(0, 400)]
def theta_w(t):
    return W[0] + 2 * sum(W[n] * mp.e ** (-t * n * n) for n in range(1, 400))
for t in (1e-1, 1e-2, 1e-3, 1e-4):
    unit = mp.sqrt(t) * mp.jtheta(3, 0, mp.e ** (-t))
    val = mp.sqrt(t) * theta_w(t)
    print(f"t={t:g}: sqrt(t)*Theta_w = {mp.nstr(val, 6)},   unit weights sqrt(t)*Theta_1 = {mp.nstr(unit, 8)} (sqrt(pi)={mp.nstr(mp.sqrt(mp.pi), 8)})")
assert val < 0.05 and abs(unit - mp.sqrt(mp.pi)) < 1e-6
# Jacobi inversion for unit weights: Theta(t) = sqrt(pi/t) Theta(pi^2/t)
for t in (0.3, 1.0, 2.5):
    l = mp.jtheta(3, 0, mp.e ** (-t)); r = mp.sqrt(mp.pi / t) * mp.jtheta(3, 0, mp.e ** (-mp.pi**2 / t))
    assert abs(l - r) < 1e-25
print("unit-weight Jacobi inversion Theta(t)=sqrt(pi/t)Theta(pi^2/t) holds; its t->0 limit needs w_0 = 1 with all weights 1")
# generic bound: head/tail split. For w_n<=eps for |n|>N: sqrt(t)Theta_w <= sqrt(t)(2N+1)max w + eps*sqrt(t)*Theta_1(t)
N = 50; eps = max(W[N + 1:])
t = 1e-6
bound = mp.sqrt(t) * (2 * N + 1) * max(W) + eps * mp.sqrt(t) * mp.jtheta(3, 0, mp.e ** (-t))
print(f"head/tail bound at t=1e-6 with N=50: sqrt(t)Theta_w <= {mp.nstr(bound, 5)} (eps={eps:.2e}, tends to eps*sqrt(pi))")
print("ALL CHECKS PASSED")
