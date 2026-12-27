"""Formula (3.1) checked exactly on a unisolvent grid.

Both sides, for unit y, y', are trigonometric polynomials of degree <= 3 in
phi and in phi'.  Seven distinct values of each angle determine them.
Left side: Phi at the unit crossing: y,y' have degree 6 in the half angle,
hence degree <= 3 in phi.  Right side: S W has degree <= 3.
"""
from tk import *

ok = True


def Phi(q):
    w, x = q[0], q[1:]
    out = []
    for p in range(3):
        a, b = [t for t in range(3) if t != p]
        out.append(x[a] * x[b] * (w * w - x[p] ** 2)
                   * (w * w + x[p] ** 2 - x[a] ** 2 - x[b] ** 2))
    return out


def eps(kap, j):
    v = qmul(qmul(kap, E[j]), conj(kap))
    assert all(v[i + 1] == 0 for i in range(3) if i != j) and v[0] == 0
    return 1 if v[j + 1] > 0 else -1


half = [(1, 0), (2, 1), (3, 1), (1, 1), (1, 2), (1, 3), (0, 1)]   # 7 values
angles = []
for a, b in half:
    N = a * a + b * b
    angles.append((Fr(a * a - b * b, N), Fr(2 * a * b, N)))
assert len(set(angles)) == 7


def run(flip=False):
    bad = cnt = 0
    for n in range(3):
        for n2 in range(3):
            for m in range(3):
                m2 = (m + 1) % 3
                e, e2 = (n - m) % 3, (n2 - m2) % 3
                for kap in K4:
                    for kap2 in K4:
                        ks = qmul(kap, kap2)
                        e1, e0 = eps(ks, m2), eps(ks, m)
                        if flip:
                            e0 = -e0
                        for (a, b), (c, s) in zip(half, angles):
                            y = qmul(qmul(gn(n, a, b), hpow(e)), kap)
                            Ny = nrm(y)
                            for (a2, b2), (c2, s2) in zip(half, angles):
                                z = qmul(qmul(gn(n2, a2, b2), hpow(e2)), kap2)
                                q = qmul(y, conj(z))
                                L = [Fr(t, (Ny * nrm(z)) ** 3) for t in Phi(q)]
                                W = [Fr(0)] * 3
                                W[(n - 1) % 3] += e1 * c
                                W[(n + 1) % 3] += e1 * s
                                W[(n2 + 1) % 3] += e0 * c2
                                W[(n2 - 1) % 3] -= e0 * s2
                                R = [-Fr(1, 8) * c * s * c2 * s2 * t for t in W]
                                cnt += 1
                                if L != R:
                                    bad += 1
    return cnt, bad


c, b = run()
print(f"formula (3.1): {c} exact evaluations, mismatches {b}")
ok &= b == 0
c, b = run(True)
print(f"control with one sign changed: mismatches {b}")
ok &= b > 0

# Lemma 3: n != n' and non degenerate angles => W != 0.  r+ has no e_n
# component, r'- has no e_{n'} component; if W=0, r+ = -+ r'- is supported on
# the third axis, so cos or sin vanishes.  Checked on a grid of
# non degenerate rational angles, and the converse n=n' where W can vanish.
nd = []
for a in range(1, 8):
    for b2 in range(-8, 9):
        if b2 and gcd(a, abs(b2)) == 1 and a != abs(b2):
            N = a * a + b2 * b2
            nd.append((Fr(a * a - b2 * b2, N), Fr(2 * a * b2, N)))
nd = sorted(set(nd))
z_ne = z_eq = 0
for n in range(3):
    for n2 in range(3):
        for (c, s) in nd:
            for (c2, s2) in nd:
                for e1 in (1, -1):
                    for e0 in (1, -1):
                        W = [Fr(0)] * 3
                        W[(n - 1) % 3] += e1 * c
                        W[(n + 1) % 3] += e1 * s
                        W[(n2 + 1) % 3] += e0 * c2
                        W[(n2 - 1) % 3] -= e0 * s2
                        if not any(W):
                            if n == n2:
                                z_eq += 1
                            else:
                                z_ne += 1
print(f"Lemma 3 grid ({len(nd)} angles): W=0 with n!=n': {z_ne}; with n=n':"
      f" {z_eq}")
ok &= z_ne == 0 and z_eq > 0
print("RESULT:", "as stated" if ok else "FAILED")
