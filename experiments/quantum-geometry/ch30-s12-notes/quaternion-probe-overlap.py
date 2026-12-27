#!/usr/bin/env python3
"""How well one integer quaternion probe separates gates 1 and 63
(section 30.12 of Geometric Intuition for Quantum Computing).

The gates are the bilateral Hurwitz products of ../replay/robin-hurwitz-products.py,
rebuilt here in the same order (each stored as 4 U_d).  For a probe x/|x| with 0 != x in Z^4 the two outputs
have overlap x^T S x / (2 x^T x), S = (U_1^T U_63 + U_63^T U_1).

Checks:
  * S has rows (1,1,0,-1), (1,-1,1,0), (0,1,1,1), (-1,0,1,-1), and the overlap
    formula agrees with the gates on sample vectors;
  * Q(x) = x^T S x is nonzero modulo 8 for all 3840 residue vectors with an
    odd coordinate, so |Q(x)| >= 1 for every nonzero integer x;
  * x = (3,0,4,-4) has |x|^2 = 41 and |Q(x)| = 1, so mu(41) = 1/82 exactly;
  * the reflections R_w = I - 2 w w^T S for w = e, w_2, w_4 are integral
    involutions preserving Q, with B(e, w_s) = s, and M_s = R_{w_s} R_e has
    eigenvalues lambda_s^{+-1} = (s +- sqrt(s^2-1))^{+-2} and 1, 1;
  * the projection coefficient B(u_4^+, u_2^-) is negative (nonzero);
  * the vectors M_2^n M_4^m e (n, m <= 40) all have Q = 1;
  * the Helstrom error (1 - sqrt(1 - mu^2))/2 is 1/(16 T^2) to six digits at mu = 1/(2T).

Run from the repository root with python-flint 0.9.0:
    python3 experiments/quantum-geometry/ch30-s12-notes/quaternion-probe-overlap.py
"""
import sys
from itertools import product
from math import sqrt

from flint import fmpz_mat

CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


def left_matrix(q):
    w, i, j, k = q
    return fmpz_mat([[w, -i, -j, -k], [i, w, -k, j], [j, k, w, -i], [k, -j, i, w]])


def scaled_gates():
    """The 64 gates 4 U_d, d = 8 l + r, as in ../replay/robin-hurwitz-products.py:
    x -> p_l x conj(p_r) with p = (1, +-1, +-1, +-1)."""
    factors = [left_matrix((1, *signs)) for signs in product((1, -1), repeat=3)]
    conjugation = fmpz_mat([[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    return [left * conjugation * right * conjugation for left in factors for right in factors]


def main():
    gates = scaled_gates()
    g1, g63 = gates[1], gates[63]
    identity = fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])
    check("gates 1 and 63 are 4 U_d with U_d^3 = I", g1 ** 3 == 64 * identity and g63 ** 3 == 64 * identity)
    check("4 U_d is 4 times an orthogonal matrix", g1.transpose() * g1 == 16 * identity)
    rel = g1.transpose() * g63
    s = (rel + rel.transpose()) / 16
    S = fmpz_mat([[1, 1, 0, -1], [1, -1, 1, 0], [0, 1, 1, 1], [-1, 0, 1, -1]])
    check("S has the stated rows", s == S)

    def Q(x):
        v = fmpz_mat(4, 1, list(x))
        return int((v.transpose() * S * v)[0, 0])

    def B(x, y):
        return int((fmpz_mat(1, 4, list(x)) * S * fmpz_mat(4, 1, list(y)))[0, 0])

    ok = True
    for x in ((1, 2, 3, 4), (3, 0, 4, -4), (-2, 5, 1, 7)):
        v = fmpz_mat(4, 1, list(x))
        inner = int(((g1 * v).transpose() * (g63 * v))[0, 0])  # 16 <U_1 x, U_63 x>
        ok = ok and 16 * Q(x) == 2 * inner
    check("overlap <U_1 x, U_63 x> equals Q(x)/2 on samples", ok)

    residues = [x for x in product(range(8), repeat=4) if any(c % 2 for c in x)]
    check("3840 residue vectors mod 8 with an odd coordinate", len(residues) == 3840)
    check("Q(x) is nonzero mod 8 on all of them", all(Q(x) % 8 for x in residues))

    x41 = (3, 0, 4, -4)
    check("x = (3,0,4,-4): |x|^2 = 41 and |Q(x)| = 1", sum(c * c for c in x41) == 41 and abs(Q(x41)) == 1)

    e = (1, 0, 0, 0)
    ws = {2: (1, 0, 1, -1), 4: (1, 1, 1, -2)}

    def refl(w):
        col = fmpz_mat(4, 1, list(w))
        return identity - 2 * col * col.transpose() * S

    ok = True
    for w in (e, *ws.values()):
        r = refl(w)
        ok = ok and Q(w) == 1 and r * r == identity and r.transpose() * S * r == S
    check("Q(e) = Q(w_2) = Q(w_4) = 1; reflections are integral involutions preserving Q", ok)
    check("B(e, w_2) = 2 and B(e, w_4) = 4", B(e, ws[2]) == 2 and B(e, ws[4]) == 4)
    M = {sh: refl(w) * refl(e) for sh, w in ws.items()}
    check("M_2 e = (3,0,4,-4) up to sign", tuple(int(c) for c in (M[2] * fmpz_mat(4, 1, list(e))).entries())
          in (x41, tuple(-c for c in x41)))

    def mat_vec(m, v):
        return [sum(float(m[i, j]) * v[j] for j in range(4)) for i in range(4)]

    vecs = {}
    for sh, w in ws.items():
        k = sh + sqrt(sh * sh - 1)
        up = [a - b / k for a, b in zip(w, e)]
        um = [a - k * b for a, b in zip(w, e)]
        lam = k * k
        mu_p, mu_m = mat_vec(M[sh], up), mat_vec(M[sh], um)
        ok = all(abs(a - lam * b) < 1e-9 * lam for a, b in zip(mu_p, up)) and \
            all(abs(a - b / lam) < 1e-9 for a, b in zip(mu_m, um))
        tr = sum(int(M[sh][i, i]) for i in range(4))
        check(f"M_{sh}: u^+ and u^- have eigenvalues {lam:.6f} and its inverse; trace = lambda + 1/lambda + 2",
              ok and abs(tr - (lam + 1 / lam + 2)) < 1e-9)
        vecs[sh] = (up, um, k)

    def Bf(x, y):
        return sum(x[i] * float(S[i, j]) * y[j] for i in range(4) for j in range(4))

    up4, um4, k4 = vecs[4]
    up2, um2, k2 = vecs[2]
    val = Bf(up4, um2)
    check("B(u_4^+, u_2^-) = 2 - 4 k_2 + (k_2 - 2)/k_4 < 0",
          val < 0 and abs(val - (2 - 4 * k2 + (k2 - 2) / k4)) < 1e-9)
    check("B(u_2^+, u_2^-) = -6", abs(Bf(up2, um2) + 6) < 1e-9)

    # Orbit vectors with Q = 1 and their squared norms.
    ok = True
    v4 = fmpz_mat(4, 1, list(e))
    for m in range(41):
        v = v4
        for n in range(41):
            ok = ok and int((v.transpose() * S * v)[0, 0]) == 1
            v = M[2] * v
        v4 = M[4] * v4
    check("all 1681 vectors M_2^n M_4^m e have Q = 1", ok)
    T = 10 ** 9
    mu = 1 / (2 * T)
    helstrom = mu * mu / (2 * (1 + sqrt(1 - mu * mu)))  # = (1 - sqrt(1 - mu^2))/2
    check("Helstrom error ~ 1/(16 T^2) at mu = 1/(2T)", abs(helstrom * 16 * T * T - 1) < 1e-6)

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        sys.exit(1)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
