#!/usr/bin/env python3
"""Largest single-frame probability of a gate in the tetrahedral readout of
section 30.12 of Geometric Intuition for Quantum Computing.

Each frame is eight levels read as three qubits.  The frame is dephased once,
D_eta(rho) = (1-eta) rho + eta diag(rho), and each qubit is then measured with
the tetrahedral POVM F_u = (I + u.sigma)/4, u in {(+++),(+--),(-+-),(--+)}/sqrt3.
Readings s1, s2, s3 give the gate g = 16 s1 + 4 s2 + s3 with effect
E_g = F_u1 (x) F_u2 (x) F_u3 and dephased effect M_g = D_eta(E_g).

The program checks, in floating point with tolerance 1e-9:
  * the 64 effects E_g sum to the identity and Tr(E_g)/8 = 1/64;
  * all 64 matrices M_g have the same largest eigenvalue kappa_eta, and
    1/kappa_eta = 8, 12.01127..., 16.30781... for eta = 0, 1/2, 1;
  * kappa_eta is the root of the secular equation of the note, computed
    independently with 60-digit decimal bisection;
  * all 64 matrices Re M_g have the same largest eigenvalue r_eta, and
    1/r_eta = 16/(1+(2/3)^(3/2)) = 10.36047..., 13.97705..., 16.30781....

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s12-notes/tetrahedral-gate-weights.py
"""
import sys
from decimal import Decimal, getcontext
from itertools import product
from math import comb, sqrt

CHECKS = 0
FAILURES = 0
TOL = 1e-9


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


def kron(a, b):
    n, m = len(a), len(b)
    return [[a[i // m][j // m] * b[i % m][j % m] for j in range(n * m)]
            for i in range(n * m)]


def jacobi_eigenvalues(a):
    """Eigenvalues of a real symmetric matrix by cyclic Jacobi rotations."""
    n = len(a)
    a = [row[:] for row in a]
    for _ in range(100):
        off = sum(a[i][j] ** 2 for i in range(n) for j in range(n) if i != j)
        if off < 1e-30:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-300:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + sqrt(theta * theta + 1))
                c = 1 / sqrt(t * t + 1)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
    return sorted(a[i][i] for i in range(n))


def lambda_max_hermitian(m):
    # [[Re, -Im], [Im, Re]] has every eigenvalue of m twice.
    n = len(m)
    big = [[0.0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            big[i][j] = big[i + n][j + n] = m[i][j].real
            big[i + n][j] = m[i][j].imag
            big[i][j + n] = -m[i][j].imag
    return jacobi_eigenvalues(big)[-1]


def dephase(e, eta):
    n = len(e)
    return [[e[i][j] * (1 if i == j else 1 - eta) for j in range(n)] for i in range(n)]


def secular_root(eta):
    """Largest root of (1-eta) sum_l C(3,l) q_l/(lam - eta q_l) = 1, times 1."""
    getcontext().prec = 60
    eta = Decimal(eta)
    a = (1 + 1 / Decimal(3).sqrt()) / 2
    b = 1 - a
    q = [a ** (3 - l) * b ** l for l in range(4)]
    if eta == 1:
        return q[0]
    lo, hi = eta * q[0], Decimal(2)

    def f(lam):
        return (1 - eta) * sum(comb(3, l) * q[l] / (lam - eta * q[l]) for l in range(4)) - 1

    lo += Decimal(10) ** -50
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo


def main():
    r3 = 1 / sqrt(3)
    paulis = (
        [[0, 1], [1, 0]],
        [[0, -1j], [1j, 0]],
        [[1, 0], [0, -1]],
    )
    directions = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    effects = []
    for u in directions:
        f = [[(1 if i == j else 0) / 4 + sum(u[k] * r3 * paulis[k][i][j] for k in range(3)) / 4
              for j in range(2)] for i in range(2)]
        effects.append(f)
    gates = []
    for s1, s2, s3 in product(range(4), repeat=3):
        gates.append(kron(kron(effects[s1], effects[s2]), effects[s3]))
    assert len(gates) == 64

    total = [[sum(g[i][j] for g in gates) for j in range(8)] for i in range(8)]
    check("the 64 effects sum to I_8",
          all(abs(total[i][j] - (i == j)) < TOL for i in range(8) for j in range(8)))
    check("Tr(I_8/8 E_g) = 1/64 for every gate",
          all(abs(sum(g[i][i] for i in range(8)) / 8 - 1 / 64) < TOL for g in gates))
    # Dephasing preserves the trace, so the mixed-state weight is the same after D_eta.

    a = (1 + r3) / 2
    expected_complex = {0: 8.0, 0.5: None, 1: 8 / a ** 3}
    for eta, closed in expected_complex.items():
        values = [lambda_max_hermitian(dephase(g, eta)) for g in gates]
        kappa = values[0]
        check(f"eta={eta}: all 64 gates share lambda_max(M_g)",
              max(values) - min(values) < TOL)
        root = float(secular_root(eta)) / 8
        check(f"eta={eta}: lambda_max(M_g) equals the secular root / 8", abs(kappa - root) < TOL)
        if closed is not None:
            check(f"eta={eta}: 1/kappa equals the closed form {closed:.10f}",
                  abs(1 / kappa - closed) < 1e-7)
        print(f"     1/kappa_{eta} = {1 / kappa:.8f}")
        book = {0: "8.00000", 0.5: "12.01127", 1: "16.30781"}[eta]
        check(f"eta={eta}: 1/kappa rounds to the book value {book}", f"{1 / kappa:.5f}" == book)

    expected_real = {0: 16 / (1 + (2 / 3) ** 1.5), 0.5: None, 1: 8 / a ** 3}
    for eta, closed in expected_real.items():
        values = [jacobi_eigenvalues([[x.real for x in row] for row in dephase(g, eta)])[-1]
                  for g in gates]
        r = values[0]
        check(f"eta={eta}: all 64 gates share lambda_max(Re M_g)", max(values) - min(values) < TOL)
        if closed is not None:
            check(f"eta={eta}: 1/r equals the closed form {closed:.10f}", abs(1 / r - closed) < 1e-7)
        print(f"     1/r_{eta} = {1 / r:.8f}")
        book = {0: "10.36047", 0.5: "13.97705", 1: "16.30781"}[eta]
        check(f"eta={eta}: 1/r rounds to the book value {book}", f"{1 / r:.5f}" == book)

    # The single-qubit quantity |psi_u^T psi_u|^2 = 2/3 used in the note.
    for u in directions:
        z = complex(u[0] * r3, u[1] * r3)
        # Spinor of Bloch vector u: (sqrt((1+uz)/2), (ux + i uy)/sqrt(2(1+uz))).
        uz = u[2] * r3
        psi = (sqrt((1 + uz) / 2), z / sqrt(2 * (1 + uz)))
        check(f"u={u}: |psi^T psi|^2 = 2/3", abs(abs(psi[0] ** 2 + psi[1] ** 2) ** 2 - 2 / 3) < TOL)

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        sys.exit(1)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
