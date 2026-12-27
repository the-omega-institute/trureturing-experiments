"""Replay for time-line-singular-value.md: the time line fixed by the two rotations of Section 29.5.

For a step eps the direct rotation X carries A = (sin eps, cos eps, 0) to C = (0, cos eps, sin eps)
about the axis A x C.  The two-step rotation Y first turns A to B = e2 in the e1-e2 wall and then
B to C in the e2-e3 wall.  Both act on quaternions by conjugation, that is on R^4 = R + R^3 as
1 + X and 1 + Y.  Stack the two matrices minus the identity.  The real axis (the time line) is
the kernel, and Gamma is the least nonzero singular value.

The program builds the matrices from rotation formulas, finds the eigenvalues of the 4 x 4 Gram
matrix of the stack from its characteristic polynomial, and compares them with the closed form
of the note.  It then evaluates Gamma at eps(t) = 2 arctan(1/(2t)) and checks that t^2 Gamma
tends to 1/(2 sqrt 2).  Floating point with stated tolerances; standard library only.

Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-s07-and-ch31-s09-notes/time-line-singular-value.py
"""

import math
import sys

CHECKS = 0
FAILURES = 0


def check(label, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    print(("ok   " if ok else "FAIL ") + label)
    FAILURES += not ok


def mat(rows):
    return [list(r) for r in rows]


def mul(P, Q):
    return [[sum(P[i][k] * Q[k][j] for k in range(len(Q))) for j in range(len(Q[0]))]
            for i in range(len(P))]


def apply(P, v):
    return [sum(P[i][k] * v[k] for k in range(len(v))) for i in range(len(P))]


def rodrigues(axis, angle):
    n = math.sqrt(sum(x * x for x in axis))
    x, y, z = (a / n for a in axis)
    c, s, k = math.cos(angle), math.sin(angle), 1 - math.cos(angle)
    return mat([[c + x * x * k, x * y * k - z * s, x * z * k + y * s],
                [y * x * k + z * s, c + y * y * k, y * z * k - x * s],
                [z * x * k - y * s, z * y * k + x * s, c + z * z * k]])


def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def close(u, v, tol=1e-12):
    return all(abs(a - b) <= tol for a, b in zip(u, v))


def rotations(eps):
    A = [math.sin(eps), math.cos(eps), 0.0]
    B = [0.0, 1.0, 0.0]
    C = [0.0, math.cos(eps), math.sin(eps)]
    hyp = math.acos(math.cos(eps) ** 2)               # arc AC, cos c = cos^2 eps
    X = rodrigues(cross(A, C), hyp)
    R1 = rodrigues(cross(A, B), eps)                 # e1-e2 wall, A -> B
    R2 = rodrigues(cross(B, C), eps)                 # e2-e3 wall, B -> C
    return A, B, C, X, R1, R2, mul(R2, R1)


def gram_of_stack(X, Y):
    """4 x 4 Gram matrix of [ (1+X) - I ; (1+Y) - I ]."""
    G = [[0.0] * 4 for _ in range(4)]
    for R in (X, Y):
        M = [[0.0] * 4] + [[0.0] + [R[i][j] - (i == j) for j in range(3)] for i in range(3)]
        for i in range(4):
            for j in range(4):
                G[i][j] += sum(M[k][i] * M[k][j] for k in range(4))
    return G


def spatial_invariants(G):
    S = [row[1:] for row in G[1:]]
    tr = S[0][0] + S[1][1] + S[2][2]
    pair = (S[0][0] * S[1][1] - S[0][1] * S[1][0] + S[0][0] * S[2][2] - S[0][2] * S[2][0]
            + S[1][1] * S[2][2] - S[1][2] * S[2][1])
    det = (S[0][0] * (S[1][1] * S[2][2] - S[1][2] * S[2][1])
           - S[0][1] * (S[1][0] * S[2][2] - S[1][2] * S[2][0])
           + S[0][2] * (S[1][0] * S[2][1] - S[1][1] * S[2][0]))
    return tr, pair, det


def closed_form(eps):
    p, b, c, s = math.cos(eps / 2), math.sin(eps / 2), math.cos(eps), math.sin(eps)
    alpha, beta = 8 * p * p * b * b, 4 * b * b * (1 + p * p)
    one_minus_r2 = 2 * b * b / ((1 + c * c) * (1 + p * p))
    root = math.sqrt((alpha - beta) ** 2 + 4 * alpha * beta * (1 - one_minus_r2))
    low = 2 * alpha * beta * one_minus_r2 / (alpha + beta + root)
    high = (alpha + beta + root) / 2
    return alpha, beta, one_minus_r2, low, high


for eps in (0.05, 0.3, math.pi / 12, 0.7, math.pi / 4, 1.2, math.pi / 2):
    A, B, C, X, R1, R2, Y = rotations(eps)
    check(f"eps = {eps:.4f}: X sends A to C, the walls send A to B to C",
          close(apply(X, A), C) and close(apply(R1, A), B) and close(apply(R2, B), C)
          and close(apply(Y, A), C))
    p, b = math.cos(eps / 2), math.sin(eps / 2)
    trace_y = sum(Y[i][i] for i in range(3))
    check(f"eps = {eps:.4f}: angle of Y has cos(theta/2) = cos^2(eps/2)",
          abs((trace_y - 1) / 2 - (2 * p ** 4 - 1)) < 1e-12)
    G = gram_of_stack(X, Y)
    check(f"eps = {eps:.4f}: the time line e0 is in the kernel of the stack",
          all(abs(G[0][j]) < 1e-15 and abs(G[j][0]) < 1e-15 for j in range(4)))
    alpha, beta, omr2, low, high = closed_form(eps)
    tr, pair, det = spatial_invariants(G)
    roots = (low, high, alpha + beta)
    check(f"eps = {eps:.4f}: spatial eigenvalues are Gamma^2, the other root and alpha + beta",
          abs(sum(roots) - tr) < 1e-12 and
          abs(roots[0] * roots[1] + roots[0] * roots[2] + roots[1] * roots[2] - pair) < 1e-12 and
          abs(roots[0] * roots[1] * roots[2] - det) < 1e-12 and low > 0)
    n_axis = cross(A, C)
    m_axis = [p, -b, p]
    unit = lambda v: [x / math.sqrt(sum(y * y for y in v)) for x in v]
    r = sum(x * y for x, y in zip(unit(n_axis), unit(m_axis)))
    check(f"eps = {eps:.4f}: the axis of Y is (p, -b, p) and 1 - r^2 = 2b^2/((1+c^2)(1+p^2))",
          close(apply(Y, m_axis), m_axis) and abs(1 - r * r - omr2) < 1e-12)

target = 1 / (2 * math.sqrt(2))
previous = None
for t in (10, 100, 1000, 10000):
    eps = 2 * math.atan(1 / (2 * t))
    gamma = math.sqrt(closed_form(eps)[3])
    gap = abs(t * t * gamma - target)
    check(f"t = {t}: t^2 Gamma = {t * t * gamma:.10f}, distance to 1/(2 sqrt 2) below 1/t^2",
          gap < 1 / t ** 2 and (previous is None or gap < previous))
    previous = gap
eps = 1e-3
check("small eps: Gamma / eps^2 = 1/(2 sqrt 2) to six digits",
      abs(math.sqrt(closed_form(eps)[3]) / eps ** 2 - target) < 1e-6)

print(f"{'FAIL' if FAILURES else 'PASS'} {CHECKS} checks" + (f", {FAILURES} failures" if FAILURES else ""))
sys.exit(1 if FAILURES else 0)
