"""A finite instrument with the same output as the octant direction measurement.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/klein64-path-sampling-notes/octant-instrument.py

Checks the area moments of the positive octant, the four-node rule of the
note, the moment matrix, the affine dimension of the moment points and the
Bell-test loss formula.
"""

import sys
from fractions import Fraction

from flint import acb, arb, ctx, fmpq, fmpq_mat

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def small(x, eps=arb(10) ** -40):
    return abs(x) < eps


def octant_mean(f):
    """(2/pi) times the integral over the octant in spherical coordinates."""
    def inner(phi, _):
        return acb.integral(lambda t, _: f(t.sin() * phi.cos(), t.sin() * phi.sin(), t.cos()) * t.sin(),
                            0, acb.pi() / 2)
    return (2 / arb.pi()) * acb.integral(inner, 0, acb.pi() / 2).real


def main():
    ctx.prec = 200
    pi = arb.pi()
    one = octant_mean(lambda x, y, z: acb(1))
    m1 = octant_mean(lambda x, y, z: x)
    m2 = octant_mean(lambda x, y, z: x * x)
    m12 = octant_mean(lambda x, y, z: x * y)
    check("normalized area: total 1, E[v_i] = 1/2, E[v_i^2] = 1/3, E[v_i v_j] = 2/(3 pi)",
          small(one - 1, arb(10) ** -30) and small(m1 - arb(1) / 2, arb(10) ** -30)
          and small(m2 - arb(1) / 3, arb(10) ** -30) and small(m12 - 2 / (3 * pi), arb(10) ** -30))

    m = arb(3) / 2
    mu2 = 1 + 4 / pi
    s_plus = arb(3).sqrt()
    s_minus = m - (mu2 - m * m) / (s_plus - m)
    # 3 < pi < 16/5 gives 5/4 < 4/pi < 4/3, so 0 < mu2 - m^2 < 1/12; sqrt3 > 5/3
    # gives s_+ - m > 1/6. Hence 0 < m - s_- < 1/2, that is 1 < s_- < 3/2.
    gap_hi = 1 + Fraction(4, 3) - Fraction(9, 4)
    den_lo = Fraction(5, 3) - Fraction(3, 2)
    check("rational bounds give 0 < m - s_- < (1/12)/(1/6) = 1/2, so 1 < s_- < 3/2",
          Fraction(4) / Fraction(16, 5) == Fraction(5, 4) and Fraction(5, 3) ** 2 < 3
          and 3 < arb.pi() < arb(16) / 5 and gap_hi == Fraction(1, 12) and den_lo == Fraction(1, 6)
          and Fraction(3, 2) - gap_hi / den_lo == 1 and 1 < s_minus < m)
    a = (s_minus + (2 * (3 - s_minus ** 2)).sqrt()) / 3
    b = (s_minus - a) / 2
    w0 = (m - s_minus) / (s_plus - s_minus)
    w = (1 - w0) / 3
    check("(a, b, b) is a strictly positive unit vector with coordinate sum s_-",
          a > 0 and b > 0 and small(a * a + 2 * b * b - 1) and small(a + 2 * b - s_minus))
    check("calibration a ~ 0.94745343, b ~ 0.22619903, w_0 ~ 0.30147117",
          small(a - arb("0.94745343"), arb("5e-9")) and small(b - arb("0.22619903"), arb("5e-9"))
          and small(w0 - arb("0.30147117"), arb("5e-9")) and 0 < w0 < 1)
    r3 = 1 / arb(3).sqrt()
    nodes = [(w0, (r3, r3, r3)), (w, (a, b, b)), (w, (b, a, b)), (w, (b, b, a))]
    first = [sum(wt * v[i] for wt, v in nodes) for i in range(3)]
    second = [[sum(wt * v[i] * v[j] for wt, v in nodes) for j in range(3)] for i in range(3)]
    check("four-node rule: total weight 1 and E[v_i] = 1/2",
          small(sum(wt for wt, _ in nodes) - 1) and all(small(x - arb(1) / 2) for x in first))
    check("four-node rule: E[v_i^2] = 1/3 and E[v_i v_j] = 2/(3 pi)",
          all(small(second[i][i] - arb(1) / 3) for i in range(3))
          and all(small(second[i][j] - 2 / (3 * pi)) for i in range(3) for j in range(3) if i != j))
    c = 2 / (3 * pi)
    M = [[arb(1), m / 3, m / 3, m / 3], [m / 3, arb(1) / 3, c, c],
         [m / 3, c, arb(1) / 3, c], [m / 3, c, c, arb(1) / 3]]

    def det(A):
        if len(A) == 1:
            return A[0][0]
        return sum((-1) ** j * A[0][j] * det([row[:j] + row[j + 1:] for row in A[1:]])
                   for j in range(len(A)))
    check("moment matrix E[u u^T] is positive definite (leading minors > 0)",
          all(det([row[:k] for row in M[:k]]) > 0 for k in range(1, 5)))

    # Rational points of the open octant on the unit sphere by inverse stereographic map.
    points = []
    for s in range(1, 6):
        for t in range(1, 6):
            x, y = Fraction(s, 7), Fraction(t, 9)
            r = x * x + y * y
            v = (2 * x / (1 + r), 2 * y / (1 + r), (1 - r) / (1 + r))
            if all(u > 0 for u in v):
                points.append(v)
    rows = [[1, *v, v[0] ** 2, v[1] ** 2, v[2] ** 2, v[0] * v[1], v[1] * v[2], v[0] * v[2]]
            for v in points]
    check(f"moment points of {len(points)} rational octant directions span an 8-dim affine space",
          len(points) >= 9 and fmpq_mat([[fmpq(x.numerator, x.denominator) for x in map(Fraction, r)] for r in rows]).rank() == 9
          and all(sum(r[4:7]) == 1 for r in rows))

    # Bell identity <Phi| X (x) Y |Phi> = tr(X Y^T)/2 and the loss formula.
    import itertools
    X = [[Fraction(2), Fraction(1, 3)], [Fraction(-1), Fraction(5)]]
    Y = [[Fraction(1, 2), Fraction(7)], [Fraction(3), Fraction(-2)]]
    phi = {(0, 0): 1, (1, 1): 1}
    lhs = Fraction(0)
    for (i, j), (k, l) in itertools.product(phi, phi):
        lhs += X[i][k] * Y[j][l] / 2
    rhs = sum(X[i][k] * Y[i][k] for i in range(2) for k in range(2)) / 2
    check("Bell identity <Phi|X (x) Y|Phi> = tr(X Y^T)/2", lhs == rhs)
    v = (arb(3) / 5, arb(0), arb(4) / 5)
    z = (arb(0), arb(5) / 13, arb(12) / 13)
    cos = sum(p * q for p, q in zip(v, z))
    tr = (1 + cos) / 2
    theta = cos.acos()
    check("loss (1/2)(tr P_v^2 - tr P_v P_z) equals (1/2) sin^2(angle/2)",
          small(arb(1) / 2 - tr / 2 - (theta / 2).sin() ** 2 / 2))


main()
print(f"PASS {CHECKS} checks")
