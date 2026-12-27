"""Finite replay for fixed-circle-rational-points.md.

One beat maps an 8 x 8 density matrix rho to R^2/tr(R^2), where R = c rho + (1-c) diag(rho).
The frames here are rho = U (x) L + V (x) S with real symmetric 2 x 2 matrices U, V,
L = J/4 and S = 1 - L of size 4.  A closed frame is a fixed point of the beat.

Exact rational arithmetic, standard library only.

Run:
    python3 experiments/quantum-geometry/klein64-path-sampling-notes/fixed-circle-rational-points.py
"""

import sys
from fractions import Fraction as F
from math import isqrt


CHECKS = 0


def check(label, condition):
    """Count one check, print it and stop with a non-zero exit status if it fails."""
    global CHECKS
    CHECKS += 1
    if not condition:
        print("FAIL " + label)
        sys.exit(1)
    print("ok   " + label)


def beat(rho, c):
    n = len(rho)
    R = [[rho[i][j] * (1 if i == j else c) for j in range(n)] for i in range(n)]
    square = [[sum(R[i][k] * R[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    total = sum(square[i][i] for i in range(n))
    return [[v / total for v in row] for row in square]


def frame(U, V):
    return [[U[a // 4][b // 4] * F(1, 4) + V[a // 4][b // 4] * ((a % 4 == b % 4) - F(1, 4))
             for b in range(8)] for a in range(8)]


def circle_frame(U, V, W):
    """rho = 1/8 + (1/4) [ (U Z + V X)/2 (x) L + ((-U Z + W X)/3)/2 (x) S ], with Z = diag(1,-1)."""
    A = [[F(1, 8) + U / 8, V / 8], [V / 8, F(1, 8) - U / 8]]
    B = [[F(1, 8) - U / 24, W / 24], [W / 24, F(1, 8) + U / 24]]
    return frame(A, B)


def is_square(x):
    x = F(x)
    return x >= 0 and isqrt(x.numerator) ** 2 == x.numerator and isqrt(x.denominator) ** 2 == x.denominator


def root(x):
    x = F(x)
    return F(isqrt(x.numerator), isqrt(x.denominator))


# Part 1: the count 23 + 2 circles ------------------------------------------------


def larger_roots(c, k, m=8):
    """Number of t > 1 with (1-c)k t^2 - c m t + (1-c)(m-k) = 0 (the constant diagonal is k/m)."""
    a, b, d = (1 - c) * k, -c * m, (1 - c) * (m - k)
    disc = b * b - 4 * a * d
    if disc < 0:
        return 0
    # Both roots are positive.  f(1) < 0 separates them; otherwise compare the vertex with 1.
    at_one = a + b + d
    if at_one < 0:
        return 1
    if at_one == 0:
        return 1 if d > a else 0                  # the roots are 1 and d/a
    return (2 if disc > 0 else 1) if -b > 2 * a else 0


def count(c):
    n = {k: larger_roots(c, k) for k in range(1, 8)}
    q = 2 + n[2] + n[6]
    return q * (q - 1) + 1 + 2 * (n[1] + n[3] + n[5] + n[7]) + n[2] + n[6], 2 * n[4]


check("c = 51/100, 11/20, 5/9, 2/3, 3/4, 99/100: 23 isolated closed frames and 2 circles",
      all(count(c) == (23, 2) for c in (F(51, 100), F(11, 20), F(5, 9), F(2, 3), F(3, 4), F(99, 100))))
check("c = 1/2: 12 closed frames and no circle", count(F(1, 2)) == (12, 0))

# Part 2: the frames on the circles -----------------------------------------------


def D(c):
    return (2 * c - 1) / c ** 2


def on_circles(c, U, V, W):
    return U * U + V * V == D(c) and U * U + W * W == 9 * D(c)


def closed(c, U, V, W):
    rho = circle_frame(U, V, W)
    return all(rho[i][i] == F(1, 8) for i in range(8)) and beat(rho, c) == rho


c = F(5, 9)
check("c = 5/9: D = 9/25 is a square", D(c) == F(9, 25))
points = [(F(0), s * F(3, 5), t * F(9, 5)) for s in (1, -1) for t in (1, -1)]
check("c = 5/9: the 4 points (0, +-3/5, +-9/5) are closed frames", all(on_circles(c, *p) and closed(c, *p) for p in points))

c = F(11, 20)
scale = F(2, 11)                                  # D = 40/121 = 10 (2/11)^2
check("c = 11/20: D = 40/121 is not a square", D(c) == F(40, 121) and not is_square(D(c)))
base = (3 * scale, scale, 9 * scale)              # 3^2 + 1^2 = 10 and 3^2 + 9^2 = 90
check("c = 11/20: (U, V, W) = (2/11)(3, 1, 9) is a closed frame", on_circles(c, *base) and closed(c, *base))
off = (F(1, 5), F(1, 5), F(1, 5))
check("a point off the circles is not closed", not on_circles(c, *off) and beat(circle_frame(*off), c) != circle_frame(*off))


def plus(P, Q, d):
    """Addition on y^2 = x (x-d)(x-9d); None is the point at infinity."""
    if P is None or Q is None:
        return Q if P is None else P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2:
        if y1 + y2 == 0:
            return None
        m = (3 * x1 ** 2 - 20 * d * x1 + 9 * d ** 2) / (2 * y1)
    else:
        m = (y2 - y1) / (x2 - x1)
    x3 = m * m + 10 * d - x1 - x2
    return x3, m * (x1 - x3) - y1


d = D(c)
P = (base[0] ** 2, base[0] * base[1] * base[2])
check("(U^2, UVW) lies on y^2 = x(x-D)(x-9D)", P[1] ** 2 == P[0] * (P[0] - d) * (P[0] - 9 * d))
double, Q, abscissae, good = plus(P, P, d), P, [], True
for _ in range(12):
    x = Q[0]
    good &= 0 < x < d and is_square(x) and is_square(d - x) and is_square(9 * d - x)
    U, V, W = root(x), root(d - x), root(9 * d - x)
    good &= on_circles(c, U, V, W)
    abscissae.append(x)
    Q = plus(Q, double, d)
check("the odd multiples 1, 3, ..., 23 of this point give 12 different rational values of U", good and len(set(abscissae)) == 12)
Q = plus(P, double, d)
second = (root(Q[0]), root(d - Q[0]), root(9 * d - Q[0]))
check("the triple of the point gives another closed frame, for both signs of W",
      closed(c, *second) and closed(c, second[0], second[1], -second[2]))

c = F(2, 3)
check("c = 2/3: D = 3/4", D(c) == F(3, 4))
check("c = 2/3: x^2 + y^2 = 3 z^2 forces x, y, z to be divisible by 3",
      all((x * x + y * y - 3 * z * z) % 9 or (x % 3 == y % 3 == z % 3 == 0)
          for x in range(9) for y in range(9) for z in range(9)))

# Part 3: the elliptic curve --------------------------------------------------------

check("3z^4 - 40z^3 + 54z^2 - 81 has no root modulo 5", all((3 * z ** 4 - 40 * z ** 3 + 54 * z ** 2 - 81) % 5 for z in range(5)))
# x(2P) = x(P) for a point of order 3: compare the polynomial identity at 9 abscissae.
check("this polynomial vanishes exactly where doubling on y^2 = x(x-1)(x-9) keeps the abscissa",
      all((3 * x ** 4 - 40 * x ** 3 + 54 * x ** 2 - 81) ==
          4 * x * (x - 1) * (x - 9) * x - ((3 * x * x - 20 * x + 9) ** 2 - 4 * x * (x - 1) * (x - 9) * (2 * x - 10))
          for x in map(F, range(2, 12))))
check("9/8 and 8/9 are not squares, so 9D and 8D are never both squares", not is_square(F(9, 8)) and not is_square(F(8, 9)))
check("descent for D = 1: 3u^4 - 10u^2v^2 + 3v^4 is 2 modulo 3 when 3 divides neither u nor v",
      all((3 * u ** 4 - 10 * u * u * v * v + 3 * v ** 4) % 3 == 2 for u in (1, 2) for v in (1, 2)))
check("and it is 3 modulo 9 when 3 divides exactly one of them",
      all((3 * u ** 4 - 10 * u * u * v * v + 3 * v ** 4) % 9 == 3
          for u in range(9) for v in range(9) if (u % 3 == 0) != (v % 3 == 0)))
check("(-4, 0) and (8, 48) lie on the isogenous curve y^2 = x(x^2 + 20x + 64)",
      all(y * y == x * (x * x + 20 * x + 64) for x, y in ((-4, 0), (8, 48))) and (20, 64) == (-2 * -10, 100 - 36))

# Part 4: the three cases are dense in 1/2 < c < 1 -------------------------------------

good = True
for m, r in ((3, F(1, 2)), (3, F(2, 7)), (1, F(1, 3)), (1, F(5, 6)), (10, F(1, 4)), (10, F(3, 10))):
    c = (1 + m * r * r) / 2
    good &= F(1, 2) < c < 1 and D(c) == m * (r / c) ** 2
check("c = (1 + m r^2)/2 gives D = m (r/c)^2, tested for m = 3, 1, 10", good)

print("PASS %d checks" % CHECKS)
