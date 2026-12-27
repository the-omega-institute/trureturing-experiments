"""Certified replay for irrational-collision-minimum.md.

q* is the value of P/H at an isolated constrained stationary point (a, b, c, d).  The program checks
the six polynomial equations, the size of the elimination determinant, an enclosure of q* to more
than 680000 bits, and two Farey neighbours around that enclosure.

Needs python-flint 0.9.0 and SymPy.  Runs in about a minute with one process.

Run:
    python3 experiments/quantum-geometry/klein64-path-sampling-notes/irrational-collision-minimum.py
"""

import sys
from fractions import Fraction
from math import comb

import sympy as sy
from flint import arb, arb_mat, ctx, fmpz


CHECKS = 0


def check(label, condition):
    """Count one check, print it and stop with a non-zero exit status if it fails."""
    global CHECKS
    CHECKS += 1
    if not condition:
        print("FAIL " + label)
        sys.exit(1)
    print("ok   " + label)


# Part 1: the system and the determinant bound --------------------------------------

SYMBOLS = a, b, c, d, t, q = sy.symbols("a b c d t q")
X, Y = a ** 2 + b ** 2 + 6, c ** 2 + d ** 2 + 6
H, P = X * Y, a ** 2 * c ** 2 + b ** 2 * d ** 2 + 6
C = a * (a + b + 6) * Y + c * (c + d + 6) * X - 2 * H
J = P - q * H
SYSTEM = [sy.Poly(sy.expand(sy.diff(J - t * C, v)), *SYMBOLS) for v in (a, b, c, d)]
SYSTEM += [sy.Poly(sy.expand(C), *SYMBOLS), sy.Poly(sy.expand(J), *SYMBOLS)]
check("the six polynomials have integer coefficients and degree at most 4 in a, b, c, d, t",
      all(sum(m[:5]) <= 4 and k.is_integer for p in SYSTEM for m, k in p.terms()))
norms = [sum(abs(int(k)) for k in p.coeffs()) + 1 for p in SYSTEM]
check("row bounds including the perturbation: 103, 71, 103, 71, 225, 73", norms == [103, 71, 103, 71, 225, 73])
SIZE = comb(24, 5)
check("there are 42504 monomials of degree 19 in six variables", SIZE == 42504 and 19 > 6 * 3)
check("225^42504 < 2^340032", 225 < 2 ** 8 and 225 ** SIZE < 2 ** 340032)

# Part 2: the isolated root ------------------------------------------------------------

equations = sy.lambdify(SYMBOLS, [p.as_expr() for p in SYSTEM], "math", cse=True)
jacobian = sy.lambdify(SYMBOLS, list(sy.Matrix([p.as_expr() for p in SYSTEM]).jacobian(SYMBOLS)), "math", cse=True)
value_q = sy.lambdify((a, b, c, d), P / H, "math", cse=True)
multiplier = sy.lambdify(SYMBOLS, sy.diff(J, a), "math", cse=True)
gradient = sy.lambdify((a, b, c, d), sy.diff(C, a), "math", cse=True)


def middle(values):
    return [v.mid() for v in values]


def matrix(values):
    return arb_mat(6, 6, [arb(v) for v in jacobian(*values)])


def row_sum(M):
    return max((sum((abs(M[i, j]) for j in range(6)), arb(0)).upper() for i in range(6)))


ctx.prec = 256
CENTRE = ["1.328797290908963841882499669870652391572674542", "12.992998428024536112660270431324273388193208000",
          "3.601332149078576440041111997986636615636535517", "0.137651618358231141090054595110549055395637298"]
# The published certificate isolates the amplitudes within 10^-24 of these decimals.
amplitudes = [arb(v) + arb(0, "1.0001e-24") for v in CENTRE]
check("C_a does not vanish on the published box", not gradient(*amplitudes).contains(0))
q_box = value_q(*amplitudes)
t_box = multiplier(*amplitudes, arb(0), q_box) / gradient(*amplitudes)
start = middle([arb(v) for v in CENTRE] + [t_box, q_box])
box = [v + arb(0, arb(2) ** (-57)) for v in start]
check("the box of radius 2^-57 contains the root with its t and q",
      all(outer.contains(inner) for outer, inner in zip(box, amplitudes + [t_box, q_box])))
V = arb_mat(6, 6, middle(matrix(start).inv().entries()))
defect = row_sum(arb_mat(6, 6, [int(i == j) for i in range(6) for j in range(6)]) - V * matrix(box))
norm = row_sum(V)
check("|1 - V F'| < 1/2 on the box and |V| < 16", bool(defect < arb(1) / 2) and bool(norm < 16))
check("the defect is below 2*10^-13", bool(defect < arb("2e-13")))

# Part 3: 680184-bit Newton iteration -----------------------------------------------------

BITS = 2 * 340032 + 20
point, precision = start, 192
while True:
    ctx.prec = precision
    for _ in range(2):
        step = matrix(point).solve(arb_mat(6, 1, [arb(v) for v in equations(*point)]))
        point = middle([u - step[i, 0] for i, u in enumerate(point)])
    if precision == BITS + 100:
        break
    precision = min(2 * precision, BITS + 100)
check("the computed point lies in the box", all(outer.contains(inner) for outer, inner in zip(box, point)))
residual = max(abs(arb(v)).upper() for v in equations(*point))
error = 2 * norm * residual
check("|y - y*| <= 2 |V| |F(y)| < 2^-680094", bool(error < arb(2) ** (-680094)))
s = (point[-1] * arb(2) ** BITS).floor().unique_fmpz()
check("s = floor(2^680084 y_q) is determined, so (s-1)/2^680084 < q* < (s+2)/2^680084", s is not None)
low, high, den = s - 1, s + 2, fmpz(1) << BITS
decimal = Fraction(int(low >> (BITS - 200)), 2 ** 200)
check("the enclosure agrees with 0.009573085618331037347 to 21 decimals",
      abs(decimal - Fraction("0.009573085618331037347")) < Fraction(1, 10 ** 21))

# Part 4: Farey neighbours -------------------------------------------------------------------


def common_quotients(n1, n2, m):
    """Common partial quotients of n1/m and n2/m, and the smaller of the first two different ones."""
    r1, r2, s1, s2, out = n1, m, n2, m, []
    while True:
        k, rest = divmod(r1, r2)
        l, tail = divmod(s1, s2)
        if k != l:
            return out, min(k, l)
        out.append(k)
        r1, r2, s1, s2 = r2, rest, s2, tail


def convergents(quotients):
    """Product of the matrices [[k, 1], [1, 0]] by halves."""
    if len(quotients) == 1:
        return quotients[0], fmpz(1), fmpz(1), fmpz(0)
    m = len(quotients) // 2
    a1, b1, c1, d1 = convergents(quotients[:m])
    a2, b2, c2, d2 = convergents(quotients[m:])
    return a1 * a2 + b1 * c2, a1 * b2 + b1 * d2, c1 * a2 + d1 * c2, c1 * b2 + d1 * d2


quotients, k = common_quotients(low, high, den)
p1, p0, q1, q0 = convergents(quotients)
p2, q2 = k * p1 + p0, k * q1 + q0
if p1 * q2 > p2 * q1:
    p1, q1, p2, q2 = p2, q2, p1, q1
check("two positive fractions p1/q1 < p2/q2 satisfy p2 q1 - p1 q2 = 1", q1 > 0 and q2 > 0 and p2 * q1 - p1 * q2 == 1)
check("they enclose the interval strictly", p1 * den < low * q1 and high * q2 < p2 * den)
check("q1 + q2 has 340041 bits", (q1 + q2).bit_length() == 340041)
check("q1 + q2 > 2^340032", q1 + q2 > fmpz(1) << 340032)

print("PASS %d checks" % CHECKS)
