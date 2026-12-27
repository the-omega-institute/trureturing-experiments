"""How many repeated blocks one direction measurement reads.

Supports periodic-block-tails.md. Needs python-flint 0.9.0 and loads
../replay/first-frame-qubit-minimum.py (cell geometry). Prints PASS <n> checks.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_mat

HERE = Path(__file__).resolve().parent
geometry = run_path(str(HERE.parent / "replay" / "first-frame-qubit-minimum.py"))
children, effect = geometry["children"], geometry["effect"]

checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


# right-multiplication matrices of the four arithmetic children (columns a, b, c)
K = [
    fmpz_mat([[1, 1, 1], [0, 1, 0], [0, 0, 1]]),  # (a, a+b, c+a)
    fmpz_mat([[1, 0, 0], [1, 1, 1], [0, 0, 1]]),  # (a+b, b, b+c)
    fmpz_mat([[1, 0, 0], [0, 1, 0], [1, 1, 1]]),  # (c+a, b+c, c)
    fmpz_mat([[1, 0, 1], [1, 1, 0], [0, 1, 1]]),  # (a+b, b+c, c+a)
]
I3 = fmpz_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])


def columns(m):
    return tuple(tuple(int(m[i, j]) for i in range(3)) for j in range(3))


# the matrices reproduce the replay's children
root = I3
for d in range(4):
    check(columns(root * K[d]) == children(columns(root))[d], f"child {d} is right multiplication by K_{d}")


def digits(gate):
    return [(gate >> 4) & 3, (gate >> 2) & 3, gate & 3]


def blueprint_to_arithmetic(blue_gates, c):
    """Blueprint centre 0 keeps the offset; blueprint corner j goes to corner (c+j-1) mod 3."""
    out = []
    for gate in blue_gates:
        arith = []
        for j in digits(gate):
            if j == 0:
                arith.append(3)
            else:
                c = (c + j - 1) % 3
                arith.append(c)
        out.append(16 * arith[0] + 4 * arith[1] + arith[2])
    return out, c


def block_matrix(arith_gates):
    m = I3
    for g in arith_gates:
        for d in digits(g):
            m = m * K[d]
    return m


arith, c_end = blueprint_to_arithmetic([46, 59], 0)
check(arith == [17, 4] and c_end == 0, "blueprint 46|59 is arithmetic 17|4")
arith2, c_end2 = blueprint_to_arithmetic([59, 46], 0)
check(arith2 == [34, 8] and c_end2 == 0, "blueprint 59|46 is arithmetic 34|8")
M = block_matrix(arith)
check(M == fmpz_mat([[5, 8, 12], [8, 13, 20], [0, 0, 1]]), "block matrix of 17|4 is (5 8 12; 8 13 20; 0 0 1)")
check(M.charpoly().coeffs() == [-1, 19, -19, 1], "characteristic polynomial (x-1)(x^2-18x+1)")
M2 = block_matrix(arith2)
check(M2 == fmpz_mat([[5, 12, 8], [0, 1, 0], [8, 20, 13]]) and M2.charpoly() == M.charpoly(),
      "59|46 swaps the roles of y and z, same spectrum")

# residues modulo 13 along both words
for word, expected in (([17, 4], [3, 1]), ([34, 8], [7, 1])):
    h, seen = 1, []
    for i in range(12):
        h = 64 * h + word[i % 2]
        seen.append(h % 13)
    check(seen == expected * 6, f"word {word}: residues modulo 13 alternate {expected}")

# single dominant root for every blueprint block of length 1 or 2 except repeated 21


def structure(m):
    """'primitive', 'two-corner' or 'other' for a matrix with m >= I entrywise."""
    a = [[int(m[i, j]) for j in range(3)] for i in range(3)]
    if any(a[i][j] < (i == j) for i in range(3) for j in range(3)):
        return "other"
    reach = [{i} for i in range(3)]
    for _ in range(3):
        for i in range(3):
            for j in range(3):
                if a[i][j]:
                    reach[i] |= reach[j]
    if all(len(r) == 3 for r in reach):
        return "primitive"  # irreducible with self-loops
    for k in range(3):
        rest = [i for i in range(3) if i != k]
        if all(a[k][j] == 0 for j in rest) and a[k][k] == 1:
            A = [[a[i][j] for j in rest] for i in rest]
            u = [a[i][k] for i in rest]
            if (all(x > 0 for row in A for x in row) and A[0][0] * A[1][1] - A[0][1] * A[1][0] == 1
                    and A[0][0] + A[1][1] >= 3 and any(u)):
                return "two-corner"
    return "other"


exceptions, bad = [], []
for length in (1, 2):
    for word in product(range(64), repeat=length):
        for c0 in range(3):
            c, total = c0, I3
            for _ in range(3):
                a, c = blueprint_to_arithmetic(list(word), c)
                total = total * block_matrix(a)
            kind = structure(total)
            if all(g == 21 for g in word):
                exceptions.append(kind == "other" and total.charpoly().coeffs() == [-1, 3, -3, 1])
            elif not (c == c0 and kind in ("primitive", "two-corner")):
                bad.append((word, c0))
check(not bad, "three blocks of any other word return to the offset and are primitive or two-corner")
check(exceptions and all(exceptions), "repeated 21 keeps one corner: unipotent, characteristic polynomial (x-1)^3")

# areas after m blocks of 17|4: ratio tends to lambda^-3; reverse pure state ratio tends to lambda^-5
ctx.prec = 400
lam = 9 + 4 * arb(5).sqrt()
phi = (1 + arb(5).sqrt()) / 2
norm_e = (1 + phi * phi).sqrt()
e = [1 / norm_e, phi / norm_e, arb(0)]
cell = columns(I3)
probs_generic, probs_reverse = [], []
cur = I3
for m in range(1, 9):
    cur = cur * M
    omega, vec = effect(columns(cur))
    probs_generic.append(omega)
    probs_reverse.append(omega - sum(v * x for v, x in zip(vec, e)))
r3 = [probs_generic[i + 1] / probs_generic[i] for i in range(7)]
r5 = [probs_reverse[i + 1] / probs_reverse[i] for i in range(7)]
check(abs(float((r3[-1] * lam**3 - 1).mid())) < 1e-6, "maximally mixed state: ratio of consecutive areas -> lambda^-3")
check(abs(float((r5[-1] * lam**5 - 1).mid())) < 1e-3, "reverse pure state -e: ratio -> lambda^-5")

# the reverse spinor slope for e' = [1:0:phi] is -alpha, an algebraic irrational
alpha = norm_e + phi
check(abs(float((alpha - 1 / alpha - 2 * phi).mid())) < 1e-50, "alpha - 1/alpha = 2 phi")


check(abs(float((alpha**4 - 2 * alpha**3 - 6 * alpha**2 + 2 * alpha + 1).mid())) < 1e-50,
      "alpha is a root of x^4 - 2x^3 - 6x^2 + 2x + 1, which has no rational root")
check(all(x**4 - 2 * x**3 - 6 * x**2 + 2 * x + 1 != 0 for x in (1, -1)), "rational root test")

print(f"PASS {checks} checks")
