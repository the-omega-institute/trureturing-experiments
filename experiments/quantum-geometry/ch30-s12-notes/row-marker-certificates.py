"""Checks for row-marker-certificates.md.

Run with python-flint 0.9.0. Prints PASS <n> checks.
"""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product

from flint import acb, acb_mat, arb, ctx

ctx.prec = 120
checks = 0


def check(condition, message):
    global checks
    assert condition, message
    checks += 1


def bloch(x):
    """Cube marker of row x: signs from the three bits, before dividing by sqrt 3."""
    return tuple(1 - 2 * ((x >> (2 - i)) & 1) for i in range(3))


def overlap2(x, y):
    """Squared overlap tr(rho_x rho_y) = (1 + n_x . n_y)/2."""
    return Fraction(1, 2) * (1 + Fraction(sum(a * b for a, b in zip(bloch(x), bloch(y))), 3))


def hamming(x, y):
    return bin(x ^ y).count("1")


# 1. markers
check(all(sum(bloch(x)[i] for x in range(8)) == 0 for i in range(3)), "the eight markers sum to 4 I")
check(all(overlap2(x, y) == 1 - Fraction(hamming(x, y), 3) for x in range(8) for y in range(8)),
      "tr(rho_x rho_y) = 1 - d_H(x, y)/3")
check(all((1 - overlap2(x, y)) / 4 == Fraction(hamming(x, y), 12) for x in range(8) for y in range(8)),
      "tr(rho_x E_y) = d_H(x, y)/12 for E_y = (I - rho_y)/4")
check(min(1 - overlap2(x, y) for x in range(8) for y in range(8) if x != y) == Fraction(1, 3) and
      max(overlap2(x, y) for x in range(8) for y in range(8) if x != y) == Fraction(2, 3),
      "distinct rows: largest squared overlap 2/3, from one differing bit")

# 2. the 393 two-frame records that straddle 5040
SLOTS = list(combinations_with_replacement(range(8), 2))


def orientations(slot):
    i, j = slot
    return [(i, j)] if i == j else [(i, j), (j, i)]


def records():
    out = []
    for s1, s2 in product(SLOTS, repeat=2):
        options = []
        for (a1, b1), (a2, b2) in product(orientations(s1), orientations(s2)):
            n = 4096 + 64 * (8 * a1 + b1) + 8 * a2 + b2
            options.append(((a1, a2), n > 5040))
        verdicts = {v for _, v in options}
        if verdicts == {True, False}:
            out.append(options)
    return out


R = records()
check(len(R) == 393, "393 two-frame records admit addresses on both sides of 5040")


def solvable(record, orth1, orth2):
    """Perfect classification: every opposite-verdict pair has orthogonal product markers."""
    for (r1, v1), (r2, v2) in combinations(record, 2):
        if v1 != v2 and not (orth1(r1[0], r2[0]) or orth2(r1[1], r2[1])):
            return False
    return True


cube = lambda x, y: x ^ y == 7
check(sum(solvable(r, cube, cube) for r in R) == 60, "cube markers solve exactly 60 of the 393 records")
ex = [r for r in R if {o for o, _ in r} == {(1, 0), (6, 0)}]
check(len(ex) == 1 and solvable(ex[0], cube, cube), "{1,6},{0,0} is solved by one antipodal marker")


def structures(n=8):
    """All orthogonality relations of eight pure qubit markers: each row sits on one pole of
    an axis, rows on opposite poles of one axis are orthogonal, axes and poles canonically named."""
    def rec(i, canon, used):
        if i == n:
            yield tuple(canon)
            return
        for ax in range(used + 1):
            for pole in ((0,) if ax == used else (0, 1)):
                yield from rec(i + 1, canon + [(ax, pole)], max(used, ax + 1) if ax == used else used)
    yield from rec(0, [], 0)


best = 0
for st in structures():
    orth = lambda x, y, st=st: st[x][0] == st[y][0] and st[x][1] != st[y][1]
    count = sum(solvable(r, orth, orth) for r in R)
    best = max(best, count)
check(best == 385, "one reused qubit rule solves at most 385 records")
group = {0: 0, 1: 0, 2: 1, 3: 1, 4: 1, 5: 1, 6: 2, 7: 2}
qutrit = lambda x, y: group[x] != group[y]
check(all(solvable(r, qutrit, qutrit) for r in R), "the qutrit rule {0,1},{2,3,4,5},{6,7} solves all 393")
first = lambda x, y: (x in (0, 1)) != (y in (0, 1))
second = lambda x, y: (x in (6, 7)) != (y in (6, 7))
check(all(solvable(r, first, second) for r in R), "two different qubit rules for the two frames solve all 393")


def forced(pair):
    """A pair of rows is forced orthogonal if some record fails without it under any rule
    that makes every other distinct pair orthogonal."""
    x, y = pair
    orth = lambda a, b: a != b and {a, b} != {x, y}
    return not all(solvable(r, orth, orth) for r in R)


check(all(forced(p) for p in ((0, 2), (0, 7), (2, 7))), "full coverage forces rows 0, 2, 7 pairwise orthogonal")
check(all(len({o[0] for o, _ in r}) <= 2 and len({o[1] for o, _ in r}) <= 2 for r in R),
      "each frame of a record has at most two candidate rows, so the product markers are independent")

# 3. one-sided certificate for the 43962-frame example: rows 0 and 1
check(1 - overlap2(0, 1) == Fraction(1, 3), "issuing a pre-specified J has optimal success 1/3")

# 4. qutrit memory for two complementary slots
s3 = arb(3).sqrt()


def projector(x):
    n = [arb(c) / s3 for c in bloch(x)]
    return acb_mat([[(1 + n[2]) / 2, acb(n[0], -n[1]) / 2], [acb(n[0], n[1]) / 2, (1 - n[2]) / 2]])


def kron(A, B):
    return acb_mat([[A[i // 2, k // 2] * B[i % 2, k % 2] for k in range(4)] for i in range(4)])


I4 = acb_mat([[1 if i == k else 0 for k in range(4)] for i in range(4)])
P = [projector(x) for x in range(8)]
total = acb_mat(4, 4)
K = {}
for a in range(8):
    for b in range(8):
        K[a, b] = (I4 - kron(P[a], P[b])) * (1 / arb(48).sqrt())
        total = total + K[a, b].conjugate().transpose() * K[a, b]


def small(M, eps=arb(10) ** -25):
    return all(abs(M[i, k]) < eps for i in range(M.nrows()) for k in range(M.ncols()))


check(small(total - I4), "the 64 Kraus operators (I - P_a x P_b)/sqrt 48 are complete")


def vec(x, y):
    """|x> tensor |y> as a column, using the leading eigenvector of each projector."""
    def ket(z):
        p = projector(z)
        if abs(p[0, 0]) > arb("0.1"):
            v = [p[0, 0], p[1, 0]]
        else:
            v = [p[0, 1], p[1, 1]]
        norm = (abs(v[0]) ** 2 + abs(v[1]) ** 2).sqrt()
        return [v[0] / norm, v[1] / norm]
    u, w = ket(x), ket(y)
    return acb_mat([[u[i // 2] * w[i % 2]] for i in range(4)])


ok = True
for x, y in product(range(8), repeat=2):
    psi = vec(x, y)
    succ = arb(0)
    for (a, b), Kab in K.items():
        out = Kab * psi
        kept = all(abs(out[i, 0] - psi[i, 0] / arb(48).sqrt()) < arb(10) ** -25 for i in range(4))
        if kept:
            succ += arb(1) / 48
            # zero error: the other three candidates of the same axes have no amplitude
            for xp, yp in product((x, 7 - x), (y, 7 - y)):
                if (xp, yp) != (x, y):
                    amp = (vec(xp, yp).conjugate().transpose() * out)[0, 0]
                    ok &= abs(amp) < arb(10) ** -25
    ok &= abs(succ - arb(15) / 48) < arb(10) ** -25 and sum(1 for a, b in K if a == 7 - x or b == 7 - y) == 15
check(ok, "every true pair survives in 15 branches with no amplitude on the other candidates: 5/16")

# 5. the symmetric two-fibre bound
off = (overlap2(0, 1) * (1 - overlap2(0, 1)))
check(off == Fraction(2, 9), "off-diagonal magnitude sqrt(2)/3 in a non-designated basis")
vals = []
for k in range(0, 301):
    t = arb(k) / 300
    vals.append((1 + t) / 2 - arb(2).sqrt() / 3 * abs(3 * t - 1))
check(all(bool(v <= arb(2) / 3 + arb(10) ** -30) for v in vals), "t + s - 2 sqrt(2)|t - s|/3 <= 2/3 when t + 2s = 1")
check(all(t * t + 3 * (m - t) ** 2 <= m * m for m in range(1, 40) for t in range((m + 1) // 2, m + 1)),
      "t^2 + 3(m - t)^2 <= m^2 for m/2 <= t <= m")

print(f"PASS {checks} checks")
