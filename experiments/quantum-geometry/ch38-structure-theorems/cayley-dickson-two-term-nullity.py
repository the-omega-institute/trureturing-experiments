#!/usr/bin/env python3
"""Finite exact checks for the nullity of left multiplication by a e_p + b e_q
in the Cayley-Dickson algebras A_n.

Everything is built from the doubling rule
    (a,b)(c,d) = (ac + g d* b, da + b c*),   (a,b)* = (a*, -b).
Ranks are computed by Gaussian elimination over Q or F_p.  No floating point.
The statements and the proof are in cayley-dickson-two-term-nullity.md.

Run: python3 experiments/quantum-geometry/ch38-structure-theorems/cayley-dickson-two-term-nullity.py
"""
import random
import sys
from collections import Counter
from fractions import Fraction

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Bad(list):
    """Collects the first few exceptions to a statement; [] means none."""

    def test(self, ok, case):
        if not ok and len(self) < 3:
            self.append(case)


# --------------------------------------------------------------------------
# The algebras
# --------------------------------------------------------------------------

def conj(x):
    return [x[0]] + [-t for t in x[1:]]


def mul(x, y, g):
    """Product straight from the doubling rule; g[-1] belongs to the last step."""
    if len(x) == 1:
        return [x[0] * y[0]]
    h = len(x) // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    r = g[:-1]
    ac, db = mul(a, c, r), mul(conj(d), b, r)
    da, bc = mul(d, a, r), mul(b, conj(c), r)
    return [s + g[-1] * t for s, t in zip(ac, db)] + [s + t for s, t in zip(da, bc)]


def mul2(x, y):
    """The other common doubling, (ac - d b*, a* d + c b)."""
    if len(x) == 1:
        return [x[0] * y[0]]
    h = len(x) // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    ac, db = mul2(a, c), mul2(d, conj(b))
    ad, cb = mul2(conj(a), d), mul2(c, b)
    return [s - t for s, t in zip(ac, db)] + [s + t for s, t in zip(ad, cb)]


def unit(size, a):
    v = [0] * size
    v[a] = 1
    return v


def table(n, g=None):
    """T[a][b] with e_a e_b = T[a][b] e_{a xor b}; parameters g, default all -1."""
    g = [-1] * n if g is None else g
    t = [[1]]
    for s in range(n):
        h = len(t)
        new = [[0] * (2 * h) for _ in range(2 * h)]
        for p in range(h):
            for q in range(h):
                sq = 1 if q == 0 else -1
                new[p][q] = t[p][q]
                new[p][h + q] = t[q][p]
                new[h + p][q] = sq * t[p][q]
                new[h + p][h + q] = g[s] * sq * t[q][p]
        t = new
    return t


def table_mod(n, g, p):
    return [[x % p for x in row] for row in table(n, g)]


def sign_rows(n, g=None):
    """Rows of the +-1 table as integers: bit b of row a is set iff T[a][b] = -1."""
    g = [-1] * n if g is None else g
    rows, cols = [0], [0]
    for s in range(n):
        h = len(rows)
        ones = (1 << h) - 1
        imag = ones ^ 1                                  # q != 0, where e_q* = -e_q
        flip = ones if g[s] == -1 else 0
        new_rows = [rows[p] | cols[p] << h for p in range(h)]
        new_rows += [(rows[p] ^ imag) | (cols[p] ^ imag ^ flip) << h for p in range(h)]
        new_cols = [cols[q] | (cols[q] ^ (ones if q else 0)) << h for q in range(h)]
        new_cols += [rows[q] | (rows[q] ^ (ones if q else 0) ^ flip) << h for q in range(h)]
        rows, cols = new_rows, new_cols
    return rows


def equal_blocks(rows, n):
    """Yield (a, b, number of sets {k, k xor a xor b} with P(k) = +1) for all a < b."""
    size = 1 << n
    ones = (1 << size) - 1
    low = []                                             # positions with bit t of the index 0
    for t in range(n):
        m = 0
        for k in range(size):
            if not k >> t & 1:
                m |= 1 << k
        low.append(m)
    for d in range(1, size):
        folded = []
        for row in rows:
            x = row
            for t in range(n):
                if d >> t & 1:
                    x = (x & low[t]) << (1 << t) | (x >> (1 << t)) & low[t]
            folded.append(row ^ x)                       # signs of T[a][k] T[a][k xor d]
        for a in range(size):
            b = a ^ d
            if a < b:
                yield a, b, (ones ^ folded[a] ^ folded[b]).bit_count() // 2


# --------------------------------------------------------------------------
# The integer nu_n(a,b)
# --------------------------------------------------------------------------

def independent(x, y):
    return x != 0 and y != 0 and x != y


def nu_rec(a, b, n):
    if n == 0 or a == b:
        return 0
    h = 1 << (n - 1)
    i, j = a % h, b % h
    if (a < h) == (b < h):
        return 2 * nu_rec(i, j, n - 1)
    return h - 4 - 2 * nu_rec(i, j, n - 1) if independent(i, j) else 0


def nu(a, b, n):
    """Closed form: r = least level at which a and b are independent."""
    r = next((s for s in range(n + 1) if independent(a % (1 << s), b % (1 << s))), None)
    if r is None:
        return 0
    k, total = a ^ b, 0
    for s in range(3, n):
        digit = (k >> max(s, r)).bit_count() & 1
        total += digit << (n - 1 - s)
    return 4 * total


# --------------------------------------------------------------------------
# Exact elimination (sparse rows; p = 0 means the rationals)
# --------------------------------------------------------------------------

def rank(rows, p=0):
    pivots = {}
    for row in rows:
        row = {c: (x % p if p else Fraction(x)) for c, x in row.items()}
        row = {c: x for c, x in row.items() if x}
        while row:
            c = min(row)
            if c not in pivots:
                inv = pow(row[c], -1, p) if p else 1 / row[c]
                pivots[c] = {j: (x * inv % p if p else x * inv) for j, x in row.items()}
                break
            f = row[c]
            for j, x in pivots[c].items():
                y = row.get(j, 0) - f * x
                if p:
                    y %= p
                if y:
                    row[j] = y
                else:
                    row.pop(j, None)
    return len(pivots)


def matrix(t, a, b, al, be, right=False):
    """Rows (as dicts) of x -> (al e_a + be e_b) x, or x -> x (al e_a + be e_b)."""
    size = len(t)
    rows = [{} for _ in range(size)]
    for k in range(size):
        for i, co in ((a, al), (b, be)):
            rows[i ^ k][k] = co * (t[k][i] if right else t[i][k])
    return rows


def gram(rows):
    """G^T G for a matrix given by sparse rows, as sparse rows."""
    out = {}
    for row in rows:
        for i, x in row.items():
            for j, y in row.items():
                d = out.setdefault(i, {})
                d[j] = d.get(j, 0) + x * y
    return out


# --------------------------------------------------------------------------
# Checks
# --------------------------------------------------------------------------

def check_table():
    for n in range(6):
        size = 1 << n
        bad = Bad()
        for g in ([-1] * n, [1] * n, [(-1) ** t for t in range(n)], [2 + 3 * t for t in range(n)]):
            t = table(n, g)
            for a in range(size):
                for b in range(size):
                    want = [0] * size
                    want[a ^ b] = t[a][b]
                    bad.test(mul(unit(size, a), unit(size, b), g) == want, (g, a, b))
        check("e_a e_b = c(a,b) e_(a xor b) from the doubling rule, 4 parameter lists, n=%d" % n, bad, [])
    for n in range(6):
        bad = Bad()
        for g in ([-1] * n, [(-1) ** t for t in range(n)]):
            t, rows = table(n, g), sign_rows(n, g)
            for a in range(1 << n):
                for b in range(1 << n):
                    bad.test((t[a][b] == -1) == bool(rows[a] >> b & 1), (g, a, b))
        check("bit-packed sign table equals the table, n=%d" % n, bad, [])


def check_basis_facts():
    for n in range(1, 7):
        t = table(n)
        size = 1 << n
        bad = Bad()
        for a in range(1, size):
            for k in range(size):
                bad.test(t[a][k] * t[a][a ^ k] == -1, ("e_a(e_a x) = -x", a, k))
                bad.test(t[k][a] * t[a ^ k][a] == -1, ("(x e_a)e_a = -x", a, k))
                bad.test(t[a][k] * t[a ^ k][a] == t[k][a] * t[a][a ^ k], ("flexible", a, k))
                if k and k != a:
                    bad.test(t[a][k] == -t[k][a], ("anticommute", a, k))
        check("basis vectors: alternative, flexible, anticommuting, n=%d" % n, bad, [])


def check_four_elements():
    """The set W = {0, i, j, i xor j} and the associator / commutator statement."""
    for m in range(1, 7):
        t = table(m)
        size = 1 << m
        bad = Bad()
        for i in range(size):
            for j in range(size):
                count = 0
                for k in range(size):
                    left = t[i][k] * t[i ^ k][j]             # (e_i x) e_j
                    right = t[k][j] * t[i][k ^ j]            # e_i (x e_j)
                    assoc = left == right
                    count += not assoc
                    if independent(i, j):
                        com = t[j][k] * t[i][j ^ k] == t[i][k] * t[j][i ^ k]
                        if k in (0, i, j, i ^ j):
                            bad.test(assoc and not com, (i, j, k))
                        else:
                            bad.test(assoc == com, (i, j, k))
                bad.test(count == nu(i, size + j, m + 1), (i, j, count))
        check("exceptional set {0,i,j,i^j}; nu_%d(i,%d+j) = number of x with (e_i x)e_j != e_i(x e_j), all i,j"
              % (m + 1, size), bad, [])


def check_rank_standard():
    for n in range(1, 6):
        t = table(n)
        size = 1 << n
        bad = Bad()
        cases = 0
        for a in range(size):
            for b in range(size):
                if a == b:
                    continue
                for s in (1, -1):
                    for right in (False, True):
                        if n == 5 and (right or a > b):
                            continue
                        null = size - rank(matrix(t, a, b, 1, s, right))
                        bad.test(null == nu(a, b, n), (a, b, s, right, null))
                        cases += 1
        check("nullity over Q of multiplication by e_a +- e_b is nu, n=%d, %d matrices" % (n, cases), bad, [])


def check_all_pairs():
    """Block count for every pair, compared with the recursion, the closed form,
    the distribution, the extreme counts and the total."""
    for n in range(1, 11):
        size, h = 1 << n, 1 << (n - 1)
        hist = Counter()
        bad_rec, bad_closed, bad_top = Bad(), Bad(), Bad()
        for a, b, v in equal_blocks(sign_rows(n), n):
            hist[v] += 1
            bad_rec.test(v == nu_rec(a, b, n), (a, b, v))
            bad_closed.test(v == nu(a, b, n), (a, b, v))
            t = (a ^ b).bit_length() - 1
            low = 1 << t
            bad_top.test((v != 0) == (t >= 3 and independent(a % low, b % low)), (a, b, v))
        pairs = size * (size - 1) // 2
        check("n=%d: block count equals the recursion for all %d pairs" % (n, pairs), bad_rec, [])
        check("n=%d: block count equals the closed form for all pairs" % n, bad_closed, [])
        check("n=%d: nonzero iff the top differing bit t >= 3 and the residues mod 2^t are independent" % n,
              bad_top, [])
        check("n=%d: total over unordered pairs is (h-1)(h-2)(h-4)" % n,
              sum(v * c for v, c in hist.items()), (h - 1) * (h - 2) * (h - 4))
        if n >= 3:
            check("n=%d: the values are 0, 4, ..., 2^(n-1)-4" % n, sorted(hist), list(range(0, h - 3, 4)))
            check("n=%d: %d pairs have nullity 0" % (n, hist[0]), hist[0], 2 ** (n - 2) * (6 * n - 5) + 2)
        if n >= 4:
            check("n=%d: %d pairs have the largest nullity %d" % (n, hist[h - 4], h - 4),
                  hist[h - 4], 2 ** (n - 2) * (6 * n - 15) + 6)
            want = {}
            for x in range(1 << (n - 3)):
                digits = format(x, "0%db" % (n - 3))
                run = len(digits) - len(digits.lstrip(digits[0]))
                m = 3 * 2 ** (n - 1) * (2 * run + 1) + 3 * 2 ** (n - 1 - run)
                if x == 0:
                    m += 5 * 2 ** n - 8
                want[4 * x] = m
            check("n=%d: distribution formula for all %d values" % (n, len(want)),
                  {v: 2 * c for v, c in hist.items()}, want)


def check_opposite_halves():
    for m in range(2, 10):
        size = 1 << m
        values = Counter()
        bad = Bad()
        for i in range(size):
            for j in range(size):
                v = nu(i, size + j, m + 1)
                bad.test((v != 0) == (m >= 3 and independent(i, j)), (i, j, v))
                values[v] += 1
        check("opposite halves, m=%d: singular iff i,j independent and m >= 3" % m, bad, [])
        singular = size * size - values.pop(0)
        if m >= 3:
            check("opposite halves, m=%d: %d singular and %d nonsingular pairs"
                  % (m, singular, size * size - singular),
                  (singular, size * size - singular), ((size - 1) * (size - 2), 3 * size - 2))
            check("opposite halves, m=%d: nullities 4, 12, ..., 2^m-4" % m,
                  sorted(values), list(range(4, size - 3, 8)))
        if m == 3:
            check("dimension 16: 42 pairs of rank 12, 22 of rank 16", dict(values), {4: 42})
        if m == 4:
            check("dimension 32: 84 pairs of nullity 4, 126 of nullity 12", dict(values), {4: 84, 12: 126})


def check_sign_parameters():
    for n in range(1, 7):
        bad = Bad()
        for code in range(1 << n):
            g = [1 if code >> t & 1 else -1 for t in range(n)]
            for a, b, v in equal_blocks(sign_rows(n, g), n):
                odd = ((a ^ b) & code).bit_count() & 1       # n(e_a) = -n(e_b)
                want = (1 << (n - 1)) - nu(a, b, n) if odd else nu(a, b, n)
                bad.test(v == want, (g, a, b, v))
        check("all %d parameter lists +-1, all pairs, n=%d" % (1 << n, n), bad, [])


def check_general_parameters():
    rng = random.Random(3816)
    for p in (3, 5, 7, 13, 101):
        kinds = Counter()
        bad = Bad()
        plan = [(n, a, b) for n in range(1, 5) for a in range(1 << n) for b in range(1 << n) if a != b]
        for n in (5, 6):
            for _ in range(40):
                a, b = rng.sample(range(1 << n), 2)
                plan.append((n, a, b))
        for n, a, b in plan:
            g = [rng.randrange(1, p) for _ in range(n)]
            t = table_mod(n, g, p)
            norm = [1, 1]
            for s in range(n):
                norm = [x * (-g[s]) % p if c >> s & 1 else x for x, c in zip(norm, (a, b))]
            al = rng.randrange(1, p)
            be = rng.randrange(1, p)
            # steer a third of the cases to alpha^2 n(e_a) = +- beta^2 n(e_b) when a root exists
            u = al * al * norm[0] % p
            want_sign = rng.choice((1, -1, 0))
            if want_sign:
                roots = [x for x in range(1, p) if (x * x * norm[1] - want_sign * u) % p == 0]
                if roots:
                    be = rng.choice(roots)
            v = be * be * norm[1] % p
            if u == v:
                kind, want = "equal", nu(a, b, n)
            elif (u + v) % p == 0:
                kind, want = "opposite", (1 << (n - 1)) - nu(a, b, n)
            else:
                kind, want = "other", 0
            for right in (False, True):
                null = (1 << n) - rank(matrix(t, a, b, al, be, right), p)
                bad.test(null == want, (n, g, a, b, al, be, right, null, want))
            kinds[kind] += 1
        check("rank theorem over F_%d, random parameters and coefficients: %d equal, %d opposite, %d other cases"
              % (p, kinds["equal"], kinds["opposite"], kinds["other"]), bad, [])
        check("F_%d: every case of the theorem that can occur did occur" % p,
              kinds["equal"] > 0 and kinds["opposite"] > 0 and (p == 3 or kinds["other"] > 0), True)


def check_characteristic_two():
    for n in range(1, 5):
        t = table(n)
        size = 1 << n
        bad = Bad()
        for a in range(size):
            for b in range(size):
                if a != b:
                    null = size - rank(matrix(t, a, b, 1, 1), 2)
                    bad.test(null == size // 2, (a, b, null))
        check("characteristic 2 is excluded: over F_2 the nullity of e_a + e_b is always 2^(n-1), n=%d" % n, bad, [])


def check_singular_values():
    for n in range(1, 5):
        t = table(n)
        size = 1 << n
        for al, be in ((1, 1), (2, 3), (5, -1)):
            bad = Bad()
            big, small, mid = (abs(al) + abs(be)) ** 2, (abs(al) - abs(be)) ** 2, al * al + be * be
            for a in range(size):
                for b in range(size):
                    if a == b:
                        continue
                    gr = gram(matrix(t, a, b, al, be))
                    mult = []
                    for lam in (big, small, mid):
                        shifted = []
                        for i in range(size):
                            row = dict(gr.get(i, {}))
                            row[i] = row.get(i, 0) - lam
                            shifted.append(row)
                        mult.append(size - rank(shifted))
                    v = nu(a, b, n)
                    bad.test(mult == [v, v, size - 2 * v], (a, b, mult))
            check("L^T L for %d e_a %+d e_b has eigenvalues %d, %d, %d with multiplicities nu, nu, 2^n-2nu, n=%d"
                  % (al, be, big, small, mid, n), bad, [])


def check_zero_products():
    for n in range(3, 7):
        t = table(n)
        size, h = 1 << n, 1 << (n - 1)
        related = set()
        for a in range(size):
            for b in range(a + 1, size):
                for c in range(size):
                    for d in range(c + 1, size) if n <= 4 else (c ^ a ^ b,):
                        if d <= c:
                            continue
                        for s in (1, -1):
                            for u in (1, -1):
                                z = {}
                                for i, x in ((a, 1), (b, s)):
                                    for j, y in ((c, 1), (d, u)):
                                        z[i ^ j] = z.get(i ^ j, 0) + x * y * t[i][j]
                                if not any(z.values()):
                                    related.add((a, b, c, d))
        check("n=%d: the relation (e_a +- e_b)(e_c +- e_d) = 0 is symmetric and irreflexive" % n,
              all((c, d, a, b) in related and (a, b) != (c, d) for a, b, c, d in related), True)
        partners = Counter((a, b) for a, b, c, d in related)
        bad = Bad()
        for a in range(size):
            for b in range(a + 1, size):
                bad.test(partners[a, b] == nu(a, b, n), (a, b, partners[a, b]))
        check("n=%d: every set {a,b} is related to exactly nu(a,b) sets" % n, bad, [])
        check("n=%d: %d unordered pairs of two-term zero divisors" % (n, len(related) // 2),
              len(related), (h - 1) * (h - 2) * (h - 4))


def check_fixed_difference():
    def total(k, n):
        return sum(nu(a, a ^ k, n) for a in range(1 << n))

    for n in range(2, 9):
        h = 1 << (n - 1)
        bad = Bad()
        for k in range(1, 1 << n):
            rest = k % h
            if k < h:
                want = 4 * total(k, n - 1)
            elif rest:
                want = 2 * (h - 2) * (h - 4) - 4 * total(rest, n - 1)
            else:
                want = 0
            bad.test(total(k, n) == want, (k, total(k, n), want))
        check("recursion for the sum of nu over a xor b = k, all k, n=%d" % n, bad, [])
    check("dimension 64, 24 < S < 32: 23 box-kites (48 per box-kite)",
          {total(32 + s, 6) for s in range(25, 32)}, {48 * 23})
    check("dimension 128, S = 57: 63 box-kites", total(64 + 57, 7), 48 * 63)


def check_other_doubling():
    for n in range(1, 5):
        size = 1 << n
        phi = [1]                                        # Phi(e_a) = phi[a] e_a
        for t in range(n):
            phi = phi + [x if a == 0 else -x for a, x in enumerate(phi)]
        t2 = [[0] * size for _ in range(size)]
        t = table(n)
        bad = Bad()
        for a in range(size):
            for b in range(size):
                z = mul2(unit(size, a), unit(size, b))
                t2[a][b] = z[a ^ b]
                bad.test(sum(map(abs, z)) == 1 and phi[a] * phi[b] * z[a ^ b] == phi[a ^ b] * t[a][b], (a, b))
        check("the map Phi is an isomorphism onto the algebra with product (ac - d b*, a* d + c b), n=%d" % n, bad, [])
        bad = Bad()
        for a in range(size):
            for b in range(size):
                if a != b:
                    null = size - rank(matrix(t2, a, b, 1, 1))
                    bad.test(null == nu(a, b, n), (a, b, null))
        check("same nullities for that product, n=%d" % n, bad, [])


def check_examples():
    check("the level r is needed: 1^10 = 3^8 but nu_4(1,10) = 4 and nu_4(3,8) = 0",
          (1 ^ 10 == 3 ^ 8, nu(1, 10, 4), nu(3, 8, 4)), (True, 4, 0))
    for n in range(4, 9):
        bad = Bad()
        for a in range(1 << n):
            for b in range(1 << n):
                if not independent(a % 8, b % 8):
                    continue
                gray, code = 0, (a ^ b) >> 3
                while code:
                    gray ^= code
                    code >>= 1
                bits = format(gray, "0%db" % (n - 3))
                bad.test(nu(a, b, n) == 4 * int(bits[::-1], 2), (a, b))
        check("for r <= 3, nu/4 is the bit reversal of the inverse Gray code of (a^b)>>3, n=%d" % n, bad, [])
    t = table(4)
    z = mul([0, 1] + [0] * 8 + [1] + [0] * 5, [0] * 4 + [1] + [0] * 10 + [-1], [-1] * 4)
    check("(e_1 + e_10)(e_4 - e_15) = 0 in dimension 16", z, [0] * 16)
    bad = Bad()
    for a in range(16):
        for b in range(16):
            for s in (1, -1):
                for k in range(16):
                    d = a ^ b
                    if a == b or t[a][k] * t[a][k ^ d] * t[b][k] * t[b][k ^ d] != 1:
                        continue
                    x = unit(16, k)
                    x[k ^ d] = -s * t[a][k] * t[b][k ^ d]
                    y = unit(16, a)
                    y[b] = s
                    bad.test(not any(mul(y, x, [-1] * 4)), (a, b, s, k))
    check("the two-term kernel vectors are annihilated, n=4, all pairs and signs", bad, [])


def main():
    check_table()
    check_basis_facts()
    check_four_elements()
    check_rank_standard()
    check_all_pairs()
    check_opposite_halves()
    check_sign_parameters()
    check_general_parameters()
    check_characteristic_two()
    check_singular_values()
    check_zero_products()
    check_fixed_difference()
    check_other_doubling()
    check_examples()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
