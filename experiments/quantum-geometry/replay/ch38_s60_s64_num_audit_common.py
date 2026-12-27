"""Exact finite objects shared by the numeric audits of Sections 38.60-38.64.

Every conclusion is drawn from integers and fractions.Fraction only.
The module performs no file IO, no network access and starts no subprocess.

Definitions follow the page copies (Section 38.58 for the monoid):
  * F4 = {0,1,2,3}; the code c = 2*g + p stands for p + g*w with w^2 = w + 1,
    so 2 <-> w and 3 <-> w^2 = w + 1; addition is XOR of the 2-bit codes.
  * a 6-bit state is x = x_x + 4*x_y + 16*x_z with axis values in F4.
  * H = 64*a + b = (a, b) acts by T_H(x) = (a (.) x) XOR b, axiswise.
  * (a2,b2) * (a1,b1) = (a2 (.) a1, (a2 (.) b1) XOR b2).
"""
from fractions import Fraction
from itertools import combinations, permutations

# ---------------------------------------------------------------------------
# F4 arithmetic computed from polynomials over F2 (independent of the table)
# ---------------------------------------------------------------------------


def f4_mul_poly(a, b):
    """Multiply F4 codes via (p1 + g1 w)(p2 + g2 w) with w^2 = w + 1."""
    p1, g1 = a & 1, a >> 1
    p2, g2 = b & 1, b >> 1
    const = (p1 & p2) ^ (g1 & g2)
    wcoef = (p1 & g2) ^ (g1 & p2) ^ (g1 & g2)
    return const | (wcoef << 1)


F4_MUL = [[f4_mul_poly(a, b) for b in range(4)] for a in range(4)]

# Multiplication table printed in Section 38.58 (row a: a*0, a*1, a*2, a*3).
PAGE_F4_TABLE = {0: (0, 0, 0, 0), 1: (0, 1, 2, 3), 2: (0, 2, 3, 1), 3: (0, 3, 1, 2)}


def f4_inv(a):
    for b in range(1, 4):
        if F4_MUL[a][b] == 1:
            return b
    raise ZeroDivisionError("0 has no inverse in F4")


def selftest_f4():
    for a in range(4):
        assert tuple(F4_MUL[a]) == PAGE_F4_TABLE[a], "F4 table differs from page"
    for a in range(4):
        for b in range(4):
            assert F4_MUL[a][b] == F4_MUL[b][a]
            for c in range(4):
                assert F4_MUL[F4_MUL[a][b]][c] == F4_MUL[a][F4_MUL[b][c]]
                assert F4_MUL[a][b ^ c] == F4_MUL[a][b] ^ F4_MUL[a][c]
    for a in range(1, 4):
        assert F4_MUL[a][f4_inv(a)] == 1
    return True


# ---------------------------------------------------------------------------
# 6-bit states and the 4096-element monoid
# ---------------------------------------------------------------------------


def axes(x):
    return (x & 3, (x >> 2) & 3, (x >> 4) & 3)


def from_axes(t):
    return t[0] | (t[1] << 2) | (t[2] << 4)


MUL6 = [[from_axes(tuple(F4_MUL[ai][xi] for ai, xi in zip(axes(a), axes(x))))
         for x in range(64)] for a in range(64)]

IDENTITY = 1344  # (21, 0)


def split(H):
    return H >> 6, H & 63


def make(a, b):
    return 64 * a + b


def star(H2, H1):
    """H2 * H1 = (a2 (.) a1, (a2 (.) b1) XOR b2): first H1, then H2."""
    a2, b2 = H2 >> 6, H2 & 63
    a1, b1 = H1 >> 6, H1 & 63
    return 64 * MUL6[a2][a1] + (MUL6[a2][b1] ^ b2)


def act(H, x):
    """T_H(x) = (a (.) x) XOR b for a 6-bit state x."""
    return MUL6[H >> 6][x] ^ (H & 63)


def fold(chain):
    """Fold [H1, H2, ..., HK] (H1 acts first) to HK * ... * H1.

    Returns (total, partial products after each operator)."""
    total = chain[0]
    partial = [total]
    for H in chain[1:]:
        total = star(H, total)
        partial.append(total)
    return total, partial


def rank(H):
    return sum(1 for ai in axes(H >> 6) if ai)


def image(H):
    return frozenset(act(H, x) for x in range(64))


def is_idempotent(H):
    return star(H, H) == H


def idempotents():
    return [H for H in range(4096) if is_idempotent(H)]


def selftest_monoid():
    selftest_f4()
    # axis-level composition law, exhaustive: 16 x 16 axis maps x 4 inputs
    for a2 in range(4):
        for b2 in range(4):
            for a1 in range(4):
                for b1 in range(4):
                    for x in range(4):
                        lhs = F4_MUL[a2][F4_MUL[a1][x] ^ b1] ^ b2
                        rhs = F4_MUL[F4_MUL[a2][a1]][x] ^ (F4_MUL[a2][b1] ^ b2)
                        assert lhs == rhs
    # data embedding: H * x = T_H(x) for every H and every x < 64
    for H in range(4096):
        for x in range(64):
            assert star(H, x) == act(H, x)
    # identity 1344 on both sides
    for H in range(4096):
        assert star(IDENTITY, H) == H and star(H, IDENTITY) == H
    # full composition law on a fixed spread of left factors
    for H2 in (0, 42, 104, 1066, 1344, 1365, 1386, 2709, 2730, 4053, 4074, 4095):
        for H1 in range(4096):
            HH = star(H2, H1)
            for x in range(64):
                assert act(HH, x) == act(H2, act(H1, x))
    return True


# ---------------------------------------------------------------------------
# Bits, clauses and small set helpers on the 64-state cell
# ---------------------------------------------------------------------------

OMEGA64 = range(64)


def bit(x, k):
    return (x >> k) & 1


def pattern(w, vars_):
    return tuple(bit(w, v) for v in vars_)


def avoid(vars_, forbidden):
    """States whose bits on vars_ avoid every pattern in forbidden."""
    forb = set(forbidden)
    return frozenset(w for w in OMEGA64 if pattern(w, vars_) not in forb)


def mask_of(states):
    m = 0
    for w in states:
        m |= 1 << w
    return m


def hex64(m):
    return "0x%016X" % m


def popcount(m):
    return bin(m).count("1")


# ---------------------------------------------------------------------------
# Exact rational helpers
# ---------------------------------------------------------------------------


def frac_str(q):
    q = Fraction(q)
    return "%d/%d" % (q.numerator, q.denominator)


def round_half_up(q, digits):
    """Decimal string of the exact rational q rounded half up to digits places."""
    q = Fraction(q)
    scale = 10 ** digits
    n = q * scale
    k = (n.numerator * 2 + n.denominator) // (2 * n.denominator)  # floor(n + 1/2)
    sign = "-" if k < 0 else ""
    k = abs(k)
    s = str(k).rjust(digits + 1, "0")
    return sign + s[:-digits] + "." + s[-digits:] if digits else sign + s


def rounding_is_certified(lo, hi, digits):
    """True when every number in [lo, hi] rounds to the same string."""
    return round_half_up(lo, digits) == round_half_up(hi, digits)


def ln_bounds(x, terms=40):
    """Rigorous rational bounds lo <= ln(x) <= hi for a rational x > 1.

    Uses ln x = 2 atanh(y), y = (x - 1)/(x + 1) in (0, 1): partial sums are
    lower bounds, and the tail is at most y^(2N+1) / ((2N+1)(1 - y^2))."""
    x = Fraction(x)
    assert x > 1
    y = (x - 1) / (x + 1)
    y2 = y * y
    s = Fraction(0)
    p = y
    for k in range(terms):
        s += p / (2 * k + 1)
        p *= y2
    tail = p / ((2 * terms + 1) * (1 - y2))
    return 2 * s, 2 * (s + tail)


# ---------------------------------------------------------------------------
# Polynomials with Fraction coefficients (index = power)
# ---------------------------------------------------------------------------


def p_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def p_add(a, b):
    n = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def p_neg(a):
    return [-c for c in a]


def p_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return p_trim(out)


def p_pow(a, e):
    out = [Fraction(1)]
    for _ in range(e):
        out = p_mul(out, a)
    return out


def p_eval(a, x):
    r = Fraction(0)
    for c in reversed(a):
        r = r * x + c
    return r


def p_deriv(a):
    return p_trim([i * a[i] for i in range(1, len(a))] or [Fraction(0)])


def p_divmod(a, b):
    a = p_trim([Fraction(c) for c in a])
    b = p_trim([Fraction(c) for c in b])
    if p_is_zero(b):
        raise ZeroDivisionError("division by the zero polynomial")
    db = len(b) - 1
    q = [Fraction(0)] * max(1, len(a) - db)
    r = a[:]
    while not p_is_zero(r) and len(r) - 1 >= db:
        shift = len(r) - 1 - db
        f = r[-1] / b[-1]
        q[shift] = f
        for i, c in enumerate(b):
            r[i + shift] -= f * c
        r = p_trim(r)
    return p_trim(q), r


def p_is_zero(a):
    return all(c == 0 for c in a)


def p_gcd(a, b):
    a, b = p_trim(a), p_trim(b)
    while not p_is_zero(b):
        _, r = p_divmod(a, b)
        a, b = b, r
    lead = a[-1]
    return [c / lead for c in a]


def sturm_count(poly, lo, hi):
    """Number of distinct real roots of poly in (lo, hi], by a Sturm sequence."""
    seq = [p_trim([Fraction(c) for c in poly])]
    seq.append(p_deriv(seq[0]))
    while not p_is_zero(seq[-1]):
        _, r = p_divmod(seq[-2], seq[-1])
        if p_is_zero(r):
            break
        seq.append(p_neg(r))

    def changes(x):
        vals = [p_eval(s, x) for s in seq]
        vals = [v for v in vals if v != 0]
        return sum(1 for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))

    return changes(lo) - changes(hi)


def binom_row(n):
    row = [1]
    for k in range(n):
        row.append(row[-1] * (n - k) // (k + 1))
    return row


def descartes_unit_interval(poly_int):
    """Sign changes of (1+t)^d * P(t/(1+t)); bounds roots of P in (0, 1).

    poly_int: integer coefficients, index = power. If the count is 0 or 1 it
    equals the exact number of roots in the open interval (0, 1)."""
    d = len(poly_int) - 1
    out = [0] * (d + 1)
    # P(t/(1+t)) (1+t)^d = sum_i c_i t^i (1+t)^(d-i)
    for i, c in enumerate(poly_int):
        if c == 0:
            continue
        row = binom_row(d - i)
        for j, bj in enumerate(row):
            out[i + j] += c * bj
    nz = [c for c in out if c != 0]
    return sum(1 for i in range(len(nz) - 1) if (nz[i] > 0) != (nz[i + 1] > 0))


# ---------------------------------------------------------------------------
# GF(2) linear algebra and Berlekamp-Massey
# ---------------------------------------------------------------------------


def gf2_rank(vectors):
    """Rank over GF(2) of integer bit-vectors."""
    basis = []
    for v in vectors:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def berlekamp_massey(bits):
    """Linear complexity L and connection polynomial (list, c[0] = 1) over GF(2)."""
    n = len(bits)
    c = [1] + [0] * n
    b = [1] + [0] * n
    L, m = 0, -1
    for i in range(n):
        d = bits[i]
        for j in range(1, L + 1):
            d ^= c[j] & bits[i - j]
        if d:
            t = c[:]
            shift = i - m
            for j in range(n + 1 - shift):
                c[j + shift] ^= b[j]
            if 2 * L <= i:
                L, m, b = i + 1 - L, i, t
    return L, c[:L + 1]


def lfsr_extend(seed, conn, length):
    """Continue a GF(2) sequence with connection polynomial conn (c[0] = 1)."""
    s = list(seed)
    L = len(conn) - 1
    while len(s) < length:
        i = len(s)
        v = 0
        for j in range(1, L + 1):
            v ^= conn[j] & s[i - j]
        s.append(v)
    return s


# ---------------------------------------------------------------------------
# Rational matrices: rank by exact elimination
# ---------------------------------------------------------------------------


def q_rank(rows):
    m = [[Fraction(x) for x in r] for r in rows]
    if not m:
        return 0
    rk, col, ncol = 0, 0, len(m[0])
    while rk < len(m) and col < ncol:
        piv = next((i for i in range(rk, len(m)) if m[i][col] != 0), None)
        if piv is None:
            col += 1
            continue
        m[rk], m[piv] = m[piv], m[rk]
        for i in range(len(m)):
            if i != rk and m[i][col] != 0:
                f = m[i][col] / m[rk][col]
                m[i] = [a - f * b for a, b in zip(m[i], m[rk])]
        rk += 1
        col += 1
    return rk


# ---------------------------------------------------------------------------
# Graph helpers: strongly connected components and treewidth by elimination
# ---------------------------------------------------------------------------


def sccs(nodes, edges):
    """Strongly connected components (Kosaraju) as a list of frozensets."""
    adj = {v: [] for v in nodes}
    radj = {v: [] for v in nodes}
    for u, v in edges:
        adj[u].append(v)
        radj[v].append(u)
    seen, order = set(), []
    for s in nodes:
        if s in seen:
            continue
        stack = [(s, iter(adj[s]))]
        seen.add(s)
        while stack:
            v, it = stack[-1]
            nxt = next(it, None)
            if nxt is None:
                stack.pop()
                order.append(v)
            elif nxt not in seen:
                seen.add(nxt)
                stack.append((nxt, iter(adj[nxt])))
    comp, out = {}, []
    for s in reversed(order):
        if s in comp:
            continue
        cur, stack = [], [s]
        comp[s] = len(out)
        while stack:
            v = stack.pop()
            cur.append(v)
            for u in radj[v]:
                if u not in comp:
                    comp[u] = len(out)
                    stack.append(u)
        out.append(frozenset(cur))
    return out


def treewidth(vertices, edges):
    """Exact treewidth by trying every elimination ordering (small graphs)."""
    vs = list(vertices)
    best = None
    for order in permutations(vs):
        adj = {v: set() for v in vs}
        for u, v in edges:
            adj[u].add(v)
            adj[v].add(u)
        width = 0
        alive = set(vs)
        for v in order:
            nb = adj[v] & alive
            width = max(width, len(nb))
            for a, b in combinations(nb, 2):
                adj[a].add(b)
                adj[b].add(a)
            alive.discard(v)
        best = width if best is None else min(best, width)
    return best


# ---------------------------------------------------------------------------
# Reporting with a built-in control
# ---------------------------------------------------------------------------


class Audit:
    """Collects (claim id, page value, recomputed value) and prints verdicts.

    A claim is SAME when the two values are equal (compared as Python values),
    DIFFERENT otherwise; UNDEFINED rows record claims the page definitions do
    not fix. With control=True the first registered page value is perturbed,
    so the run must end with a reported difference."""

    def __init__(self, title, control=False):
        self.title = title
        self.control = control
        self.rows = []

    def check(self, cid, page, computed, note=""):
        if self.control and not self.rows:
            page = perturb(page)
            note = (note + "; " if note else "") + "CONTROL: page value perturbed on purpose"
        verdict = "SAME" if page == computed else "DIFFERENT"
        self.rows.append((cid, page, computed, verdict, note))
        return verdict == "SAME"

    def undefined(self, cid, page, readings, note=""):
        self.rows.append((cid, page, readings, "UNDEFINED", note))

    def report(self):
        # comparator self-test: a perturbed copy must never compare equal
        probe = ("probe", Fraction(7, 8), 56, (1, 2, 3), frozenset({42}))
        for value in probe:
            assert perturb(value) != value, "control perturbation failed"
        print("# " + self.title)
        print("# columns: claim id | page value | recomputed value | verdict [| note]")
        for cid, page, computed, verdict, note in self.rows:
            line = "%s | %s | %s | %s" % (cid, show(page), show(computed), verdict)
            if note:
                line += " | " + note
            print(line)
        n_same = sum(1 for r in self.rows if r[3] == "SAME")
        n_diff = sum(1 for r in self.rows if r[3] == "DIFFERENT")
        n_undef = sum(1 for r in self.rows if r[3] == "UNDEFINED")
        print("SUMMARY: %d same, %d different, %d undefined (of %d rows)"
              % (n_same, n_diff, n_undef, len(self.rows)))
        print("comparator self-test: perturbed probes never compare equal")
        if n_diff:
            print("RESULT: DIFFERENCES FOUND (%d)" % n_diff)
            return 2
        print("RESULT: as stated")
        return 0


def perturb(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, (int, Fraction)):
        return value + 1
    if isinstance(value, str):
        return value + "?"
    if isinstance(value, tuple):
        return (perturb(value[0]),) + value[1:] if value else ("?",)
    if isinstance(value, list):
        return [perturb(value[0])] + value[1:] if value else ["?"]
    if isinstance(value, frozenset):
        return frozenset(value | {"?"})
    if isinstance(value, dict):
        return dict(value, perturbed=True)
    return ("perturbed", value)


def show(v):
    if isinstance(v, Fraction):
        return frac_str(v)
    if isinstance(v, frozenset):
        key = lambda x: (not isinstance(x, int), x if isinstance(x, int) else str(x))
        return "{" + ", ".join(show(x) for x in sorted(v, key=key)) + "}"
    if isinstance(v, (list, tuple)):
        inner = ", ".join(show(x) for x in v)
        return ("[%s]" if isinstance(v, list) else "(%s)") % inner
    if isinstance(v, dict):
        return "{" + ", ".join("%s: %s" % (show(k), show(x)) for k, x in v.items()) + "}"
    return str(v)


def run(main):
    import sys
    control = "--control" in sys.argv[1:]
    code = main(control)
    sys.exit(code)
