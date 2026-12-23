#!/usr/bin/env python3
"""Replay of the finite evidence for the exact block scale law F^b I_b = I_b F.

I_b replaces every cell of Z^d by a block of side b: (I_b x)(v) = x(floor(v/b)).
A local rule F satisfies the law at scale b if b fine steps on the inflated configuration
give the inflation of one coarse step, for every configuration.  S(F) is the set of all b
for which this holds.  See exact-block-scale-laws.md for the theorems and proofs.

Sections
  0  closure of S(F) under products and exact quotients
  A  rules X -> X + N
  B  multiplication by a Laurent polynomial over fields, Z and Z/n
  C  all binary rules on Z with at most seven neighbouring inputs
  D  nested max/min rules
  E  all binary rules on Z^2 with window {0,1}^2 (the necessity half of Theorem E)
  F  cube-symmetric steps of radius one

Exact integer arithmetic, standard library only, no input files, no random choices.
Rules or coarse patterns are processed in parallel as the bits of Python integers.
"""
import itertools
import sys
from collections import Counter
from math import prod

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print("ok   " + claim, flush=True)
    else:
        FAILS += 1
        print(f"FAIL {claim}: got {got}, expected {expected}", flush=True)


def is_power(b, l):
    while b % l == 0:
        b //= l
    return b == 1


def independent(a, b):
    """a^m = b^n only for m = n = 0 (a, b >= 2): the exponent vectors are not proportional"""
    primes = [p for p in range(2, max(a, b) + 1) if all(p % q for q in range(2, p)) and (a % p == 0 or b % p == 0)]

    def val(x, p):
        k = 0
        while x % p == 0:
            x //= p
            k += 1
        return k

    va, vb = [val(a, p) for p in primes], [val(b, p) for p in primes]
    return any(va[i] * vb[j] != va[j] * vb[i] for i in range(len(primes)) for j in range(i))


# ------------------------------------------------------------------ section 0
def section_0():
    """all rules on {0,1,2}^Z with window {0,1}, scales b <= 9"""
    top, patterns, violations = 9, Counter(), 0
    for f in itertools.product(range(3), repeat=9):
        scales = [1]
        for b in range(2, top + 1):
            for x0, x1 in itertools.product(range(3), repeat=2):
                row, want = [x0] * b + [x1] * b, f[3 * x0 + x1]
                for _ in range(b):
                    row = [f[3 * p + q] for p, q in zip(row, row[1:])]
                if row != [want] * b:
                    break
            else:
                scales.append(b)
        s = set(scales)
        patterns[tuple(scales)] += 1
        for b in s:
            for c in range(1, top // b + 1):
                violations += (c in s) != (b * c in s)
    check("0  all 19683 ternary rules with window 2: for b in S(F), c in S(F) iff bc in S(F) (bc <= 9)", violations, 0)
    check("0  scale sets seen up to 9: {1}, powers of 2, powers of 3, odd, 1 mod 3, all", set(patterns),
          {(1,), (1, 2, 4, 8), (1, 3, 9), (1, 3, 5, 7, 9), (1, 4, 7), tuple(range(1, 10))})


# ------------------------------------------------------------------ section A
def law_union(N, b, d):
    """(inclusion, equality) of bN + C_b and N + ... + N + C_b; point sets are encoded as bit masks"""
    lo = min(min(v) for v in N)
    N = [tuple(x - lo for x in v) for v in N]               # a shift does not change the law
    base = b * (max(max(v) for v in N) + 1) + 1
    enc = lambda v: sum(x * base ** i for i, x in enumerate(v))
    cube = sum(1 << enc(c) for c in itertools.product(range(b), repeat=d))
    left = cube
    for _ in range(b):
        out = 0
        for v in N:
            out |= left << enc(v)
        left = out
    right = 0
    for v in N:
        right |= cube << (b * enc(v))
    return right & ~left == 0, left == right


def is_box(N):
    sides = [max(c) - min(c) + 1 for c in zip(*N)]
    return prod(sides) == len(N)


def subsets(cells):
    for m in range(1, 1 << len(cells)):
        yield [c for i, c in enumerate(cells) if m >> i & 1]


def section_A():
    line = [(i,) for i in range(8)]
    for name, d, cells, scales, boxes in (
            ("{0..7}", 1, line, (2, 3, 4, 5, 7), 36),
            ("{-1,0,1}^2", 2, list(itertools.product((-1, 0, 1), repeat=2)), (2, 3), 36),
            ("{0,1}x{0..3}", 2, list(itertools.product(range(2), range(4))), (2, 3, 4), 30),
            ("{0,1}^3", 3, list(itertools.product((0, 1), repeat=3)), (2, 3), 27)):
        for b in scales:
            total = exact = good = 0
            for N in subsets(cells):
                inc, eq = law_union(N, b, d)
                total += 1
                exact += eq
                good += inc and eq == is_box(N)
            check(f"A  b={b}: {total} nonempty N in {name}, law iff N is a box ({boxes} boxes), coarse always inside fine",
                  (exact, good), (boxes, total))
    count = good = 0                                         # N = finite part + half line, compared below a cutoff
    for K in range(1, 8):
        for m in range(1 << K):
            for b in (2, 3):
                cut = 2 * b * (K + 3)
                full = (1 << cut) - 1
                N = [i for i in range(cut) if i >= K or m >> i & 1]
                left = (1 << b) - 1
                for _ in range(b):
                    left = sum_masks(left, N) & full
                right = sum_masks((1 << b) - 1, [b * v for v in N]) & full
                interval = all(i >= K or m >> i & 1 for i in range(min(N), K))
                count += 1
                good += (left == right) == interval
    check("A  508 cases with infinite N (finite set plus half-line, b = 2, 3): law iff N is an interval", (count, good), (508, 508))


def sum_masks(mask, shifts):
    out = 0
    for s in shifts:
        out |= mask << s
    return out


# ------------------------------------------------------------------ section B
def convolve(p, q, ring):
    add, mult = ring
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, c in enumerate(q):
                if c:
                    out[i + j] = add(out[i + j], mult(a, c))
    return out


def poly_power(p, b, ring):
    out = p
    for _ in range(b - 1):
        out = convolve(out, p, ring)
    return out


def substitute(p, b):
    out = [0] * (b * (len(p) - 1) + 1)
    out[::b] = p
    return out


def satisfies(p, b, ring):
    return poly_power(p, b, ring) == substitute(p, b)


def modular(n):
    return (lambda a, c: (a + c) % n), (lambda a, c: a * c % n)


GF4 = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
FIELD4 = (lambda a, c: a ^ c), (lambda a, c: GF4[a][c])
INTEGERS = (lambda a, c: a + c), (lambda a, c: a * c)


def elt_power(c, b, ring):
    out = c
    for _ in range(b - 1):
        out = ring[1](out, c)
    return out


def predicted_prime_power(l, k, D, b):
    """Theorem B' for Z/l^k and polynomials of degree at most D, as a set of coefficient tuples"""
    n, ring = l ** k, modular(l ** k)
    if not is_power(b, l):
        out = {(0,) * (D + 1)}
        out |= {tuple(c * (i == a) for i in range(D + 1)) for a in range(D + 1) for c in range(1, n) if pow(c, b - 1, n) == 1}
        return out
    Q, out = l ** (k - 1), set()
    for g in itertools.product(range(n), repeat=D // Q + 1):
        h = {i: c for i, c in enumerate(poly_power(list(g), Q, ring)) if c}
        for a in range(-D, D + 1):
            if not h:
                out.add((0,) * (D + 1))
            elif min(h) + a >= 0 and max(h) + a <= D:
                out.add(tuple(h.get(i - a, 0) for i in range(D + 1)))
    return out


def section_B():
    for q, l, D, ring, scales in ((2, 2, 6, modular(2), (2, 3, 4, 5, 6)), (3, 3, 4, modular(3), (2, 3, 4, 5, 6)),
                                  (5, 5, 3, modular(5), (2, 3, 4, 5)), (4, 2, 3, FIELD4, (2, 3, 4, 6))):
        for b in scales:
            exact = good = 0
            for p in itertools.product(range(q), repeat=D + 1):
                e = satisfies(list(p), b, ring)
                pred = all(elt_power(c, b, ring) == c for c in p if c) and (is_power(b, l) or sum(map(bool, p)) <= 1)
                exact += e
                good += e == pred
            check(f"B  F_{q}, b={b}: {q ** (D + 1)} polynomials of degree <= {D}, Theorem B predicts exactly the {exact} exact ones",
                  good, q ** (D + 1))
    for b in (2, 3, 4):
        good = 0
        for p in itertools.product(range(-2, 3), repeat=4):
            support = [c for c in p if c]
            pred = not support or (len(support) == 1 and support[0] ** (b - 1) == 1)
            good += satisfies(list(p), b, INTEGERS) == pred
        check(f"B  Z, b={b}: 625 polynomials with coefficients -2..2, exact iff 0 or c x^v with c^(b-1) = 1", good, 625)
    for l, k, D in ((2, 2, 5), (2, 3, 4), (3, 2, 3)):
        n = l ** k
        for b in (2, 3, 4):
            found = {p for p in itertools.product(range(n), repeat=D + 1) if satisfies(list(p), b, modular(n))}
            check(f"B' Z/{n}, b={b}: {n ** (D + 1)} polynomials of degree <= {D}, the {len(found)} exact ones are those of Theorem B'",
                  found == predicted_prime_power(l, k, D, b))
    for n, parts, D in ((6, ((2, 1), (3, 1)), 3), (12, ((2, 2), (3, 1)), 2)):
        for b in (2, 3, 4, 5):
            pred = [(l ** k, predicted_prime_power(l, k, D, b)) for l, k in parts]
            good = all(satisfies(list(p), b, modular(n)) == all(tuple(c % m for c in p) in S for m, S in pred)
                       for p in itertools.product(range(n), repeat=D + 1))
            check(f"B' Z/{n}, b={b}: {n ** (D + 1)} polynomials of degree <= {D}, exact iff exact modulo each prime power", good)
    check("B' Z/4, b=2: 1 + 2x + x^2 satisfies the law, 1 + x does not",
          (satisfies([1, 2, 1], 2, modular(4)), satisfies([1, 1], 2, modular(4))), (True, False))


# ------------------------------------------------------------------ sections C and E: all rules at once
class AllRules:
    """bit r of every integer refers to the rule whose value on input number t is bit t of r"""

    def __init__(self, inputs):
        self.inputs = inputs
        self.size = 1 << (1 << inputs)
        self.full = (1 << self.size) - 1
        self.table = []
        for t in range(1 << inputs):
            block = ((1 << (1 << t)) - 1) << (1 << t)        # 2^t zeros, then 2^t ones
            width = 2 << t
            while width < self.size:
                block |= block << width
                width *= 2
            self.table.append(block)

    def value(self, cells):
        """value of every rule on the inputs given by the bit-parallel cells"""
        level = self.table
        for c in cells:                                      # Shannon expansion, input 0 first
            nc = self.full ^ c
            level = [(level[i] & nc) | (level[i + 1] & c) for i in range(0, len(level), 2)]
        return level[0]

    def bits(self, mask):
        s = bin(mask)[:1:-1]
        return {i for i, ch in enumerate(s) if ch == "1"}


def exact_on_line(R, b):
    """mask of the rules on window {0..k-1} that satisfy the law at b; k coarse cells determine a block"""
    k, good = R.inputs, R.full
    for pattern in range(1 << k):
        row = [R.full * (pattern >> (i // b) & 1) for i in range(b * k)]
        for _ in range(b):
            row = [R.value(row[i:i + k]) for i in range(len(row) - k + 1)]
        want = R.table[pattern]
        for cell in row:
            good &= R.full ^ cell ^ want
    return good


def truth_table(k, f):
    return sum(int(bool(f([t >> j & 1 for j in range(k)]))) << t for t in range(1 << k))


def interval_rules(k):
    out = {0, (1 << (1 << k)) - 1}
    for a in range(k):
        for c in range(a, k):
            out |= {truth_table(k, lambda v: any(v[a:c + 1])), truth_table(k, lambda v: all(v[a:c + 1]))}
    return out


def negated_shifts(k):
    return {truth_table(k, lambda v: 1 - v[a]) for a in range(k)}


def exact_single(f, k, b):
    for pattern in itertools.product((0, 1), repeat=k):
        row = [pattern[i // b] for i in range(b * k)]
        for _ in range(b):
            row = [f(row[i:i + k]) for i in range(len(row) - k + 1)]
        if set(row) != {f(list(pattern))}:
            return False
    return True


def affine_rules(k):
    return {truth_table(k, lambda v: (s + sum(v[j] for j in range(k) if m >> j & 1)) % 2) for m in range(1 << k) for s in (0, 1)}


def search_rules(k, scales):
    """all rules on k inputs that are exact at every given scale, without listing the 2^(2^k) rules:
    evolve the inflated patterns with a partial table and branch on an entry when it is first needed"""
    cases = [(b, p) for b in scales for p in range(1 << k)]
    cases.sort(key=lambda c: (sum((c[1] >> i ^ c[1] >> i + 1) & 1 for i in range(k - 1)), c))
    table, found = [None] * (1 << k), []

    def evolve(b, p):
        """-1 if the law holds for this pattern, -2 if it fails, else the number of an unset entry"""
        row = [p >> (i // b) & 1 for i in range(b * k)]
        for _ in range(b):
            w, new = sum(row[i] << (i + 1) for i in range(k - 1)), []
            for x in row[k - 1:]:
                w = w >> 1 | x << (k - 1)
                if table[w] is None:
                    return w
                new.append(table[w])
            row = new
        if table[p] is None:
            return p if min(row) == max(row) else -2
        return -1 if min(row) == max(row) == table[p] else -2

    def branch(at):
        while at < len(cases):
            t = evolve(*cases[at])
            if t == -2:
                return
            if t == -1:
                at += 1
                continue
            for value in (0, 1):
                table[t] = value
                branch(at)
            table[t] = None
            return
        found.append(sum(x << i for i, x in enumerate(table)))      # every entry p was needed in case p

    branch(0)
    return set(found)


def section_C():
    scales = range(2, 11)
    for k, counts in ((1, (3, 1, 0)), (2, (6, 2, 2)), (3, (11, 3, 7)), (4, (18, 4, 20))):
        R = AllRules(k)
        exact = {b: R.bits(exact_on_line(R, b)) for b in scales}
        by_scales = {}
        for r in set().union(*exact.values()):
            by_scales.setdefault(tuple(b for b in scales if r in exact[b]), set()).add(r)
        every, odd, two = (by_scales.get(s, set()) for s in (tuple(scales), (3, 5, 7, 9), (2, 4, 8)))
        check(f"C  window {k}, all {R.size} rules, b = 2..10: rules exact at all / odd / 2-power scales only",
              (len(every), len(odd), len(two)), counts)
        check(f"C  window {k}: no other nonempty scale set occurs", set(by_scales) <= {tuple(scales), (3, 5, 7, 9), (2, 4, 8)})
        check(f"C  window {k}: exact at all scales = constants and interval OR/AND; at odd scales only = negated shifts",
              (every, odd), (interval_rules(k), negated_shifts(k)))
        good = all(exact[b] & exact[c] == interval_rules(k) | (negated_shifts(k) if b % 2 and c % 2 else set())
                   for b, c in itertools.combinations(scales, 2) if independent(b, c))
        check(f"C  window {k}: every pair of multiplicatively independent b, c <= 10 leaves exactly the list of Theorem C", good)
        if k == 4:
            check("C  window 4: exactly two rules are exact at 2, 4, 8 only and are not affine over F_2", two - affine_rules(4), {20874, 44661})
            check("C  window 4: the branching search at b = 2 and at b = 3 returns the same rules as the full enumeration",
                  (search_rules(4, (2,)), search_rules(4, (3,))), (exact[2], exact[3]))
    for k, n in ((5, 27), (6, 38), (7, 51)):
        found = search_rules(k, (2, 3))
        check(f"C  window {k}, all 2^{1 << k} rules by branching: exact at b = 2 and 3 are the {n} of Theorem C.1",
              (len(found), found), (n, interval_rules(k)))
    for k, n in ((5, 32), (6, 44)):
        found = search_rules(k, (3,))
        check(f"C  window {k}: exact at b = 3 are the same rules and the {k} negated shifts, {n} in all",
              (len(found), found), (n, interval_rules(k) | negated_shifts(k)))
    for k, n, rest in ((5, 76, 8), (6, 158, 32)):
        found = search_rules(k, (2,))
        check(f"C  window {k}: {n} rules are exact at b = 2; {rest} are neither affine over F_2 nor in Theorem C.1",
              (len(found), len(found - affine_rules(k) - interval_rules(k))), (n, rest))
    one_wall = lambda v: int(sum(p != q for p, q in zip(v, v[1:])) == 1)
    check("C  rule 20874 is 'exactly one change of value among four consecutive cells'; 44661 is its negation",
          (truth_table(4, one_wall), truth_table(4, lambda v: 1 - one_wall(v))), (20874, 44661))
    check("C  rule 20874 is exact at b = 2, 4, 8, 16 and at no other 2 <= b <= 17",
          [b for b in range(2, 18) if exact_single(one_wall, 4, b)], [2, 4, 8, 16])


# ------------------------------------------------------------------ section D
def nested(cells, shape, sides, order, quantifier):
    """apply Q_{axis order[0]} ... Q_{axis order[-1]}; cells are bit-parallel over coarse patterns"""
    for a in reversed(order):
        new = tuple(s - sides[a] + 1 if i == a else s for i, s in enumerate(shape))
        out = {}
        for v in itertools.product(*map(range, new)):
            line = [cells[v[:a] + (v[a] + t,) + v[a + 1:]] for t in range(sides[a])]
            acc = line[0]
            for x in line[1:]:
                acc = acc | x if quantifier[a] else acc & x
            out[v] = acc
        cells, shape = out, new
    return cells, shape


def section_D():
    def test(sides, order, quantifier, b):
        d, m = len(sides), prod(sides)
        coarse = {}
        for i, v in enumerate(itertools.product(*map(range, sides))):
            width = 1 << i                                   # bit P of coarse[v] is bit i of the pattern number P
            block = ((1 << width) - 1) << width
            while 2 * width < 1 << m:
                block |= block << (2 * width)
                width *= 2
            coarse[v] = block & ((1 << (1 << m)) - 1)
        want = nested(coarse, sides, sides, order, quantifier)[0][(0,) * d]
        shape = tuple(b * s for s in sides)
        cells = {v: coarse[tuple(x // b for x in v)] for v in itertools.product(*map(range, shape))}
        for _ in range(b):
            cells, shape = nested(cells, shape, sides, order, quantifier)
        exact = shape == (b,) * d and all(x == want for x in cells.values())
        axes = [a for a in order if sides[a] > 1]
        first = len(list(itertools.takewhile(lambda a: quantifier[a] == quantifier[axes[0]], axes)))
        return exact, all(sides[a] == 2 for a in axes[first:])

    families = (("d=1, sides 1..5, b = 2..5", 1, [(s,) for s in range(1, 6)], (2, 3, 4, 5)),
                ("d=2, sides 1..3, b = 2, 3, 4", 2, list(itertools.product((1, 2, 3), repeat=2)), (2, 3, 4)),
                ("d=2, sides (2,4), (4,2), (3,4), b = 2, 3", 2, [(2, 4), (4, 2), (3, 4)], (2, 3)),
                ("d=3, sides 1..2, b = 2, 3", 3, list(itertools.product((1, 2), repeat=3)), (2, 3)),
                ("d=3, sides (3,2,2), (2,3,2), (2,2,3), b = 2", 3, [(3, 2, 2), (2, 3, 2), (2, 2, 3)], (2,)))
    for (name, d, windows, scales), (n_exact, n_all) in zip(families, ((40, 40), (192, 216), (32, 48), (768, 768), (84, 144))):
        exact = total = good = 0
        for sides in windows:
            for order in itertools.permutations(range(d)):
                for quantifier in itertools.product((0, 1), repeat=d):
                    for b in scales:
                        got, pred = test(sides, order, quantifier, b)
                        total += 1
                        exact += got
                        good += got == pred
        check(f"D  {name}: criterion of Theorem D right in all {n_all} cases, {n_exact} of them exact", (total, good, exact), (n_all, n_all, n_exact))


# ------------------------------------------------------------------ section E
def exact_on_plane(R, b):
    good = R.full
    for pattern in range(16):
        n = 2 * b
        grid = [[R.full * (pattern >> (u // b + 2 * (v // b)) & 1) for v in range(n)] for u in range(n)]
        for _ in range(b):
            n -= 1
            grid = [[R.value((grid[u][v], grid[u + 1][v], grid[u][v + 1], grid[u + 1][v + 1])) for v in range(n)] for u in range(n)]
        want = R.table[pattern]
        for line in grid:
            for cell in line:
                good &= R.full ^ cell ^ want
    return good


def section_E():
    R = AllRules(4)
    t = lambda f: truth_table(4, lambda v: f(*v))
    listed = {0, 65535}
    for cells in ((0,), (1,), (2,), (3,), (0, 1), (2, 3), (0, 2), (1, 3), (0, 1, 2, 3)):
        listed |= {t(lambda *v: any(v[i] for i in cells)), t(lambda *v: all(v[i] for i in cells))}
    extra = (lambda a, b, c, d: 0, lambda a, b, c, d: b & c, lambda a, b, c, d: a & d, lambda a, b, c, d: b & c | a & d)
    listed |= {t(lambda a, b, c, d: a & c | b & d | g(a, b, c, d)) for g in extra}
    listed |= {t(lambda a, b, c, d: a & b | c & d | g(a, b, c, d)) for g in extra}
    check("E  the list of Theorem E has 24 different rules", len(listed), 24)
    exact = {b: R.bits(exact_on_plane(R, b)) for b in range(2, 8)}
    check("E  all 65536 rules: numbers exact at b = 2, 3, 4, 5, 6, 7", [len(exact[b]) for b in range(2, 8)], [294, 28, 294, 28, 24, 28])
    check("E  the rules exact at b = 2 and b = 3 are the 24 listed ones", exact[2] & exact[3], listed)
    check("E  the 24 listed rules are exact at every b = 2..7", all(listed <= exact[b] for b in exact))
    check("E  the rules exact at b = 3 and b = 5 are the 24 and the 4 negated shifts", exact[3] & exact[5], listed | negated_shifts(4))
    good = True                                              # closed forms used in the sufficiency proof
    for b in range(1, 9):
        span = range(-3 * b - 2, 5 * b + 2)
        step = lambda S: {(u, v) for u in span for v in span if ((u, v) in S and (u, v + 1) in S)
                          or ((u + 1, v) in S and (u + 1, v + 1) in S) or ((u + 1, v) in S and (u, v + 1) in S)}
        one = {(u, v) for u in span for v in span if (u >= b) != (v >= b)}
        two = {(u, v) for u in span for v in span if (u >= b) == (v >= b)}
        window = [(u, v) for u in range(-2 * b, 3 * b) for v in range(-2 * b, 3 * b)]
        for s in range(b + 1):
            m = b - s
            for u, v in window:
                good &= ((u, v) in one) == ((v >= b and u < b) or (m <= v < b and m <= u < b) or (v < m and u >= m))
                good &= ((u, v) in two) == ((v >= b and u >= m) or (v < m and u < b))
            one, two = step(one), step(two)
    check("E  closed forms E_t and H_t for ac or bd or bc on quadrants, b = 1..8, t = 0..b", good)


# ------------------------------------------------------------------ section F
def section_F():
    for d in (1, 2, 3):
        shells = [[v for v in itertools.product((-1, 0, 1), repeat=d) if sum(map(abs, v)) == k] for k in range(d + 1)]
        for b in (2, 3):
            exact = [tuple(ks) for r in range(1, d + 2) for ks in itertools.combinations(range(d + 1), r)
                     if law_union([v for k in ks for v in shells[k]], b, d)[1]]
            check(f"F  d={d}, b={b}: of the {2 ** (d + 1) - 1} nonempty cube-symmetric N in {{-1,0,1}}^d only the centre and the full cube are exact",
                  exact, [(0,), tuple(range(d + 1))])
    # weak form: a block counts as lit when all its cells are lit.  Let every coarse cell at a distance
    # of more than r from the cell 0 be lit.  Then 0 stays dark for r coarse steps, so the law requires
    # that some cell c of block 0 is out of reach of the lit blocks for r*b fine steps.
    for d, r, top, expected in ((2, 1, 6, [3, 5]), (2, 2, 6, [3, 5]), (2, 3, 6, [3, 5]), (3, 1, 6, [3, 5]), (3, 2, 5, [])):
        holds = []
        for b in range(2, top + 1):
            reach = [v for v in itertools.product(range(-r * b, r * b + 1), repeat=d) if sum(map(abs, v)) <= r * b]
            if any(all(sum(abs((x + y) // b) for x, y in zip(c, v)) <= r for v in reach) for c in itertools.product(range(b), repeat=d)):
                holds.append(b)
        what = "the odd b" if expected else "no b"
        check(f"F  d={d}: read by full blocks only, {r} coarse face-neighbour step{'s' * (r > 1)} reproduced exactly for {what} (2 <= b <= {top})",
              holds, expected)


if __name__ == "__main__":
    for section in (section_0, section_A, section_B, section_C, section_D, section_E, section_F):
        section()
    print(f"{CHECKS} checks, {FAILS} failures")
    sys.exit(1 if FAILS else 0)
