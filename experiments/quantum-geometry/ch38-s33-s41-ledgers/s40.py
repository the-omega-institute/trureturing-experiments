"""Replay of the finite exact claims in section 38.40 (OQRC and the OQR-64 register views).

Checks the hand-derived / NUM statements of the section by exhaustive finite computation:
the sizes, ranks and fibres of the bare tensor types B1, B2, B3 and the projection
pi_macro; the boolean cross product and the Walsh shells; the 8m+l index facts; the
prime-exponent quotient machine examples (commuting and non-commuting rule pairs, the
9-step carry-free addition); the PrimeZeck64 encoding of [2,2,0,1]; the even-parity CNF
counts and the n = 6 Posit[X] witness table; the det/perm row-elimination example; the
32-clause planted 3-CNF landscape around 42 and 21; and the OQR-64 layout counts.
The two Lean-anchored theorem boxes are out of scope.

Run:
    python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s40.py
"""

import itertools
import sys
from collections import Counter
from fractions import Fraction

FAILURES = 0
CHECKS = 0


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


# ---------------------------------------------------------------------------
# Part 1. The bare tensor algebra K_{2,3}
# ---------------------------------------------------------------------------

BOOL = (0, 1)


def t3(values):
    """T_3(A) = A_x x A_y x A_z as a list of triples."""
    return list(itertools.product(values, repeat=3))


def upsilon(triple_of_pairs):
    """Equation (38.40.1): ((a_x,b_x),(a_y,b_y),(a_z,b_z)) -> ((a_x,a_y,a_z),(b_x,b_y,b_z))."""
    (ax, bx), (ay, by), (az, bz) = triple_of_pairs
    return ((ax, ay, az), (bx, by, bz))


def flatten_bits(obj):
    if isinstance(obj, tuple):
        out = []
        for part in obj:
            out.extend(flatten_bits(part))
        return out
    return [obj]


def check_upsilon(name, a_values, b_values, expected_size):
    pairs = list(itertools.product(a_values, b_values))
    domain = t3(pairs)
    images = [upsilon(x) for x in domain]
    check("§38.40 |T3(A x B)| for %s" % name, len(domain), expected_size)
    check("§38.40 Upsilon injective for %s" % name, len(set(images)), expected_size)
    codomain = set(itertools.product(t3(a_values), t3(b_values)))
    check("§38.40 Upsilon onto T3(A) x T3(B) for %s" % name, set(images) == codomain, True)
    # Pure rewiring: the multiset of bit values is unchanged.
    preserved = all(sorted(flatten_bits(x)) == sorted(flatten_bits(upsilon(x))) for x in domain)
    check("§38.40 Upsilon only rewires bits for %s" % name, preserved, True)


B1 = t3(BOOL)
check("§38.40 |B1| = 2^3 = 8", len(B1), 8)
check_upsilon("B2 = T3(B x B)", BOOL, BOOL, 64)
check_upsilon("B3 = T3(B1 x B)", B1, BOOL, 4096)


def cross(u, v):
    """Boolean cross product: (u x v)_x = (u_y & v_z) ^ (u_z & v_y), and cyclic."""
    ux, uy, uz = u
    vx, vy, vz = v
    return ((uy & vz) ^ (uz & vy), (uz & vx) ^ (ux & vz), (ux & vy) ^ (uy & vx))


EX, EY, EZ = (1, 0, 0), (0, 1, 0), (0, 0, 1)
check("§38.40 e_x x e_y = e_z", cross(EX, EY), EZ)
check("§38.40 e_y x e_z = e_x (cyclic)", cross(EY, EZ), EX)
check("§38.40 e_z x e_x = e_y (cyclic)", cross(EZ, EX), EY)


def rotate(u):
    return (u[1], u[2], u[0])


cyclic_ok = all(cross(rotate(u), rotate(v)) == rotate(cross(u, v)) for u in B1 for v in B1)
check("§38.40 cross product is cyclically symmetric on all 64 pairs", cyclic_ok, True)
self_zero = sum(1 for u in B1 if cross(u, u) == (0, 0, 0))
check("§38.40 u x u = 0 for all 8 states", self_zero, 8)


def walsh(s, u):
    return -1 if sum(a & b for a, b in zip(s, u)) % 2 else 1


gram_ok = all(
    sum(walsh(s, u) * walsh(t, u) for u in B1) == (8 if s == t else 0) for s in B1 for t in B1
)
check("§38.40 8x8 Walsh-Hadamard characters are orthogonal", gram_ok, True)
shells = [sum(1 for s in B1 if sum(s) == k) for k in range(4)]
check("§38.40 Walsh shells 1 + 3 + 3 + 1", shells, [1, 3, 3, 1])


# B2 as 8x8 board, flat index 8m + l (m = macro / out row, l = micro / in column).
def idx(m, l):
    return 8 * m + l


def bits3(b2, b1, b0):
    return 4 * b2 + 2 * b1 + b0


check("§38.40 (101_2, 010_2) -> 42", idx(bits3(1, 0, 1), bits3(0, 1, 0)), 42)
check("§38.40 (010_2, 101_2) -> 21", idx(bits3(0, 1, 0), bits3(1, 0, 1)), 21)
diag = {(u, u) for u in B1}
check("§38.40 diagonal of B2 has 8 elements", len(diag), 8)
check("§38.40 complement of diagonal has 56 elements", 64 - len(diag), 56)
flip_ok = all(divmod(idx(m, 7) ^ 1, 8) == (m, 6) for m in range(8))
check("§38.40 (m,111) with l xor 1 -> (m,110) for all m", flip_ok, True)
carry_ok = all(divmod(idx(m, 7) + 1, 8) == (m + 1, 0) for m in range(7))
check("§38.40 flat index +1 on (m,111) gives (m+1,000) for 0 <= m < 7", carry_ok, True)


def rank_f2(rows):
    """Rank over F_2 of a list of integer bitmasks (Gaussian elimination)."""
    rows = list(rows)
    rank = 0
    width = max((r.bit_length() for r in rows), default=0)
    for col in range(width):
        pivot = None
        for i in range(rank, len(rows)):
            if (rows[i] >> col) & 1:
                pivot = i
                break
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(len(rows)):
            if i != rank and (rows[i] >> col) & 1:
                rows[i] ^= rows[rank]
        rank += 1
    return rank


# pi_macro : B3 = T3(B1 x B) -> B1 keeps the B component of each of the three axes.
# Two bit layouts are checked (the claims do not depend on the layout):
#   "axis-major": axis k uses bits 4k..4k+3, bit 4k+3 is its B component;
#   "split":      bits 0..8 hold T3(B1), bits 9..11 hold the three B components.
LAYOUTS = {
    "axis-major": [4 * k + 3 for k in range(3)],
    "split": [9 + k for k in range(3)],
}

for layout, macro_bits in LAYOUTS.items():
    rows = [1 << b for b in macro_bits]  # matrix rows of the linear map F_2^12 -> F_2^3

    def pi_macro(s, macro_bits=macro_bits):
        return tuple((s >> b) & 1 for b in macro_bits)

    rank = rank_f2(rows)
    check("§38.40 rank_F2(pi_macro) = 3 [%s]" % layout, rank, 3)
    kernel = sum(1 for s in range(4096) if pi_macro(s) == (0, 0, 0))
    nullity = kernel.bit_length() - 1
    check("§38.40 |ker pi_macro| = 2^9 [%s]" % layout, kernel, 512)
    check("§38.40 nullity(pi_macro) = 9, rank + nullity = 12 [%s]" % layout, (nullity, rank + nullity), (9, 12))
    linear = all(
        pi_macro(s ^ t) == tuple(a ^ b for a, b in zip(pi_macro(s), pi_macro(t)))
        for s in range(0, 4096, 37) for t in range(4096)
    )
    check("§38.40 pi_macro is F2-linear (s over every 37th word, t all) [%s]" % layout, linear, True)
    fibres = Counter(pi_macro(s) for s in range(4096))
    check("§38.40 pi_macro onto: 8 fibres [%s]" % layout, len(fibres), 8)
    check("§38.40 every fibre has 512 states [%s]" % layout, set(fibres.values()), {512})

check("§38.40 4096 = 8 x 512", 8 * 512, 2 ** 12)


# ---------------------------------------------------------------------------
# Part 2. The quotient-remainder machine M_QR
# ---------------------------------------------------------------------------

PRIMES = [2, 3, 5, 7, 11, 13]


def exponents(n, k):
    vec = []
    for p in PRIMES[:k]:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        vec.append(e)
    return vec


def rule(text, k):
    f = Fraction(text)
    return (exponents(f.numerator, k), exponents(f.denominator, k))


def ready(r, s):
    return all(si >= di for si, di in zip(s, r[1]))


def apply_rule(r, s):
    """T_r: fire r if ready (s - d + a), else return s unchanged."""
    a, d = r
    if ready(r, s):
        return [si - di + ai for si, ai, di in zip(s, a, d)]
    return list(s)


REG0 = [2, 2, 0, 1]
TA, TB, TC = rule("5/2", 4), rule("7/3", 4), rule("3/5", 4)
check("§38.40 T_A = 5/2 has vector [-1,0,+1,0]",
      [a - d for a, d in zip(*TA)], [-1, 0, 1, 0])
check("§38.40 T_B = 7/3 has vector [0,-1,0,+1]",
      [a - d for a, d in zip(*TB)], [0, -1, 0, 1])
check("§38.40 T_C = 3/5 has vector [0,+1,-1,0]",
      [a - d for a, d in zip(*TC)], [0, 1, -1, 0])
check("§38.40 T_B(T_A(reg0)) = [1,1,1,2]", apply_rule(TB, apply_rule(TA, REG0)), [1, 1, 1, 2])
check("§38.40 T_A(T_B(reg0)) = [1,1,1,2]", apply_rule(TA, apply_rule(TB, REG0)), [1, 1, 1, 2])
check("§38.40 T_A(reg0) = [1,2,1,1]", apply_rule(TA, REG0), [1, 2, 1, 1])
check("§38.40 T_C(T_A(reg0)) = [1,3,0,1]", apply_rule(TC, apply_rule(TA, REG0)), [1, 3, 0, 1])
check("§38.40 T_C not ready on reg0 (5-exponent 0)", ready(TC, REG0), False)
check("§38.40 T_A(T_C(reg0)) = [1,2,1,1]", apply_rule(TA, apply_rule(TC, REG0)), [1, 2, 1, 1])
check("§38.40 shared-prime orders differ", apply_rule(TC, apply_rule(TA, REG0)) != apply_rule(TA, apply_rule(TC, REG0)), True)


def support(r):
    return {i for i, (a, d) in enumerate(zip(*r)) if a > 0 or d > 0}


def all_reduced_rules(k, emax):
    """Rules (a, d) over k primes with exponents <= emax and a_i * d_i = 0 (reduced fraction)."""
    per_prime = [(a, d) for a in range(emax + 1) for d in range(emax + 1) if a * d == 0]
    for choice in itertools.product(per_prime, repeat=k):
        yield ([c[0] for c in choice], [c[1] for c in choice])


# Coprime-support commutation. Bounded box: 3 primes, exponents <= 2, states in {0..3}^3.
# Exhaustive inside this box only; this is a finite test of the general claim, not a proof.
rules3 = list(all_reduced_rules(3, 2))
states3 = [list(s) for s in itertools.product(range(4), repeat=3)]
pairs_tested = 0
commute_failures = 0
for r1 in rules3:
    for r2 in rules3:
        if support(r1) & support(r2):
            continue
        pairs_tested += 1
        for s in states3:
            if apply_rule(r2, apply_rule(r1, s)) != apply_rule(r1, apply_rule(r2, s)):
                commute_failures += 1
check("§38.40 disjoint-support rules commute (bounded box, %d pairs x 64 states)" % pairs_tested,
      commute_failures, 0)


def run_vector(program, s):
    """Priority-table semantics: fire the first ready rule; halt when none is ready."""
    s = list(s)
    trace = []
    while True:
        for j, r in enumerate(program):
            if ready(r, s):
                s = apply_rule(r, s)
                trace.append(j)
                break
        else:
            return s, trace


def run_integer(fractions, n):
    """Plain integer FRACTRAN, independent of the exponent-vector code."""
    steps = 0
    while True:
        for f in fractions:
            if (n * f).denominator == 1:
                n = int(n * f)
                steps += 1
                break
        else:
            return n, steps


ADD = [rule("5/2", 3), rule("5/3", 3)]
final, trace = run_vector(ADD, [4, 5, 0])
check("§38.40 Pi_add halts at [0,0,9]", final, [0, 0, 9])
check("§38.40 Pi_add takes 9 steps", len(trace), 9)
check("§38.40 Pi_add trace = four 5/2 then five 5/3", trace, [0] * 4 + [1] * 5)
check("§38.40 addInit = 2^4 * 3^5 = 3888", 2 ** 4 * 3 ** 5, 3888)
n_final, n_steps = run_integer([Fraction(5, 2), Fraction(5, 3)], 3888)
check("§38.40 integer FRACTRAN 3888 -> 5^9 in 9 steps", (n_final, n_steps), (1953125, 9))


# PrimeZeck64. Convention (from 38.39.3): Fibonacci F_1 = F_2 = 1, F_3 = 2, F_4 = 3, ...
# Each exponent e is shifted to m = e + 1, written as its Zeckendorf digits LSB-first
# starting at F_2, then a terminator bit 1 (so each field ends in "11"). Trailing zero
# exponents are omitted. Primes in order 2, 3, 5, 7, ...
FIB = [1, 2]  # FIB[j] = F_{j+2}
while FIB[-1] < 10 ** 6:
    FIB.append(FIB[-1] + FIB[-2])


def zeckendorf_lsb(m):
    digits = [0] * len(FIB)
    for j in range(len(FIB) - 1, -1, -1):
        if FIB[j] <= m:
            digits[j] = 1
            m -= FIB[j]
    while digits and digits[-1] == 0:
        digits.pop()
    return digits


def encode_field(e):
    return "".join(str(b) for b in zeckendorf_lsb(e + 1)) + "1"


def encode_pz64(vec):
    vec = list(vec)
    while vec and vec[-1] == 0:
        vec.pop()
    return "".join(encode_field(e) for e in vec)


def decode_pz64(stream):
    """Read each field up to its first '11', drop the terminator, subtract 1."""
    out = []
    field = []
    for ch in stream:
        bit = int(ch)
        if bit == 1 and field and field[-1] == 1:
            out.append(sum(FIB[j] for j, b in enumerate(field) if b) - 1)
            field = []
        else:
            field.append(bit)
    if field:
        raise ValueError("dangling field")
    return out


def length_formula(vec):
    return sum(len(zeckendorf_lsb(e + 1)) + 1 for e in vec)


check("§38.40 shifted reg0 = [3,3,1,2]", [e + 1 for e in REG0], [3, 3, 1, 2])
check("§38.40 Zeckendorf: 3 = F_4", zeckendorf_lsb(3), [0, 0, 1])
check("§38.40 Zeckendorf: 1 = F_2", zeckendorf_lsb(1), [1])
check("§38.40 Zeckendorf: 2 = F_3", zeckendorf_lsb(2), [0, 1])
check("§38.40 PrimeZeck64 fields of reg0", [encode_field(e) for e in REG0], ["0011", "0011", "11", "011"])
stream = encode_pz64(REG0)
check("§38.40 PrimeZeck64(reg0) = 0011001111011", stream, "0011001111011")
check("§38.40 PrimeZeck64(reg0) has 13 bits", len(stream), 13)
check("§38.40 L(s) formula gives 13 for reg0", length_formula(REG0), 13)
payload = sum(len(zeckendorf_lsb(e + 1)) for e in REG0)
check("§38.40 payload 9 + 4 terminator bits", (payload, len(REG0)), (9, 4))
check("§38.40 13 <= 64 fits one word", len(stream) <= 64, True)
check("§38.40 decode(0011001111011) = [2,2,0,1]", decode_pz64("0011001111011"), [2, 2, 0, 1])
# Bounded-box round trip: all vectors of length <= 4 with entries <= 6, last entry nonzero.
roundtrip_bad = 0
for k in range(1, 5):
    for vec in itertools.product(range(7), repeat=k):
        if vec[-1] == 0:
            continue
        if decode_pz64(encode_pz64(vec)) != list(vec):
            roundtrip_bad += 1
check("§38.40 PrimeZeck64 round trip on bounded box (len <= 4, entries <= 6)", roundtrip_bad, 0)


# ---------------------------------------------------------------------------
# Part 3. Posit[X] parity compression, det vs perm, 32-clause moat
# ---------------------------------------------------------------------------

def odd_words(n):
    return sum(1 for w in range(2 ** n) if bin(w).count("1") % 2 == 1)


def parity_implicates_all_full_width(n):
    """Every clause implied by even parity on n vars has width n (exhaustive over 3^n clauses).

    Hence each clause of a variable-free CNF excludes exactly one odd word and the CNF
    needs one clause per odd word."""
    for clause in itertools.product((None, 0, 1), repeat=n):
        fixed = [(i, v) for i, v in enumerate(clause) if v is not None]
        if not fixed:
            continue
        free = [i for i in range(n) if clause[i] is None]
        implicate = True
        for completion in itertools.product((0, 1), repeat=len(free)):
            x = list(clause)
            for i, b in zip(free, completion):
                x[i] = b
            if sum(x) % 2 == 0:  # an even word falsifies the clause
                implicate = False
                break
        if implicate and free:
            return False
    return True


check("§38.40 native parity CNF n=6: 2^(n-1) = 32 odd words", odd_words(6), 32)
check("§38.40 native parity CNF n=12: 2^(n-1) = 2048 odd words", odd_words(12), 2048)
for n in range(2, 7):
    check("§38.40 parity implicates are full width, n=%d" % n, parity_implicates_all_full_width(n), True)


# Clause = list of signed literals over variable numbers (positive = true literal).
# Tseitin convention for o <-> a xor b: four 3-literal clauses.
def xor_gate(o, a, b):
    return [[-o, a, b], [-o, -a, -b], [o, -a, b], [o, a, -b]]


def gate_clauses(n):
    """Variables: w_i -> i+1, X_k -> n+k (1 <= k <= n-2)."""
    w = lambda i: i + 1
    x = lambda k: n + k
    clauses = xor_gate(x(1), w(0), w(1))
    for k in range(2, n - 1):
        clauses += xor_gate(x(k), x(k - 1), w(k))
    return clauses


def final_clauses(n):
    return [[-(n + n - 2), n], [n + n - 2, -n]]  # X_{n-2} <-> w_{n-1}


def satisfied(clauses, value):
    return all(any(value[abs(l)] == (1 if l > 0 else 0) for l in c) for c in clauses)


gate_table = sorted(
    (o, a, b) for o, a, b in itertools.product(BOOL, repeat=3)
    if satisfied(xor_gate(1, 2, 3), {1: o, 2: a, 3: b})
)
check("§38.40 XOR gate clauses accept exactly o = a xor b",
      gate_table, sorted((a ^ b, a, b) for a in BOOL for b in BOOL))

for n, expected in ((6, 18), (12, 42)):
    total = len(gate_clauses(n)) + len(final_clauses(n))
    check("§38.40 Posit[X] CNF n=%d has 4(n-2)+2 = %d clauses" % (n, expected), total, expected)

# n = 6: exhaustive over 64 words and all 16 four-bit xMasks.
n = 6
gates6 = gate_clauses(n)
full6 = gates6 + final_clauses(n)
gate_witnesses = Counter()
table = Counter()
for word in range(64):
    value = {i + 1: (word >> i) & 1 for i in range(n)}
    gw = 0
    fw = 0
    for xmask in range(16):
        for k in range(1, n - 1):
            value[n + k] = (xmask >> (k - 1)) & 1
        if satisfied(gates6, value):
            gw += 1
        if satisfied(full6, value):
            fw += 1
    gate_witnesses[gw] += 1
    parity = bin(word).count("1") % 2
    table[("even" if parity == 0 else "odd", fw)] += 1
check("§38.40 n=6 prefix gates fix a unique X for every word", dict(gate_witnesses), {1: 64})
check("§38.40 n=6 even words: 32 with exactly 1 witness", table[("even", 1)], 32)
check("§38.40 n=6 odd words: 32 with 0 witnesses", table[("odd", 0)], 32)
equiv = table[("even", 1)] + table[("odd", 0)]
check("§38.40 n=6 Posit[X] equivalence 64/64", equiv, 64)

# n = 12: the gates force X; check acceptance with the forced X equals even parity.
n = 12
full12 = gate_clauses(n) + final_clauses(n)
mismatch = 0
for word in range(4096):
    value = {i + 1: (word >> i) & 1 for i in range(n)}
    acc = value[1] ^ value[2]
    value[n + 1] = acc
    for k in range(2, n - 1):
        acc ^= value[k + 1]
        value[n + k] = acc
    if satisfied(full12, value) != (bin(word).count("1") % 2 == 0):
        mismatch += 1
check("§38.40 n=12 extended CNF with forced X accepts exactly even words", mismatch, 0)
check("§38.40 compression ratio 2048 : 42", (odd_words(12), len(full12)), (2048, 42))


def permutation_sign(p):
    sign = 1
    p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                sign = -sign
    return sign


def leibniz(matrix, signed):
    total = 0
    size = len(matrix)
    for p in itertools.permutations(range(size)):
        term = 1
        for i in range(size):
            term *= matrix[i][p[i]]
        total += (permutation_sign(p) if signed else 1) * term
    return total


A = [[1, 2], [3, 4]]
U = [A[0][:], [A[1][j] - 3 * A[0][j] for j in range(2)]]
check("§38.40 R2 <- R2 - 3R1 gives U = [[1,2],[0,-2]]", U, [[1, 2], [0, -2]])
check("§38.40 det(A) = -2", leibniz(A, True), -2)
check("§38.40 det(U) = -2", leibniz(U, True), -2)
check("§38.40 perm(A) = 10", leibniz(A, False), 10)
check("§38.40 perm(U) = -2", leibniz(U, False), -2)


# Phi_32 from 38.29.1. y_i(w) = ((w xor 21) >> i) & 1, indices mod 6.
# Literal (i, s): satisfied when y_i == s (s = 1 positive, s = 0 negated).
def phi32():
    clauses = [[(0, 1), (2, 1), (4, 1)], [(1, 1), (3, 1), (5, 1)]]
    for i in range(6):
        clauses.append([(i, 0), ((i + 1) % 6, 1), ((i + 2) % 6, 1)])
        clauses.append([(i, 0), ((i + 3) % 6, 1), ((i + 4) % 6, 1)])
    for i in range(6):
        clauses.append([(i, 0), ((i + 1) % 6, 0), ((i + 2) % 6, 1)])
        clauses.append([(i, 0), ((i + 2) % 6, 0), ((i + 1) % 6, 1)])
        clauses.append([(i, 0), ((i + 3) % 6, 0), ((i + 1) % 6, 1)])
    return clauses


CLAUSES = phi32()


def y(w, i):
    return ((w ^ 21) >> i) & 1


def score(w):
    return sum(1 for c in CLAUSES if any(y(w, i) == s for i, s in c))


check("§38.40 Phi_32 has 32 clauses", len(CLAUSES), 32)
check("§38.40 Phi_32 clauses have 3 distinct variables",
      all(len({i for i, _ in c}) == 3 for c in CLAUSES), True)
check("§38.40 Phi_32 clauses pairwise distinct", len({frozenset(c) for c in CLAUSES}), 32)
scores = {w: score(w) for w in range(64)}
check("§38.40 unique 32/32 solution is w = 42", [w for w in range(64) if scores[w] == 32], [42])
check("§38.40 score(21) = 30", scores[21], 30)
neighbours = sorted(21 ^ (1 << b) for b in range(6))
check("§38.40 Hamming-1 neighbours of 21", neighbours, sorted([20, 23, 17, 29, 5, 53]))
check("§38.40 all six neighbours of 21 score 29", [scores[v] for v in neighbours], [29] * 6)
check("§38.40 21 is a strict local maximum under single-bit flips",
      all(scores[21] > scores[21 ^ (1 << b)] for b in range(6)), True)


# ---------------------------------------------------------------------------
# Part 4. OQR-64 layout counts
# ---------------------------------------------------------------------------

MASK64 = (1 << 64) - 1

# TENSOR_2C2C: flipMicroX64 swaps cell (m,l) with (m, l xor 1), using mask 0x5555...
micro_x_zero = sum(1 << idx(m, l) for m in range(8) for l in range(8) if l & 1 == 0)
check("§38.40 cells with micro x-bit 0 form mask 0x5555555555555555", micro_x_zero, 0x5555555555555555)


def flip_micro_x64(board):
    mask = 0x5555555555555555
    return ((board & mask) << 1) | ((board >> 1) & mask)


flip_ok = all(flip_micro_x64(1 << idx(m, l)) == 1 << idx(m, l ^ 1) for m in range(8) for l in range(8))
check("§38.40 flipMicroX64 moves every cell (m,l) to (m,l xor 1)", flip_ok, True)


def transpose_board(board):
    out = 0
    for m in range(8):
        for l in range(8):
            if (board >> idx(m, l)) & 1:
                out |= 1 << idx(l, m)
    return out


check("§38.40 8x8 transpose moves bit 42 to bit 21", transpose_board(1 << 42), 1 << 21)
check("§38.40 8x8 transpose moves bit 21 to bit 42", transpose_board(1 << 21), 1 << 42)

# BILOCAL_Q64: diagonal mask and 56 off-diagonal bits.
diag_mask = sum(1 << idx(u, u) for u in range(8))
check("§38.40 diagonal mask = 0x8040201008040201", diag_mask, 0x8040201008040201)
check("§38.40 off-diagonal bridge has 56 bits", bin(MASK64 & ~diag_mask).count("1"), 56)

# SUPEROP_12x5: five 12-bit B3 slots + 4-bit header. Layout convention: slot k at bits
# 12k..12k+11, header at bits 60..63. Disjoint fields covering all 64 bits make pack64
# a bijection between (five 12-bit words, one 4-bit word) and u64.
fields = [((1 << 12) - 1) << (12 * k) for k in range(5)] + [0xF << 60]
check("§38.40 5 x 12 + 4 = 64", sum(bin(f).count("1") for f in fields), 64)
disjoint = all(fields[i] & fields[j] == 0 for i in range(len(fields)) for j in range(i + 1, len(fields)))
covering = 0
for f in fields:
    covering |= f
check("§38.40 SUPEROP_12x5 fields are disjoint and cover the word", (disjoint, covering == MASK64), (True, True))
check("§38.40 512 : 1 projection, 4096 / 8 = 512", Fraction(2 ** 12, 2 ** 3), Fraction(512))

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
