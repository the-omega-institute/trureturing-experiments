"""Replay of the finite exact computations in section 38.41 of
Geometric Intuition for Quantum Computing (OQR-64 engineering prototypes).

Checks the hand-derived / NUM ledgers of the section: the six 64-bit feature
bitboards and the logic-net predicate of prototype 1, the parity-CNF clause
counts of scenario 1, the 16 binary gates, the prime-mask wave scheduler of
prototype 2, the exact 2-jet Cayley curvature and u64 octree broad phase of
prototype 3, and the PrimeZeck64 / ZigZag bit streams of scenario 5 together
with the exponent arithmetic of the fractional-dimension examples.
The two Lean-anchored theorem boxes are not replayed here.

Run:
    python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s41.py
"""

import itertools
from math import isqrt
import sys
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


S = "\u00a738.41 "  # section sign prefix for labels
MASK64 = (1 << 64) - 1


# ---------------------------------------------------------------------------
# Prototype 1: bitboard logic net
# Convention: bit w of a u64 word (bit 0 = least significant) holds sample w.
# Base-4 digit j of w is (w >> 2j) & 3; axis x = digit 0, y = digit 1,
# z = digit 2. The claims below are symmetric in the three digits, so they do
# not depend on which digit is called x, y or z.
# ---------------------------------------------------------------------------

def feature_board(k):
    word = 0
    for w in range(64):
        if (w >> k) & 1:
            word |= 1 << w
    return word


def set_bits(word):
    return [w for w in range(64) if (word >> w) & 1]


def base4_digits(w):
    return ((w >> 0) & 3, (w >> 2) & 3, (w >> 4) & 3)


def base4_string(w):
    d = base4_digits(w)
    return "%d%d%d" % (d[2], d[1], d[0])


def prototype1():
    f = [feature_board(k) for k in range(6)]
    expected_f = [
        0xAAAAAAAAAAAAAAAA, 0xCCCCCCCCCCCCCCCC, 0xF0F0F0F0F0F0F0F0,
        0xFF00FF00FF00FF00, 0xFFFF0000FFFF0000, 0xFFFFFFFF00000000,
    ]
    for k in range(6):
        check(S + "f%d = %#018x" % (k, expected_f[k]), f[k], expected_f[k])

    hx = f[0] ^ f[1]
    hy = f[2] ^ f[3]
    hz = f[4] ^ f[5]
    pred = hx & hy & hz
    check(S + "h_x = f0 xor f1 = 0x6666666666666666", hx, 0x6666666666666666)
    check(S + "h_y = f2 xor f3 = 0x0FF00FF00FF00FF0", hy, 0x0FF00FF00FF00FF0)
    check(S + "h_z = f4 xor f5 = 0x0000FFFFFFFF0000", hz, 0x0000FFFFFFFF0000)
    check(S + "pred64 = 0x0000066006600000", pred, 0x0000066006600000)

    active = set_bits(pred)
    check(S + "popcount(pred64) = 8", bin(pred).count("1"), 8)
    check(S + "active set = {21,22,25,26,37,38,41,42}",
          active, [21, 22, 25, 26, 37, 38, 41, 42])
    digits12 = [w for w in range(64)
                if all(d in (1, 2) for d in base4_digits(w))]
    check(S + "active set = all w with base-4 digits in {1,2}",
          active, digits12)
    check(S + "count of w with base-4 digits in {1,2} is 8", len(digits12), 8)
    check(S + "42 = 222 in base 4", base4_string(42), "222")
    check(S + "21 = 111 in base 4", base4_string(21), "111")
    check(S + "antipode of 42 in the 6-cube: 42 xor 63 = 21", 42 ^ 63, 21)

    delta = [0, 3, 12, 15, 48, 51, 60, 63]
    m_static = 0
    for w in delta:
        m_static |= 1 << w
    check(S + "M_static of Delta = 0x9009000000009009",
          m_static, 0x9009000000009009)
    check(S + "pred64 & M_static = 0", pred & m_static, 0)

    check(S + "21 = 010101 in binary", format(21, "06b"), "010101")
    agree = 0
    for w in range(64):
        spec = ((w ^ (w >> 1)) & 21) == 21
        bit = bool((pred >> w) & 1)
        if spec == bit:
            agree += 1
    check(S + "pred64 equals spec ((w^(w>>1))&21)==21 on 64/64 inputs",
          agree, 64)


# ---------------------------------------------------------------------------
# Scenario 1 and scenario 2 side facts
# ---------------------------------------------------------------------------

def clause_satisfied(clause, assignment):
    # clause: list of (variable, polarity); polarity True means positive literal
    for var, pos in clause:
        if assignment[var] == pos:
            return True
    return False


def xor_gadget(a, b, y):
    # four clauses encoding y = a xor b
    return [
        [(a, False), (b, False), (y, False)],
        [(a, True), (b, True), (y, False)],
        [(a, True), (b, False), (y, True)],
        [(a, False), (b, True), (y, True)],
    ]


def parity_cnf_checks(n=12):
    # Native CNF of even parity over x0..x(n-1): one full clause blocking each
    # odd-parity assignment.
    native = []
    for bits in itertools.product((False, True), repeat=n):
        if sum(bits) % 2 == 1:
            native.append([(i, not bits[i]) for i in range(n)])
    check(S + "native even-parity CNF, n=12: 2048 clauses", len(native), 2048)

    ok_native = True
    for bits in itertools.product((False, True), repeat=n):
        sat = all(clause_satisfied(c, bits) for c in native)
        if sat != (sum(bits) % 2 == 0):
            ok_native = False
    check(S + "native CNF holds exactly on even-parity inputs (4096 inputs)",
          ok_native, True)

    # Prefix-xor extension (convention of section 38.40.3 as stated there):
    # y0 = x0 xor x1, y_i = y_(i-1) xor x_(i+1) for i = 1..n-3, then the
    # last constraint y_(n-2-1) xor x_(n-1) = 0 written as two clauses.
    aux = list(range(n, n + n - 2))
    ext = xor_gadget(0, 1, aux[0])
    for i in range(1, n - 2):
        ext += xor_gadget(aux[i - 1], i + 1, aux[i])
    last = aux[-1]
    ext += [[(last, True), (n - 1, False)], [(last, False), (n - 1, True)]]
    check(S + "prefix-xor extended CNF, n=12: 42 clauses", len(ext), 42)

    # The 4-clause gadget holds exactly when y = a xor b (all 8 cases), so the
    # auxiliaries are forced; then the extended CNF is satisfiable for x iff
    # the forced chain satisfies the last two clauses.
    gadget_ok = True
    for a, b, y in itertools.product((False, True), repeat=3):
        asg = {0: a, 1: b, 2: y}
        sat = all(clause_satisfied(c, asg) for c in xor_gadget(0, 1, 2))
        if sat != (y == (a != b)):
            gadget_ok = False
    check(S + "xor gadget clauses hold iff y = a xor b", gadget_ok, True)

    ext_ok = True
    for bits in itertools.product((False, True), repeat=n):
        asg = dict(enumerate(bits))
        acc = bits[0] != bits[1]
        asg[aux[0]] = acc
        for i in range(1, n - 2):
            acc = acc != bits[i + 1]
            asg[aux[i]] = acc
        sat = all(clause_satisfied(c, asg) for c in ext)
        if sat != (sum(bits) % 2 == 0):
            ext_ok = False
    check(S + "extended CNF satisfiable exactly on even-parity inputs",
          ext_ok, True)


def binary_gate_count():
    tables = set()
    for outputs in itertools.product((0, 1), repeat=4):
        table = tuple(outputs[2 * a + b] for a in (0, 1) for b in (0, 1))
        tables.add(table)
    check(S + "number of binary Boolean gates is 16", len(tables), 16)


# ---------------------------------------------------------------------------
# Prototype 2: prime-mask wave scheduler
# Slot i corresponds to the i-th prime of (2, 3, 5, 7, 11, 13); mask bit i set
# iff n_i > 0 or d_i > 0.
# ---------------------------------------------------------------------------

PRIMES = (2, 3, 5, 7, 11, 13)


def exponent_vector(x):
    v = []
    for p in PRIMES:
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        v.append(e)
    if x != 1:
        raise ValueError("not 13-smooth")
    return v


def transaction(fraction):
    return (exponent_vector(fraction.numerator),
            exponent_vector(fraction.denominator))


def tx_mask(tx):
    n, d = tx
    m = 0
    for i in range(6):
        if n[i] > 0 or d[i] > 0:
            m |= 1 << i
    return m


def execute(tx, s):
    n, d = tx
    if all(s[i] >= d[i] for i in range(6)):
        return [s[i] - d[i] + n[i] for i in range(6)]
    return list(s)


def prototype2():
    tx1 = transaction(Fraction(5, 2))
    tx2 = transaction(Fraction(11, 3))
    tx3 = transaction(Fraction(7, 25))
    check(S + "tx1 = 5/2 has n=[0,0,1,0,0,0], d=[1,0,0,0,0,0]",
          tx1, ([0, 0, 1, 0, 0, 0], [1, 0, 0, 0, 0, 0]))
    check(S + "tx2 = 11/3 has n=[0,0,0,0,1,0], d=[0,1,0,0,0,0]",
          tx2, ([0, 0, 0, 0, 1, 0], [0, 1, 0, 0, 0, 0]))
    check(S + "tx3 = 7/25 has n=[0,0,0,1,0,0], d=[0,0,2,0,0,0]",
          tx3, ([0, 0, 0, 1, 0, 0], [0, 0, 2, 0, 0, 0]))

    m1, m2, m3 = tx_mask(tx1), tx_mask(tx2), tx_mask(tx3)
    check(S + "mask(tx1) = 0x05", m1, 0x05)
    check(S + "mask(tx2) = 0x12", m2, 0x12)
    check(S + "mask(tx3) = 0x0C", m3, 0x0C)
    check(S + "mask(tx1) = 000101 in binary", format(m1, "06b"), "000101")
    check(S + "mask(tx2) = 010010 in binary", format(m2, "06b"), "010010")
    check(S + "mask(tx3) = 001100 in binary", format(m3, "06b"), "001100")
    check(S + "0x05 & 0x12 = 0x00", m1 & m2, 0x00)
    check(S + "0x12 & 0x0C = 0x00", m2 & m3, 0x00)
    check(S + "0x05 & 0x0C = 0x04", m1 & m3, 0x04)
    shared = set_bits(m1 & m3)
    check(S + "tx1 and tx3 share exactly the prime slot p2 = 5",
          [PRIMES[i] for i in shared], [5])

    s0 = [3, 2, 1, 2, 0, 1]
    a = execute(tx2, execute(tx1, s0))
    b = execute(tx1, execute(tx2, s0))
    check(S + "exec(tx2, exec(tx1, s0)) = [2,1,2,2,1,1]", a, [2, 1, 2, 2, 1, 1])
    check(S + "exec(tx1, exec(tx2, s0)) = [2,1,2,2,1,1]", b, [2, 1, 2, 2, 1, 1])

    check(S + "s0 slot 2 is 1 < 2", s0[2] < tx3[1][2], True)
    check(S + "exec(tx3, s0) = [3,2,1,2,0,1] (no-op)",
          execute(tx3, s0), [3, 2, 1, 2, 0, 1])
    t31 = execute(tx1, execute(tx3, s0))
    t13 = execute(tx3, execute(tx1, s0))
    check(S + "tx3 then tx1 gives [2,2,2,2,0,1]", t31, [2, 2, 2, 2, 0, 1])
    check(S + "tx1 then tx3 gives [2,2,0,3,0,1]", t13, [2, 2, 0, 3, 0, 1])
    check(S + "tx1 then tx3 differs from tx3 then tx1", t13 != t31, True)
    check(S + "wave 1 then tx3 gives [2,1,0,3,1,1]",
          execute(tx3, a), [2, 1, 0, 3, 1, 1])

    # Disjoint masks commute in every state: exhaustive over the box
    # s in {0..3}^6 (a bounded box, not all of N^6).
    def commute_on_box(ta, tb):
        for s in itertools.product(range(4), repeat=6):
            if execute(tb, execute(ta, s)) != execute(ta, execute(tb, s)):
                return False
        return True

    check(S + "tx1, tx2 commute on all states in {0..3}^6",
          commute_on_box(tx1, tx2), True)
    check(S + "tx2, tx3 commute on all states in {0..3}^6",
          commute_on_box(tx2, tx3), True)


# ---------------------------------------------------------------------------
# Prototype 3a: exact 2-jets in Q[eta]/(eta^3); a jet is (a0, a1, a2).
# ---------------------------------------------------------------------------

def jet_mul(a, b):
    return (a[0] * b[0],
            a[0] * b[1] + a[1] * b[0],
            a[0] * b[2] + a[1] * b[1] + a[2] * b[0])


def jet_inv(a):
    a0, a1, a2 = (Fraction(x) for x in a)
    return (1 / a0, -a1 / a0 ** 2, (a1 ** 2 - a0 * a2) / a0 ** 3)


def series_divide(num, den, terms):
    # power-series division of polynomials in h, first `terms` coefficients
    num = [Fraction(x) for x in num] + [Fraction(0)] * terms
    den = [Fraction(x) for x in den] + [Fraction(0)] * terms
    q = []
    for k in range(terms):
        c = (num[k] - sum(q[j] * den[k - j] for j in range(k))) / den[0]
        q.append(c)
    return q


def exact_sqrt(q):
    # exact square root of a nonnegative rational square, else None
    q = Fraction(q)
    rn, rd = isqrt(q.numerator), isqrt(q.denominator)
    if rn * rn == q.numerator and rd * rd == q.denominator:
        return Fraction(rn, rd)
    return None


def prototype3_jet():
    one = (Fraction(1), Fraction(0), Fraction(0))
    t = (Fraction(1), Fraction(1), Fraction(0))
    num = tuple(2 * x for x in t)
    tt = jet_mul(t, t)
    den = (one[0] + tt[0], tt[1], tt[2])
    check(S + "num_jet = 2 t_jet = (2,2,0)", num, (2, 2, 0))
    check(S + "den_jet = 1 + t_jet^2 = (2,2,1)", den, (2, 2, 1))
    dinv = jet_inv(den)
    check(S + "den_jet^-1 = (1/2,-1/2,1/4)", dinv,
          (Fraction(1, 2), Fraction(-1, 2), Fraction(1, 4)))
    check(S + "den_jet * den_jet^-1 = (1,0,0)", jet_mul(den, dinv), (1, 0, 0))
    z = jet_mul(num, dinv)
    check(S + "z_arc(1+eta) = (1,0,-1/2)", z, (1, 0, Fraction(-1, 2)))

    # Inverse formula on a grid of rational jets with a0 != 0.
    vals = [Fraction(p, q) for p in range(-3, 4) for q in (1, 2, 3)]
    inv_ok = True
    for a0 in vals:
        if a0 == 0:
            continue
        for a1 in vals:
            for a2 in vals:
                a = (a0, a1, a2)
                if jet_mul(a, jet_inv(a)) != (1, 0, 0):
                    inv_ok = False
    check(S + "2-jet inverse formula on a rational grid (sample)",
          inv_ok, True)

    # Independent route: Taylor coefficients of 2(1+h)/(1+(1+h)^2) at h=0
    # by power-series division of 2+2h by 2+2h+h^2.
    coeffs = series_divide([2, 2], [2, 2, 1], 3)
    z0, z1, z2 = coeffs[0], coeffs[1], 2 * coeffs[2]
    check(S + "z(1) = 1", z0, 1)
    check(S + "z'(1) = 0", z1, 0)
    check(S + "z''(1) = 2*(-1/2) = -1", z2, -1)
    check(S + "jet coefficients agree with series division",
          tuple(coeffs), z)
    # kappa = z'' / (1 + z'^2)^(3/2); exact only when 1 + z'^2 is a rational
    # square; here z' = 0, so the base is 1.
    base = 1 + z1 ** 2
    check(S + "1 + z'(1)^2 = 1 (exact radical)", base, 1)
    kappa = z2 / exact_sqrt(base ** 3)
    check(S + "kappa(1) = -1", kappa, -1)
    # 1/(1+t^2) jet at t = 1, the same denominator inverse
    check(S + "series of 1/(1+t^2) at t=1 is (1/2,-1/2,1/4)",
          tuple(series_divide([1], [2, 2, 1], 3)),
          (Fraction(1, 2), Fraction(-1, 2), Fraction(1, 4)))


# ---------------------------------------------------------------------------
# Prototype 3b: u64 octree broad phase.
# S8(W) bit m = 1 iff byte m of W is nonzero (byte 0 = least significant).
# Convention for "byte = octant": voxel (x, y, z) in a 4x4x4 grid gets the
# Morton (Z-order) index with bits x0 y0 z0 x1 y1 z1 (low to high). Under this
# order byte m holds exactly octant m = (x>>1) | (y>>1)<<1 | (z>>1)<<2.
# Under the linear order x + 4y + 16z the bytes are NOT octants; the book's
# octant reading needs a Z-order layout.
# ---------------------------------------------------------------------------

def summary8(word):
    s = 0
    for m in range(8):
        if (word >> (8 * m)) & 0xFF:
            s |= 1 << m
    return s


def morton(x, y, z):
    r = 0
    for b in range(2):
        r |= ((x >> b) & 1) << (3 * b)
        r |= ((y >> b) & 1) << (3 * b + 1)
        r |= ((z >> b) & 1) << (3 * b + 2)
    return r


def prototype3_octree():
    check(S + "8 octants x 8 voxels = 64 voxels", 8 * 8, 4 * 4 * 4)
    octant_ok = True
    for x, y, z in itertools.product(range(4), repeat=3):
        octant = (x >> 1) | ((y >> 1) << 1) | ((z >> 1) << 2)
        if morton(x, y, z) >> 3 != octant:
            octant_ok = False
    check(S + "Z-order: byte index of a voxel equals its octant",
          octant_ok, True)

    o64 = 0x00FFFFFFFFFFFFFF
    p_safe = 0x1800000000000000
    p_coll = 0x0000000000000400
    bytes_o = [(o64 >> (8 * m)) & 0xFF for m in range(8)]
    check(S + "O64 octants 0..6 full, octant 7 empty",
          bytes_o, [0xFF] * 7 + [0x00])
    check(S + "S8(O64) = 0x7F", summary8(o64), 0x7F)
    check(S + "S8(P_safe) = 0x80", summary8(p_safe), 0x80)
    check(S + "S8(P_coll) = 0x02", summary8(p_coll), 0x02)
    check(S + "0x7F & 0x80 = 0x00", summary8(o64) & summary8(p_safe), 0x00)
    check(S + "safe trajectory fine intersection is also 0", o64 & p_safe, 0)
    check(S + "0x7F & 0x02 = 0x02", summary8(o64) & summary8(p_coll), 0x02)
    check(S + "O64 & P_coll = 0x0000000000000400", o64 & p_coll, 0x400)
    check(S + "collision voxel index is 10", set_bits(o64 & p_coll), [10])

    # Soundness of the skip: disjoint summaries imply disjoint words.
    # Exhaustive over words built from byte patterns {0x00, 0x01, 0x80}.
    patterns = (0x00, 0x01, 0x80)
    sound = True
    words = []
    for combo in itertools.product(patterns, repeat=4):
        w = 0
        for m, byte in enumerate(combo):
            w |= byte << (16 * m)
        words.append(w)
    for a in words:
        for b in words:
            if summary8(a) & summary8(b) == 0 and a & b != 0:
                sound = False
    check(S + "disjoint summaries imply disjoint words (sample family)",
          sound, True)


# ---------------------------------------------------------------------------
# Scenario 5: PrimeZeck64 and ZigZag.
# Convention: value v >= 1 is written in Zeckendorf form, low Fibonacci index
# first (bit i stands for F_(i+2), F_2 = 1, F_3 = 2, ...), ending at its top
# 1 bit, then one terminator bit 1 is appended. Exponents are shifted by +1
# before encoding.
# ---------------------------------------------------------------------------

def fibonacci(k):
    a, b = 0, 1
    for _ in range(k):
        a, b = b, a + b
    return a


def zeck_payload(v):
    # greedy Zeckendorf digits, low index first, for v >= 1
    fibs = []
    k = 2
    while fibonacci(k) <= v:
        fibs.append(fibonacci(k))
        k += 1
    digits = [0] * len(fibs)
    r = v
    for i in range(len(fibs) - 1, -1, -1):
        if fibs[i] <= r:
            digits[i] = 1
            r -= fibs[i]
    while digits and digits[-1] == 0:
        digits.pop()
    return "".join(str(d) for d in digits)


def zeck_field(v):
    return zeck_payload(v) + "1"


def decode_stream(bits):
    values = []
    i = 0
    while i < len(bits):
        j = bits.index("11", i)
        payload = bits[i:j + 1]
        values.append(sum(fibonacci(k + 2) for k, c in enumerate(payload)
                          if c == "1"))
        i = j + 2
    return values


def encode_exponents(exps):
    return "".join(zeck_field(e + 1) for e in exps)


def decode_exponents(bits):
    return [v - 1 for v in decode_stream(bits)]


def zigzag(e):
    return 2 * e if e >= 0 else -2 * e - 1


def scenario5_smooth():
    check(S + "F2..F11 = 1,2,3,5,8,13,21,34,55,89",
          [fibonacci(k) for k in range(2, 12)],
          [1, 2, 3, 5, 8, 13, 21, 34, 55, 89])
    exps = [88, 54, 33]
    shifted = [e + 1 for e in exps]
    check(S + "shifted exponents [89,55,34]", shifted, [89, 55, 34])
    check(S + "[89,55,34] = [F11,F10,F9]",
          shifted, [fibonacci(11), fibonacci(10), fibonacci(9)])
    fields = [zeck_field(v) for v in shifted]
    check(S + "fields 00000000011, 0000000011, 000000011",
          fields, ["00000000011", "0000000011", "000000011"])
    check(S + "field lengths 11, 10, 9", [len(x) for x in fields], [11, 10, 9])
    stream = "".join(fields)
    check(S + "smooth stream = 000000000110000000011000000011",
          stream, "000000000110000000011000000011")
    check(S + "smooth stream length 30", len(stream), 30)
    check(S + "payload bits 27", sum(len(x) - 1 for x in fields), 27)
    check(S + "terminator bits 3", len(fields), 3)
    check(S + "30 bits is under half of 64", len(stream) < 32, True)
    check(S + "smooth stream decodes back to [88,54,33]",
          decode_exponents(stream), exps)

    n_big = 2 ** 88 * 3 ** 54 * 5 ** 33
    check(S + "N exceeds u64", n_big > MASK64, True)
    check(S + "N = 2^64 * (2^24 3^54 5^33)",
          n_big, (2 ** 64) * (2 ** 24 * 3 ** 54 * 5 ** 33))

    # Round trip, exhaustive over exponent triples in {0..30}^3.
    rt_ok = True
    for t in itertools.product(range(31), repeat=3):
        s = encode_exponents(list(t))
        if decode_exponents(s) != list(t):
            rt_ok = False
        for f in (zeck_field(e + 1) for e in t):
            if "11" in f[:-1] or not f.endswith("11"):
                rt_ok = False
    check(S + "shifted PrimeZeck round trip on {0..30}^3", rt_ok, True)

    # Without the +1 shift, 0 encodes as the lone terminator "1", so the
    # stream of [0, 0] equals the stream of [1]: the fields fuse.
    unshifted_00 = "".join((zeck_payload(e) if e > 0 else "") + "1"
                           for e in [0, 0])
    unshifted_1 = zeck_payload(1) + "1"
    check(S + "unshifted [0,0] and [1] give the same stream 11",
          (unshifted_00, unshifted_1), ("11", "11"))


SI_AXES = ("kg", "m", "s", "A", "K", "mol", "cd")


def unit(name):
    return [Fraction(1) if a == name else Fraction(0) for a in SI_AXES]


def vadd(*vs):
    return [sum(c) for c in zip(*vs)]


def vscale(c, v):
    return [Fraction(c) * x for x in v]


def scenario5_si():
    newton = vadd(unit("kg"), unit("m"), vscale(-2, unit("s")))
    check(S + "N = kg m s^-2 has exponents [1,1,-2,0,0,0,0]",
          newton, [1, 1, -2, 0, 0, 0, 0])
    e_n = [int(x) for x in newton]

    zz_range = sorted(zigzag(e) for e in range(-1000, 1000))
    check(S + "ZigZag maps -1000..999 onto 0..1999", zz_range,
          list(range(2000)))
    zz = [zigzag(e) for e in e_n]
    check(S + "zz(e_N) = [2,2,3,0,0,0,0]", zz, [2, 2, 3, 0, 0, 0, 0])
    plus = [x + 1 for x in zz]
    check(S + "zz(e_N)+1 = [3,3,4,1,1,1,1]", plus, [3, 3, 4, 1, 1, 1, 1])
    check(S + "3 = F4 -> 0011", (fibonacci(4), zeck_field(3)), (3, "0011"))
    check(S + "4 = F4 + F2 -> 1011",
          (fibonacci(4) + fibonacci(2), zeck_field(4)), (4, "1011"))
    check(S + "1 = F2 -> 11", (fibonacci(2), zeck_field(1)), (1, "11"))

    fields = [zeck_field(v) for v in plus]
    full = "".join(fields)
    check(S + "7-axis stream = 00110011101111111111", full,
          "00110011101111111111")
    check(S + "7-axis stream is 20 bits", len(full), 20)
    check(S + "7-axis payload 13 bits", sum(len(f) - 1 for f in fields), 13)
    check(S + "7-axis terminators 7", len(fields), 7)
    trimmed_fields = fields[:3]
    trimmed = "".join(trimmed_fields)
    check(S + "trimmed stream = 001100111011", trimmed, "001100111011")
    check(S + "trimmed stream is 12 bits", len(trimmed), 12)
    check(S + "trimmed payload 9 bits",
          sum(len(f) - 1 for f in trimmed_fields), 9)
    check(S + "trimmed terminators 3", len(trimmed_fields), 3)
    check(S + "dropped axes are all zero exponents", e_n[3:], [0, 0, 0, 0])
    decoded = [v - 1 for v in decode_stream(full)]
    unzz = [x // 2 if x % 2 == 0 else -(x + 1) // 2 for x in decoded]
    check(S + "7-axis stream decodes back to [1,1,-2,0,0,0,0]", unzz, e_n)

    # Fractional dimensions as exponent arithmetic, Hz = s^-1, Pa = N m^-2.
    hz = vscale(-1, unit("s"))
    lhs = vadd(unit("m"), vscale(Fraction(1, 2), unit("s")))
    rhs = vadd(unit("m"), vscale(Fraction(-1, 2), hz))
    check(S + "m s^(1/2) = m Hz^(-1/2)", lhs, rhs)
    pa = vadd(newton, vscale(-2, unit("m")))
    toughness = vadd(pa, vscale(Fraction(1, 2), unit("m")))
    check(S + "Pa m^(1/2) = kg m^(-1/2) s^-2", toughness,
          [1, Fraction(-1, 2), -2, 0, 0, 0, 0])
    for name, vec in (("m s^(1/2)", lhs), ("Pa m^(1/2)", toughness)):
        check(S + name + " has a non-integer exponent",
              any(x.denominator != 1 for x in vec), True)


def main():
    prototype1()
    parity_cnf_checks()
    binary_gate_count()
    prototype2()
    prototype3_jet()
    prototype3_octree()
    scenario5_smooth()
    scenario5_si()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
