"""Replay of the finite exact claims in section 38.39 of "Geometric Intuition for
Quantum Computing" (carry-free u64 bit board, {2,3}-smooth holes, the
six-fraction FRACTRAN multiplier and the self-delimiting PrimeZeck64 code).

Checked: the 8x8 bit-board pair flip and macro/micro transpose on 64-bit words,
the 3-smooth numbers and the residues coprime to 6, the 25-step FRACTRAN trace
from 108 to 15625, the 21 six-bit Zeckendorf states, and every PrimeZeck64
bit stream, length and round trip stated in the section. The Lean-anchored
theorem boxes and the interpretive MODEL statements are not encoded.

Run: python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s39.py
"""

import sys
from fractions import Fraction
from math import gcd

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


S = "\u00a738.39 "
MASK64 = (1 << 64) - 1

# ---------------------------------------------------------------------------
# 1. u64 bit board.
# Convention (from the section): zero-based bit index idx = 8*macro + micro,
# 0 <= macro, micro <= 7. The micro X axis is bit 0 of micro, so the pair
# flip exchanges bits 2k and 2k+1.
# ---------------------------------------------------------------------------

MASK_EVEN_X = 0x5555555555555555
DIAG_SPINE = 0x8040201008040201


def flip_micro_x(w):
    return (((w & MASK_EVEN_X) << 1) | ((w >> 1) & MASK_EVEN_X)) & MASK64


def swap_mm(w):
    out = 0
    for m in range(8):
        for l in range(8):
            if (w >> (8 * m + l)) & 1:
                out |= 1 << (8 * l + m)
    return out


def set_bits(w):
    return [i for i in range(64) if (w >> i) & 1]


def bit_board_checks():
    diag_bits = [8 * k + k for k in range(8)]
    check(S + "diagSpine64 lights exactly macro = micro bits", set_bits(DIAG_SPINE), diag_bits)
    check(S + "diagSpine64 lit bits are {0,9,...,63}", set_bits(DIAG_SPINE), [0, 9, 18, 27, 36, 45, 54, 63])
    even_bits = [i for i in range(64) if i % 2 == 0]
    check(S + "maskEvenX64 lights the even (micro x = 0) bits", set_bits(MASK_EVEN_X), even_bits)

    check(S + "flipMicroX64(diagSpine64) = 0x4080102004080102",
          flip_micro_x(DIAG_SPINE), 0x4080102004080102)

    # Single-bit images: bit i must go to bit i^1 (only micro x changes,
    # micro y, micro z and macro untouched, no carry).
    images_ok = True
    for i in range(64):
        img = flip_micro_x(1 << i)
        if img != 1 << (i ^ 1):
            images_ok = False
    check(S + "flipMicroX64 moves each bit only along micro x (no leak)", images_ok, True)

    # Involution: the map never moves a bit across an aligned 16-bit lane,
    # so exhausting every 16-bit pattern in each of the 4 lanes covers all
    # 2^64 words lane by lane (the map is a bit permutation, hence acts
    # independently on each lane).
    inv_ok = True
    for lane in range(4):
        shift = 16 * lane
        for v in range(1 << 16):
            w = v << shift
            if flip_micro_x(flip_micro_x(w)) != w:
                inv_ok = False
    check(S + "flipMicroX64 is an involution (all 16-bit lanes)", inv_ok, True)
    # A further mixed-lane sample, fixed seed: sample only, not a proof.
    import random
    rng = random.Random(3839)
    sample_ok = all(flip_micro_x(flip_micro_x(w)) == w
                    for w in (rng.getrandbits(64) for _ in range(2000)))
    check(S + "flipMicroX64 involution on 2000 random words (sample)", sample_ok, True)

    check(S + "swapMM64(diagSpine64) = 0x8040201008040201", swap_mm(DIAG_SPINE), 0x8040201008040201)
    check(S + "42 = 8*5 + 2", divmod(42, 8), (5, 2))
    check(S + "21 = 8*2 + 5", divmod(21, 8), (2, 5))
    check(S + "bit 42 mask = 0x0000040000000000", 1 << 42, 0x0000040000000000)
    check(S + "bit 21 mask = 0x0000000000200000", 1 << 21, 0x0000000000200000)
    check(S + "swapMM64(bit42) = bit21 = 0x200000", swap_mm(1 << 42), 0x200000)
    check(S + "swapMM64(bit21) = bit42 = 0x40000000000", swap_mm(1 << 21), 0x40000000000)

    # FORTRAN DIMENSION (2,2,2,2,2,2), column-major: offset = sum i_k 2^(k-1).
    # Indices 1-3 read as micro, 4-6 as macro give idx = 8*macro + micro.
    offsets = set()
    agree = True
    for t in range(64):
        idx = [(t >> k) & 1 for k in range(6)]  # i1..i6 in {0,1}
        offset = sum(idx[k] * (2 ** k) for k in range(6))
        micro = idx[0] + 2 * idx[1] + 4 * idx[2]
        macro = idx[3] + 2 * idx[4] + 4 * idx[5]
        if offset != 8 * macro + micro:
            agree = False
        offsets.add(offset)
    check(S + "DIMENSION(2,2,2,2,2,2) column-major covers 64 slots", len(offsets), 64)
    check(S + "column-major offset = 8*macro + micro", agree, True)


# ---------------------------------------------------------------------------
# 2. {2,3}-smooth lattice and holes.
# ---------------------------------------------------------------------------

def is_3_smooth(n):
    for p in (2, 3):
        while n % p == 0:
            n //= p
    return n == 1


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def smooth_checks():
    first = [n for n in range(1, 25) if is_3_smooth(n)]
    check(S + "3-smooth monoid starts 1,2,3,4,6,8,9,12,16,18,24", first, [1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 24])
    in16 = [n for n in range(1, 17) if is_3_smooth(n)]
    check(S + "3-smooth numbers in 1..16", in16, [1, 2, 3, 4, 6, 8, 9, 12, 16])
    check(S + "nine 3-smooth numbers in 1..16", len(in16), 9)
    check(S + "3^2 - 2^3 = 1", 3 ** 2 - 2 ** 3, 1)
    check(S + "3^12 = 531441", 3 ** 12, 531441)
    check(S + "2^19 = 524288", 2 ** 19, 524288)
    check(S + "3^12 - 2^19 = 7153", 3 ** 12 - 2 ** 19, 7153)
    twelve_fifths_over_seven_octaves = Fraction(3, 2) ** 12 / Fraction(2) ** 7
    check(S + "12 fifths / 7 octaves = 531441/524288", twelve_fifths_over_seven_octaves, Fraction(531441, 524288))
    holes16 = [n for n in range(2, 17) if gcd(n, 6) == 1]
    check(S + "2..16 coprime to 6 = [5,7,11,13]", holes16, [5, 7, 11, 13])
    check(S + "2..16 coprime to 6 lie in classes 6k+-1",
          all(n % 6 in (1, 5) for n in holes16), True)
    holes24 = [n for n in range(2, 25) if gcd(n, 6) == 1]
    check(S + "2..24 coprime to 6 = [5,7,11,13,17,19,23]", holes24, [5, 7, 11, 13, 17, 19, 23])
    check(S + "2..24 coprime to 6 are all prime", all(is_prime(n) for n in holes24), True)
    first_composite = min(n for n in range(2, 200) if gcd(n, 6) == 1 and not is_prime(n))
    check(S + "first composite coprime to 6 is 25 = 5^2", first_composite, 25)


# ---------------------------------------------------------------------------
# 3. Six-fraction FRACTRAN multiplier.
# ---------------------------------------------------------------------------

PROGRAM = [(455, 33), (11, 13), (1, 11), (3, 7), (11, 2), (1, 3)]


def factor(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def fractran_step(prog, n):
    """Return (rule index, next value) or None if halted."""
    for k, (a, d) in enumerate(prog):
        if n % d == 0:
            return k, (n // d) * a
    return None


def fractran_run(prog, n, limit=10 ** 6):
    trace = [n]
    rules = []
    while len(rules) < limit:
        s = fractran_step(prog, n)
        if s is None:
            return trace, rules
        k, n = s
        rules.append(k)
        trace.append(n)
    raise RuntimeError("no halt within limit")


def fractran_checks():
    primes = set()
    for a, d in PROGRAM:
        primes |= set(factor(a)) | set(factor(d))
    check(S + "program uses exactly primes {2,3,5,7,11,13}", sorted(primes), [2, 3, 5, 7, 11, 13])
    check(S + "program fractions are reduced", all(gcd(a, d) == 1 for a, d in PROGRAM), True)
    check(S + "455 = 5*7*13", factor(455), {5: 1, 7: 1, 13: 1})
    check(S + "33 = 3*11", factor(33), {3: 1, 11: 1})
    check(S + "M6 = 2*3*5*7*11*13 = 30030", 2 * 3 * 5 * 7 * 11 * 13, 30030)
    check(S + "108 = 2^2 * 3^3", factor(108), {2: 2, 3: 3})

    trace, rules = fractran_run(PROGRAM, 108)
    names = ["455/33", "11/13", "1/11", "3/7", "11/2", "1/3"]
    rule_names = [names[k] for k in rules]
    check(S + "FRACTRAN 108 halts after 25 steps", len(rules), 25)
    check(S + "FRACTRAN 108 halts at 15625", trace[-1], 15625)
    check(S + "15625 = 5^6", factor(15625), {5: 6})
    check(S + "no denominator divides 15625",
          [d for _, d in PROGRAM if 15625 % d == 0], [])
    check(S + "step 1 uses 11/2: 108 -> 594", (rule_names[0], trace[1]), ("11/2", 594))
    check(S + "steps 2-7 trace 594 ... 943250",
          trace[1:8], [594, 8190, 6930, 95550, 80850, 1114750, 943250])
    check(S + "steps 2-7 alternate 455/33, 11/13 three times",
          rule_names[1:7], ["455/33", "11/13"] * 3)
    check(S + "943250 carries 5^3 * 7^3", (factor(943250)[5], factor(943250)[7]), (3, 3))
    check(S + "943250 has no factor 3", factor(943250).get(3, 0), 0)
    check(S + "step 8 uses 1/11: 943250 -> 85750", (rule_names[7], trace[8]), ("1/11", 85750))
    check(S + "steps 9-11 use 3/7: 85750 -> 36750 -> 15750 -> 6750",
          (rule_names[8:11], trace[8:12]), (["3/7"] * 3, [85750, 36750, 15750, 6750]))
    check(S + "6750 = 2 * 3^3 * 5^3", factor(6750), {2: 1, 3: 3, 5: 3})
    check(S + "second outer loop 6750 -> 37125", trace[12], 37125)
    check(S + "421875 = 3^3 * 5^6 reached after step 22", (trace[22], factor(trace[22])), (421875, {3: 3, 5: 6}))
    check(S + "last three steps use 1/3: 421875 -> 140625 -> 46875 -> 15625",
          (rule_names[22:25], trace[22:26]), (["1/3"] * 3, [421875, 140625, 46875, 15625]))

    # Extra finding (not a claim of the book): on 2^a 3^b the program halts at
    # 5^(a*b) after 3ab + 2a + b steps; checked for 0 <= a, b <= 6.
    grid_ok = True
    for a in range(7):
        for b in range(7):
            tr, rl = fractran_run(PROGRAM, 2 ** a * 3 ** b)
            if tr[-1] != 5 ** (a * b) or len(rl) != 3 * a * b + 2 * a + b:
                grid_ok = False
    check(S + "extra finding: 2^a 3^b -> 5^(ab) in 3ab+2a+b steps, a,b<=6", grid_ok, True)


# ---------------------------------------------------------------------------
# 4. Zeckendorf states and PrimeZeck64.
# Conventions (from the section): F_1 = F_2 = 1; payload bit j has weight
# F_(j+2); bit strings are written LSB-first, i.e. the leftmost character is
# stream position 0, which is packed into u64 bit 0. Each axis codes
# m = e + 1 and appends one terminator bit 1. Fields follow the prime order
# 2,3,5,7,11,13,...; trailing zero exponents are omitted.
# ---------------------------------------------------------------------------

def fib(n):
    a, b = 0, 1  # F_0, F_1
    for _ in range(n):
        a, b = b, a + b
    return a


def zeck_bits(m):
    """Zeckendorf payload of m >= 1, LSB-first, weight of bit j = F_(j+2)."""
    weights = []
    j = 0
    while fib(j + 2) <= m:
        weights.append(fib(j + 2))
        j += 1
    bits = [0] * len(weights)
    for j in range(len(weights) - 1, -1, -1):
        if weights[j] <= m:
            bits[j] = 1
            m -= weights[j]
    while bits and bits[-1] == 0:
        bits.pop()
    return "".join(str(b) for b in bits)


def axis_code(e):
    return zeck_bits(e + 1) + "1"


def exponent_vector(n, primes):
    vec = []
    for p in primes:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        vec.append(e)
    if n != 1:
        raise ValueError("prime list too short")
    while vec and vec[-1] == 0:
        vec.pop()
    return vec


def encode(vec):
    return "".join(axis_code(e) for e in vec)


def decode(stream):
    """Field-by-field decoder: a field ends at its own first adjacent 11."""
    vec = []
    field = []
    for ch in stream:
        bit = int(ch)
        if bit == 1 and field and field[-1] == 1:
            payload = field
            m = sum(fib(j + 2) for j, b in enumerate(payload) if b)
            vec.append(m - 1)
            field = []
        else:
            field.append(bit)
    if field:
        raise ValueError("trailing unterminated field")
    return vec


def pack(stream):
    return sum(int(ch) << pos for pos, ch in enumerate(stream))


def count_adjacent_11(stream):
    return sum(1 for i in range(len(stream) - 1) if stream[i:i + 2] == "11")


PRIMES = [p for p in range(2, 20001) if is_prime(p)]


def zeckendorf_checks():
    weights = [fib(i + 2) for i in range(6)]
    check(S + "6-bit weights F2..F7 = [1,2,3,5,8,13]", weights, [1, 2, 3, 5, 8, 13])
    legal = [w for w in range(64) if (w & (w >> 1)) == 0]
    check(S + "21 six-bit states with no adjacent ones", len(legal), 21)
    sums = sorted(sum(weights[i] for i in range(6) if (w >> i) & 1) for w in legal)
    check(S + "zeckSum6 maps the 21 states onto 0..20", sums, list(range(21)))
    check(S + "42 = 0b101010 lights bits 1,3,5", set_bits(42), [1, 3, 5])
    check(S + "zeckSum6(42) = 2+5+13 = 20", sum(weights[i] for i in set_bits(42)), 20)
    best = max(legal, key=lambda w: sum(weights[i] for i in range(6) if (w >> i) & 1))
    check(S + "42 is the peak state", best, 42)
    fold_ok = all(fib(k + 2) + fib(k + 3) == fib(k + 4) for k in range(62))
    check(S + "local fold 011 -> 100 preserves value on all 64 slots", fold_ok, True)
    check(S + "F_2..F_7 = 1,2,3,5,8,13", [fib(k) for k in range(2, 8)], [1, 2, 3, 5, 8, 13])


def primezeck_checks():
    check(S + "axis code e=0 -> 11", axis_code(0), "11")
    check(S + "axis code e=1 -> 011", axis_code(1), "011")
    check(S + "axis code e=3 -> 1011", axis_code(3), "1011")
    check(S + "N = 1 has the empty code", encode(exponent_vector(1, PRIMES)), "")

    # 2730
    v2730 = exponent_vector(2730, PRIMES)
    check(S + "2730 -> exponents [1,1,1,1,0,1]", v2730, [1, 1, 1, 1, 0, 1])
    s2730 = encode(v2730)
    check(S + "2730 stream = 01101101101111011", s2730, "01101101101111011")
    check(S + "2730 stream fields 011 011 011 011 11 011",
          [axis_code(e) for e in v2730], ["011", "011", "011", "011", "11", "011"])
    check(S + "2730 stream is 17 bits", len(s2730), 17)
    check(S + "2730 payload bits = 11", len(s2730) - len(v2730), 11)
    check(S + "2730 leaves 47 free bits in a u64", 64 - len(s2730), 47)
    check(S + "2730 stream has 7 overlapping adjacent 11 pairs", count_adjacent_11(s2730), 7)
    # Locate the pair that is not a field terminator.
    ends = []
    pos = 0
    for e in v2730:
        pos += len(axis_code(e))
        ends.append(pos - 1)
    terminator_pairs = [(i - 1, i) for i in ends]
    all_pairs = [(i, i + 1) for i in range(len(s2730) - 1) if s2730[i:i + 2] == "11"]
    extra = [p for p in all_pairs if p not in terminator_pairs]
    check(S + "6 of the 11 pairs are field terminators", len(all_pairs) - len(extra), 6)
    # The extra pair straddles the end of field 4 (011) and start of field 5 (11).
    check(S + "extra 11 pair sits at the 011|11 seam", extra, [(ends[3], ends[3] + 1)])
    check(S + "2730 round trip", decode(s2730), [1, 1, 1, 1, 0, 1])
    check(S + "2730 packs below 2^64", pack(s2730) < 2 ** 64, True)

    # Round trip and injectivity of the canonical code, finite range only.
    seen = {}
    rt_ok = True
    for n in range(1, 20001):
        vec = exponent_vector(n, PRIMES)
        st = encode(vec)
        if decode(st) != vec:
            rt_ok = False
        seen.setdefault(st, n)
    check(S + "round trip for N in 1..20000 (finite range)", rt_ok, True)
    check(S + "codes distinct for N in 1..20000 (finite range)", len(seen), 20000)

    # Cosmic number.
    n_cosmic = 2 ** 88 * 3 ** 54 * 5 ** 33
    check(S + "N_cosmic decimal value",
          n_cosmic,
          2095065071188668445187017844383342072430592000000000000000000000000000000000)
    check(S + "N_cosmic has 76 decimal digits", len(str(n_cosmic)), 76)
    check(S + "N_cosmic > 2.095 * 10^75", n_cosmic > 2095 * 10 ** 72, True)
    check(S + "N_cosmic > 10^75", n_cosmic > 10 ** 75, True)
    check(S + "2^64 - 1 is about 1.84 * 10^19", 184 * 10 ** 17 <= 2 ** 64 - 1 < 185 * 10 ** 17, True)
    check(S + "N_cosmic exceeds 2^64 - 1 by over 56 orders", n_cosmic > (2 ** 64 - 1) * 10 ** 56, True)
    check(S + "shifted exponents (89,55,34) = (F11,F10,F9)", (89, 55, 34), (fib(11), fib(10), fib(9)))
    vc = exponent_vector(n_cosmic, PRIMES)
    check(S + "N_cosmic exponents [88,54,33]", vc, [88, 54, 33])
    check(S + "cosmic field codes 11/10/9 bits",
          [axis_code(e) for e in vc], ["00000000011", "0000000011", "000000011"])
    sc = encode(vc)
    check(S + "cosmic stream = 000000000110000000011000000011", sc, "000000000110000000011000000011")
    check(S + "cosmic stream is 30 bits", len(sc), 30)
    check(S + "cosmic payload 27 bits", len(sc) - len(vc), 27)
    check(S + "cosmic stream under half a u64", 2 * len(sc) < 64, True)
    check(S + "with three trailing zeros the code is 36 bits", len(encode([88, 54, 33, 0, 0, 0])), 36)
    check(S + "cosmic round trip", decode(sc), [88, 54, 33])

    # 91/30 transition.
    check(S + "91 = 7*13", factor(91), {7: 1, 13: 1})
    check(S + "30 = 2*3*5", factor(30), {2: 1, 3: 1, 5: 1})
    n_next = n_cosmic * 91 // 30
    check(S + "N_cosmic * 91/30 is an integer", n_cosmic * 91 % 30, 0)
    vn = exponent_vector(n_next, PRIMES)
    check(S + "transition state [87,53,32,1,0,1]", vn, [87, 53, 32, 1, 0, 1])
    vn_exp = [a - b + c for a, b, c in zip([88, 54, 33, 0, 0, 0], [1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 0, 1])]
    check(S + "subtract [1,1,1,0,0,0], add [0,0,0,1,0,1]", vn_exp, [87, 53, 32, 1, 0, 1])
    check(S + "88 = 1+3+8+21+55", [fib(j + 2) for j, b in enumerate(zeck_bits(88)) if b == "1"], [1, 3, 8, 21, 55])
    check(S + "54 = 2+5+13+34", [fib(j + 2) for j, b in enumerate(zeck_bits(54)) if b == "1"], [2, 5, 13, 34])
    check(S + "33 = 1+3+8+21", [fib(j + 2) for j, b in enumerate(zeck_bits(33)) if b == "1"], [1, 3, 8, 21])
    check(S + "payloads 101010101 / 01010101 / 1010101 / 01 / 1 / 01",
          [zeck_bits(m) for m in (88, 54, 33, 2, 1, 2)],
          ["101010101", "01010101", "1010101", "01", "1", "01"])
    fields = [axis_code(e) for e in vn]
    check(S + "transition field codes",
          fields, ["1010101011", "010101011", "10101011", "011", "11", "011"])
    check(S + "transition field lengths 10+9+8+3+2+3", [len(f) for f in fields], [10, 9, 8, 3, 2, 3])
    sn = encode(vn)
    check(S + "transition stream = 10101010110101010111010101101111011", sn,
          "10101010110101010111010101101111011")
    check(S + "transition stream is 35 bits", len(sn), 35)
    check(S + "transition payload 29 bits", len(sn) - len(vn), 29)
    check(S + "transition fits L' <= 64", len(sn) <= 64, True)
    check(S + "transition round trip", decode(sn), [87, 53, 32, 1, 0, 1])

    # Single-prime state [F64 - 1] under 11/2.
    f64 = fib(64)
    v0 = [f64 - 1]
    s0 = encode(v0)
    check(S + "[F64-1] code is 64 bits", len(s0), 64)
    check(S + "[F64-1] payload is 63 bits", len(zeck_bits(f64)), 63)
    # FRACTRAN step in exponent space: first rule whose denominator divides.
    exps = {2: f64 - 1}
    chosen = None
    for a, d in PROGRAM:
        fd = factor(d)
        if all(exps.get(p, 0) >= k for p, k in fd.items()):
            chosen = (a, d)
            break
    check(S + "first applicable rule on [F64-1] is 11/2", chosen, (11, 2))
    new = dict(exps)
    for p, k in factor(chosen[1]).items():
        new[p] -= k
    for p, k in factor(chosen[0]).items():
        new[p] = new.get(p, 0) + k
    v1 = [new.get(p, 0) for p in PRIMES[:5]]
    check(S + "11/2 sends [F64-1] to [F64-2,0,0,0,1]", v1, [f64 - 2, 0, 0, 0, 1])
    check(S + "F64 - 1 = sum_{j=1}^{31} F_(2j+1)", f64 - 1, sum(fib(2 * j + 1) for j in range(1, 32)))
    top = max(j for j, b in enumerate(zeck_bits(f64 - 1)) if b == "1") + 2
    check(S + "Zeckendorf top term of F64 - 1 is F63", top, 63)
    check(S + "first field of the successor is 63 bits", len(axis_code(f64 - 2)), 63)
    check(S + "successor field lengths 63+2+2+2+3", [len(axis_code(e)) for e in v1], [63, 2, 2, 2, 3])
    check(S + "successor code is 72 bits > 64", len(encode(v1)), 72)


def main():
    bit_board_checks()
    smooth_checks()
    fractran_checks()
    zeckendorf_checks()
    primezeck_checks()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
