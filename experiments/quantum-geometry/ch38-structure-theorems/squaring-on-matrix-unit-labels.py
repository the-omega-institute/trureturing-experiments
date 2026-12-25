"""Finite replay for squaring-on-matrix-unit-labels.md.

A label bridge is an F_2-linear bijection B from the field with 2^n elements to words of n bits.  For
n = 2h a word is a pair (a, b) of h-bit words, the label of the matrix unit E_ab.  The conditions are

  (D)  the subfield with 2^h elements goes onto the labels a = b, and 1 goes to the word 11...1
  (S)  B(z^(2^h)) = swap(B(z)), where swap(a, b) = (b, a)
  (P)  B(z^2) = pi(B(z)) for a permutation pi of the n bit positions

Field elements and words are integers, bit i of a field element is the coefficient of x^i, a word is
2^h a + b.  A bridge is stored as its basis, base[l] = the element whose image is the word 2^l.

  Part 1  normal elements, the trace criterion, Theorem 1 by brute force
  Part 2  the field with 16 elements: all 20160 bridges
  Part 3  Theorem 4: the correction term for all bridges with (D) and (S)
  Part 4  the bridge of section 38.33 and its modification
  Part 5  counts for n = 2, 4, 6 and cycles with a given half power
  Part 6  the field with 256 elements: byte rotation, subfields, folding, towers
  Part 7  Theorem 6: products of matrix units
  Part 8  Theorem 7: permutations of the bit positions

Standard library only, exact arithmetic, no input, no random numbers.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/squaring-on-matrix-unit-labels.py
"""

import sys
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial, gcd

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
# Fields with 2^n elements, linear algebra over F_2, permutations
# ---------------------------------------------------------------------------

MODULUS = {1: 0b10, 2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011, 7: 0b10000011,
           8: 0b100011011, 9: 0b1000010001, 10: 0b10000001001, 12: 0b1000001010011,
           16: 0b10001000000001011}


def poly_mod(a, m):
    while a.bit_length() >= m.bit_length():
        a ^= m << (a.bit_length() - m.bit_length())
    return a


def poly_gcd(a, b):
    while b:
        a, b = b, poly_mod(a, b)
    return a


def irreducible(f):
    n = f.bit_length() - 1
    return n >= 1 and all(poly_mod(f, g) for d in range(1, n // 2 + 1) for g in range(1 << d, 2 << d))


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            top = v.bit_length()
            if top not in pivots:
                pivots[top] = v
                break
            v ^= pivots[top]
    return len(pivots)


def xor(vectors):
    total = 0
    for v in vectors:
        total ^= v
    return total


class Field:
    def __init__(self, n):
        self.n, self.size, self.modulus = n, 1 << n, MODULUS[n]
        square = [self.mul(z, z) for z in range(self.size)]
        self.power = [list(range(self.size))]                 # power[i][z] = z^(2^i)
        for _ in range(n):
            self.power.append([square[z] for z in self.power[-1]])
        self.square = square

    def mul(self, a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a >> self.n & 1:
                a ^= self.modulus
        return r

    def conjugates(self, z):
        return [self.power[i][z] for i in range(self.n)]

    def trace(self, z):
        return xor(self.conjugates(z))

    def normal(self, z):
        return rank(self.conjugates(z)) == self.n


def tables(base):
    """word -> element and element -> word"""
    n = len(base)
    element = [0] * (1 << n)
    for w in range(1, 1 << n):
        top = w.bit_length() - 1
        element[w] = element[w ^ (1 << top)] ^ base[top]
    word = [0] * (1 << n)
    for w, z in enumerate(element):
        word[z] = w
    return element, word


def move(p, w):
    """permutation p of the bit positions, applied to the word w: bit l goes to position p[l]"""
    r = 0
    for l, m in enumerate(p):
        if w >> l & 1:
            r |= 1 << m
    return r


def compose(p, q):
    return tuple(p[x] for x in q)


def perm_power(p, k):
    r = tuple(range(len(p)))
    for _ in range(k):
        r = compose(p, r)
    return r


def cycle_lengths(p):
    seen, out = [False] * len(p), []
    for s in range(len(p)):
        c, x = 0, s
        while not seen[x]:
            seen[x] = True
            x = p[x]
            c += 1
        if c:
            out.append(c)
    return tuple(sorted(out))


def swap_positions(h):
    """bits 0..h-1 are b, bits h..2h-1 are a"""
    return tuple((l + h) % (2 * h) for l in range(2 * h))


def gl_order(n):
    r = 1
    for i in range(n):
        r *= 2 ** n - 2 ** i
    return r


def units(n):
    """number of units of F_2[x]/(x^n - 1)"""
    return sum(1 for u in range(1, 1 << n) if poly_gcd((1 << n) | 1, u) == 1)


def v2(x):
    return (x & -x).bit_length() - 1 if x else 10 ** 9


FIELDS = {n: Field(n) for n in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16)}
check("the moduli used for the fields are irreducible", all(irreducible(f) for f in MODULUS.values()), True)

# ---------------------------------------------------------------------------
# Part 1  normal elements
# ---------------------------------------------------------------------------

NORMAL = {n: [z for z in range(1 << n) if FIELDS[n].normal(z)] for n in range(1, 11)}
NU = {n: len(NORMAL[n]) for n in NORMAL}
check("the numbers of normal elements for n = 1..10 are 1, 2, 3, 8, 15, 24, 49, 128, 189, 480",
      [NU[n] for n in range(1, 11)], [1, 2, 3, 8, 15, 24, 49, 128, 189, 480])
check("n = 1..10: they equal the numbers of units of F_2[x]/(x^n - 1)",
      [NU[n] for n in range(1, 11)], [units(n) for n in range(1, 11)])
check("n = 1..10: 'normal if and only if the trace is 1' holds exactly for n = 1, 2, 4, 8",
      [n for n in range(1, 11) if NORMAL[n] == [z for z in range(1 << n) if FIELDS[n].trace(z) == 1]],
      [1, 2, 4, 8])
check("n = 16: all 65536 elements, normal if and only if the trace is 1",
      all(FIELDS[16].normal(z) == (FIELDS[16].trace(z) == 1) for z in range(1 << 16)), True)

for n in (2, 3, 4, 5):
    F, sets, types = FIELDS[n], 0, set()
    for s in combinations(range(1, 1 << n), n):
        chosen = set(s)
        if all(F.square[z] in chosen for z in s) and rank(s) == n:
            sets += 1
            types.add(cycle_lengths([s.index(F.square[z]) for z in s]))
    check("n = %d: among all bases, %d labelled ones are permuted by squaring, always in one %d-cycle"
          % (n, factorial(n - 1) * NU[n], n),
          (sets * factorial(n), types), (factorial(n - 1) * NU[n], {(n,)}))


def cube_field_count(n, modulus):
    """labelled bases of F_(3^n) over F_3 that are permuted by z -> z^3; modulus = low coefficients of x^n"""
    elements = list(product(range(3), repeat=n))

    def times(u, v):
        c = [0] * (2 * n - 1)
        for i, a in enumerate(u):
            for j, b in enumerate(v):
                c[i + j] += a * b
        for d in range(2 * n - 2, n - 1, -1):
            for i, m in enumerate(modulus):
                c[d - n + i] += c[d] * m
        return tuple(x % 3 for x in c[:n])

    def independent(vs):
        combos = {tuple(sum(c * v[i] for c, v in zip(cs, vs)) % 3 for i in range(n))
                  for cs in product(range(3), repeat=n)}
        return len(combos) == 3 ** n
    cube = {z: times(z, times(z, z)) for z in elements}
    count = 0
    for s in combinations([z for z in elements if any(z)], n):
        if {cube[z] for z in s} == set(s) and independent(s):
            count += factorial(n)
    return count


# x^2 = -1 and x^3 = x + 2; F_3[x]/(x^2 - 1) has 4 units, F_3[x]/(x^3 - 1) has 18
check("fields with 9 and 27 elements over F_3: 1! * 4 and 2! * 18 labelled bases are permuted by z -> z^3",
      (cube_field_count(2, (2, 0)), cube_field_count(3, (2, 1, 0))), (4, 36))

for n in (3, 4, 6, 8):
    F, ok, count = FIELDS[n], True, 0
    invertible = [u for u in range(1, 1 << n) if poly_gcd((1 << n) | 1, u) == 1]
    for z in NORMAL[n]:
        conj = F.conjugates(z)
        images = {xor(conj[i] for i in range(n) if u >> i & 1) for u in invertible}
        ok &= images == set(NORMAL[n]) and len(images) == len(invertible)
    check("n = %d: the units of F_2[x]/(x^n - 1) permute the normal elements simply transitively" % n, ok, True)

# ---------------------------------------------------------------------------
# Part 2  the field with 16 elements, all bridges
# ---------------------------------------------------------------------------

F16 = FIELDS[4]
SQ, HALF = F16.square, F16.power[2]
TR = [F16.trace(z) for z in range(16)]
SWAP = swap_positions(2)                                      # o1, o2, i1, i2 = positions 3, 2, 1, 0
S4 = list(permutations(range(4)))
FOUR_CYCLES = [p for p in S4 if cycle_lengths(p) == (4,)]
SUBFIELD = [z for z in range(16) if HALF[z] == z]
DIAGONAL = {0, 5, 10, 15}
check("the subfield with 4 elements has the masks 0, 1, 6, 7, and the trace is bit 3 of the mask",
      (SUBFIELD, TR), ([0, 1, 6, 7], [z >> 3 for z in range(16)]))

bridges = {}                                                  # base -> (D, S, pi or None)
images_of_subfield, one_under_s = Counter(), Counter()
one_permutation = label_facts = s_gives_diagonal = d_half_is_permutation = True
for base in permutations(range(1, 16), 4):
    if rank(base) < 4:
        continue
    element, word = tables(base)
    d = {word[z] for z in SUBFIELD} == DIAGONAL and word[1] == 15
    s = all(word[HALF[z]] == move(SWAP, word[z]) for z in range(16))
    pis = [p for p in S4 if all(word[SQ[base[l]]] == 1 << p[l] for l in range(4))]
    if pis:
        one_permutation &= len(pis) == 1 and all(word[SQ[z]] == move(pis[0], word[z]) for z in range(16))
        label_facts &= word[1] == 15 and all(bin(word[z]).count("1") % 2 == TR[z] for z in range(16))
        images_of_subfield[tuple(sorted(word[z] for z in SUBFIELD))] += 1
    if s:
        s_gives_diagonal &= {word[z] for z in SUBFIELD} == DIAGONAL
        one_under_s[word[1]] += 1
    elif {word[z] for z in SUBFIELD} == DIAGONAL:
        d_half_is_permutation &= not all(bin(word[HALF[x]]).count("1") == 1 for x in base)
    bridges[base] = (d, s, pis[0] if pis else None)

count = Counter((d, s, p is not None) for d, s, p in bridges.values())


def total(*need):
    return sum(c for key, c in count.items() if all(key["DSP".index(x)] for x in need))


check("there are 20160 bridges for the field with 16 elements", len(bridges), 20160)
check("192 satisfy (D), 96 satisfy (S), 48 satisfy (P)", (total("D"), total("S"), total("P")), (192, 96, 48))
check("32 satisfy (D) and (S)", total("D", "S"), 32)
check("16 satisfy (D) and (P), 16 satisfy (S) and (P), 16 satisfy all three",
      (total("D", "P"), total("S", "P"), total("D", "S", "P")), (16, 16, 16))
by_cycle = Counter(p for _, _, p in bridges.values() if p)
check("(P): the permutation is unique, and exactly the six 4-cycles occur, 8 bridges each",
      (one_permutation, by_cycle), (True, Counter({p: 8 for p in FOUR_CYCLES})))
check("(P): the image of 1 is 1111, and the parity of the label of z is the trace of z", label_facts, True)
check("(S): the subfield goes to the labels 0, 5, 10, 15", s_gives_diagonal, True)
check("(P): the image of the subfield is {0,5,10,15}, {0,3,12,15} or {0,6,9,15}, 16 bridges each",
      images_of_subfield, Counter({(0, 5, 10, 15): 16, (0, 3, 12, 15): 16, (0, 6, 9, 15): 16}))
check("(S): the image of 1 is 5, 10, 15 for 32 bridges each", one_under_s, Counter({5: 32, 10: 32, 15: 32}))
check("if the subfield goes to the diagonal and z^4 becomes a bit permutation, then (S) holds",
      d_half_is_permutation, True)
conjugates = F16.conjugates(8)                                # zeta^3 and its powers 2, 4, 8
example = (conjugates[3], conjugates[1], conjugates[2], conjugates[0])
check("example: basis beta, beta^2, beta^4, beta^8 at o1, i1, o2, i2 with beta = zeta^3 gives (P) without (S), "
      "with the cycle o1 -> i1 -> o2 -> i2 -> o1; the subfield goes to {0,3,12,15}",
      (bridges[example], sorted(tables(example)[1][z] for z in SUBFIELD)),
      ((False, False, (3, 2, 0, 1)), [0, 3, 12, 15]))

# ---------------------------------------------------------------------------
# Part 3  Theorem 4
# ---------------------------------------------------------------------------

ORBIT = {z: frozenset(F16.conjugates(z)) for z in range(16)}
pairs, solutions_ok, criterion, traces, repaired_ok, best = Counter(), True, True, True, True, set()
all_three = [b for b, (d, s, p) in bridges.items() if d and s and p]
for base, (d, s, p) in bridges.items():
    if not (d and s):
        continue
    element, word = tables(base)
    solutions = [(q, e) for q in S4 for e in (0, 1)
                 if all(word[SQ[z]] == move(q, word[z]) ^ (15 * e * TR[z]) for z in range(16))]
    if len(solutions) != 1:
        solutions_ok = False
        continue
    pi, eps = solutions[0]
    pairs[pi, eps] += 1
    solutions_ok &= cycle_lengths(pi) == (4,) and compose(pi, pi) == SWAP and (eps == 0) == (p is not None)
    traces &= all(TR[z] == 1 for z in base)
    criterion &= (eps == 1) == (ORBIT[base[3]] != ORBIT[base[2]])
    if eps == 1:
        new = [word[z] ^ (15 * ((word[z] >> 2 & 1) ^ (word[z] & 1))) for z in range(16)]
        new_base = tuple(new.index(1 << l) for l in range(4))
        equal = [z for z in range(16) if new[z] == word[z]]
        repaired_ok &= bridges[new_base] == (True, True, pi) and tables(new_base)[1] == new
        repaired_ok &= len(equal) == 8 and set(SUBFIELD) <= set(equal)
        repaired_ok &= all(word[SQ[z] ^ TR[z]] == move(pi, word[z]) for z in range(16))
        best.add(max(sum(tables(b)[1][z] == word[z] for z in range(16)) for b in all_three))
check("(D) and (S): exactly one pair (pi, eps) solves B(z^2) = pi(B(z)) + eps Tr(z) 1111, "
      "pi is a 4-cycle whose square is the swap, eps = 0 exactly under (P)", solutions_ok, True)
check("four pairs (pi, eps) occur, 8 bridges each", sorted(pairs.values()), [8, 8, 8, 8])
check("the two values of pi are the two 4-cycles whose square is the swap",
      {p for p, _ in pairs}, {p for p in FOUR_CYCLES if compose(p, p) == SWAP})
check("all four basis elements have trace 1", traces, True)
check("eps = 1 exactly when the pairs at o1, i1 and at o2, i2 lie in different normal bases", criterion, True)
check("eps = 1: adding (bit o2 + bit i2) 1111 gives a bridge with (D), (S), (P) and the same pi, "
      "equal on 8 elements including the subfield", repaired_ok, True)
check("eps = 1: no bridge with (D), (S), (P) agrees with the given one on more than 8 elements", best, {8})
D4 = [p for p in S4 if compose(p, SWAP) == compose(SWAP, p)]
orbits = {frozenset(tuple(b[p[l]] for l in range(4)) for p in D4) for b in all_three}
check("renamings of positions that commute with the swap form a group of order 8 with two free orbits on "
      "the 16 bridges with (S) and (P)", (len(D4), sorted(len(o) for o in orbits)), (8, [8, 8]))
check("the two orbits belong to the normal bases {8,10,12,15} and {9,11,13,14}",
      sorted(sorted({tuple(sorted(b)) for b in o}) for o in orbits), [[(8, 10, 12, 15)], [(9, 11, 13, 14)]])


def value(coefficients, z):
    r, power = 0, 1
    for c in coefficients:
        if c:
            r ^= power
        power = F16.mul(power, z)
    return r


check("they are the roots of x^4+x^3+x^2+x+1 and of x^4+x^3+1",
      ([z for z in range(16) if value((1, 1, 1, 1, 1), z) == 0],
       [z for z in range(16) if value((1, 0, 0, 1, 1), z) == 0]), ([8, 10, 12, 15], [9, 11, 13, 14]))

# ---------------------------------------------------------------------------
# Part 4  the bridge of section 38.33
# ---------------------------------------------------------------------------


def bits(m):
    return m >> 3 & 1, m >> 2 & 1, m >> 1 & 1, m & 1


def pack(y3, y2, y1, y0):
    return 8 * y3 + 4 * y2 + 2 * y1 + y0


def book(m):
    b3, b2, b1, b0 = bits(m)
    return pack(b3 ^ b0, b2 ^ b0, b2 ^ b1 ^ b0, b1 ^ b0)


def book_inverse(w):
    y3, y2, y1, y0 = bits(w)
    return pack(y3 ^ y0 ^ y1 ^ y2, y0 ^ y1, y1 ^ y2, y0 ^ y1 ^ y2)


def modified(m):
    b3, b2, b1, b0 = bits(m)
    return pack(b3 ^ b2 ^ b1 ^ b0, b1 ^ b0, b0, b2 ^ b0)


def rotate(w):
    return (w << 1) & 15 | w >> 3


ZETA = [1]
for _ in range(14):
    ZETA.append(F16.mul(ZETA[-1], 2))
LOG = {z: i for i, z in enumerate(ZETA)}
B4, B4M = [book(m) for m in range(16)], [modified(m) for m in range(16)]
base4 = tuple(B4.index(1 << l) for l in range(4))
base4m = tuple(B4M.index(1 << l) for l in range(4))
check("B_4 has the inverse printed in section 38.33", [book_inverse(B4[m]) for m in range(16)], list(range(16)))
check("B_4 on 0..15", B4, [0, 15, 3, 12, 6, 9, 5, 10, 8, 7, 11, 4, 14, 1, 13, 2])
check("B_4 satisfies (D) and (S) and not (P)", bridges[base4], (True, True, None))
check("the basis of B_4 at y3, y2, y1, y0 is zeta^3, zeta^7, zeta^12, zeta^13",
      [LOG[base4[l]] for l in (3, 2, 1, 0)], [3, 7, 12, 13])
check("squaring takes the labels 1000, 0100, 0010, 0001 of B_4 to 1110, 0111, 1011, 1101",
      [format(B4[SQ[base4[l]]], "04b") for l in (3, 2, 1, 0)], ["1110", "0111", "1011", "1101"])
check("B_4(z^4) = 4 q_in + q_out for every z", all(B4[HALF[z]] == 4 * (B4[z] & 3) + (B4[z] >> 2) for z in range(16)),
      True)
check("B_4(z^2) = rotation of B_4(z), complemented exactly when bit 3 of z is 1",
      all(B4[SQ[z]] == rotate(B4[z]) ^ (15 * (z >> 3)) for z in range(16)), True)
check("the modified bridge is B_4 + (b2 + b1) 1111",
      B4M, [B4[m] ^ (15 * ((m >> 2 ^ m >> 1) & 1)) for m in range(16)])
check("the modified bridge on 0..15", B4M, [0, 15, 12, 3, 9, 6, 5, 10, 8, 7, 4, 11, 1, 14, 13, 2])
check("the modified bridge satisfies (D), (S), (P) with the rotation 0 -> 1 -> 2 -> 3 -> 0 of positions",
      bridges[base4m], (True, True, (1, 2, 3, 0)))
check("the modified bridge turns squaring into the rotation of the four bits",
      all(B4M[SQ[z]] == rotate(B4M[z]) for z in range(16)), True)
check("the two bridges agree exactly on the masks 0, 1, 6, 7, 8, 9, 14, 15",
      [z for z in range(16) if B4[z] == B4M[z]], [0, 1, 6, 7, 8, 9, 14, 15])
check("the basis of the modified bridge at y3, y2, y1, y0 is zeta^3, zeta^9, zeta^12, zeta^6",
      [LOG[base4m[l]] for l in (3, 2, 1, 0)], [3, 9, 12, 6])
pure = sum(1 for z in product(range(16), repeat=3)
           if all(B4[SQ[c]] == rotate(B4[c]) for c in z))
check("three axes: with B_4 squaring only rotates the three nibbles for 512 of the 4096 states", pure, 512)

# ---------------------------------------------------------------------------
# Part 5  counts for n = 2h
# ---------------------------------------------------------------------------

for n in (2, 4, 6):
    h, F = n // 2, FIELDS[n]
    half, with_s, with_ds, with_sp, traces_basis, ones = F.power[h], 0, 0, 0, True, Counter()
    for a in product(range(1 << n), repeat=h):
        b = [half[x] for x in a]
        full = rank(list(a) + b) == n
        traces_basis &= full == (rank([x ^ y for x, y in zip(a, b)]) == h)
        if full:
            with_s += 1
            with_ds += xor(a) ^ xor(b) == 1
            members = set(a) | set(b)
            with_sp += {F.square[x] for x in members} == members
            element, word = tables(b + list(a))
            ones[word[1]] += 1
    size = 2 ** (h * h) * gl_order(h)
    check("n = %d: %d bridges satisfy (S), %d satisfy (D) and (S), %d satisfy (S) and (P)"
          % (n, size, size // (2 ** h - 1), 2 ** (h - 1) * factorial(h - 1) * NU[n]),
          (with_s, with_ds, with_sp),
          (size, size // (2 ** h - 1), 2 ** (h - 1) * factorial(h - 1) * NU[n]))
    check("n = %d: the pairs a_j, a_j' form a basis exactly when their sums form a basis of the subfield, "
          "for all %d choices" % (n, (1 << n) ** h), traces_basis, True)
    check("n = %d: under (S) every nonzero label (c, c) is the image of 1 equally often" % n,
          ones, Counter({(1 << h | 1) * c: size // (2 ** h - 1) for c in range(1, 1 << h)}))
small = []
for b in permutations((1, 2, 3), 2):                          # the six bridges for the field with 4 elements
    word, squares = tables(b)[1], [FIELDS[2].square[x] for x in b]
    small.append((word[1] == 3, [word[x] for x in squares] == [2, 1], set(squares) == set(b)))
check("n = 2: (D), (S) and (P) hold for the same two of the six bridges",
      sorted(small), [(False,) * 3] * 4 + [(True,) * 3] * 2)
check("n = 8: the formulas give 88080384 bridges with (D) and (S) and 6144 with (P) as well, one in 14336",
      (2 ** 16 * gl_order(4) // 15, 2 ** 3 * factorial(3) * NU[8], 2 ** 16 * gl_order(4) // 15 // 6144),
      (88080384, 6144, 14336))
for n in (2, 4, 6, 8):
    h, swap, c = n // 2, swap_positions(n // 2), 0
    for rest in permutations(range(1, n)):                    # the n-cycles 0 -> rest[0] -> rest[1] -> ...
        order = (0,) + rest
        c += all(order[(i + h) % n] == swap[order[i]] for i in range(n))
    check("%d of the %d-cycles have the swap as their power %d" % (2 ** (h - 1) * factorial(h - 1), n, h),
          c, 2 ** (h - 1) * factorial(h - 1))

# ---------------------------------------------------------------------------
# Part 6  the field with 256 elements
# ---------------------------------------------------------------------------

F256 = FIELDS[8]
relative = [z ^ F256.power[4][z] for z in range(256)]
sub16 = [z for z in range(256) if F256.power[4][z] == z]


def trace_down(z, d):
    """absolute trace of an element of the subfield with 2^d elements"""
    return xor(F256.power[i][z] for i in range(d))


normal16 = [z for z in sub16 if rank([F256.power[i][z] for i in range(4)]) == 4]
check("256 elements: 128 normal elements in 16 normal bases",
      (NU[8], len({frozenset(F256.conjugates(z)) for z in NORMAL[8]})), (128, 16))
polynomials = [f for f in range(256, 512) if irreducible(f) and f >> 7 & 1]


def minimal_polynomial(z):
    coefficients = [1]
    for c in F256.conjugates(z):
        shifted = [0] + coefficients
        for i, a in enumerate(coefficients):
            shifted[i] ^= F256.mul(a, c)
        coefficients = shifted
    return sum(a << i for i, a in enumerate(coefficients))


check("their minimal polynomials are the 16 irreducible polynomials of degree 8 with x^7-coefficient 1",
      sorted({minimal_polynomial(z) for z in NORMAL[8]}), polynomials)
rotation_ok = subfields_ok = parity_ok = fold_ok = True
for z in NORMAL[8]:
    element, word = tables(F256.conjugates(z))
    rotation_ok &= all(word[F256.square[y]] == ((word[y] << 1) & 255 | word[y] >> 7) for y in range(256))
    subfields_ok &= [sorted(word[y] for y in range(256) if F256.power[d][y] == y) for d in (4, 2, 1)] == \
        [[17 * i for i in range(16)], [0, 85, 170, 255], [0, 255]]
    parity_ok &= all(bin(word[y]).count("1") % 2 == F256.trace(y) for y in range(256))
    low = [F256.power[i][relative[z]] for i in range(4)]
    fold_ok &= all(word[xor(low[i] for i in range(4) if w >> i & 1)] == 17 * w for w in range(16))
check("for every normal element the bridge along the cycle +1 turns squaring into the rotation of a byte",
      rotation_ok, True)
check("the subfields with 16, 4, 2 elements become the bytes with period 4, 2, 1", subfields_ok, True)
check("the parity of the byte is the trace", parity_ok, True)
check("beta + beta^16 is normal in the subfield with 16 elements, and each normal element there has 16 lifts",
      Counter(relative[z] for z in NORMAL[8]), Counter({w: 16 for w in normal16}))
check("the restriction to that subfield, read on the folded positions, is the bridge of beta + beta^16",
      fold_ok, True)
folds = True
for u in range(256):
    folded = (u & 15) ^ (u >> 4)
    for z in range(256):
        left = relative[xor(F256.power[i][z] for i in range(8) if u >> i & 1)]
        folds &= left == xor(F256.power[i][relative[z]] for i in range(4) if folded >> i & 1)
check("t(u z) = (folded u) t(z) for all 256 elements u of F_2[x]/(x^8 - 1) and all z", folds, True)
families = set()
for z in NORMAL[8]:
    down4 = relative[z]
    down2 = down4 ^ F256.power[2][down4]
    down1 = down2 ^ F256.power[1][down2]
    families.add((down1, down2, down4, z))
check("coherent families for the fields with 2, 4, 16, 256 elements: 1, 2, 8, 128 up to each level, all starting with 1",
      ([len({f[:i] for f in families}) for i in (1, 2, 3, 4)], {f[0] for f in families}), ([1, 2, 8, 128], {1}))

# ---------------------------------------------------------------------------
# Part 7  products of matrix units
# ---------------------------------------------------------------------------


def respects(theta, size):
    """Does E_ab -> E_theta(ab) preserve all products of matrix units, or reverse all of them?
    Labels are size * a + b.  Returns 'auto', 'anti' or None.  Uses only the multiplication rule."""
    auto = anti = True
    split = [divmod(t, size) for t in theta]
    for p in range(size * size):
        a, b = divmod(p, size)
        pa, pb = split[p]
        for q in range(size * size):
            c, d = divmod(q, size)
            qc, qd = split[q]
            image = theta[a * size + d] if b == c else None
            if auto and (pa * size + qd if pb == qc else None) != image:
                auto = False
            if anti and (qc * size + pb if qd == pa else None) != image:
                anti = False
            if not (auto or anti):
                return None
    return "auto" if auto else "anti"


def form(theta, size):
    """theta(a,b) = (ta, tb) or (tb, ta) for a permutation t"""
    t = [divmod(theta[a * size + a], size) for a in range(size)]
    if any(x != y for x, y in t):
        return None
    t = [x for x, _ in t]
    if all(theta[a * size + b] == t[a] * size + t[b] for a in range(size) for b in range(size)):
        return "auto"
    if all(theta[a * size + b] == t[b] * size + t[a] for a in range(size) for b in range(size)):
        return "anti"
    return None


for size, number in ((2, 4), (3, 12)):
    results = Counter()
    for theta in permutations(range(size * size)):
        r = respects(theta, size)
        if (r is None) != (form(theta, size) is None):
            results["different"] += 1
        results[r is not None] += 1
    check("size %d: of the %d permutations of the matrix units, %d preserve or reverse all products, "
          "exactly those of the form (ta,tb) or (tb,ta)" % (size, factorial(size * size), number),
          (results[True], results["different"]), (number, 0))

transposition = [4 * (w & 3) + (w >> 2) for w in range(16)]
check("the exchange of row and column reverses products and does not preserve them",
      respects(transposition, 4), "anti")
beats = Counter()
for base, (d, s, p) in bridges.items():
    if s:
        element, word = tables(base)
        beats[tuple(respects([word[F16.power[j][element[w]]] for w in range(16)], 4) for j in range(4))] += 1
check("all 96 bridges with (S): z and z^4 respect composition, z^2 and z^8 do not",
      beats, Counter({("auto", None, "anti", None): 96}))

fixed = [w for w in range(16) if transposition[w] == w]
moved = [w for w in range(16) if transposition[w] > w]
roots, bad, square_roots = 0, 0, True


def pairings(items):
    if not items:
        yield ()
        return
    first = items[0]
    for i in range(1, len(items)):
        for rest in pairings(items[1:i] + items[i + 1:]):
            yield ((first, items[i]),) + rest


for x, y in combinations(fixed, 2):
    for pairing in pairings(tuple(moved)):
        for flips in product((0, 1), repeat=3):
            theta = list(range(16))
            theta[x], theta[y] = y, x
            for (u, w), flip in zip(pairing, flips):
                if flip:
                    w = transposition[w]
                theta[u], theta[w] = w, transposition[u]
                theta[transposition[u]], theta[transposition[w]] = transposition[w], u
            square_roots &= [theta[theta[w]] for w in range(16)] == transposition
            square_roots &= cycle_lengths(theta) == cycle_lengths(SQ)
            roots += 1
            bad += respects(theta, 4) is not None
check("all 720 permutations of the 16 labels that have the cycle type of squaring and the swap as square: "
      "none respects composition", (roots, square_roots, bad), (720, True, 0))


def partitions(total_, parts):
    if total_ == 0:
        yield ()
        return
    for i, p in enumerate(parts):
        if p <= total_:
            for rest in partitions(total_ - p, parts[i:]):
                yield (p,) + rest


def realisable(h):
    """Is the cycle type of squaring on 2^(2h) elements that of some (ta,tb) or (tb,ta)?"""
    n, size = 2 * h, 1 << h
    divisors = [d for d in range(n, 0, -1) if n % d == 0]
    target = [2 ** gcd(j, n) for j in divisors]
    kinds = set()
    for t in partitions(size, divisors):
        fix = {j: sum(c for c in t if j % c == 0) for j in divisors + [2 * d for d in divisors]}
        if [fix[j] ** 2 for j in divisors] == target:
            kinds.add("auto")
        if [fix[2 * j] if j % 2 else fix[j] ** 2 for j in divisors] == target:
            kinds.add("anti")
    return kinds


check("number of solutions of z^(2^j) = z in the fields with 2^n elements, n = 2, 4, 6, 8: 2^gcd(j,n)",
      all(sum(FIELDS[n].power[j][z] == z for z in range(1 << n)) == 2 ** gcd(j, n)
          for n in (2, 4, 6, 8) for j in range(1, n + 1)), True)
for h in range(1, 8):
    check("h = %d: %s bijection between the field with 2^%d elements and the labels makes z^2 respect composition"
          % (h, "some" if h % 2 else "no", 2 * h), realisable(h), {"anti"} if h % 2 else set())


def sharp_bridge(h):
    """The bridge of Theorem 6(b): products of a normal element of degree h' and one of degree 2^(v+1)."""
    n, v = 2 * h, v2(h)
    odd, two = h >> v, 2 << v
    F = FIELDS[n]
    gamma = next(z for z in range(1, F.size) if F.power[odd][z] == z
                 and rank([F.power[i][z] for i in range(odd)]) == odd)
    delta = next(z for z in range(1, F.size) if F.power[two % n][z] == z
                 and xor(F.power[i][z] for i in range(two)) == 1)
    base = [0] * n
    for i in range(odd):
        for e in range(1 << v):
            position = i * (1 << v) + e
            base[h + position] = F.mul(F.power[i][gamma], F.power[e][delta])
            base[position] = F.mul(F.power[i][gamma], F.power[(e + (1 << v)) % n][delta])
    return F, base


for h in range(1, 7):
    F, base = sharp_bridge(h)
    n, size = 2 * h, 1 << h
    element, word = tables(base)
    swap = swap_positions(h)
    good = sorted(element) == list(range(1 << n)) and {F.square[x] for x in base} == set(base)
    good &= all(word[F.power[h][x]] == 1 << swap[l] for l, x in enumerate(base))
    powers = []
    for j in range(n):
        theta = [word[F.power[j][element[w]]] for w in range(1 << n)]
        kind = form(theta, size)
        if h <= 3:
            good &= kind == respects(theta, size)
        if kind:
            powers.append(j)
    expected = [j for j in range(n) if v2(j) >= v2(h)]
    check("h = %d: an explicit bridge with (S) and (P) for which z^(2^j) respects composition exactly for j in %s"
          % (h, expected), (good, powers), (True, expected))


def block_matrix(sizes, exchanged):
    """rows of theta on X + X as bit masks, theta = t + t or (a,b) -> (tb, ta), t = 1 + nilpotent blocks"""
    d, t, s = sum(sizes), [], 0
    for c in sizes:
        t += [1 << s + i | (1 << s + i + 1 if i + 1 < c else 0) for i in range(c)]
        s += c
    return [r << d for r in t] + t if exchanged else t + [r << d for r in t]


def kernel_dimensions(rows, steps):
    """dim ker (theta + 1)^i for i = 1..steps"""
    d = len(rows)
    nilpotent = [r ^ 1 << i for i, r in enumerate(rows)]
    current, out = nilpotent, []
    for _ in range(steps):
        out.append(d - rank(current))
        current = [xor(nilpotent[j] for j in range(d) if r >> j & 1) for r in current]
    return out


for n, axes in ((4, range(1, 8)), (8, range(1, 5))):
    h, ok = n // 2, True
    for m in axes:
        target = [m * i for i in range(1, n + 1)]             # m Jordan blocks of size n
        for exchanged in (False, True):
            found = [p for p in partitions(h * m, list(range(n, 0, -1)))
                     if kernel_dimensions(block_matrix(p, exchanged), n) == target]
            ok &= found == ([(n,) * (m // 2)] if m % 2 == 0 else [])
    check("n = %d, up to %d axes: a linear bijection that makes z^2 respect composition exists exactly for an even "
          "number m of axes, with m/2 blocks of size %d" % (n, max(axes), n), ok, True)

kinds = []
for exchanged in (False, True):
    rows = block_matrix((4,), exchanged)

    def apply(w):
        return sum((bin(r & w).count("1") & 1) << i for i, r in enumerate(rows))
    theta = [apply(w) for w in range(256)]

    def orbit(w):
        out = [w]
        for _ in range(3):
            out.append(theta[out[-1]])
        return out
    first = next(w for w in range(256) if rank(orbit(w)) == 4)
    second = next(w for w in range(256) if rank(orbit(first) + orbit(w)) == 8)
    source = F16.conjugates(8) + [16 * z for z in F16.conjugates(8)]
    goal = orbit(first) + orbit(second)
    element, word = tables(source)
    image = [xor(goal[i] for i in range(8) if word[z] >> i & 1) for z in range(256)]
    inverse = {w: z for z, w in enumerate(image)}
    moved_by_square = [image[SQ[inverse[w] & 15] | SQ[inverse[w] >> 4] << 4] for w in range(256)]
    kinds.append((len(inverse), respects(moved_by_square, 16)))
check("two axes of 16 elements: explicit linear bijections make z^2 an automorphism and an antiautomorphism",
      kinds, [(256, "auto"), (256, "anti")])
t = list(range(64))
for i in range(8, 64, 4):
    t[i:i + 4] = [i + 1, i + 2, i + 3, i]
exchange = [64 * t[b] + t[a] for a in range(64) for b in range(64)]
three = [SQ[z & 15] | SQ[z >> 4 & 15] << 4 | SQ[z >> 8] << 8 for z in range(4096)]
check("three axes of 16 elements: (tb, ta) with 8 fixed points and 14 four-cycles of t has the cycle type of z^2, "
      "8 fixed points, 28 two-cycles, 1008 four-cycles",
      (Counter(cycle_lengths(exchange)), Counter(cycle_lengths(three)), form(exchange, 64)),
      (Counter({1: 8, 2: 28, 4: 1008}),) * 2 + ("anti",))


def three_axes(bridge):
    """squaring on the labels (a1 a2 a3, b1 b2 b3) of three axes"""
    inverse = [bridge.index(w) for w in range(16)]
    theta = []
    for a in product(range(4), repeat=3):
        for b in product(range(4), repeat=3):
            w = [bridge[SQ[inverse[4 * x + y]]] for x, y in zip(a, b)]
            theta.append(64 * sum((c >> 2) * 4 ** (2 - i) for i, c in enumerate(w))
                         + sum((c & 3) * 4 ** (2 - i) for i, c in enumerate(w)))
    return theta


both = []
for bridge in (B4, B4M):
    theta = three_axes(bridge)
    both.append((form(theta, 64), [theta[w] for w in theta] == [64 * (w & 63) + (w >> 6) for w in range(4096)]))
check("three axes with B_4 or the modified bridge: z^2 does not respect composition, z^4 is the transposition",
      both, [(None, True), (None, True)])
check("j m = h modulo 2h has an even solution m exactly when v(j) < v(h), for h <= 40",
      all(any(j * m % (2 * h) == h for m in range(0, 4 * h, 2)) == (v2(j) < v2(h))
          for h in range(1, 41) for j in range(2 * h)), True)

# ---------------------------------------------------------------------------
# Part 8  permutations of the bit positions
# ---------------------------------------------------------------------------

for h in (1, 2, 3, 4):
    n, size, swap = 2 * h, 1 << h, swap_positions(h)
    expected = set()
    for alpha in permutations(range(h)):
        both_halves = alpha + tuple(h + x for x in alpha)
        expected |= {both_halves, compose(swap, both_halves)}
    found, long_cycle = set(), False
    for p in permutations(range(n)):
        units_kept = True
        for a in range(size):                                 # E_aa is idempotent
            x, y = divmod(move(p, a * size + a), size)
            if x != y:
                units_kept = False
                break
        if units_kept and form([move(p, w) for w in range(1 << n)], size):
            found.add(p)
            long_cycle |= cycle_lengths(p) == (n,)
    check("h = %d: %d of the %d permutations of the bit positions respect composition, the group S_%d x <swap>; "
          "it contains %s %d-cycle" % (h, 2 * factorial(h), factorial(n), h, "a" if h % 2 else "no", n),
          (found == expected, len(found), long_cycle), (True, 2 * factorial(h), h % 2 == 1))
PAIRINGS = [frozenset((frozenset((0, x)), frozenset({1, 2, 3} - {x}))) for x in (1, 2, 3)]


def act(p, pairing):
    return frozenset(frozenset(p[l] for l in pair) for pair in pairing)


check("every 4-cycle preserves exactly one of the three pairings of the four positions, the orbits of its square",
      all([q for q in PAIRINGS if act(p, q) == q] == [frozenset(frozenset((l, p[p[l]])) for l in range(4))]
          for p in FOUR_CYCLES), True)
klein = [p for p in S4 if respects([move(p, w) for w in range(16)], 4)]
check("h = 2: checked on products of matrix units, only the identity and the three double transpositions "
      "respect composition", sorted(klein), [(0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)])

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
