"""Replay of the finite exact claims in section 38.38 (bare binary 2^3 and the
distributive wiring law (A x B)^3 = A^3 x B^3).

Checks the exponent identities and tower sizes 8, 64, 4096; the bit-weight
packing flat_8 and the axes changed by integer +1 (carry) versus XOR flips; the
carry-free F_2 cross product on F_2^3 (cycle, self-annihilation, bilinearity,
Jacobi, non-associativity, symmetry); the zip/unzip bijections on 64 and 4096
tuples, the 512-element fibres of the second projection and their agreement
with the F_16 trace; and the flattened values 42, 21, 2730, 1365, 273.
All checks are exhaustive over the finite sets involved.

Run: python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s38.py
"""

import sys
from itertools import product
from collections import Counter

checks = 0
failures = 0


def check(label, got, expected):
    global checks, failures
    checks += 1
    if got == expected:
        print("ok   " + label)
    else:
        failures += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


S = "\u00a738.38 "  # section sign

# ---------------------------------------------------------------------------
# Conventions (as stated in the section):
#   points of 2^3 are ordered triples (x, y, z);
#   flat_8(x, y, z) = x + 2y + 4z  (x is the least significant bit);
#   flat_64(((g_x,p_x),(g_y,p_y),(g_z,p_z))) = sum_k (2 g_k + p_k) 4^k;
#   flat_4096(((f_x,m_x),...)) = sum_k (flat_8(f_k) + 8 m_k) 16^k;
#   F_16 = F_2[zeta]/(zeta^4 + zeta + 1) (the modulus fixed in section 38.35),
#   iota_16(c) = sum_j b_j zeta^j with c = sum_j b_j 2^j.
# ---------------------------------------------------------------------------

B3 = list(product((0, 1), repeat=3))
EX, EY, EZ = (1, 0, 0), (0, 1, 0), (0, 0, 1)
ZERO = (0, 0, 0)


def flat8(v):
    x, y, z = v
    return x + 2 * y + 4 * z


def unflat8(n):
    return (n & 1, (n >> 1) & 1, (n >> 2) & 1)


def flip_x(v):
    x, y, z = v
    return (x ^ 1, y, z)


def changed_axes(u, v):
    return [i for i in range(3) if u[i] != v[i]]


def xor3(a, b):
    return tuple(i ^ j for i, j in zip(a, b))


def cross_f2(a, b):
    # (a_y b_z + a_z b_y, a_z b_x + a_x b_z, a_x b_y + a_y b_x) over F_2
    ax, ay, az = a
    bx, by, bz = b
    return ((ay & bz) ^ (az & by), (az & bx) ^ (ax & bz), (ax & by) ^ (ay & bx))


def unzip3(t):
    return (tuple(p[0] for p in t), tuple(p[1] for p in t))


def zip3(a, b):
    return tuple((a[k], b[k]) for k in range(3))


def flat64(t):
    return sum((2 * g + p) * 4 ** k for k, (g, p) in enumerate(t))


def flat4096(t):
    return sum((flat8(f) + 8 * m) * 16 ** k for k, (f, m) in enumerate(t))


def unflat4096(h):
    out = []
    for k in range(3):
        c = (h >> (4 * k)) & 15
        out.append((unflat8(c & 7), (c >> 3) & 1))
    return tuple(out)


GF16_MOD = 0b10011  # zeta^4 + zeta + 1


def gf16_mul(a, b, mod=GF16_MOD):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= mod
    return r


def gf16_trace(z, mod=GF16_MOD):
    # Tr(z) = z + z^2 + z^4 + z^8, result lies in F_2 = {0, 1}
    s = 0
    x = z
    for _ in range(4):
        s ^= x
        x = gf16_mul(x, x, mod)
    return s


# --- exponent identities and tower sizes ----------------------------------
check(S + "2^3 = 8", 2 ** 3, 8)
check(S + "(2*2)^3 = 64", (2 * 2) ** 3, 64)
check(S + "2^3 * 2^3 = 64", 2 ** 3 * 2 ** 3, 64)
check(S + "(2^3*2)^3 = 4096", (2 ** 3 * 2) ** 3, 4096)
check(S + "(2^3)^3 * 2^3 = 4096", (2 ** 3) ** 3 * 2 ** 3, 4096)
check(S + "left-associated (2^3)^3 = 512", (2 ** 3) ** 3, 512)
check(S + "right-associated 2^(3^3) = 2^27", 2 ** (3 ** 3), 134217728)
check(S + "2^(3^3) differs from (2^3)^3", 2 ** (3 ** 3) != (2 ** 3) ** 3, True)
check(S + "4096 = 2^12", 2 ** 12, 4096)
check(S + "4096 = 64^2", 64 ** 2, 4096)
check(S + "4096 = 16^3", 16 ** 3, 4096)
check(S + "B^(2^(k-1)) brick counts for k=1,2,3",
      [2 ** (k - 1) for k in (1, 2, 3)], [1, 2, 4])
check(S + "|B^(2^(k-1))| for k=1,2,3",
      [len(B3) ** (2 ** (k - 1)) for k in (1, 2, 3)], [8, 64, 4096])
check(S + "1^3 = 1 (degenerate base)", 1 ** 3, 1)

# --- flat_8, flips and carry ----------------------------------------------
check(S + "flat_8 is a bijection onto 0..7",
      sorted(flat8(v) for v in B3), list(range(8)))
check(S + "flat_8 decodes 1 to e_X", unflat8(1), EX)
check(S + "flat_8(e_X), flat_8(e_Y), flat_8(1,1,0), flat_8(e_Z)",
      [flat8(EX), flat8(EY), flat8((1, 1, 0)), flat8(EZ)], [1, 2, 3, 4])
check(S + "flip_X(e_X) = (0,0,0)", flip_x(EX), (0, 0, 0))
check(S + "flip_X leaves y and z of e_X unchanged",
      (flip_x(EX)[1], flip_x(EX)[2]), (0, 0))
check(S + "packed XOR 1 ^ 1 = 0", 1 ^ 1, 0)
check(S + "n XOR 1 equals flip_X on all 8 packed states",
      sum(unflat8(n ^ 1) == flip_x(unflat8(n)) for n in range(8)), 8)
check(S + "0 + 1 = 1 changes only the X axis",
      changed_axes(unflat8(0), unflat8(1)), [0])
check(S + "1 + 1 = 2 sends e_X to e_Y", unflat8(1 + 1), EY)
check(S + "1 + 1 = 2 changes axes X and Y",
      changed_axes(unflat8(1), unflat8(2)), [0, 1])
check(S + "3 + 1 = 4 sends (1,1,0) to e_Z", unflat8(3 + 1), EZ)
check(S + "3 + 1 = 4 changes all three axes",
      changed_axes(unflat8(3), unflat8(4)), [0, 1, 2])

# --- dimension equation d(d-1)/2 = d ---------------------------------------
check(S + "d(d-1)/2 = d has the unique solution d=3 in 1..10000",
      [d for d in range(1, 10001) if d * (d - 1) == 2 * d], [3])
check(S + "d(d-1)/2 at d = 1, 2, 4",
      [d * (d - 1) // 2 for d in (1, 2, 4)], [0, 1, 6])

# --- F_2 cross product -----------------------------------------------------
check(S + "e_X x e_Y = e_Z", cross_f2(EX, EY), EZ)
check(S + "e_Y x e_Z = e_X", cross_f2(EY, EZ), EX)
check(S + "e_Z x e_X = e_Y", cross_f2(EZ, EX), EY)
check(S + "b x b = 0 for 8/8 elements",
      sum(cross_f2(b, b) == ZERO for b in B3), 8)
check(S + "left additivity holds for 512/512 triples (a, a', b)",
      sum(cross_f2(xor3(a, a2), b) == xor3(cross_f2(a, b), cross_f2(a2, b))
          for a in B3 for a2 in B3 for b in B3), 512)
check(S + "right additivity holds for 512/512 triples (a, b, b')",
      sum(cross_f2(a, xor3(b, b2)) == xor3(cross_f2(a, b), cross_f2(a, b2))
          for a in B3 for b in B3 for b2 in B3), 512)


def jacobi_terms(a, b, c):
    return [cross_f2(cross_f2(a, b), c),
            cross_f2(cross_f2(b, c), a),
            cross_f2(cross_f2(c, a), b)]


def jacobi_sum(a, b, c):
    t = jacobi_terms(a, b, c)
    return xor3(xor3(t[0], t[1]), t[2])


check(S + "Jacobi identity holds for 512/512 triples",
      sum(jacobi_sum(a, b, c) == ZERO for a in B3 for b in B3 for c in B3), 512)

BASIS = [EX, EY, EZ]
distinct_nonzero = [sum(t != ZERO for t in jacobi_terms(a, b, c))
                    for a in BASIS for b in BASIS for c in BASIS
                    if len({a, b, c}) == 3]
check(S + "three distinct basis vectors: every Jacobi term is 0",
      distinct_nonzero, [0] * 6)
same_nonzero = [sum(t != ZERO for t in jacobi_terms(a, a, a)) for a in BASIS]
check(S + "three equal basis vectors: every Jacobi term is 0",
      same_nonzero, [0, 0, 0])
two_equal = [(a, b, c) for a in BASIS for b in BASIS for c in BASIS
             if len({a, b, c}) == 2]
two_equal_counts = Counter(sum(t != ZERO for t in jacobi_terms(a, b, c))
                           for a, b, c in two_equal)
check(S + "exactly two equal basis vectors: exactly two nonzero Jacobi terms",
      dict(two_equal_counts), {2: 18})
check(S + "exactly two equal basis vectors: the two nonzero terms are equal",
      sum(len({t for t in jacobi_terms(a, b, c) if t != ZERO}) == 1
          for a, b, c in two_equal), 18)
check(S + "(e_X x e_Y) x e_Y = e_X", cross_f2(cross_f2(EX, EY), EY), EX)
check(S + "e_X x (e_Y x e_Y) = 0", cross_f2(EX, cross_f2(EY, EY)), ZERO)
check(S + "a x b = b x a for 64/64 pairs (characteristic 2)",
      sum(cross_f2(a, b) == cross_f2(b, a) for a in B3 for b in B3), 64)

# --- second level: (2 x 2)^3 = 2^3 x 2^3 ---------------------------------
PAIRS = list(product((0, 1), repeat=2))
X64 = list(product(PAIRS, repeat=3))
check(S + "|(2x2)^3| = 64", len(X64), 64)
check(S + "zip_3 . unzip_3 = id on 64/64 tuples",
      sum(zip3(*unzip3(t)) == t for t in X64), 64)
check(S + "unzip_3 . zip_3 = id on 64/64 pairs in 2^3 x 2^3",
      sum(unzip3(zip3(a, b)) == (a, b) for a in B3 for b in B3), 64)
check(S + "flat_64 is a bijection onto 0..63",
      sorted(flat64(t) for t in X64), list(range(64)))
diag = [t for t in X64 if unzip3(t)[0] == unzip3(t)[1]]
check(S + "diagonal index set Delta(2^3) has 8 elements", len(diag), 8)
check(S + "diagonal index set is the image of u -> (u, u)",
      sorted(unzip3(t)[0] for t in diag), sorted(B3))
check(S + "off-diagonal index pairs (u != v) number 56",
      sum(1 for t in X64 if unzip3(t)[0] != unzip3(t)[1]), 56)
# (1/8) I_8 written in the matrix units |u><v|: nonzero coefficients
coeff = {(u, v): (1 if u == v else 0) for u in B3 for v in B3}
check(S + "(1/8) I_8 uses all 8 diagonal matrix units and no off-diagonal one",
      (sum(1 for (u, v), c in coeff.items() if c and u == v),
       sum(1 for (u, v), c in coeff.items() if c and u != v)), (8, 0))
T42 = ((1, 0),) * 3
T21 = ((0, 1),) * 3
check(S + "flat_64(((1,0),(1,0),(1,0))) = 42", flat64(T42), 42)
check(S + "2(1 + 4 + 16) = 42", 2 * (1 + 4 + 16), 42)
check(S + "unzip_3(((1,0)^3)) = ((1,1,1),(0,0,0))", unzip3(T42),
      ((1, 1, 1), (0, 0, 0)))
check(S + "flat_64(((0,1),(0,1),(0,1))) = 21", flat64(T21), 21)
check(S + "1(1 + 4 + 16) = 21", 1 * (1 + 4 + 16), 21)
check(S + "unzip_3(((0,1)^3)) = ((0,0,0),(1,1,1))", unzip3(T21),
      ((0, 0, 0), (1, 1, 1)))

# --- third level: (2^3 x 2)^3 = (2^3)^3 x 2^3 -----------------------------
A16 = [(f, m) for f in B3 for m in (0, 1)]
X4096 = list(product(A16, repeat=3))
check(S + "|(2^3 x 2)^3| = 4096", len(X4096), 4096)
check(S + "zip_3 . unzip_3 = id on 4096/4096 tuples",
      sum(zip3(*unzip3(t)) == t for t in X4096), 4096)
FIBRES = list(product(B3, repeat=3))
check(S + "unzip_3 . zip_3 = id on 4096/4096 pairs in (2^3)^3 x 2^3",
      sum(unzip3(zip3(F, b)) == (F, b) for F in FIBRES for b in B3), 4096)
check(S + "(2^3)^3 x 2^3 has the size of (2^3)^4",
      len(FIBRES) * len(B3), len(list(product(B3, repeat=4))))
check(S + "flat_4096 is a bijection onto 0..4095",
      sorted(flat4096(t) for t in X4096), list(range(4096)))
check(S + "unflat_4096 inverts flat_4096 on 0..4095",
      sum(flat4096(unflat4096(h)) == h for h in range(4096)), 4096)
fibre_sizes = Counter(unzip3(t)[1] for t in X4096)
check(S + "pi_2 has 8 fibres", len(fibre_sizes), 8)
check(S + "every pi_2 fibre has 512 = 8^3 elements",
      sorted(set(fibre_sizes.values())), [8 ** 3])
check(S + "512 = 8^3", 8 ** 3, 512)

# trace of the monomial basis under zeta^4 + zeta + 1
check(S + "Tr(1), Tr(zeta), Tr(zeta^2), Tr(zeta^3) = (0,0,0,1)",
      [gf16_trace(1 << j) for j in range(4)], [0, 0, 0, 1])


def axis_nibbles(h):
    return [(h >> (4 * k)) & 15 for k in range(3)]


def pi2_after_unzip(h):
    return unzip3(unflat4096(h))[1]


def axis_traces(h):
    return tuple(gf16_trace(c) for c in axis_nibbles(h))


def top_bits(h):
    return tuple((c >> 3) & 1 for c in axis_nibbles(h))


check(S + "nibble c_k = flat_8(f_k) + 8 m_k for all 4096 tuples",
      sum([flat8(f) + 8 * m for f, m in t] == axis_nibbles(flat4096(t))
          for t in X4096), 4096)
check(S + "pi_2(unzip_3(flat_4096^-1 h)) = (b_03, b_13, b_23) on 4096/4096",
      sum(pi2_after_unzip(h) == top_bits(h) for h in range(4096)), 4096)
check(S + "pi_2(unzip_3(flat_4096^-1 h)) = per-axis F_16 trace on 4096/4096",
      sum(pi2_after_unzip(h) == axis_traces(h) for h in range(4096)), 4096)

# --- 2730 and 1365 ---------------------------------------------------------
TA = (((0, 1, 0), 1),) * 3
T5 = (((1, 0, 1), 0),) * 3
check(S + "flat_8((0,1,0)) = 2", flat8((0, 1, 0)), 2)
check(S + "flat_8((0,1,0)) + 8 = 10 = 0xA", flat8((0, 1, 0)) + 8, 0xA)
check(S + "nibble 10 has bits (0,1,0,1), least significant first",
      tuple((10 >> j) & 1 for j in range(4)), (0, 1, 0, 1))
check(S + "273 = 1 + 16 + 256", 1 + 16 + 256, 273)
check(S + "flat_4096(((0,1,0),1)^3) = 2730", flat4096(TA), 2730)
check(S + "10 * 273 = 2730", 10 * 273, 2730)
check(S + "2730 = 0xAAA", format(flat4096(TA), "X"), "AAA")
check(S + "flat_8((1,0,1)) + 8*0 = 5", flat8((1, 0, 1)), 5)
check(S + "nibble 5 has bits (1,0,1,0), least significant first",
      tuple((5 >> j) & 1 for j in range(4)), (1, 0, 1, 0))
check(S + "flat_4096(((1,0,1),0)^3) = 1365", flat4096(T5), 1365)
check(S + "5 * 273 = 1365", 5 * 273, 1365)
check(S + "1365 = 0x555", format(flat4096(T5), "X"), "555")
check(S + "(0,1,0) and (1,0,1) are antipodal in 2^3",
      xor3((0, 1, 0), (1, 0, 1)), (1, 1, 1))

# --- regrouping the 12 wires ----------------------------------------------
check(S + "12 binary wires: 3 axes x 4 wires", 3 * 4, 12)
check(S + "|2^3 x 2| = |(2x2) x (2x2)| = 16",
      (len(B3) * 2, len(PAIRS) * len(PAIRS)), (16, 16))


def regroup_31_to_22(cell):
    # (f, m) with f = (b0, b1, b2) in 2^3, m in 2  ->  ((b0, b1), (b2, m))
    (b0, b1, b2), m = cell
    return ((b0, b1), (b2, m))


def regroup_22_to_31(cell):
    (b0, b1), (b2, m) = cell
    return ((b0, b1, b2), m)


check(S + "per-axis 2^3 x 2 <-> (2x2)x(2x2) is bijective on 16/16 cells",
      (sum(regroup_22_to_31(regroup_31_to_22(c)) == c for c in A16),
       len({regroup_31_to_22(c) for c in A16})), (16, 16))


def to_b2_b2(t):
    # ((2x2)x(2x2))^3 -> (2x2)^3 x (2x2)^3 -> (2^3 x 2^3) x (2^3 x 2^3)
    left, right = unzip3(t)
    return (unzip3(left), unzip3(right))


def from_b2_b2(s):
    (l0, l1), (r0, r1) = s
    return zip3(zip3(l0, l1), zip3(r0, r1))


X22 = [tuple(regroup_31_to_22(c) for c in t) for t in X4096]
check(S + "((2x2)x(2x2))^3 -> B^2 x B^2 has two-sided inverse on 4096/4096",
      sum(from_b2_b2(to_b2_b2(t)) == t for t in X22), 4096)
check(S + "((2x2)x(2x2))^3 -> B^2 x B^2 hits 4096 distinct images",
      len({to_b2_b2(t) for t in X22}), 4096)
check(S + "|B^2 x B^2| = 64 * 64 = 4096", 64 * 64, 4096)

print("%d checks, %d failures" % (checks, failures))
sys.exit(1 if failures else 0)
