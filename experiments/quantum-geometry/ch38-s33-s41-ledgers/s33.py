"""Replay program for section 38.33 of *Geometric Intuition for Quantum Computing*.

Checks, by exact integer, rational and GF(2)/GF(16) arithmetic, the finite claims
of the section's prose, definition and example blocks: the radix tower
2 -> 4 -> 16 and 8 -> 64 -> 4096, the octahedral cochain ranks 5 + 7 = 12, the
trace-preserving Choi dimension count 4096 - 64 = 4032, the GF(16)/GF(4) trace
kernel and the change of basis B_4, the four channel sectors
64 + 448 + 448 + 3136, the two 12-bit encodings T_pair and T_axis with the
fixed points 0xAAA = 2730 and 0x555 = 1365, the denominator of B_12
(von Staudt-Clausen), and the yarrow and coin distributions of the line values
6, 7, 8, 9. The two Lean-anchored theorem boxes are not replayed here.

Run:
    python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s33.py
"""

import random
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod

SEC = "\u00a738.33"
N_CHECKS = 0
N_FAIL = 0


def check(label, got, expected):
    global N_CHECKS, N_FAIL
    N_CHECKS += 1
    if got == expected:
        print(f"ok   {SEC} {label}")
    else:
        N_FAIL += 1
        print(f"FAIL {SEC} {label}: got {got!r}, expected {expected!r}")


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def prime_factors(n):
    """Prime factorisation as a sorted list with multiplicity."""
    out = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def gf2_rank(vectors):
    """Rank over GF(2) of a list of integers read as bit vectors."""
    basis = []
    for v in vectors:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def rational_rank(rows):
    """Rank over Q of sparse rows given as dicts {column: value}."""
    pivots = {}
    rank = 0
    for row in rows:
        r = {k: Fraction(v) for k, v in row.items() if v}
        while r:
            k = min(r)
            if k not in pivots:
                pivots[k] = r
                rank += 1
                break
            p = pivots[k]
            f = r[k] / p[k]
            for kk, vv in p.items():
                nv = r.get(kk, 0) - f * vv
                if nv:
                    r[kk] = nv
                else:
                    r.pop(kk, None)
    return rank


def quaternary_digits(w):
    """Base-4 digits (q_0, q_1, q_2) with w = sum 4^k q_k (q_0 least significant)."""
    return [(w >> (2 * k)) & 3 for k in range(3)]


# ---------------------------------------------------------------------------
# 1. Radix tower b_{k+1} = b_k^2
# ---------------------------------------------------------------------------

def check_radix_tower():
    b = [2]
    for _ in range(2):
        b.append(b[-1] ** 2)
    check("radix tower b_{k+1} = b_k^2 from b_1 = 2 gives (2, 4, 16)", tuple(b), (2, 4, 16))
    closed = tuple(2 ** (2 ** (k - 1)) for k in (1, 2, 3))
    check("closed form b_k = 2^(2^(k-1)) for k = 1, 2, 3", closed, (2, 4, 16))
    check("cubes (b_1^3, b_2^3, b_3^3) = (8, 64, 4096)", tuple(x ** 3 for x in b), (8, 64, 4096))
    check("bits per level 3, 6, 12", tuple((x ** 3).bit_length() - 1 for x in b), (3, 6, 12))
    check("16^3 = 4096", 16 ** 3, 4096)
    check("64^2 = 4096", 64 ** 2, 4096)
    check("2^12 = 4096", 2 ** 12, 4096)
    check("4^3 = 64", 4 ** 3, 64)
    check("8^2 = 64", 8 ** 2, 64)
    check("8^3 = 512", 8 ** 3, 512)
    check("8 x 64 = 512", 8 * 64, 512)
    check("512 - 64 = 448", 8 ** 3 - 4 ** 3, 448)
    check("8 x 512 = 4096", 8 * 512, 4096)


# ---------------------------------------------------------------------------
# 2. Choi space: L(M_8) ~ M_64, Herm_64 real dimension, trace-preserving count
# ---------------------------------------------------------------------------

def check_choi_bijection():
    # Basis superoperator S_{ijkl} maps E_ij to E_kl and every other matrix
    # unit to 0. Its Choi matrix sum_{ab} S(E_ab) (x) E_ab equals
    # E_kl (x) E_ij, a single matrix unit of M_64 at row (k, i), column (l, j).
    n = 8
    positions = set()
    for i, j, k, l in product(range(n), repeat=4):
        positions.add((k * n + i, l * n + j))
    check("Choi map sends the 4096 basis superoperators to 4096 distinct units of M_64",
          len(positions), 4096)
    check("complex dimension of L(M_8) is 64^2", (n * n) ** 2, 4096)


def check_choi_not_multiplicative():
    # J(id) = sum_{ij} E_ij (x) E_ij. Compute J(id) * J(id) as a sparse matrix
    # and compare with J(id o id) = J(id); the book notes Choi is linear but
    # does not turn composition into matrix multiplication.
    n = 8
    j_id = {}
    for i in range(n):
        for j in range(n):
            j_id[(i * n + i, j * n + j)] = 1
    rows = {}
    for (r, c), v in j_id.items():
        rows.setdefault(r, []).append((c, v))
    square = Counter()
    for (r, c), v in j_id.items():
        for c2, v2 in rows.get(c, []):
            square[(r, c2)] += v * v2
    square = {k: v for k, v in square.items() if v}
    check("J(id)^2 differs from J(id o id) (Choi is not multiplicative)", square != j_id, True)
    check("J(id)^2 = 8 J(id)", square, {k: 8 * v for k, v in j_id.items()})


def herm_coordinates(dim):
    """Real coordinates of Herm_dim: diagonal reals, and re/im of upper entries."""
    coords = []
    for r in range(dim):
        for c in range(r, dim):
            if r == c:
                coords.append((r, c, "d"))
            else:
                coords.append((r, c, "re"))
                coords.append((r, c, "im"))
    return coords


def trace_out_constraints(n, out_first):
    """Real linear equations Tr_out J = I_n on Herm_{n^2}.

    Index convention: if out_first, the Choi row index is (out a, in i) -> a*n + i;
    otherwise (in i, out a) -> i*n + a. Tr_out sums over the out index.
    Returns (rows, number of real coordinates).
    """
    dim = n * n
    coords = herm_coordinates(dim)
    index = {c: t for t, c in enumerate(coords)}

    def pos(a, i):
        return a * n + i if out_first else i * n + a

    rows = []
    for i in range(n):
        for j in range(i, n):
            parts = ["d"] if i == j else ["re", "im"]
            for part in parts:
                row = {}
                for a in range(n):
                    r, c = pos(a, i), pos(a, j)
                    if part == "d":
                        row[index[(r, r, "d")]] = 1
                    elif r < c:
                        row[index[(r, c, part)]] = 1
                    else:
                        # entry (r, c) below the diagonal is the conjugate of (c, r)
                        row[index[(c, r, part)]] = 1 if part == "re" else -1
                rows.append(row)
    return rows, len(coords)


def check_trace_preserving_dimension():
    for out_first in (True, False):
        conv = "out-in" if out_first else "in-out"
        rows, ncoord = trace_out_constraints(8, out_first)
        check(f"real dimension of Herm_64 is 4096 ({conv} index order)", ncoord, 4096)
        check(f"Tr_out J = I_8 gives 64 real equations ({conv})", len(rows), 64)
        rank = rational_rank(rows)
        check(f"Tr_out constraints have rank 64 ({conv})", rank, 64)
        check(f"trace-preserving affine dimension 4096 - 64 = 4032 ({conv})", ncoord - rank, 4032)
    check("4032 = 63 x 64", 63 * 64, 4032)
    check("ledger: 64^2 - 8^2 = 4032", 64 ** 2 - 8 ** 2, 4032)
    # Consistency: J = I_64 / 8 satisfies Tr_out J = I_8, so the affine set is nonempty.
    n = 8
    tr = [[Fraction(0)] * n for _ in range(n)]
    for a in range(n):
        for i in range(n):
            tr[i][i] += Fraction(1, 8)
    check("J = I_64/8 satisfies Tr_out J = I_8",
          all(tr[i][j] == (1 if i == j else 0) for i in range(n) for j in range(n)), True)


# ---------------------------------------------------------------------------
# 3. Cl(1,3) dimension and the Cayley-Dickson zero-divisor boundary
# ---------------------------------------------------------------------------

def blade_product(a, b, signature):
    """Product of basis blades given as bitmasks; returns (sign, blade)."""
    sign = 1
    # count swaps needed to bring b's generators past a's
    x = a >> 1
    swaps = 0
    while x:
        swaps += bin(x & b).count("1")
        x >>= 1
    if swaps % 2:
        sign = -sign
    common = a & b
    k = 0
    while common:
        if common & 1:
            sign *= signature[k]
        common >>= 1
        k += 1
    return sign, a ^ b


def check_clifford():
    grades = Counter(bin(m).count("1") for m in range(16))
    check("Cl(1,3) blade counts by grade (1, 4, 6, 4, 1)",
          tuple(grades[r] for r in range(5)), (1, 4, 6, 4, 1))
    check("sum_r C(4, r) = 16", sum(comb(4, r) for r in range(5)), 16)
    check("1 + 4 + 6 + 4 + 1 = 16", sum(grades.values()), 16)
    # Signature convention (+,-,-,-); closure does not depend on it.
    for sig in ((1, -1, -1, -1), (-1, 1, 1, 1)):
        closed = all(blade_product(a, b, sig)[1] in range(16) for a in range(16) for b in range(16))
        gens = [1 << k for k in range(4)]
        anti = all(blade_product(gens[p], gens[q], sig)[0] == -blade_product(gens[q], gens[p], sig)[0]
                   for p in range(4) for q in range(4) if p != q)
        squares = tuple(blade_product(g, g, sig)[0] for g in gens)
        check(f"Cl(1,3) signature {sig}: 16 blades closed, generators anticommute, squares = signature",
              (closed, anti, squares), (True, True, sig))


def cd_conj(x):
    return [x[0]] + [-v for v in x[1:]]


def cd_mul(x, y, convention):
    """Cayley-Dickson product of coefficient lists of length 2^k.

    Convention A: (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c)).
    Convention B: (a,b)(c,d) = (ac - d conj(b), conj(a) d + c b).
    """
    n = len(x)
    if n == 1:
        return [x[0] * y[0]]
    h = n // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]

    def sub(u, v):
        return [p - q for p, q in zip(u, v)]

    def add(u, v):
        return [p + q for p, q in zip(u, v)]

    if convention == "A":
        left = sub(cd_mul(a, c, convention), cd_mul(cd_conj(d), b, convention))
        right = add(cd_mul(d, a, convention), cd_mul(b, cd_conj(c), convention))
    else:
        left = sub(cd_mul(a, c, convention), cd_mul(d, cd_conj(b), convention))
        right = add(cd_mul(cd_conj(a), d, convention), cd_mul(c, b, convention))
    return left + right


def unit(n, k, s=1):
    v = [0] * n
    v[k] = s
    return v


def two_term_zero_divisor_pairs(n, convention):
    """Count pairs of elements e_a + s e_b (a < b, s = +-1) with zero product."""
    elems = []
    for a in range(n):
        for b in range(a + 1, n):
            for s in (1, -1):
                v = [0] * n
                v[a] = 1
                v[b] = s
                elems.append(v)
    count = 0
    for x in elems:
        for y in elems:
            if all(t == 0 for t in cd_mul(x, y, convention)):
                count += 1
    return count


def norm2(x):
    return sum(t * t for t in x)


def check_cayley_dickson():
    for conv in ("A", "B"):
        # octonions are alternative: (x x) y = x (x y) on all basis pairs
        alt = all(cd_mul(cd_mul(unit(8, p), unit(8, p), conv), unit(8, q), conv)
                  == cd_mul(unit(8, p), cd_mul(unit(8, p), unit(8, q), conv), conv)
                  for p in range(8) for q in range(8))
        check(f"octonion basis is alternative (convention {conv})", alt, True)
        check(f"no two-term zero divisors in dimension 8 (convention {conv})",
              two_term_zero_divisor_pairs(8, conv), 0)
        check(f"two-term zero divisors exist in dimension 16 (convention {conv})",
              two_term_zero_divisor_pairs(16, conv) > 0, True)
        # Sample (not a proof): octonion norm is multiplicative on 200 random
        # integer pairs; sedenion norm fails on some pair of the same sample.
        rng = random.Random(3833)
        oct_ok = True
        sed_fail = False
        for _ in range(200):
            x8 = [rng.randint(-3, 3) for _ in range(8)]
            y8 = [rng.randint(-3, 3) for _ in range(8)]
            if norm2(cd_mul(x8, y8, conv)) != norm2(x8) * norm2(y8):
                oct_ok = False
            x16 = [rng.randint(-3, 3) for _ in range(16)]
            y16 = [rng.randint(-3, 3) for _ in range(16)]
            if norm2(cd_mul(x16, y16, conv)) != norm2(x16) * norm2(y16):
                sed_fail = True
        check(f"sample: octonion norm multiplicative, sedenion norm not (convention {conv})",
              (oct_ok, sed_fail), (True, True))


# ---------------------------------------------------------------------------
# 4. Octahedral arc complex S_oct: V = 6, E = 12, F = 8 and its cochains
# ---------------------------------------------------------------------------

def octahedron():
    verts = [(s, ax) for ax in range(3) for s in (1, -1)]
    edges = [(u, v) for i, u in enumerate(verts) for v in verts[i + 1:] if u[1] != v[1]]
    faces = [tuple((sgn[ax], ax) for ax in range(3)) for sgn in product((1, -1), repeat=3)]
    return verts, edges, faces


def check_octahedral_cochains():
    verts, edges, faces = octahedron()
    V, E, F = len(verts), len(edges), len(faces)
    check("S_oct has V = 6 poles", V, 6)
    check("S_oct has E = 12 quarter-circle arcs", E, 12)
    check("S_oct has F = 8 octant triangles", F, 8)
    check("Euler characteristic V - E + F = 2", V - E + F, 2)
    # arcs per great circle: a great circle is the set of poles off one axis
    per_circle = [sum(1 for (u, v) in edges if u[1] != ax and v[1] != ax) for ax in range(3)]
    check("each of the 3 great circles carries 4 arcs", per_circle, [4, 4, 4])

    # d0 : C^0 -> C^1 over GF(2); image of each vertex indicator as an edge mask
    d0_cols = []
    for v in verts:
        d0_cols.append(sum(1 << k for k, e in enumerate(edges) if v in e))
    # d1 : C^1 -> C^2; row of each face as an edge mask
    face_rows = []
    for f in faces:
        face_rows.append(sum(1 << k for k, e in enumerate(edges) if e[0] in f and e[1] in f))
    rank_d0 = gf2_rank(d0_cols)
    rank_d1 = gf2_rank(face_rows)
    check("rank d0 = V - 1 = 5", rank_d0, 5)
    check("rank d1 = F - 1 = 7", rank_d1, 7)
    check("E - (V - 1) = 7", E - (V - 1), 7)
    check("d1 o d0 = 0 over GF(2)",
          all(bin(c & r).count("1") % 2 == 0 for c in d0_cols for r in face_rows), True)

    # all images of d0 by enumeration of the 64 zero-cochains
    images = set()
    for f in range(64):
        m = 0
        for k in range(6):
            if (f >> k) & 1:
                m ^= d0_cols[k]
        images.add(m)
    check("|im d0| = 2^5 = 32 by enumerating all 64 zero-cochains", len(images), 32)
    ker_d1 = [e for e in range(1 << 12)
              if all(bin(e & r).count("1") % 2 == 0 for r in face_rows)]
    check("ker d1 = im d0 (first cohomology vanishes, b_1 = 0)", set(ker_d1), images)
    flux_values = {tuple(bin(e & r).count("1") % 2 for r in face_rows) for e in range(1 << 12)}
    check("|im d1| = 2^7 = 128 face-flux patterns", len(flux_values), 128)
    check("|C^1| = 32 x 128 = 4096", len(images) * len(flux_values), 4096)
    check("|C^0| = 2^6 = 64 and |C^1| = 2^12 = 4096", (2 ** V, 2 ** E), (64, 4096))

    # sum of d0 f along closed vertex chains is zero (GF(2)), for every f:
    # checked on the 8 octant triangles and the 3 great circles.
    def edge_index(u, v):
        for k, e in enumerate(edges):
            if set(e) == {u, v}:
                return k
        raise KeyError((u, v))

    loops = [list(f) for f in faces]
    for ax in range(3):
        a, b = [x for x in range(3) if x != ax]
        loops.append([(1, a), (1, b), (-1, a), (-1, b)])
    ok = True
    for f in range(64):
        val = {v: (f >> k) & 1 for k, v in enumerate(verts)}
        for loop in loops:
            total = 0
            for t in range(len(loop)):
                u, v = loop[t], loop[(t + 1) % len(loop)]
                edge_index(u, v)  # the step is an arc of S_oct
                total ^= val[u] ^ val[v]
            if total:
                ok = False
    check("sum of d0 f along the 11 closed arc loops vanishes for all 64 f", ok, True)


# ---------------------------------------------------------------------------
# 5. Axis-cyclic fixed points (2, 4, 16)
# ---------------------------------------------------------------------------

def sigma(t):
    """Axis cycle (x, y, z) -> (z, x, y); sigma^3 = id."""
    return (t[2], t[0], t[1])


def check_cyclic_fixed_points():
    cube = list(product((0, 1), repeat=3))
    check("sigma^3 = id on {0,1}^3", all(sigma(sigma(sigma(t))) == t for t in cube), True)
    # Bit k of the level-1 value is axis k. The fixed set is invariant under
    # reordering axes, so the values {0, 7} do not depend on this choice.
    lvl1 = sorted(sum(t[k] << k for k in range(3)) for t in cube if sigma(t) == t)
    check("level 1: 2 axis-cyclic fixed states {000_2 = 0, 111_2 = 7}", lvl1, [0, 7])

    # Level 2: iota_2 = iota_1 x iota_1, pair (g, p) on each axis -> q_k.
    # Both digit conventions q_k = 2 g_k + p_k and q_k = g_k + 2 p_k are checked.
    for name, digit in (("q = 2g + p", lambda g, p: 2 * g + p), ("q = g + 2p", lambda g, p: g + 2 * p)):
        lvl2 = sorted(sum(4 ** k * digit(g[k], p[k]) for k in range(3))
                      for g in cube for p in cube if sigma(g) == g and sigma(p) == p)
        check(f"level 2: 4 fixed states {{0, 21, 42, 63}} ({name})", lvl2, [0, 21, 42, 63])

    # Level 3: iota_3 = iota_2 x iota_2 with diagonal sigma, encoded per axis
    # as h_k = 4 q_out + q_in.
    iota2 = [(g, p) for g in cube for p in cube]
    fixed2 = [x for x in iota2 if (sigma(x[0]), sigma(x[1])) == x]
    count3 = sum(1 for a in iota2 for c in iota2
                 if (sigma(a[0]), sigma(a[1])) == a and (sigma(c[0]), sigma(c[1])) == c)
    check("level 3: 16 fixed cells among the 4096 of iota_3", count3, 16)
    check("fixed counts follow squaring 2 -> 2^2 = 4 -> 4^2 = 16",
          (len(lvl1), len(fixed2), count3), (2, 4, 16))
    to_w = lambda x: sum(4 ** k * (2 * x[0][k] + x[1][k]) for k in range(3))
    codes = set()
    for wo in (to_w(x) for x in fixed2):
        for wi in (to_w(x) for x in fixed2):
            qo, qi = quaternary_digits(wo), quaternary_digits(wi)
            codes.add(sum(16 ** k * (4 * qo[k] + qi[k]) for k in range(3)))
    check("level 3 fixed codes are the 16 repdigits 0x000, 0x111, ..., 0xFFF",
          codes, {0x111 * d for d in range(16)})
    check("0xAAA is one of the level-3 fixed codes", 0xAAA in codes, True)


# ---------------------------------------------------------------------------
# 6. GF(16) = GF(2)[zeta]/(zeta^4 + zeta + 1), Frobenius sieves and B_4
# ---------------------------------------------------------------------------

# Mask convention from the book: z = b3 zeta^3 + b2 zeta^2 + b1 zeta + b0 has
# mask m = 8 b3 + 4 b2 + 2 b1 + b0.
MODULUS = 0b10011


def gf16_mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= MODULUS
    return r


def gf16_pow(a, e):
    r = 1
    for _ in range(e):
        r = gf16_mul(r, a)
    return r


def bits4(m):
    return ((m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1)


def from_bits4(t):
    return 8 * t[0] + 4 * t[1] + 2 * t[2] + t[3]


def B4(m):
    b3, b2, b1, b0 = bits4(m)
    return from_bits4((b3 ^ b0, b2 ^ b0, b2 ^ b1 ^ b0, b1 ^ b0))


def B4_inv(m):
    y3, y2, y1, y0 = bits4(m)
    return from_bits4((y3 ^ y0 ^ y1 ^ y2, y0 ^ y1, y1 ^ y2, y0 ^ y1 ^ y2))


def det_gf2(mat):
    """Determinant over GF(2) by Gaussian elimination."""
    m = [row[:] for row in mat]
    n = len(m)
    for c in range(n):
        piv = next((r for r in range(c, n) if m[r][c]), None)
        if piv is None:
            return 0
        m[c], m[piv] = m[piv], m[c]
        for r in range(c + 1, n):
            if m[r][c]:
                m[r] = [x ^ y for x, y in zip(m[r], m[c])]
    return 1


def check_galois_tower():
    zeta = 0b0010
    check("zeta^4 = zeta + 1 (mask 3)", gf16_pow(zeta, 4), 0b0011)
    check("zeta^8 = zeta^2 + 1 (mask 5)", gf16_pow(zeta, 8), 0b0101)
    check("zeta has multiplicative order 15", min(e for e in range(1, 16) if gf16_pow(zeta, e) == 1), 15)
    check("(zeta^2 + zeta)^4 = zeta^2 + zeta", gf16_pow(0b0110, 4), 0b0110)
    roots4 = sorted(z for z in range(16) if gf16_pow(z, 4) ^ z == 0)
    check("roots of z^4 + z in GF(16) have masks {0, 1, 6, 7}", roots4, [0, 1, 6, 7])
    trace_kernel = sorted(z for z in range(16) if z ^ gf16_pow(z, 4) == 0)
    check("kernel of Tr_{F16/F4}(z) = z + z^4 is {0, 1, 6, 7}", trace_kernel, [0, 1, 6, 7])
    closed = all(gf16_mul(a, b) in roots4 and (a ^ b) in roots4 for a in roots4 for b in roots4)
    check("{0, 1, 6, 7} is closed under + and x (a subfield of 4 elements)", closed, True)
    check("on F_4 the relative trace z + z^4 equals 2z = 0",
          [z ^ gf16_pow(z, 4) for z in roots4], [0, 0, 0, 0])
    roots2 = sorted(z for z in range(16) if gf16_pow(z, 2) ^ z == 0)
    check("roots of z^2 + z are {0, 1}", roots2, [0, 1])
    sub2 = sorted(z for z in roots4 if z ^ gf16_mul(z, z) == 0)
    check("kernel of Tr_{F4/F2}(z) = z + z^2 inside F_4 is {0, 1}", sub2, [0, 1])
    check("every element of GF(16) is a root of z^16 + z",
          sum(1 for z in range(16) if gf16_pow(z, 16) ^ z == 0), 16)
    triples4 = sum(1 for t in product(range(16), repeat=3) if all(x in roots4 for x in t))
    triples2 = sum(1 for t in product(range(16), repeat=3) if all(x in roots2 for x in t))
    check("three axes: 4096 -> 64 -> 8 after the two sieves", (16 ** 3, triples4, triples2), (4096, 64, 8))

    check("B_4 is a bijection of GF(2)^4", sorted(B4(m) for m in range(16)), list(range(16)))
    check("B_4^{-1} o B_4 = id", all(B4_inv(B4(m)) == m for m in range(16)), True)
    check("B_4 o B_4^{-1} = id", all(B4(B4_inv(m)) == m for m in range(16)), True)
    linear = all(B4(a ^ b) == B4(a) ^ B4(b) for a in range(16) for b in range(16))
    check("B_4 is GF(2)-linear", linear, True)
    # matrix rows: y3..y0 in terms of b3..b0
    mat = [[1, 0, 0, 1], [0, 1, 0, 1], [0, 1, 1, 1], [0, 0, 1, 1]]
    check("matrix of B_4 matches its formula",
          all(B4(m) == from_bits4(tuple(sum(r[c] * bits4(m)[c] for c in range(4)) % 2 for r in mat))
              for m in range(16)), True)
    check("det B_4 = 1 over GF(2)", det_gf2(mat), 1)
    check("B_4: 0 -> 0, 1 -> 15, 6 -> 5, 7 -> 10",
          {m: B4(m) for m in (0, 1, 6, 7)}, {0: 0, 1: 15, 6: 5, 7: 10})
    check("B_4 maps {0,1,6,7} onto {5q : q = 0..3}",
          sorted(B4(m) for m in roots4), sorted(5 * q for q in range(4)))
    diag = sorted(4 * q + q for q in range(4))
    check("{5q} are the nibbles with q_out = q_in", sorted(B4(m) for m in roots4), diag)
    check("B_4 maps {0, 1} onto {0, 15} = {5 x 0, 5 x 3}",
          sorted(B4(m) for m in roots2), [5 * 0, 5 * 3])


# ---------------------------------------------------------------------------
# 7. Line values 6, 7, 8, 9: yarrow and three-coin distributions, 4096 = 4^6
# ---------------------------------------------------------------------------

def yarrow_line_distribution():
    """Exact distribution of one line under the 49-stalk method.

    Model: in each of three changes, the N stalks are split into heaps L, R,
    one stalk is taken from R, and both heaps are counted off by fours with
    remainders in {1, 2, 3, 4}. The remainder of L is taken uniform on
    {1, 2, 3, 4}; the remainder of R is then forced. The line value is the
    number of fours left after three changes.
    """
    dist = Counter()

    def step(n, prob, depth):
        if depth == 3:
            dist[n // 4] += prob
            return
        for r_left in (1, 2, 3, 4):
            r_right = (n - 1 - r_left) % 4 or 4
            removed = 1 + r_left + r_right
            step(n - removed, prob * Fraction(1, 4), depth + 1)

    step(49, Fraction(1), 0)
    return dict(dist)


def check_line_values():
    yarrow = yarrow_line_distribution()
    check("yarrow method: P(6, 7, 8, 9) = (1/16, 5/16, 7/16, 3/16)",
          tuple(yarrow.get(v, 0) for v in (6, 7, 8, 9)),
          (Fraction(1, 16), Fraction(5, 16), Fraction(7, 16), Fraction(3, 16)))
    check("yarrow method yields only the four values 6, 7, 8, 9", sorted(yarrow), [6, 7, 8, 9])
    # Three coins, one face worth 3 and the other 2 (both labelings checked).
    for heads, tails in ((3, 2), (2, 3)):
        coins = Counter()
        for faces in product((heads, tails), repeat=3):
            coins[sum(faces)] += Fraction(1, 8)
        check(f"three coins (faces {heads}/{tails}): P(6, 7, 8, 9) = (1/8, 3/8, 3/8, 1/8)",
              tuple(coins.get(v, 0) for v in (6, 7, 8, 9)),
              (Fraction(1, 8), Fraction(3, 8), Fraction(3, 8), Fraction(1, 8)))

    # Line value -> (bit before change, bit after change), yin = 0, yang = 1:
    # 6: 0 -> 1, 8: 0 -> 0, 7: 1 -> 1, 9: 1 -> 0.
    move = {6: (0, 1), 8: (0, 0), 7: (1, 1), 9: (1, 0)}
    pairs = set()
    for lines in product((6, 7, 8, 9), repeat=6):
        ben = sum(move[v][0] << k for k, v in enumerate(lines))
        zhi = sum(move[v][1] << k for k, v in enumerate(lines))
        pairs.add((ben, zhi))
    check("{6,7,8,9}^6 maps bijectively onto 64 x 64 hexagram pairs", len(pairs), 4096)
    check("static hexagrams 2^6 = 4^3 = 64", (2 ** 6, 4 ** 3), (64, 64))
    check("4^6 = 64 x 64 = 4096", (4 ** 6, 64 * 64), (4096, 4096))
    # Pair lines k and k+3 into one axis; nibble h = 4 q_out + q_in per axis.
    cubes = set()
    for lines in product((6, 7, 8, 9), repeat=6):
        h = []
        for k in range(3):
            lo, hi = move[lines[k]], move[lines[k + 3]]
            q_in = 2 * hi[0] + lo[0]
            q_out = 2 * hi[1] + lo[1]
            h.append(4 * q_out + q_in)
        cubes.add(tuple(h))
    check("pairing lines (1,4), (2,5), (3,6) gives all 16^3 nibble triples", len(cubes), 4096)


# ---------------------------------------------------------------------------
# 8. Four channel sectors (8 + 56)^2
# ---------------------------------------------------------------------------

D1 = {0, 3}   # classical diagonal quaternary digits
Q1 = {1, 2}   # quantum transition digits


def is_classical(w):
    return all(q in D1 for q in quaternary_digits(w))


def check_channel_sectors():
    per_axis = {"CC": [], "QC": [], "CQ": [], "QQ": []}
    for h in range(16):
        q_out, q_in = h >> 2, h & 3
        key = ("C" if q_in in D1 else "Q") + ("C" if q_out in D1 else "Q")
        per_axis[key].append(h)
    check("per axis classical -> classical nibbles {0x0, 0x3, 0xC, 0xF}", per_axis["CC"], [0x0, 0x3, 0xC, 0xF])
    check("per axis quantum -> classical nibbles {0x1, 0x2, 0xD, 0xE}", per_axis["QC"], [0x1, 0x2, 0xD, 0xE])
    check("per axis classical -> quantum nibbles {0x4, 0x7, 0x8, 0xB}", per_axis["CQ"], [0x4, 0x7, 0x8, 0xB])
    check("per axis quantum -> quantum nibbles {0x5, 0x6, 0x9, 0xA}", per_axis["QQ"], [0x5, 0x6, 0x9, 0xA])

    n_classical = sum(1 for w in range(64) if is_classical(w))
    check("classical core: 8 of the 64 states", n_classical, 8)
    check("quantum shell: 4^3 - 2^3 = 56 states", 64 - n_classical, 56)

    blocks = Counter()
    for w_out in range(64):
        for w_in in range(64):
            src = "8" if is_classical(w_in) else "56"
            dst = "8" if is_classical(w_out) else "56"
            blocks[(src, dst)] += 1
    check("sector 8 -> 8 has 64 pairs", blocks[("8", "8")], 64)
    check("sector 56 -> 8 has 448 pairs", blocks[("56", "8")], 448)
    check("sector 8 -> 56 has 448 pairs", blocks[("8", "56")], 448)
    check("sector 56 -> 56 has 3136 pairs", blocks[("56", "56")], 3136)
    check("the four sectors cover 4096", sum(blocks.values()), 4096)
    check("sector fractions 1/64, 7/64, 7/64, 49/64",
          tuple(Fraction(blocks[k], 4096) for k in (("8", "8"), ("56", "8"), ("8", "56"), ("56", "56"))),
          (Fraction(1, 64), Fraction(7, 64), Fraction(7, 64), Fraction(49, 64)))
    check("(8 + 56)^2 = 4096", (8 + 56) ** 2, 4096)
    check("448 = 8^3 - 4^3", 8 ** 3 - 4 ** 3, 448)
    check("448 = 7 x 64", 7 * 64, 448)
    check("3136 = 56^2", 56 ** 2, 3136)

    # L = 4 box [0,16)^3 minus the corner [8,16)^3
    box = list(product(range(16), repeat=3))
    corner = sum(1 for c in box if all(x >= 8 for x in c))
    rest = len(box) - corner
    check("corner [8,16)^3 has 512 cells", corner, 512)
    check("512 = 64 + 448", 64 + 448, 512)
    check("B_4 remainder 4096 - 512 = 3584 cells", rest, 3584)
    check("3584 = 64 x 56", 64 * 56, 3584)
    check("3584 = 448 + 3136", 448 + 3136, 3584)
    check("corner fraction 1/8", Fraction(corner, len(box)), Fraction(1, 8))


# ---------------------------------------------------------------------------
# 9. Two 12-bit encodings T_pair and T_axis, wire permutation tau, 0xAAA
# ---------------------------------------------------------------------------

def T_pair(w_out, w_in):
    return 64 * w_out + w_in


def T_axis(w_out, w_in):
    qo, qi = quaternary_digits(w_out), quaternary_digits(w_in)
    return sum(16 ** k * (4 * qo[k] + qi[k]) for k in range(3))


def T_pair_inv(c):
    return (c // 64, c % 64)


def T_axis_inv(c):
    h = [(c // 16 ** k) % 16 for k in range(3)]
    return (sum(4 ** k * (h[k] // 4) for k in range(3)), sum(4 ** k * (h[k] % 4) for k in range(3)))


def tau(c):
    """Wire permutation (b11,...,b0) -> (b11,b10,b5,b4,b9,b8,b3,b2,b7,b6,b1,b0).

    Tuples are written most significant bit first; b_i is bit i of c.
    """
    order = [11, 10, 5, 4, 9, 8, 3, 2, 7, 6, 1, 0]
    out = 0
    for i in order:
        out = (out << 1) | ((c >> i) & 1)
    return out


def check_encodings():
    allpairs = [(a, b) for a in range(64) for b in range(64)]
    check("T_pair is a bijection onto {0, ..., 4095}",
          sorted(T_pair(a, b) for a, b in allpairs), list(range(4096)))
    check("T_axis is a bijection onto {0, ..., 4095}",
          sorted(T_axis(a, b) for a, b in allpairs), list(range(4096)))
    check("(floor(c/64), c mod 64) inverts T_pair", all(T_pair_inv(T_pair(a, b)) == (a, b) for a, b in allpairs), True)
    check("nibble decoding inverts T_axis", all(T_axis_inv(T_axis(a, b)) == (a, b) for a, b in allpairs), True)
    check("tau is a permutation of 12-bit words", sorted(tau(c) for c in range(4096)), list(range(4096)))
    check("tau o T_pair = T_axis on all 4096 pairs", all(tau(T_pair(a, b)) == T_axis(a, b) for a, b in allpairs), True)

    # sector counts are the same whichever encoding decodes c
    for name, dec in (("T_pair", T_pair_inv), ("T_axis", T_axis_inv)):
        cnt = Counter()
        for c in range(4096):
            w_out, w_in = dec(c)
            cnt[(is_classical(w_in), is_classical(w_out))] += 1
        check(f"sector counts 64, 448, 448, 3136 under {name} decoding",
              (cnt[(True, True)], cnt[(False, True)], cnt[(True, False)], cnt[(False, False)]),
              (64, 448, 448, 3136))

    check("Now = 42 has base-4 digits 222", quaternary_digits(42), [2, 2, 2])
    check("42 = 101010_2", bin(42), "0b101010")
    check("21 has base-4 digits 111", quaternary_digits(21), [1, 1, 1])
    check("nibble 4 x 2 + 2 = 0xA", 4 * 2 + 2, 0xA)
    check("T_pair(w_out=42, w_in=42) = 2730", T_pair(42, 42), 2730)
    check("T_axis(w_out=42, w_in=42) = 0xAAA", T_axis(42, 42), 0xAAA)
    check("hex AAA = 2730", int("AAA", 16), 2730)
    check("2730 = 1010_1010_1010 in binary", format(2730, "012b"), "101010101010")
    check("64 x 42 + 42 = 42 x 65", 64 * 42 + 42, 42 * 65)
    check("T_pair(21, 21) = 1365", T_pair(21, 21), 1365)
    check("T_axis(21, 21) = 0x555", T_axis(21, 21), 0x555)
    check("21 x 65 = 1365", 21 * 65, 1365)
    check("0xAAA + 0x555 = 4095", 0xAAA + 0x555, 4095)
    check("hex FFF = 4095", int("FFF", 16), 4095)
    check("T_pair(w_out=21, w_in=42) = 0x56A", T_pair(21, 42), 0x56A)
    check("T_axis(w_out=21, w_in=42) = 0x666", T_axis(21, 42), 0x666)
    check("anisotropic pair (w_out=21, w_in=42): the two codes differ", T_pair(21, 42) != T_axis(21, 42), True)


# ---------------------------------------------------------------------------
# 10. Bernoulli number B_12 and von Staudt-Clausen
# ---------------------------------------------------------------------------

def bernoulli_numbers(n):
    """B_0..B_n with B_1 = -1/2, from sum_{k<=m} C(m+1, k) B_k = 0."""
    B = [Fraction(1)]
    for m in range(1, n + 1):
        B.append(-sum(comb(m + 1, k) * B[k] for k in range(m)) / Fraction(m + 1))
    return B


def ramanujan_tau(n_max):
    """tau(1..n_max) from q prod (1 - q^k)^24."""
    c = [0] * (n_max + 1)
    c[0] = 1
    for k in range(1, n_max + 1):
        for _ in range(24):
            for i in range(n_max, k - 1, -1):
                c[i] -= c[i - k]
    return [None] + c[:n_max]


def check_von_staudt():
    B = bernoulli_numbers(30)
    check("B_12 = -691/2730", B[12], Fraction(-691, 2730))
    check("den(B_12) = 2730", B[12].denominator, 2730)
    divisors = [d for d in range(1, 13) if 12 % d == 0]
    check("positive divisors of 12 are {1, 2, 3, 4, 6, 12}", divisors, [1, 2, 3, 4, 6, 12])
    cands = [d + 1 for d in divisors]
    check("candidates d + 1 = {2, 3, 4, 5, 7, 13}", cands, [2, 3, 4, 5, 7, 13])
    check("the only composite candidate is 4", [p for p in cands if not is_prime(p)], [4])
    primes = [p for p in range(2, 100) if is_prime(p) and 12 % (p - 1) == 0]
    check("primes with (p - 1) | 12 are {2, 3, 5, 7, 13}", primes, [2, 3, 5, 7, 13])
    check("product of those primes is 2730", prod(primes), 2730)
    check("prime factors of 2730 are 2, 3, 5, 7, 13", prime_factors(2730), [2, 3, 5, 7, 13])
    check("2730 = 42 x 65", 42 * 65, 2730)
    check("42 = 2 x 3 x 7", prime_factors(42), [2, 3, 7])
    check("65 = 5 x 13", prime_factors(65), [5, 13])
    check("65 = 8^2 + 1", 8 ** 2 + 1, 65)
    check("B_12 + sum 1/p over (p - 1) | 12 is an integer",
          (B[12] + sum(Fraction(1, p) for p in primes)).denominator, 1)
    # von Staudt-Clausen for 2m = 2..30 (finite range only; the theorem is literature)
    vs_ok = all(B[2 * m].denominator == prod(p for p in range(2, 2 * m + 2)
                                             if is_prime(p) and (2 * m) % (p - 1) == 0)
                for m in range(1, 16))
    check("den(B_2m) = prod_{(p-1)|2m} p for 2m = 2..30", vs_ok, True)
    check("B_12 / (2 x 12) = -691/65520", B[12] / (2 * 12), Fraction(-691, 65520))
    check("Eisenstein coefficient -24 / B_12 = 65520/691", Fraction(-24) / B[12], Fraction(65520, 691))
    # Sample range only: Ramanujan's congruence tau(n) = sigma_11(n) mod 691.
    tau_vals = ramanujan_tau(30)
    sigma11 = lambda n: sum(d ** 11 for d in range(1, n + 1) if n % d == 0)
    check("tau(n) = sigma_11(n) mod 691 for n = 1..30",
          all((tau_vals[n] - sigma11(n)) % 691 == 0 for n in range(1, 31)), True)
    check("tau(1..4) = 1, -24, 252, -1472", tau_vals[1:5], [1, -24, 252, -1472])


def main():
    check_radix_tower()
    check_choi_bijection()
    check_choi_not_multiplicative()
    check_trace_preserving_dimension()
    check_clifford()
    check_cayley_dickson()
    check_octahedral_cochains()
    check_cyclic_fixed_points()
    check_galois_tower()
    check_line_values()
    check_channel_sectors()
    check_encodings()
    check_von_staudt()
    print(f"{N_CHECKS} checks, {N_FAIL} failures")
    sys.exit(1 if N_FAIL else 0)


if __name__ == "__main__":
    main()
