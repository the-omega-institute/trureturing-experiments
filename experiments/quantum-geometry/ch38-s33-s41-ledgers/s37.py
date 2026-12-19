"""Replay of the finite exact claims in section 38.37 of
"Geometric Intuition for Quantum Computing" (dualism as a projection of 4096).

Checks, by exhaustive enumeration over the finite sets involved: the rank-one
parity functional ell_dual on F_16^3 = F_2^12 and its 2048 : 2048 fibres, the
space/time bijection Psi_ST on 64 x 64 states, the 64 + 896 + 3136 split by the
classical core D, the 16 binary connectives, the failure of distributivity in
the lattice of subspaces of Q^2, the Klein negation and its 8 fixed points with
the non-explosion counterexample, the octonion/sedenion witnesses, the Catalan
count C_5 = 42 and the von Staudt denominator 2730 of B_12.

Run: python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s37.py
"""

import sys
from fractions import Fraction
from itertools import product
from math import comb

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


S = "\u00a738.37 "

# ---------------------------------------------------------------------------
# F_16 = F_2[z]/(z^4 + z + 1). An element is a 4-bit mask, bit m = coefficient
# of z^m (the direct monomial encoding iota_16 of section 38.35).
# ---------------------------------------------------------------------------
MODULUS = 0b10011  # z^4 + z + 1


def gf16_mul(a, b, modulus=MODULUS):
    r = 0
    for i in range(4):
        if (b >> i) & 1:
            r ^= a << i
    for i in (6, 5, 4):
        if (r >> i) & 1:
            r ^= modulus << (i - 4)
    return r


def gf16_trace(a, modulus=MODULUS):
    """Absolute trace Tr_{16/2}(a) = a + a^2 + a^4 + a^8."""
    s = 0
    x = a
    for _ in range(4):
        s ^= x
        x = gf16_mul(x, x, modulus)
    return s


def nibble(h, k):
    return (h >> (4 * k)) & 15


def ell_dual(h):
    """Equation (38.37.1): XOR of the three axis traces of h_axis."""
    return gf16_trace(nibble(h, 0)) ^ gf16_trace(nibble(h, 1)) ^ gf16_trace(nibble(h, 2))


def popcount(x):
    return bin(x).count("1")


def check_dual_projection():
    traces = [gf16_trace(a) for a in range(16)]
    check(S + "every F_16 trace lies in F_2", set(traces) <= {0, 1}, True)
    # The book writes ell_dual = b_{0,3} xor b_{1,3} xor b_{2,3}, i.e. Tr(a) = bit 3 of a.
    # This holds for the stated modulus z^4+z+1 (it is false for z^4+z^3+1).
    check(S + "Tr_{16/2}(a) = bit 3 of a for all 16 a",
          all(gf16_trace(a) == (a >> 3) & 1 for a in range(16)), True)
    check(S + "ell_dual(h) = b03 xor b13 xor b23 for all 4096 h",
          all(ell_dual(h) == ((h >> 3) ^ (h >> 7) ^ (h >> 11)) & 1 for h in range(4096)), True)
    check(S + "ell_dual(0x008) = 1", ell_dual(0x008), 1)

    # Exhaustive linearity: ell_dual equals the XOR of its values on the 12 unit vectors.
    basis_vals = [ell_dual(1 << b) for b in range(12)]

    def from_basis(h):
        v = 0
        for b in range(12):
            if (h >> b) & 1:
                v ^= basis_vals[b]
        return v

    check(S + "ell_dual is F_2-linear (all 4096 inputs)",
          all(ell_dual(h) == from_basis(h) for h in range(4096)), True)
    image = {ell_dual(h) for h in range(4096)}
    rank = 1 if image == {0, 1} else 0
    check(S + "rank of ell_dual = 1", rank, 1)
    kernel = [h for h in range(4096) if ell_dual(h) == 0]
    fibre1 = [h for h in range(4096) if ell_dual(h) == 1]
    check(S + "|ker ell_dual| = 2048", len(kernel), 2048)
    check(S + "|ell_dual^-1(1)| = 2048", len(fibre1), 2048)
    nullity = len(kernel).bit_length() - 1
    check(S + "nullity of ell_dual = 11 (= 12 - rank)", nullity, 12 - rank)
    check(S + "nullity of ell_dual = 11", nullity, 11)
    check(S + "ell_dual^-1(1) = 0x008 + ker ell_dual",
          sorted(0x008 ^ k for k in kernel), fibre1)

    # Every nonzero linear functional on F_2^12 (mask m: h -> parity(m & h)).
    masks = range(1, 4096)
    recovered = all(sum(((popcount(m & (1 << b)) & 1) << b) for b in range(12)) == m
                    for m in masks)
    check(S + "nonzero functionals on F_2^12 are pairwise distinct", recovered, True)
    check(S + "number of nonzero functionals = 4095", len(masks), 4095)
    balanced = all(sum(popcount(m & h) & 1 for h in range(4096)) == 2048 for m in masks)
    check(S + "every nonzero functional splits F_2^12 as 2048 : 2048", balanced, True)

    # 0xAAA has axis traces (1,1,1), so it is not in the 512-state kernel of Tr^x3.
    check(S + "axis traces of 0xAAA = (1,1,1)",
          tuple(gf16_trace(nibble(0xAAA, k)) for k in range(3)), (1, 1, 1))
    ker3 = [h for h in range(4096) if all(gf16_trace(nibble(h, k)) == 0 for k in range(3))]
    check(S + "|ker Tr_{16/2}^x3| = 512", len(ker3), 512)
    check(S + "0xAAA not in ker Tr_{16/2}^x3", 0xAAA in ker3, False)


# ---------------------------------------------------------------------------
# Encodings of section 38.33. Base-4 digit q_k(w) = (w >> 2k) & 3, k = 0,1,2.
# T_pair(w_out, w_in) = 64 w_out + w_in;
# T_axis(w_out, w_in) = sum_k 16^k (4 q_k(w_out) + q_k(w_in)).
# ---------------------------------------------------------------------------
def digit(w, k):
    return (w >> (2 * k)) & 3


def t_pair(w_out, w_in):
    return 64 * w_out + w_in


def t_axis(w_out, w_in):
    return sum(16 ** k * (4 * digit(w_out, k) + digit(w_in, k)) for k in range(3))


def check_encodings():
    check(S + "T_pair(42,42) = 2730", t_pair(42, 42), 2730)
    check(S + "T_axis(42,42) = 0xAAA", t_axis(42, 42), 0xAAA)
    check(S + "hex AAA parses to 2730", int("AAA", 16), 2730)
    check(S + "42 * 65 = 2730", 42 * 65, 2730)
    # T_axis o T_pair^-1 is a 12-bit wire permutation: images of unit vectors are
    # distinct unit vectors, and the map is linear on all 4096 inputs.
    images = [t_axis((1 << b) >> 6, (1 << b) & 63) for b in range(12)]
    is_wires = all(popcount(v) == 1 for v in images) and len(set(images)) == 12

    def via_wires(h):
        v = 0
        for b in range(12):
            if (h >> b) & 1:
                v ^= images[b]
        return v

    linear = all(t_axis(h >> 6, h & 63) == via_wires(h) for h in range(4096))
    check(S + "T_axis o T_pair^-1 is a 12-bit coordinate permutation", is_wires and linear, True)


# ---------------------------------------------------------------------------
# Space/time split on h_pair = 64 w_out + w_in.
# ---------------------------------------------------------------------------
def psi_st(h):
    w_out, w_in = h >> 6, h & 63
    return (w_out, w_in ^ w_out)


def psi_st_inv(r, q):
    return 64 * r + (r ^ q)


def check_spacetime():
    static = [h for h in range(4096) if (h >> 6) == (h & 63)]
    dynamic = [h for h in range(4096) if (h >> 6) != (h & 63)]
    check(S + "static sector w_in = w_out has 64 states", len(static), 64)
    check(S + "dynamic sector w_in != w_out has 4032 states", len(dynamic), 4032)
    check(S + "4032 = 96 * 42", len(dynamic), 96 * 42)
    check(S + "static sector = {65 w : w in 0..63}", static, [65 * w for w in range(64)])
    check(S + "diagonal stride 65 = 8^2 + 1", static[1] - static[0], 8 ** 2 + 1)
    check(S + "2730 lies in the static sector", 2730 in static, True)
    check(S + "static <=> w_in xor w_out = 0",
          all(((h >> 6) == (h & 63)) == (((h >> 6) ^ (h & 63)) == 0) for h in range(4096)), True)
    # Superoperator count of section 38.33: Hermiticity-preserving maps on M_8 have
    # real dimension (8^2)^2; trace preservation imposes 8^2 real conditions.
    check(S + "HP TP affine real dimension (8^2)^2 - 8^2 = 4032",
          (8 ** 2) ** 2 - 8 ** 2, len(dynamic))

    images = [psi_st(h) for h in range(4096)]
    check(S + "Psi_ST is injective on 4096 states", len(set(images)), 4096)
    check(S + "Psi_ST^-1 o Psi_ST = id",
          all(psi_st_inv(*psi_st(h)) == h for h in range(4096)), True)
    check(S + "Psi_ST o Psi_ST^-1 = id",
          all(psi_st(psi_st_inv(r, q)) == (r, q) for r in range(64) for q in range(64)), True)

    def as_int(pair):
        return (pair[0] << 6) | pair[1]

    basis = [as_int(psi_st(1 << b)) for b in range(12)]

    def via_basis(h):
        v = 0
        for b in range(12):
            if (h >> b) & 1:
                v ^= basis[b]
        return v

    check(S + "Psi_ST is F_2-linear (all 4096 inputs)",
          all(as_int(psi_st(h)) == via_basis(h) for h in range(4096)), True)
    check(S + "static sector <=> Q coordinate 0",
          all((psi_st(h)[1] == 0) == (h in static) for h in range(4096)), True)


# ---------------------------------------------------------------------------
# Visible / bridge / dark split by the classical core D of section 38.27.
# ---------------------------------------------------------------------------
def is_classical(w):
    return ((w ^ (w >> 1)) & 21) == 0


def check_visible_dark():
    core = [w for w in range(64) if is_classical(w)]
    shell = [w for w in range(64) if not is_classical(w)]
    check(S + "classical core D = {0,3,12,15,48,51,60,63}", core, [0, 3, 12, 15, 48, 51, 60, 63])
    check(S + "D = {0_4,3_4}^3",
          set(core), {sum(d * 4 ** k for k, d in enumerate(t)) for t in product((0, 3), repeat=3)})
    check(S + "|Q| = 56", len(shell), 56)
    counts = {"DD": 0, "DQ": 0, "QD": 0, "QQ": 0}
    for h in range(4096):
        w_out, w_in = h >> 6, h & 63
        key = ("D" if is_classical(w_in) else "Q") + ("D" if is_classical(w_out) else "Q")
        counts[key] += 1
    check(S + "visible D->D = 64", counts["DD"], 64)
    check(S + "Q->D = 448", counts["QD"], 448)
    check(S + "D->Q = 448", counts["DQ"], 448)
    check(S + "bridge = 896", counts["QD"] + counts["DQ"], 896)
    check(S + "dark Q->Q = 3136", counts["QQ"], 3136)
    check(S + "64 + 896 + 3136 = 4096", counts["DD"] + counts["QD"] + counts["DQ"] + counts["QQ"], 4096)
    check(S + "(8 + 56)^2 = 4096", (len(core) + len(shell)) ** 2, 4096)
    vis = Fraction(counts["DD"], 4096)
    bridge = Fraction(counts["QD"] + counts["DQ"], 4096)
    dark = Fraction(counts["QQ"], 4096)
    check(S + "visible share = 1/64", vis, Fraction(1, 64))
    check(S + "bridge share = 14/64", bridge, Fraction(14, 64))
    check(S + "dark share = 49/64", dark, Fraction(49, 64))
    check(S + "visible = 1.5625 percent", vis * 100, Fraction("1.5625"))
    check(S + "bridge = 21.875 percent", bridge * 100, Fraction("21.875"))
    check(S + "dark = 76.5625 percent", dark * 100, Fraction("76.5625"))
    check(S + "dark share exceeds 3/4", dark > Fraction(3, 4), True)
    check(S + "complement of visible = 63/64", 1 - vis, Fraction(63, 64))
    check(S + "42 lies in the shell Q", 42 in shell, True)


# ---------------------------------------------------------------------------
# Boolean logic on {0,1}.
# ---------------------------------------------------------------------------
def check_boolean():
    connectives = set(product((0, 1), repeat=4))  # truth tables on the 4 input pairs
    check(S + "binary connectives {0,1}^2 -> {0,1} = 16", len(connectives), 16)
    check(S + "16 = 2^(2^2)", len(connectives), 2 ** (2 ** 2))
    check(S + "(number of connectives)^3 = 4096", len(connectives) ** 3, 4096)
    bits = (0, 1)
    neg = lambda a: 1 - a
    check(S + "Boolean idempotence a and a = a", all((a & a) == a for a in bits), True)
    check(S + "Boolean non-contradiction a and not a = 0", all((a & neg(a)) == 0 for a in bits), True)
    check(S + "Boolean excluded middle a or not a = 1", all((a | neg(a)) == 1 for a in bits), True)
    check(S + "Boolean negation has no fixed point", [a for a in bits if neg(a) == a], [])
    check(S + "Boolean distributivity",
          all((a & (b | c)) == ((a & b) | (a & c)) for a, b, c in product(bits, repeat=3)), True)
    check(S + "Boolean associativity of and",
          all(((a & b) & c) == (a & (b & c)) for a, b, c in product(bits, repeat=3)), True)


# ---------------------------------------------------------------------------
# Lattice of subspaces of Q^2. A subspace is represented by a reduced spanning
# set: () for {0}, a normalised direction (x, y) for a line, "ALL" for Q^2.
# ---------------------------------------------------------------------------
ZERO = ()
ALL = "ALL"


def line(x, y):
    x, y = Fraction(x), Fraction(y)
    if x != 0:
        return ((Fraction(1), y / x),)
    return ((Fraction(0), Fraction(1)),)


def dim(u):
    if u == ALL:
        return 2
    return len(u)


def join(u, v):
    if u == ALL or v == ALL:
        return ALL
    vecs = list(u) + list(v)
    if not vecs:
        return ZERO
    first = vecs[0]
    for w in vecs[1:]:
        if first[0] * w[1] - first[1] * w[0] != 0:
            return ALL
    return (first,)


def meet(u, v):
    if u == ALL:
        return v
    if v == ALL:
        return u
    if u == ZERO or v == ZERO:
        return ZERO
    return u if u == v else ZERO


def check_orthomodular():
    pz = line(1, 0)
    pnz = line(0, 1)
    px = line(1, 1)
    check(S + "P_Z + P_notZ = Q^2", join(pz, pnz), ALL)
    lhs = meet(px, join(pz, pnz))
    rhs = join(meet(px, pz), meet(px, pnz))
    check(S + "P_X meet (P_Z join P_notZ) = P_X", lhs, px)
    check(S + "dim P_X meet (P_Z join P_notZ) = 1", dim(lhs), 1)
    check(S + "(P_X meet P_Z) join (P_X meet P_notZ) = {0}", rhs, ZERO)
    check(S + "dim (P_X meet P_Z) join (P_X meet P_notZ) = 0", dim(rhs), 0)
    check(S + "P_Z meet (P_Z join P_notZ) = P_Z", meet(pz, join(pz, pnz)), pz)
    check(S + "(P_Z meet P_Z) join (P_Z meet P_notZ) = P_Z", join(meet(pz, pz), meet(pz, pnz)), pz)
    classical = [ZERO, pz, pnz, ALL]
    check(S + "distributivity holds on {0, P_Z, P_notZ, Q^2} (all 64 triples)",
          all(meet(a, join(b, c)) == join(meet(a, b), meet(a, c))
              for a, b, c in product(classical, repeat=3)), True)


# ---------------------------------------------------------------------------
# Klein negation on base-4 digits q = 2g + p: (g, p) -> (1 - p, 1 - g).
# The claims are symmetric in the three digits, so the digit order does not matter.
# ---------------------------------------------------------------------------
def klein_digit(q):
    g, p = q >> 1, q & 1
    return 2 * (1 - p) + (1 - g)


def klein64(w):
    return sum(klein_digit(digit(w, k)) * 4 ** k for k in range(3))


def base4(*digits_high_first):
    v = 0
    for d in digits_high_first:
        v = 4 * v + d
    return v


def check_klein():
    check(S + "single-digit Klein negation 0<->3, 1->1, 2->2",
          [klein_digit(q) for q in range(4)], [3, 1, 2, 0])
    check(S + "kleinNeg64 is an involution on all 64 states",
          all(klein64(klein64(w)) == w for w in range(64)), True)
    core = [w for w in range(64) if is_classical(w)]
    check(S + "no fixed point of kleinNeg64 on the classical core",
          [w for w in core if klein64(w) == w], [])
    fixed = [w for w in range(64) if klein64(w) == w]
    check(S + "fixed points = {21,22,25,26,37,38,41,42}", fixed, [21, 22, 25, 26, 37, 38, 41, 42])
    check(S + "fixed points = {1_4,2_4}^3",
          set(fixed), {base4(*t) for t in product((1, 2), repeat=3)})
    check(S + "number of fixed points = 2^3", len(fixed), 2 ** 3)
    check(S + "single-digit fixed points are 1_4 and 2_4",
          [q for q in range(4) if klein_digit(q) == q], [1, 2])
    check(S + "42 = 222_4", 42, base4(2, 2, 2))
    check(S + "21 = 111_4", 21, base4(1, 1, 1))
    named = {(1, 1, 2): 22, (1, 2, 1): 25, (1, 2, 2): 26, (2, 1, 1): 37, (2, 1, 2): 38, (2, 2, 1): 41}
    check(S + "base-4 readings 112,121,122,211,212,221 = 22,25,26,37,38,41",
          {t: base4(*t) for t in named}, named)
    check(S + "all fixed points lie in the 56-state shell",
          all(not is_classical(w) for w in fixed), True)

    designated = {w for w in range(64) if all(digit(w, k) in (1, 2, 3) for k in range(3))}
    check(S + "|T_des| = 27", len(designated), 27)
    check(S + "|T_des| = 3^3", len(designated), 3 ** 3)
    check(S + "42 in T_des", 42 in designated, True)
    check(S + "63 in T_des", 63 in designated, True)
    check(S + "0 not in T_des", 0 in designated, False)
    check(S + "kleinNeg64(42) = 42", klein64(42), 42)

    def explosion_valid(des):
        """P, notP |= Q holds iff no valuation makes v(P), v(notP) designated while
        some value of Q is undesignated (Q is an independent atom)."""
        has_glut = any(w in des and klein64(w) in des for w in range(64))
        has_undesignated = any(w not in des for w in range(64))
        return not (has_glut and has_undesignated)

    check(S + "counterexample v(P)=42, v(Q)=0 refutes explosion under T_des",
          (42 in designated) and (klein64(42) in designated) and (0 not in designated), True)
    check(S + "explosion fails under T_des", explosion_valid(designated), False)
    check(S + "explosion holds under T = {63}", explosion_valid({63}), True)


# ---------------------------------------------------------------------------
# Cayley-Dickson algebras over Q. Convention (low half first, section 38.36):
#   (a, b)(c, d) = (a c - conj(d) b, d a + b conj(c)),
# with e_i (i < n) in the first half and e_{n+j} = (0, e_j).
# The sign of e1 e6, the products e3 e4 etc. depend on this convention.
# ---------------------------------------------------------------------------
def conj(x):
    if len(x) == 1:
        return list(x)
    n = len(x) // 2
    return conj(x[:n]) + [-t for t in x[n:]]


def vadd(a, b):
    return [x + y for x, y in zip(a, b)]


def vsub(a, b):
    return [x - y for x, y in zip(a, b)]


def vscale(s, a):
    return [s * x for x in a]


def cd_mul(x, y):
    if len(x) == 1:
        return [x[0] * y[0]]
    n = len(x) // 2
    a, b, c, d = x[:n], x[n:], y[:n], y[n:]
    return vsub(cd_mul(a, c), cd_mul(conj(d), b)) + vadd(cd_mul(d, a), cd_mul(b, conj(c)))


def cd_mul_alt(x, y):
    """A second common convention: (a, b)(c, d) = (a c - d conj(b), conj(a) d + c b).
    Used only for convention-independent claims."""
    if len(x) == 1:
        return [x[0] * y[0]]
    n = len(x) // 2
    a, b, c, d = x[:n], x[n:], y[:n], y[n:]
    return vsub(cd_mul_alt(a, c), cd_mul_alt(d, conj(b))) + vadd(cd_mul_alt(conj(a), d), cd_mul_alt(c, b))


def e(i, n):
    v = [0] * n
    v[i] = 1
    return v


def check_octonions():
    n = 8
    e1, e2, e3, e4, e6, e7 = (e(i, n) for i in (1, 2, 3, 4, 6, 7))
    check(S + "octonion e1 e2 = e3", cd_mul(e1, e2), e3)
    check(S + "octonion e3 e4 = +e7", cd_mul(e3, e4), e7)
    check(S + "octonion e2 e4 = e6", cd_mul(e2, e4), e6)
    check(S + "octonion e1 e6 = -e7", cd_mul(e1, e6), vscale(-1, e7))
    left = cd_mul(cd_mul(e1, e2), e4)
    right = cd_mul(e1, cd_mul(e2, e4))
    check(S + "octonion (e1 e2) e4 = +e7", left, e7)
    check(S + "octonion e1 (e2 e4) = -e7", right, vscale(-1, e7))
    check(S + "octonion (e1 e2) e4 != e1 (e2 e4)", left != right, True)

    # Alternativity of the octonions, proved on the basis by polarisation: the
    # associator [x,y,z] is trilinear, so (xx)y = x(xy) and y(xx) = (yx)x for all x, y
    # iff [ei,ei,ej] = 0, [ei,ej,ek] + [ej,ei,ek] = 0 and the mirror identities hold.
    basis = [e(i, n) for i in range(n)]

    def assoc(x, y, z, mul):
        return vsub(mul(mul(x, y), z), mul(x, mul(y, z)))

    zero = [0] * n
    for name, mul in (("low-half-first", cd_mul), ("alternative convention", cd_mul_alt)):
        ok = True
        for x, y, z in product(basis, repeat=3):
            if vadd(assoc(x, y, z, mul), assoc(y, x, z, mul)) != zero:
                ok = False
            if vadd(assoc(x, y, z, mul), assoc(x, z, y, mul)) != zero:
                ok = False
        check(S + "octonions are alternative (" + name + ", exhaustive on basis)", ok, True)


def check_sedenions():
    n = 16
    e0, e1, e4, e10, e15 = (e(i, n) for i in (0, 1, 4, 10, 15))
    a = vadd(e1, e10)
    b = vsub(e4, e15)
    zero = [0] * n
    check(S + "sedenion e1^2 = -e0", cd_mul(e1, e1), vscale(-1, e0))
    check(S + "sedenion e10^2 = -e0", cd_mul(e10, e10), vscale(-1, e0))
    check(S + "sedenion e1 e10 + e10 e1 = 0", vadd(cd_mul(e1, e10), cd_mul(e10, e1)), zero)
    aa = cd_mul(a, a)
    ab = cd_mul(a, b)
    check(S + "A A = -2 e0", aa, vscale(-2, e0))
    check(S + "A B = 0", ab, zero)
    lhs = cd_mul(aa, b)
    rhs = cd_mul(a, ab)
    check(S + "(A A) B = -2 B", lhs, vscale(-2, b))
    check(S + "(A A) B = -2 e4 + 2 e15", lhs, vadd(vscale(-2, e4), vscale(2, e15)))
    check(S + "(A A) B != 0", lhs != zero, True)
    check(S + "A (A B) = 0", rhs, zero)
    check(S + "A and B are nonzero", a != zero and b != zero, True)

    # Half-level formula (a,b)(a,b) = (a^2 - conj(b) b, b a + b conj(a)) at a = e1, b = e2 in O.
    o1, o2 = e(1, 8), e(2, 8)
    check(S + "half-level conj(e2) e2 = +e0", cd_mul(conj(o2), o2), e(0, 8))
    first = vsub(cd_mul(o1, o1), cd_mul(conj(o2), o2))
    second = vadd(cd_mul(o2, o1), cd_mul(o2, conj(o1)))
    check(S + "half-level e1^2 - conj(e2) e2 = -2 e0", first, vscale(-2, e(0, 8)))
    check(S + "half-level e2 e1 + e2 conj(e1) = 0", second, [0] * 8)
    check(S + "half-level formula agrees with the full product A A", first + second, aa)

    # Convention-independent part: A A = -2 e0 under the second convention too.
    check(S + "A A = -2 e0 (alternative convention)", cd_mul_alt(a, a), vscale(-2, e0))


# ---------------------------------------------------------------------------
# Catalan number and von Staudt denominator.
# ---------------------------------------------------------------------------
def bracketings(k):
    """Number of full binary bracketings of a product of k factors."""
    if k == 1:
        return 1
    return sum(bracketings(i) * bracketings(k - i) for i in range(1, k))


def bernoulli(m):
    """Bernoulli numbers via sum_{j=0}^{n} C(n+1, j) B_j = 0 (B_1 = -1/2)."""
    bs = [Fraction(1)]
    for n in range(1, m + 1):
        s = sum(comb(n + 1, j) * bs[j] for j in range(n))
        bs.append(-s / (n + 1))
    return bs[m]


def is_prime(p):
    return p >= 2 and all(p % d for d in range(2, int(p ** 0.5) + 1))


def check_catalan_and_von_staudt():
    check(S + "bracketings of 6 factors = 42", bracketings(6), 42)
    check(S + "C_5 = binom(10,5)/6 = 42", Fraction(comb(10, 5), 6), Fraction(42))
    b12 = bernoulli(12)
    check(S + "B_12 = -691/2730", b12, Fraction(-691, 2730))
    check(S + "den(B_12) = 2730", b12.denominator, 2730)
    staudt = 1
    for p in range(2, 14):
        if is_prime(p) and 12 % (p - 1) == 0:
            staudt *= p
    check(S + "product of primes p with (p-1) | 12 = 2730", staudt, 2730)
    check(S + "den(B_12) = 42 * 65", b12.denominator, 42 * 65)


def main():
    check_dual_projection()
    check_encodings()
    check_spacetime()
    check_visible_dark()
    check_boolean()
    check_orthomodular()
    check_klein()
    check_octonions()
    check_sedenions()
    check_catalan_and_von_staudt()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
