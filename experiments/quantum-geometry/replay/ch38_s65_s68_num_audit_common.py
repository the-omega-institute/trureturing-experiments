"""Shared finite objects and an exact reporting harness for the numeric audits of
sections 38.65-38.68 (closed 4096 monoid, F4 arithmetic, the twelve-arc cochain
complex, exact rounding of decimals).

Every comparison is decided with integers or fractions.Fraction.  Floating point
is never used.  The module performs no file I/O, no network access and starts no
subprocess.

Definitions follow the page copies:
  * F4 codes and multiplication table: section 38.58, lines 40-47.
  * Omega64 encoding x = x0 + 4 x1 + 16 x2, Morton digit x_k = 2 g_k + p_k:
    section 38.58 line 40, section 38.66 line 15.
  * M4096 words H = 64 a + b, action T_H(x) = (a (.) x) xor b and the composition
    law (a2, b2) * (a1, b1) = (a2 (.) a1, (a2 (.) b1) xor b2): section 38.58 eq. (38.58.2).
  * kappa6(g, p) = (1 - p, 1 - g) on every axis: section 38.59 line 24.
  * Twelve arcs: circles XY, YZ, XZ, quadrants (+,+), (-,+), (-,-), (+,-), arcs
    numbered 0..11; the eight octant faces; the wormhole complex removes the faces
    (-,-,-) and (+,+,+): section 38.59 lines 229-238.  The alternative reading with
    the third circle ordered (Z, X) is also provided (same page, line 238).
"""
from fractions import Fraction
import sys

# ---------------------------------------------------------------------------
# 1. F4 = F2[w] / (w^2 + w + 1).  Code c = c0 + 2 c1 stands for c0 + c1 w, so
#    0 <-> 0, 1 <-> 1, 2 <-> w, 3 <-> w^2 = w + 1.
# ---------------------------------------------------------------------------


def _f2poly_mul_mod(x, y):
    """Multiply two F2 polynomials of degree <= 1, reduce modulo w^2 + w + 1."""
    prod = 0
    for i in range(2):
        if (y >> i) & 1:
            prod ^= x << i
    if prod & 0b100:  # w^2 = w + 1
        prod ^= 0b111
    return prod


F4_MUL = tuple(tuple(_f2poly_mul_mod(x, y) for y in range(4)) for x in range(4))

# Table printed in section 38.58 (row a: a*0, a*1, a*2, a*3).
PAGE_F4_TABLE = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))


def f4_inv(x):
    for y in range(1, 4):
        if F4_MUL[x][y] == 1:
            return y
    raise ZeroDivisionError("0 has no inverse in F4")


# ---------------------------------------------------------------------------
# 2. Omega64 and the monoid M4096.
# ---------------------------------------------------------------------------

def digits(x):
    """Base-4 digits (x0, x1, x2) of a 6-bit state x = x0 + 4 x1 + 16 x2."""
    return (x & 3, (x >> 2) & 3, (x >> 4) & 3)


def undigits(d):
    return d[0] + 4 * d[1] + 16 * d[2]


def vmul(a, x):
    """Axis-wise F4 product of two 6-bit vectors."""
    da, dx = digits(a), digits(x)
    return undigits(tuple(F4_MUL[da[k]][dx[k]] for k in range(3)))


def split(h):
    return h >> 6, h & 63


def word(a, b):
    return 64 * a + b


def act(h, x):
    a, b = split(h)
    return vmul(a, x) ^ b


def compose(h2, h1):
    """H2 * H1 = 'first H1, then H2' (eq. 38.58.2)."""
    a2, b2 = split(h2)
    a1, b1 = split(h1)
    return word(vmul(a2, a1), vmul(a2, b1) ^ b2)


def axis_maps(h):
    """The three per-axis affine maps (a_k, b_k) of a word."""
    a, b = split(h)
    da, db = digits(a), digits(b)
    return tuple((da[k], db[k]) for k in range(3))


def rank(h):
    """Number of non-collapsed axes (a_k != 0), section 38.58 line 58."""
    return sum(1 for ak in digits(split(h)[0]) if ak != 0)


# Precomputed action table ACT[h][x] (262,144 entries).
ACT = tuple(bytes(act(h, x) for x in range(64)) for h in range(4096))

IDENTITY_WORD = 1344  # (21, 0)

DELTA8 = tuple(x for x in range(64) if all(d in (0, 3) for d in digits(x)))
B8 = tuple(64 * a for a in range(64) if all(d in (0, 1) for d in digits(a)))


def kappa6(x):
    """Two-ended Klein flip (g, p) -> (1 - p, 1 - g) on each axis."""
    out = []
    for xk in digits(x):
        g, p = xk >> 1, xk & 1
        out.append(2 * (1 - p) + (1 - g))
    return undigits(tuple(out))


def popcount(n):
    return bin(n).count("1")


def fixed_points(h):
    row = ACT[h]
    return tuple(x for x in range(64) if row[x] == x)


# ---------------------------------------------------------------------------
# 3. The twelve-arc cochain complex of the octahedron (section 38.59).
# ---------------------------------------------------------------------------

POLES = ("+X", "-X", "+Y", "-Y", "+Z", "-Z")
QUADRANTS = ((+1, +1), (-1, +1), (-1, -1), (+1, -1))


def _pole(sign, axis):
    return ("+" if sign > 0 else "-") + axis


class ArcComplex:
    """Cochains C^0 (6 poles), C^1 (12 arcs, a 12-bit integer), C^2 (faces).

    third = "XZ": circles XY, YZ, XZ (the numbering the pages use);
    third = "ZX": the third circle is walked in (Z, X) order (alternative reading).
    """

    def __init__(self, third="XZ"):
        circles = (("X", "Y"), ("Y", "Z"), ("X", "Z") if third == "XZ" else ("Z", "X"))
        arcs = []
        for (A, B) in circles:
            for (sa, sb) in QUADRANTS:
                arcs.append(frozenset((_pole(sa, A), _pole(sb, B))))
        self.third = third
        self.arcs = tuple(arcs)
        index = {arc: j for j, arc in enumerate(self.arcs)}
        self.faces = {}
        for sx in (+1, -1):
            for sy in (+1, -1):
                for sz in (+1, -1):
                    X, Y, Z = _pole(sx, "X"), _pole(sy, "Y"), _pole(sz, "Z")
                    self.faces[(sx, sy, sz)] = (index[frozenset((X, Y))],
                                                index[frozenset((Y, Z))],
                                                index[frozenset((X, Z))])
        self.face_keys = tuple(sorted(self.faces))
        removed = ((-1, -1, -1), (+1, +1, +1))
        self.wh_keys = tuple(k for k in self.face_keys if k not in removed)
        self.pole_index = {p: i for i, p in enumerate(POLES)}

    def d0(self, f):
        """Gradient of a 6-bit pole potential f (bit i = value at POLES[i])."""
        out = 0
        for j, arc in enumerate(self.arcs):
            u, v = sorted(arc)
            if ((f >> self.pole_index[u]) ^ (f >> self.pole_index[v])) & 1:
                out |= 1 << j
        return out

    def _curls(self, a, keys):
        out = 0
        for i, key in enumerate(keys):
            par = 0
            for j in self.faces[key]:
                par ^= (a >> j) & 1
            out |= par << i
        return out

    def d1(self, a):
        """Coboundary to the 8 faces of the closed sphere (8-bit integer)."""
        return self._curls(a, self.face_keys)

    def d1_wh(self, a):
        """Coboundary restricted to the 6 faces kept on the wormhole shell."""
        return self._curls(a, self.wh_keys)

    def arc_mask(self, pairs):
        """Bit mask of the arcs given as pole pairs such as ('+X', '+Y')."""
        idx = {arc: j for j, arc in enumerate(self.arcs)}
        return sum(1 << idx[frozenset(p)] for p in pairs)


# ---------------------------------------------------------------------------
# 4. Exact decimal rounding and rigorous rational bounds.
# ---------------------------------------------------------------------------

def round_decimal(q, places):
    """Round a non-negative Fraction to `places` decimals (half up); return str.

    Raises if q lies exactly on a rounding tie, so that a tie never decides silently.
    """
    q = Fraction(q)
    if q < 0:
        return "-" + round_decimal(-q, places)
    scale = 10 ** places
    n = q * scale
    fl = n.numerator // n.denominator
    rem = n - fl
    if rem == Fraction(1, 2):
        raise ValueError("exact rounding tie")
    if rem > Fraction(1, 2):
        fl += 1
    s = str(fl).rjust(places + 1, "0")
    return s[:-places] + "." + s[-places:] if places else s


def percent(q, places):
    """100 q rounded to `places` decimals, as a string (no % sign)."""
    return round_decimal(Fraction(q) * 100, places)


def interval_rounding(lo, hi, places):
    """Common rounding of an interval [lo, hi], or None if the ends disagree."""
    a, b = round_decimal(lo, places), round_decimal(hi, places)
    return a if a == b else None


def sqrt_bounds(n, digits10=30):
    """Rational lo <= sqrt(n) <= hi with integer square roots."""
    from math import isqrt
    scale = 10 ** digits10
    r = isqrt(n * scale * scale)
    lo = Fraction(r, scale)
    hi = Fraction(r + 1, scale)
    assert lo * lo <= n <= hi * hi
    return lo, hi


def arctan_bounds(x, terms=60):
    """For 0 < x <= 1/2: lo <= arctan(x) <= hi from consecutive partial sums of
    the alternating series with decreasing terms."""
    x = Fraction(x)
    assert 0 < x <= Fraction(1, 2)
    s = Fraction(0)
    partial = []
    p = x
    for k in range(terms):
        s += (-1) ** k * p / (2 * k + 1)
        partial.append(s)
        p *= x * x
    a, b = partial[-2], partial[-1]
    return min(a, b), max(a, b)


def pi_bounds():
    """Machin: pi = 16 arctan(1/5) - 4 arctan(1/239), with rigorous bounds."""
    l5, h5 = arctan_bounds(Fraction(1, 5))
    l239, h239 = arctan_bounds(Fraction(1, 239))
    return 16 * l5 - 4 * h239, 16 * h5 - 4 * l239


# ---------------------------------------------------------------------------
# 5. F2 linear algebra on bit masks.
# ---------------------------------------------------------------------------

def f2_rank(vectors):
    basis = []
    for v in vectors:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


# ---------------------------------------------------------------------------
# 6. Self-tests of the shared objects.
# ---------------------------------------------------------------------------

def _act_alternative(h, x):
    """Second implementation of T_H: digits handled one by one through the
    polynomial product instead of the lookup table."""
    a, b = h >> 6, h & 63
    out = 0
    for k in range(3):
        ak, bk, xk = (a >> 2 * k) & 3, (b >> 2 * k) & 3, (x >> 2 * k) & 3
        out |= (_f2poly_mul_mod(ak, xk) ^ bk) << (2 * k)
    return out


def self_tests():
    """Return a list of (name, ok) for the shared definitions."""
    res = []
    res.append(("F4 multiplication equals the table printed in 38.58", F4_MUL == PAGE_F4_TABLE))
    field = True
    for x in range(4):
        for y in range(4):
            if F4_MUL[x][y] != F4_MUL[y][x]:
                field = False
            for z in range(4):
                if F4_MUL[F4_MUL[x][y]][z] != F4_MUL[x][F4_MUL[y][z]]:
                    field = False
                if F4_MUL[x][y ^ z] != F4_MUL[x][y] ^ F4_MUL[x][z]:
                    field = False
    field = field and all(F4_MUL[1][x] == x for x in range(4))
    field = field and all(any(F4_MUL[x][y] == 1 for y in range(4)) for x in range(1, 4))
    res.append(("F4 is a field (comm., assoc., distributive over xor, inverses)", field))
    morton = all(undigits(digits(x)) == x for x in range(64))
    res.append(("Omega64 encoding x = x0 + 4 x1 + 16 x2 is a bijection", morton))
    alt = all(ACT[h][x] == _act_alternative(h, x) for h in range(4096) for x in range(64))
    res.append(("action table equals an independent digit-by-digit implementation", alt))
    per_axis = True
    for a2 in range(4):
        for b2 in range(4):
            for a1 in range(4):
                for b1 in range(4):
                    ac, bc = F4_MUL[a2][a1], F4_MUL[a2][b1] ^ b2
                    for x in range(4):
                        lhs = F4_MUL[ac][x] ^ bc
                        rhs = F4_MUL[a2][F4_MUL[a1][x] ^ b1] ^ b2
                        if lhs != rhs:
                            per_axis = False
    res.append(("composition law equals function composition on one axis (16x16x4)", per_axis))
    probes = (0, 42, 104, 1282, 1344, 2709, 2730, 4095)
    full = True
    for h2 in probes:
        row2 = ACT[h2]
        for h1 in range(4096):
            rowc, row1 = ACT[compose(h2, h1)], ACT[h1]
            if any(rowc[x] != row2[row1[x]] for x in range(64)):
                full = False
    res.append(("composition law on full words (8 probe words x 4096 x 64)", full))
    ident = all(compose(IDENTITY_WORD, h) == h == compose(h, IDENTITY_WORD) for h in range(4096))
    res.append(("1344 = (21, 0) is a two-sided identity", ident))
    examples = (compose(2730, 42) == 21 and compose(42, 2730) == 42 and compose(104, 1282) == 42)
    res.append(("worked examples of 38.58: 2730*42=21, 42*2730=42, 104*1282=42", examples))
    ranks = [sum(1 for h in range(4096) if rank(h) == r) for r in (3, 2, 1, 0)]
    res.append(("rank spectrum [1728, 1728, 576, 64] of 38.58", ranks == [1728, 1728, 576, 64]))
    res.append(("Delta8 = {0,3,12,15,48,51,60,63}", DELTA8 == (0, 3, 12, 15, 48, 51, 60, 63)))
    res.append(("B8 = {0,64,256,320,1024,1088,1280,1344}",
                B8 == (0, 64, 256, 320, 1024, 1088, 1280, 1344)))
    kfix = tuple(x for x in range(64) if kappa6(x) == x)
    res.append(("kappa6 fixed points {21,22,25,26,37,38,41,42} (38.59)",
                kfix == (21, 22, 25, 26, 37, 38, 41, 42)))
    res.append(("kappa6 is an involution", all(kappa6(kappa6(x)) == x for x in range(64))))
    for third in ("XZ", "ZX"):
        cx = ArcComplex(third)
        arcs_ok = len(set(cx.arcs)) == 12 and all(len(a) == 2 for a in cx.arcs)
        each_arc_two_faces = all(sum(1 for f in cx.faces.values() if j in f) == 2 for j in range(12))
        dd = all(cx.d1(cx.d0(f)) == 0 for f in range(64))
        kd0 = tuple(f for f in range(64) if cx.d0(f) == 0)
        res.append((f"arc complex ({third}): 12 distinct arcs, each in 2 faces, d1 d0 = 0, ker d0 = {{0,63}}",
                    arcs_ok and each_arc_two_faces and dd and kd0 == (0, 63)))
    cx = ArcComplex("XZ")
    named = cx.arc_mask((("+X", "+Y"), ("-Y", "-Z"), ("+X", "-Z")))
    res.append(("arcs {(+X,+Y), (-Y,-Z), (+X,-Z)} are arcs 0, 6, 11 = 2113 (XZ reading)", named == 2113))
    res.append(("the same arcs are 0, 6, 9 = 577 in the ZX reading",
                ArcComplex("ZX").arc_mask((("+X", "+Y"), ("-Y", "-Z"), ("+X", "-Z"))) == 577))
    res.append(("exact rounding helper: 1/512 -> 0.1953 %, 2197/4096 -> 53.6377 %",
                percent(Fraction(1, 512), 4) == "0.1953" and percent(Fraction(2197, 4096), 4) == "53.6377"))
    plo, phi = pi_bounds()
    res.append(("rational bounds 3.14159265358 < pi < 3.14159265359",
                Fraction(314159265358, 10 ** 11) < plo <= phi < Fraction(314159265359, 10 ** 11)))
    return res


# ---------------------------------------------------------------------------
# 7. Reporting harness.
# ---------------------------------------------------------------------------

def _fmt(v):
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, Fraction):
        return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
    if isinstance(v, (tuple, list)):
        return "[" + ", ".join(_fmt(e) for e in v) + "]"
    if isinstance(v, (set, frozenset)):
        return "{" + ", ".join(_fmt(e) for e in sorted(v)) + "}"
    if isinstance(v, dict):
        return "{" + ", ".join(f"{_fmt(k)}: {_fmt(v[k])}" for k in sorted(v)) + "}"
    return str(v)


def perturb(v):
    """A value of the same shape that differs from v (used by the controls)."""
    if isinstance(v, bool):
        return not v
    if isinstance(v, (int, Fraction)):
        return v + 1
    if isinstance(v, str):
        return v + "0"
    if isinstance(v, tuple):
        return (perturb(v[0]),) + v[1:] if v else (0,)
    if isinstance(v, list):
        return [perturb(v[0])] + v[1:] if v else [0]
    if isinstance(v, frozenset):
        marker = -1
        return v - {marker} if marker in v else v | {marker}
    if isinstance(v, dict):
        out = dict(v)
        out["__control__"] = 1
        return out
    raise TypeError(f"cannot perturb {type(v)}")


def normalize(v):
    """Make lists/sets comparable as tuples/frozensets, ints as ints."""
    if isinstance(v, list):
        return tuple(normalize(e) for e in v)
    if isinstance(v, tuple):
        return tuple(normalize(e) for e in v)
    if isinstance(v, set):
        return frozenset(normalize(e) for e in v)
    if isinstance(v, frozenset):
        return frozenset(normalize(e) for e in v)
    if isinstance(v, Fraction) and v.denominator == 1:
        return int(v)
    return v


class Audit:
    """Prints one line per claim and the final RESULT line.

    Command line: no argument for the normal run; `--mutate ID` replaces the page
    value of claim ID by a different value, which must then be reported as
    DIFFERENT (exit code 2).
    """

    def __init__(self, section):
        self.section = section
        self.mutate = None
        args = sys.argv[1:]
        if args:
            if len(args) == 2 and args[0] == "--mutate":
                self.mutate = args[1]
            else:
                print("usage: [--mutate CLAIM_ID]")
                sys.exit(64)
        self.seen = []
        self.n_same = 0
        self.n_diff = 0
        self.n_skip = 0
        self.n_under = 0
        self.diff_ids = []
        self._first = None
        print(f"Numeric audit of section {section}")
        tests = self_tests()
        bad = [name for name, ok in tests if not ok]
        for name, ok in tests:
            print(f"SELFTEST | {'ok' if ok else 'FAILED'} | {name}")
        if bad:
            print("RESULT: SELF-TEST FAILED")
            sys.exit(3)

    def check(self, cid, what, page, computed):
        if cid in self.seen:
            raise ValueError(f"duplicate claim id {cid}")
        self.seen.append(cid)
        page_n, comp_n = normalize(page), normalize(computed)
        if cid == self.mutate:
            page_n = perturb(page_n)
        same = page_n == comp_n
        if self._first is None:
            self._first = (cid, page_n, comp_n)
        if same:
            self.n_same += 1
        else:
            self.n_diff += 1
            self.diff_ids.append(cid)
        print(f"{cid} | {what} | page: {_fmt(page_n)} | recomputed: {_fmt(comp_n)} | "
              f"{'same' if same else 'DIFFERENT'}")
        return same

    def info(self, cid, what, value):
        """Extra computed facts that the page does not state (no verdict)."""
        print(f"{cid} | {what} | info: {_fmt(normalize(value))}")

    def skip(self, cid, what, reason):
        if cid in self.seen:
            raise ValueError(f"duplicate claim id {cid}")
        self.seen.append(cid)
        self.n_skip += 1
        print(f"{cid} | {what} | page: - | recomputed: - | not a finite statement ({reason})")

    def underdefined(self, cid, what, reason):
        if cid in self.seen:
            raise ValueError(f"duplicate claim id {cid}")
        self.seen.append(cid)
        self.n_under += 1
        print(f"{cid} | {what} | page: - | recomputed: - | under-defined ({reason})")

    def finish(self):
        if self.mutate is not None and self.mutate not in self.seen:
            print(f"RESULT: UNKNOWN CLAIM ID FOR --mutate: {self.mutate}")
            sys.exit(4)
        # Built-in control: an altered expectation must not compare equal.
        cid, page_n, comp_n = self._first
        altered = perturb(page_n)
        control_ok = altered != comp_n
        print(f"CONTROL | expectation of {cid} altered to {_fmt(altered)} | "
              f"{'reported as DIFFERENT (control passed)' if control_ok else 'NOT detected (control FAILED)'}")
        print(f"SUMMARY | same {self.n_same} | different {self.n_diff} | "
              f"under-defined {self.n_under} | not finite {self.n_skip}")
        if not control_ok:
            print("RESULT: CONTROL FAILED")
            sys.exit(3)
        if self.n_diff:
            print(f"RESULT: DIFFERENCES FOUND ({self.n_diff})")
            sys.exit(2)
        print("RESULT: as stated")
        sys.exit(0)
