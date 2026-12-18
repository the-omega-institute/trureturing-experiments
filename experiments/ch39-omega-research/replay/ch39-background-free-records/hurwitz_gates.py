#!/usr/bin/env python3
"""Exact check: record strengths when the background-free gates are the 24 Hurwitz gates.

Three two-level cells.  A background-free gate of the mother model is
g(x) = P + x0 Q - i (x1 s1 + x2 s2 + x3 s3), x a unit quaternion, where
s1, s2, s3 are Pauli operators on the relational cell.  The frame used here
puts the chirality axis on a body diagonal and the three pair axes on face
diagonals:  sqrt2 * X12 = s1 - s2,  sqrt2 * X23 = s2 - s3,  sqrt2 * X31 = s3 - s1.
With it the 24 Hurwitz gates form a set that is invariant under relabelling
the cells, and the cyclic relabelling is itself one of the 24 gates.

All arithmetic is exact in Q(i, sqrt2).  Standard library only.
Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
import json
import sys

RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


class G:
    """a + b*i + c*r + d*i*r with r*r = 2."""

    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a, self.b, self.c, self.d = Fr(a), Fr(b), Fr(c), Fr(d)

    def __add__(self, o):
        o = lift(o)
        return G(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    __radd__ = __add__

    def __neg__(self):
        return G(-self.a, -self.b, -self.c, -self.d)

    def __sub__(self, o):
        return self + (-lift(o))

    def __mul__(self, o):
        o = lift(o)
        a1, b1, c1, d1 = self.a, self.b, self.c, self.d
        a2, b2, c2, d2 = o.a, o.b, o.c, o.d
        return G(
            a1 * a2 - b1 * b2 + 2 * c1 * c2 - 2 * d1 * d2,
            a1 * b2 + b1 * a2 + 2 * c1 * d2 + 2 * d1 * c2,
            a1 * c2 + c1 * a2 - b1 * d2 - d1 * b2,
            a1 * d2 + d1 * a2 + b1 * c2 + c1 * b2,
        )

    __rmul__ = __mul__

    def conj(self):
        return G(self.a, -self.b, self.c, -self.d)

    def __eq__(self, o):
        o = lift(o)
        return (self.a, self.b, self.c, self.d) == (o.a, o.b, o.c, o.d)

    def __hash__(self):
        return hash((self.a, self.b, self.c, self.d))

    def is_zero(self):
        return not (self.a or self.b or self.c or self.d)

    def rational(self):
        assert not (self.b or self.c or self.d), "not rational"
        return self.a


def lift(x):
    return x if isinstance(x, G) else G(x)


ZERO, ONE, I_, R2 = G(0), G(1), G(0, 1), G(0, 0, 1)


def zeros(d):
    return [[ZERO] * d for _ in range(d)]


def eye(d):
    m = zeros(d)
    for k in range(d):
        m[k][k] = ONE
    return m


def mul(a, b):
    n, m, p = len(a), len(b), len(b[0])
    out = [[ZERO] * p for _ in range(n)]
    for i in range(n):
        ai = a[i]
        for k in range(m):
            x = ai[k]
            if x.is_zero():
                continue
            bk = b[k]
            row = out[i]
            for j in range(p):
                y = bk[j]
                if not y.is_zero():
                    row[j] = row[j] + x * y
    return out


def lin(*terms):
    d = len(terms[0][1])
    out = zeros(d)
    for c, m in terms:
        c = lift(c)
        for i in range(d):
            for j in range(d):
                if not m[i][j].is_zero():
                    out[i][j] = out[i][j] + c * m[i][j]
    return out


def dag(a):
    return [[a[j][i].conj() for j in range(len(a))] for i in range(len(a[0]))]


def tr(a):
    t = ZERO
    for k in range(len(a)):
        t = t + a[k][k]
    return t


def kron(a, b):
    da, db = len(a), len(b)
    out = zeros(da * db)
    for i in range(da):
        for j in range(da):
            if a[i][j].is_zero():
                continue
            for k in range(db):
                for l in range(db):
                    out[i * db + k][j * db + l] = a[i][j] * b[k][l]
    return out


def swap3(i, j):
    m = zeros(8)
    for s in range(8):
        bits = [(s >> (2 - k)) & 1 for k in range(3)]
        bits[i], bits[j] = bits[j], bits[i]
        m[sum(b << (2 - k) for k, b in enumerate(bits))][s] = ONE
    return m


def fs(x):
    return str(Fr(x))


# ---------- operators on three cells ----------

I8 = eye(8)
S12, S23, S31 = swap3(0, 1), swap3(1, 2), swap3(0, 2)
P = lin((Fr(1, 3), S12), (Fr(1, 3), S23), (Fr(1, 3), S31))
Q = lin((1, I8), (-1, P))
X12, X23, X31 = (lin((1, s), (-1, P)) for s in (S12, S23, S31))
C = mul(S12, S23)
Cinv = dag(C)
CHI = lin((G(0, 2), C), (G(0, -2), Cinv))          # chi = 2i (C - C^-1)

# frame on the relational cell
third_r2 = G(0, 0, Fr(1, 3))
s1 = lin((Fr(-1, 6), CHI), (third_r2, X12), (-third_r2, X31))
s2 = lin((Fr(-1, 6), CHI), (third_r2, X23), (-third_r2, X12))
s3 = lin((Fr(-1, 6), CHI), (third_r2, X31), (-third_r2, X23))
check("frame.s_k_squared_is_Q", all(mul(s, s) == Q for s in (s1, s2, s3)))
check("frame.s1_s2_is_i_s3_and_cyclic",
      mul(s1, s2) == lin((I_, s3)) and mul(s2, s3) == lin((I_, s1)) and mul(s3, s1) == lin((I_, s2)))
check("frame.pair_axes_on_face_diagonals",
      lin((R2, X12)) == lin((1, s1), (-1, s2)) and lin((R2, X23)) == lin((1, s2), (-1, s3))
      and lin((R2, X31)) == lin((1, s3), (-1, s1)))
check("frame.chirality_axis_on_body_diagonal", lin((1, s1), (1, s2), (1, s3)) == lin((Fr(-1, 2), CHI)))


def g(x):
    return lin((1, P), (x[0], Q), (-I_ * lift(x[1]), s1), (-I_ * lift(x[2]), s2), (-I_ * lift(x[3]), s3))


def qmul(x, y):
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    return (a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
            a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
            a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
            a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0)


UNITS = []
for k in range(4):
    for sg in (1, -1):
        v = [Fr(0)] * 4
        v[k] = Fr(sg)
        UNITS.append(tuple(v))
for signs in itertools.product((Fr(1, 2), Fr(-1, 2)), repeat=4):
    UNITS.append(tuple(signs))
GATES = {x: g(x) for x in UNITS}
check("hurwitz.count_is_24", len(GATES) == 24)

gen_i = (Fr(0), Fr(1), Fr(0), Fr(0))
gen_w = (Fr(1, 2),) * 4
check("hurwitz.g_is_multiplicative_on_generators",
      all(mul(GATES[x], GATES[y]) == GATES[qmul(x, y)] for x in UNITS for y in (gen_i, gen_w)))
check("hurwitz.cyclic_relabelling_is_a_hurwitz_gate",
      C == GATES[(Fr(-1, 2),) * 4] and Cinv == GATES[(Fr(-1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2))])
check("hurwitz.gate_set_invariant_under_swapping_cells_1_2",
      all(mul(mul(S12, GATES[x]), S12) == GATES[(x[0], -x[2], -x[1], -x[3])] for x in UNITS))
check("hurwitz.gate_set_invariant_under_cyclic_relabelling",
      all(mul(mul(C, GATES[x]), Cinv) == GATES[(x[0], x[3], x[1], x[2])] for x in UNITS))

# ---------- the seed Phi+ on cells (1,2) with a third cell ----------

half = Fr(1, 2)
I2 = [[ONE, ZERO], [ZERO, ONE]]
PX = [[ZERO, ONE], [ONE, ZERO]]
PY = [[ZERO, -I_], [I_, ZERO]]
PZ = [[ONE, ZERO], [ZERO, -ONE]]
AXES = {"Z": PZ, "X": PX, "Y": PY}
PHI = lin((Fr(1, 4), kron(I2, I2)), (Fr(1, 4), kron(PX, PX)), (Fr(-1, 4), kron(PY, PY)), (Fr(1, 4), kron(PZ, PZ)))
THIRD = {"direction_free_I/2": lin((half, I2)), "up_along_Z": lin((half, I2), (half, PZ))}
OBS = {a + b: kron(kron(AXES[a], AXES[b]), I2) for a in "ZXY" for b in "ZXY"}
LOCAL = {"1" + a: kron(kron(AXES[a], I2), I2) for a in "ZXY"}
LOCAL.update({"2" + a: kron(kron(I2, AXES[a]), I2) for a in "ZXY"})


def label(x):
    return "(" + ",".join(fs(v) for v in x) + ")"


table = {}
closed_form_ok = True
diag_free_ok = True
zx_zero_ok = True
dir_free_bound_ok = True
in_plane_bound_ok = True
max_dir_free = Fr(0)
max_in_plane = Fr(0)
histogram = {}
xy_example = None
for x in UNITS:
    U = GATES[x]
    Ud = dag(U)
    zsq = x[0] ** 2 + (x[1] - x[2]) ** 2 / 2            # |z|^2, z = x0 - i (x1 - x2)/sqrt2
    mu = (4 * zsq - 1) / 3
    nu = (1 + 2 * x[0]) / 3
    lam = (mu + 2 * nu) / 3
    lam_y = (mu - 4 * nu) / 3
    if lam != ((1 + 2 * x[0]) ** 2 + 2 * (x[1] - x[2]) ** 2) / 9:
        closed_form_ok = False
    row = {"ZZ=XX": fs(lam), "YY": fs(lam_y)}
    for tname, tau in THIRD.items():
        out = mul(mul(U, kron(PHI, tau)), Ud)
        t = {k: tr(mul(out, o)) for k, o in OBS.items()}
        if not (t["ZZ"] == lam and t["XX"] == lam and t["YY"] == lam_y):
            closed_form_ok = False
        if not (t["ZX"].is_zero() and t["XZ"].is_zero() and t["ZY"].is_zero() and t["YZ"].is_zero()):
            zx_zero_ok = False
        if tname == "direction_free_I/2":
            if not (t["XY"].is_zero() and t["YX"].is_zero()
                    and all(tr(mul(out, o)).is_zero() for o in LOCAL.values())):
                diag_free_ok = False
        elif x == (half, half, -half, half):
            # t^T t restricted to the X-Y block; its trace bounds the two largest eigenvalues from below
            m22 = t["XX"] * t["XX"] + t["YX"] * t["YX"]
            m33 = t["XY"] * t["XY"] + t["YY"] * t["YY"]
            xy_example = {"XX": fs(t["XX"].rational()), "YY": fs(t["YY"].rational()),
                          "XY_over_sqrt2": fs(t["XY"].c), "YX_over_sqrt2": fs(t["YX"].c),
                          "lower_bound_on_(CHSH/2)^2": fs((m22 + m33).rational())}
    if x != UNITS[0]:
        v = lam * lam + max(lam * lam, lam_y * lam_y)     # (max CHSH / 2)^2 for a diagonal correlation matrix
        max_dir_free = max(max_dir_free, v)
        max_in_plane = max(max_in_plane, 2 * lam * lam)
        if not v < 1:
            dir_free_bound_ok = False
        if not 2 * lam * lam < 1:
            in_plane_bound_ok = False
    histogram[fs(lam)] = histogram.get(fs(lam), 0) + 1
    table[label(x)] = row

check("seed.diagonal_correlations_match_closed_form_for_both_third_cell_states", closed_form_ok)
check("seed.ZX_XZ_ZY_YZ_vanish_for_both_third_cell_states", zx_zero_ok)
check("seed.direction_free_third_cell_gives_a_diagonal_correlation_matrix_and_no_local_bias", diag_free_ok)
check("seed.identity_is_the_first_unit", UNITS[0] == (Fr(1), Fr(0), Fr(0), Fr(0)))
check("seed.strengths_take_seven_values",
      histogram == {"1": 1, "2/3": 4, "4/9": 4, "1/3": 4, "2/9": 4, "1/9": 3, "0": 4}, histogram)
check("seed.direction_free_third_cell.every_nontrivial_gate_gives_max_CHSH_below_2",
      dir_free_bound_ok and max_dir_free == Fr(80, 81), {"max_(CHSH/2)^2": fs(max_dir_free)})
check("seed.in_the_ZX_plane.every_nontrivial_gate_gives_max_CHSH_below_2",
      in_plane_bound_ok and max_in_plane == Fr(8, 9), {"max_(CHSH/2)^2": fs(max_in_plane)})
check("seed.third_cell_up_along_Z.XY_plane_can_exceed_2",
      xy_example is not None and Fr(xy_example["lower_bound_on_(CHSH/2)^2"]) == Fr(4, 3), xy_example)
readings = sorted({fs(Fr(14, 5) * Fr(k)) for k in histogram}, key=lambda s: -Fr(s))
check("seed.readings_of_the_3_4_5_setting", readings == ["14/5", "28/15", "56/45", "14/15", "28/45", "14/45", "0"], readings)
RESULT["table"] = {"ok": True, "value": table}

print(json.dumps(RESULT, ensure_ascii=False, indent=2, sort_keys=True))
if FAILED:
    print("FAILED: " + ", ".join(FAILED), file=sys.stderr)
    sys.exit(1)
