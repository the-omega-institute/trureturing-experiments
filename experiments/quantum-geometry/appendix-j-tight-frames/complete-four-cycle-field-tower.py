"""Checks for the field tower of the complete four-cycle tables
(Appendix J.3.1, prop-seven-slot-wreath-field). See complete-four-cycle-field-tower.md.
Requires python-flint 0.9.0; runs in about forty seconds."""
from itertools import product
from math import lcm

from flint import fmpq, fmpq_poly, fmpz_poly

from seven_slot import Checker
from flint import arb
from field_tower import (X, count_roots, isolate, root_bound, arb_eval, arb_sign, q_, red, Octic, Nonic,
                         Frame, FF, entries, sign_rows, nmod_factor, peval, qf, inv3, det3)

check = Checker()

# ------------------------------------------------------------------ anchors
OCTIC_WITNESS = {2: (37, 67, 41), 3: (163, 17, 29), 4: (79, 83, 43)}
OCTIC_BOXES = {2: [(fmpq(419, 1000), fmpq(420, 1000)), (fmpq(561, 1000), fmpq(562, 1000))],
               3: [(fmpq(-693, 1000), fmpq(-692, 1000)), (fmpq(618, 1000), fmpq(619, 1000))],
               4: [(fmpq(-47, 1000), fmpq(-46, 1000)), (fmpq(-36, 1000), fmpq(-35, 1000))]}
NONIC_K = {2: fmpq(-9, 10 ** 63), 3: fmpq(1, 125 * 10 ** 63), 4: fmpq(-9, 10 ** 71)}
NONIC_KLABEL = {2: "-9*10^-63", 3: "10^-63/125", 4: "-9*10^-71"}
NONIC_WITNESS = {2: (277, 41, 67), 3: (167, 71, 59), 4: (67, 157, 71)}


def degrees(f, p):
    fa = nmod_factor(f, p)
    return None if fa is None else sorted(g.degree() for g in fa)


def symmetric_witness(f, ps):
    """Cycle types at three good primes: an n-cycle, an (n-1)-cycle fixing a point and a
    type whose odd power is a transposition. Together they force the symmetric group."""
    n = f.degree()
    t = [degrees(f, p) for p in ps]
    third = t[2] is not None and [d for d in t[2] if d % 2 == 0] == [2]
    return t, t[0] == [n] and t[1] == [1, n - 1] and third


def irreducible(f):
    fac = fmpz_poly(f.numer()).factor()[1]
    return len(fac) == 1 and fac[0][1] == 1 and fac[0][0].degree() == f.degree()


def real_boxes(f):
    b = root_bound(f)
    return isolate(f, -b, b, fmpq(1, 1000))


def check_point(an, label):
    """The anchor point lies on B over its field K = Q(x)."""
    cy, K = an.cy, an.K
    Xk = K.gen()
    U, V, Z, Y = an.coords
    check(label + ": 219 u^2 = D1, 219 v^2 = D2, 219 z^2 = g, F(x, y) = 0, (1-x^2) y = B - Cx + 219uv",
          219 * U * U == K(cy.D1) and 219 * V * V == K(cy.D2) and 219 * Z * Z == cy.g(Xk, Y)
          and cy.F(Xk, Y).is_zero() and (1 - Xk * Xk) * Y == cy.B - cy.C * Xk + 219 * U * V)
    fr = Frame(cy, Xk, Y, lambda q: K(q))
    check(label + ": the fourth anchor Q^-1 (b, d, y) has unit length, a4^T Q a4 = 1",
          qf(fr.Q, fr.a4, fr.a4) == 1)
    check(label + ": u, z nonzero and y^2 not rational, so D1, g > 0 at every real place and y^2 generates K",
          not U.is_zero() and not Z.is_zero() and (Y * Y).p.degree() >= 1)


octics = {}
for j in (2, 3, 4):
    o = Octic(j)
    octics[j] = o
    lab = "octic j=%d" % j
    check.eq(lab + ": Taylor conditions and kernel dimension", (o.nrows_taylor, len(o.taylor)), (40, 12))
    check.eq(lab + ": boundary conditions and kernel dimension over Q(eta)",
             (o.nrows_boundary, o.boundary_kernel_dim // 2), (12, 1))
    check(lab + ": norm interpolation consistent at x = 11 and defined over Q", o.interpolation_ok and o.norm_descends)
    check(lab + ": the norm polynomial is irreducible of degree 8", o.f.degree() == 8 and irreducible(o.f))
    check(lab + ": coordinates u, v, z, y lie in K", o.field_descends)
    check_point(o, lab)
    t, ok = symmetric_witness(o.f, OCTIC_WITNESS[j])
    check(lab + ": Frobenius cycle types %s at %s give S_8" % (t, OCTIC_WITNESS[j]), ok)
    boxes = OCTIC_BOXES[j]
    b = root_bound(o.f)
    check(lab + ": exactly two real roots, in %s" % [(str(u), str(v)) for u, v in boxes],
          count_roots(o.f, -b, b) == 2 and all(count_roots(o.f, u, v) == 1 for u, v in boxes)
          and all(-1 < u and v < 1 for u, v in boxes))
    o.boxes = boxes

nonics = {}
for j in (2, 3, 4):
    nn = Nonic(j, NONIC_K[j])
    nonics[j] = nn
    lab = "nonic j=%d, k=%s" % (j, NONIC_KLABEL[j])
    check(lab + ": one-dimensional jet kernel, cleaned norm of degree 24 -> irreducible of degree 9",
          nn.jet_kernel_dim == 1 and nn.raw.degree() == 24 and nn.f.degree() == 9 and irreducible(nn.f))
    check_point(nn, lab)
    t, ok = symmetric_witness(nn.f, NONIC_WITNESS[j])
    check(lab + ": Frobenius cycle types %s at %s give S_9" % (t, NONIC_WITNESS[j]), ok)
    boxes = real_boxes(nn.f)
    check(lab + ": exactly three real roots, all in (-1, 1)",
          len(boxes) == 3 and all(-1 < u and v < 1 for u, v in boxes))
    nn.boxes = boxes
b9 = root_bound(nonics[2].f)
check("nonic j=2: the smallest real root is the only one in (11/1000, 12/1000)",
      count_roots(nonics[2].f, -b9, fmpq(11, 1000)) == 0 and count_roots(nonics[2].f, fmpq(11, 1000), fmpq(12, 1000)) == 1)
nonics[2].boxes[0] = (fmpq(11, 1000), fmpq(12, 1000))

# ------------------------------------------------------------------ real directions
def kframe(an):
    K = an.K
    return Frame(an.cy, K.gen(), an.coords[3], lambda q: K(q))


def quartic_disc(c):
    e, d, cc, b, a = c
    return (256 * a**3 * e**3 - 192 * a**2 * b * d * e**2 - 128 * a**2 * cc**2 * e**2 + 144 * a**2 * cc * d**2 * e
            - 27 * a**2 * d**4 + 144 * a * b**2 * cc * e**2 - 6 * a * b**2 * d**2 * e - 80 * a * b * cc**2 * d * e
            + 18 * a * b * cc * d**3 + 16 * a * cc**4 * e - 4 * a * cc**3 * d**2 - 27 * b**4 * e**2
            + 18 * b**3 * cc * d * e - 4 * b**3 * d**3 - 4 * b**2 * cc**3 * e + b**2 * cc**2 * d**2)


test = fmpq_poly([3, -1, -7, 2, 5])
check("quartic discriminant formula agrees with flint on a test quartic",
      quartic_disc([fmpq(c) for c in test.coeffs()]) == test.discriminant())


def kpow(a, n):
    r = 1
    for _ in range(n):
        r = r * a
    return r


def real_directions(an, samples, label):
    """Signs of the direction quartic at the sample values t over each real anchor,
    certified by interval arithmetic at the real root of the anchor polynomial."""
    fr = kframe(an)
    rs = fr.quartic()
    total = 0
    for i, (box, ts) in enumerate(zip(an.boxes, samples)):
        coeff = lambda xb: [arb_eval(c.p, xb) for c in rs]
        signs = []
        for t0 in ts:
            s, box = arb_sign(lambda xb: sum((c * arb(q_(t0)) ** k for k, c in enumerate(coeff(xb))), arb(0)),
                              an.f, box)
            signs.append(s)
        lead, box = arb_sign(lambda xb: coeff(xb)[4], an.f, box)
        changes = sum(1 for u, v in zip(signs, signs[1:]) if u != v)
        if changes == 2:
            sd, box = arb_sign(lambda xb: quartic_disc(coeff(xb)), an.f, box)
            ok = sd < 0
            note = ", quartic discriminant negative"
        else:
            ok = changes == 4
            note = ""
        check("%s: real anchor %d, quartic signs %s at t = %s: %d real directions%s"
              % (label, i + 1, signs, [str(q_(t)) for t in ts], changes, note), ok)
        total += changes
    return total, fr, rs


OCTIC_T = {2: [[-3, -1, fmpq(-3, 5), 0, 1], [-3, -2, 0, 1, 2]],
           3: [[-5, -4, fmpq(-33, 10), -3, -2], [0, fmpq(1, 3), 1]],
           4: [[-16, -3, fmpq(-23, 10), 0, 2], [0, fmpq(2, 5), 1, 4, 6]]}
NONIC_T = [[-7, -1, fmpq(-3, 10), 0, 5], [-7, -1, fmpq(-3, 10), 0, 5], [-3, -1, fmpq(-61, 100), fmpq(-1, 2), 1]]
tables = {}
for j in (2, 3, 4):
    tot, fr, rs = real_directions(octics[j], OCTIC_T[j], "octic j=%d" % j)
    check.eq("octic j=%d: real embeddings of the degree-32 table field" % j, tot, {2: 8, 3: 6, 4: 8}[j])
    tables[j] = (octics[j], fr, rs)
tot, fr, rs = real_directions(nonics[2], NONIC_T, "nonic j=2")
check.eq("nonic j=2: real embeddings of the degree-36 table field", tot, 12)
tables[9] = (nonics[2], fr, rs)

# det H = D1/g: the product n5 n6 n7 is a square in L
for key in (2, 3, 4, 9):
    an, fr, rs = tables[key]
    K = an.K
    check("table %d: det(D) * D1 = g in K, so det H = (u/z)^2" % key,
          det3(fr.D) * K(an.cy.D1) == an.cy.g(K.gen(), an.coords[3]))

# ------------------------------------------------------------------ residue places
def residue_frame(an, p, xv, yv):
    F1 = FF(p)
    Xr = F1.ctx(xv)
    g = fmpq_poly(an.f)
    fx, dfx = F1.poly_at(g, Xr), F1.poly_at(g.derivative(), Xr)
    Yr = F1.poly_at(an.coords[3].p, Xr)
    ok = fx.is_zero() and not dfx.is_zero() and Yr == F1.ctx(yv)
    return F1, Frame(an.cy, Xr, Yr, F1.cst), ok


def direction_ok(F1, fr, rs, t, s):
    """(t, s) is the reduction of a point of the plane section over a degree-one prime:
    t is a simple root of the quartic and s is the unique common root of the conics."""
    tt, ss = F1.ctx(t), F1.ctx(s)
    s0, q1, q2 = fr.common_s(tt)
    rsp = F1.R(rs)
    return (s0 == ss and peval(q1, ss).is_zero() and peval(q2, ss).is_zero() and peval(rs, tt).is_zero()
            and not rsp.derivative()(tt).is_zero() and not rs[4].is_zero())


def frame_identity(fr, cols, M):
    """sum over the seven columns of c c^T / |c|^2 equals 7/3 Q^-1."""
    one = fr.cst(1)
    S = [[sum((cols[k][i] * cols[k][j] / M[k][k] for k in range(7)), fr.cst(0)) for j in range(3)] for i in range(3)]
    return all(S[i][j] == fr.cst(fmpq(7, 3)) * fr.Qi[i][j] for i in range(3) for j in range(3))


def gram_signs(M):
    """Number of sign patterns (first row fixed) consistent with a rank-three Gram matrix."""
    total = 0
    for sg in (-1, 1):
        base = [row[:3] for row in M[:3]]
        base = [[base[i][k] * (sg if {i, k} == {1, 2} else 1) for k in range(3)] for i in range(3)]
        if det3(base).is_zero():
            raise ArithmeticError("singular basis")
        inv = inv3(base)
        poss = []
        for h in range(3, 7):
            opts = []
            for s2 in (-1, 1):
                for s3 in (-1, 1):
                    cov = [M[0][h], M[1][h] * s2, M[2][h] * s3]
                    if qf(inv, cov, cov) == M[h][h]:
                        opts.append(cov)
            poss.append(opts)
        for cs in product(*poss):
            ok = all(qf(inv, cs[i], cs[k]) ** 2 == M[3 + i][3 + k] ** 2 for i in range(4) for k in range(i + 1, 4))
            total += ok
    return total


RESIDUE = {2: (43, 17, 38, [(30, 17), (36, 27)]), 3: (31, 18, 9, [(16, 13), (18, 16)]),
           4: (103, 85, 35, [(54, 53), (89, 24)]), 9: (163, 93, 143, [(88, 91), (134, 21)])}
for key in (2, 3, 4, 9):
    an, frK, rsK = tables[key]
    p, xv, yv, dirs = RESIDUE[key]
    F1, fr, ok = residue_frame(an, p, xv, yv)
    rs = fr.quartic()
    check("table %d: (x, y) = (%d, %d) is a simple residue anchor mod %d" % (key, xv, yv, p), ok)
    vals = []
    for t, s in dirs:
        good = direction_ok(F1, fr, rs, t, s)
        cols = fr.columns(F1.ctx(t), F1.ctx(s))
        M = fr.gram(cols)
        good = good and all(not M[i][i].is_zero() for i in range(7)) and frame_identity(fr, cols, M)
        check("table %d mod %d: direction (t, s) = (%d, %d) is a simple point, frame identity holds" % (key, p, t, s), good)
        vals.append(entries(M))
    check("table %d mod %d: the two directions separate all fifteen varying edges" % (key, p),
          all(u != v for u, v in zip(*vals)))
    cols = fr.columns(F1.ctx(dirs[0][0]), F1.ctx(dirs[0][1]))
    M = fr.gram(cols)
    check("table %d mod %d: all twenty-one off-diagonal Gram entries are nonzero at the first direction" % (key, p),
          all(not M[i][k].is_zero() for i in range(7) for k in range(i + 1, 7)))
    cols = fr.columns(F1.ctx(dirs[0][0]), F1.ctx(dirs[0][1]))
    M = fr.gram(cols)
    check("table %d mod %d: first row nonzero and exactly one rank-three sign pattern" % (key, p),
          all(not e.is_zero() for e in M[0]) and gram_signs(M) == 1)

# square classes of n5, n6, n7 on the degree-36 table
for p, xv, yv, t, s, bits in ((37, 23, 36, 12, 25, [1, 1, 0]), (163, 12, 125, 130, 75, [1, 0, 1])):
    an = nonics[2]
    F1, fr, ok = residue_frame(an, p, xv, yv)
    rs = fr.quartic()
    ok = ok and direction_ok(F1, fr, rs, t, s)
    cols = fr.columns(F1.ctx(t), F1.ctx(s))
    nn = [qf(fr.Q, v, v) for v in cols[4:]]
    got = [0 if v.is_square() else 1 for v in nn] if all(not v.is_zero() for v in nn) else None
    check("degree-36 table mod %d at (x, y, t, s) = (%d, %d, %d, %d): nonsquare bits of n5, n6, n7 = %s"
          % (p, xv, yv, t, s, bits), ok and got == bits)

# ------------------------------------------------------------------ Galois groups
def cycle_lengths(rows):
    return [e * d for e, fs in rows for d, _, _ in fs]


def transposition_power(rows):
    L = cycle_lengths(rows)
    for k in range(1, lcm(*L) + 1):
        if sum(c for c in L if k % c) == 2:
            return k
    return None


def gens(n):
    out = []
    for i in (0, 1, 2):
        a = list(range(4 * n))
        a[i], a[i + 1] = a[i + 1], a[i]
        out.append(a)
    for i in range(n - 1):
        a = list(range(4 * n))
        for k in range(4):
            a[4 * i + k], a[4 * i + 4 + k] = a[4 * i + 4 + k], a[4 * i + k]
        out.append(a)
    return out


def reduce_add(basis, v):
    while v:
        top = v.bit_length()
        if top in basis:
            v ^= basis[top]
        else:
            basis[top] = v
            return True
    return False


def frob_vector(rows):
    """The translation of the Frobenius power fixing all table points, as a vector in
    V^{4n} (two bits per point), with the points labelled block by block."""
    m = lcm(*cycle_lengths(rows))
    w = []
    for e, fs in rows:
        block = []
        for d, h5, h6 in fs:
            val = (h5 + 2 * h6) if (m // (e * d)) % 2 else 0
            block += [val] * d
        if len(block) != 4:
            raise ArithmeticError("block")
        w += block * e
    return sum(v << (2 * i) for i, v in enumerate(w)), m


def span(vectors, n):
    """Basis of the smallest W_n-invariant subspace containing the vectors."""
    basis, todo, g = {}, [], gens(n)
    for v in vectors:
        if reduce_add(basis, v):
            todo.append(v)
    while todo:
        v = todo.pop()
        c = [(v >> (2 * i)) & 3 for i in range(4 * n)]
        for perm in g:
            w = sum(ci << (2 * perm[i]) for i, ci in enumerate(c))
            if reduce_add(basis, w):
                todo.append(w)
    return basis


def in_span(basis, v):
    while v:
        top = v.bit_length()
        if top not in basis:
            return False
        v ^= basis[top]
    return True


anchors_of = {2: octics[2], 3: octics[3], 4: octics[4], 9: nonics[2]}
BLOCK = {2: (53, 31, 881), 3: (31, 17, 431), 4: (37, 97, 557), 9: (37, 23, 919)}
SIGN = {2: (859, 691, 313), 3: (673, 337, 179), 4: (487, 251, 691), 9: (151, 383)}
for key in (2, 3, 4, 9):
    an = anchors_of[key]
    n = an.f.degree()
    p3, p4, pt = BLOCK[key]
    r3, r4, rt = sign_rows(an, p3), sign_rows(an, p4), sign_rows(an, pt)
    has = lambda rows, d: rows is not None and any(e == 1 and d in [x for x, _, _ in fs] for e, fs in rows)
    tp = transposition_power(rt) if rt else None
    check("table %d: a 3-cycle (p=%d) and a 4-cycle (p=%d) on a fixed block, a transposition from power %s at p=%d"
          % (key, p3, p4, tp, pt), has(r3, 3) and has(r4, 4) and tp is not None)
    basis = {}
    dims = []
    for p in SIGN[key]:
        rows = sign_rows(an, p)
        v, m = frob_vector(rows)
        for b in span([v], n).values():
            reduce_add(basis, b)
        dims.append(len(basis))
    check.eq("table %d: cumulative sign span dimensions %s after %s" % (key, dims, SIGN[key]), dims[-1], 8 * n)

# the hand argument at 151 and 383 for the degree-36 table
an = nonics[2]
r151, r383 = sign_rows(an, 151), sign_rows(an, 383)
v151, m151 = frob_vector(r151)
v383, m383 = frob_vector(r383)
check.eq("degree-36 table: Frobenius powers fixing all table points at 151, 383", (m151, m383), (45, 21))
S1 = span([v151], 9)
zero_block = [(1 << (2 * (4 * b + i))) * c | (1 << (2 * (4 * b + i + 1))) * c
              for b in range(9) for i in range(3) for c in (1, 2)]
check("degree-36 table: the span of the 151 vector contains every vector with zero sum in each block",
      all(in_span(S1, z) for z in zero_block))
check.eq("degree-36 table: dimension of the span of the 151 vector (54 + 16 + 1)", len(S1), 71)


def total(v):
    s = 0
    for i in range(36):
        s ^= (v >> (2 * i)) & 3
    return s


check.eq("degree-36 table: total sums of the two vectors (bits n5, n6)", (total(v151), total(v383)), (1, 3))

# joint characters
JOINT = (37, 41, 43, 47, 67, 131, 149, 151, 163, 167, 179, 193, 197, 199, 229, 233)


def characters(rows):
    return [sum(e - 1 for e, fs in rows) % 2, sum(d - 1 for e, fs in rows for d, _, _ in fs) % 2,
            sum(h for e, fs in rows for _, h, _ in fs) % 2, sum(h for e, fs in rows for _, _, h in fs) % 2]


rowsj, basis = [], {}
for p in JOINT:
    bits = []
    for key in (2, 3, 4, 9):
        r = sign_rows(anchors_of[key], p)
        if r is None:
            bits = None
            break
        bits += characters(r)
    if bits is None:
        check("joint: %d is good for all four fields" % p, False)
        continue
    reduce_add(basis, int("".join(map(str, bits)), 2))
    rowsj.append(bits)
check.eq("joint: rank of the 16 x 16 character matrix", len(basis), 16)

# ------------------------------------------------------------------ line recovery and odd degree
for j, (p, xv, yv, hv) in {2: (29, 1, 2, (15, 15, 1)), 3: (17, 0, 16, (3, 15, 1)), 4: (17, 9, 2, (8, 13, 1))}.items():
    an = octics[j]
    F1, fr, ok = residue_frame(an, p, xv, yv)
    A, v = fr.Qi, fr.a4
    u1 = [A[0][1], A[0][2], A[1][2]]
    u2 = [v[0] * v[1], v[0] * v[2], v[1] * v[2]]
    h = [u1[1] * u2[2] - u1[2] * u2[1], u1[2] * u2[0] - u1[0] * u2[2], u1[0] * u2[1] - u1[1] * u2[0]]
    hn = [e / h[2] for e in h] if not h[2].is_zero() else None
    detN = 2 * hn[0] * hn[1] * hn[2] if hn else None
    check("octic j=%d mod %d at (x, y) = (%d, %d): h = %s, det N = %s, all nonzero"
          % (j, p, xv, yv, hv, detN), ok and hn == [F1.ctx(e) for e in hv] and not detN.is_zero())


def hensel(f, t0, p, prec):
    """The p-adic root of the integer polynomial f near t0, modulo p^prec."""
    c = [int(e) for e in fmpz_poly(f.numer()).coeffs()]
    ev = lambda cs, x: sum(a * x ** i for i, a in enumerate(cs))
    dc = [i * a for i, a in enumerate(c)][1:]
    xv = t0
    for _ in range(12):
        fx, dfx = ev(c, xv), ev(dc, xv)
        v = 0
        while dfx % p == 0:
            dfx //= p
            v += 1
        mod = p ** (prec + v + 2)
        if fx % (p ** (2 * v + 1)):
            raise ArithmeticError("Hensel")
        xv = (xv - (fx // p ** v) * pow(dfx, -1, mod)) % p ** (prec + 2)
    if ev(c, xv) % p ** prec:
        raise ArithmeticError("no convergence")
    return xv % p ** prec


def vp(z, p):
    z = q_(z)
    if z == 0:
        return None
    n, d, v = int(z.p), int(z.q), 0
    while n % p == 0:
        n //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    return v


def unit_res(z, p):
    z = q_(z)
    v = vp(z, p)
    w = z / fmpq(p) ** v
    return red(w, p)


for j, p, t0, x12, y12 in ((3, 5, 24527358, 24527358, 15450836), (4, 31, 758097722107622907, 758097722107622907, 27262630764898980)):
    an = octics[j]
    f = an.f
    c = [int(e) for e in fmpz_poly(f.numer()).coeffs()]
    ev = lambda cs, xx: sum(a * xx ** i for i, a in enumerate(cs))
    dc = [i * a for i, a in enumerate(c)][1:]
    vf, vd = vp(ev(c, t0), p), vp(ev(dc, t0), p)
    PREC = 60
    root = hensel(f, t0, p, PREC)
    fr = kframe(an)
    U = fr.U
    h1 = -(U[0][0] * U[1][1] - U[0][1] * U[0][1])
    h2 = U[0][0] * det3(U) / h1
    Yk = an.coords[3]
    minv = min(vp(e, p) for e in list(h1.p.coeffs()) + list(h2.p.coeffs()) + list(Yk.p.coeffs()) if e != 0)
    H1, H2, Yv = h1.p(root), h2.p(root), Yk.p(root)
    ok = (PREC + minv >= 14 and vp(H1, p) == 0 and vp(H2, p) == 1 and root % p ** 12 == x12
          and vp(Yv, p) >= 0 and red(Yv, p ** 12) == y12)
    leg = pow(unit_res(H1, p), (p - 1) // 2, p)
    check("octic j=%d: v_%d(f(t0)), v(f'(t0)) = (%d, %d); at the root x = %d mod %d^12 (y = %d): v(h1), v(h2) = (0, 1), "
          "units %d, %d; (h1, h2)_%d = -1, the first-line conic is anisotropic"
          % (j, p, vf, vd, x12, p, y12, unit_res(H1, p), unit_res(H2, p), p),
          ok and vf > 2 * vd and leg == p - 1)

check.finish()
