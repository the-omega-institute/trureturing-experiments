"""Finite replay for orthogonal-reunion-holonomy.md: the two returns of a tangent vector at a strict
orthogonal reunion of three unit-quaternion gates with arbitrary real parts.

A quaternion is a 4-tuple (w, x, y, z) = w + xi + yj + zk.  Most checks use exact rational arithmetic:
rational unit quaternions come from inverse stereographic projection of small rational points, and the
strict reunions are built from rational data (alpha, beta, gamma, r), a rational frame and a rational
middle factor m.  Statements that involve irrational numbers are checked in floating point and say so.

  Part A  realisable real parts and the witness of Theorem 1(d)
  Part B  given gates: the kernel of the reunion condition, the quadratic form of the third
          orthogonality, the solution count of Theorem 1(b), the normal form of Theorem 2
  Part C  the two returns L and G (Lemma G, Theorem 2(a)-(d)); parallel transport by Runge-Kutta
  Part D  the loss form (Theorem 3, Corollary 4)
  Part E  the generated group (Lemma M, Theorem 5, Corollary 6)
  Part F  the book's case: the 72 triples from the eight units (1 +- i +- j +- k)/2

Theorem and lemma names refer to the note.  Group orders of finite groups are exact enumerations.
Density is certified for rational samples by an element of infinite order whose axis is not the axis
of L; this uses Lemmas J, K and N of the note and is not a proof of Theorem 5(d).
"Sampled" marks inputs from a fixed generator, so every run is the same.
Standard library only, no input.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/orthogonal-reunion-holonomy.py
"""

import math
import sys
from fractions import Fraction as Fr
from itertools import permutations, product

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Generator:
    """64-bit linear congruential generator, so that samples do not depend on the Python version."""

    def __init__(self, seed):
        self.state = seed

    def below(self, n):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        return (self.state >> 33) % n

    def between(self, lo, hi):
        return lo + self.below(hi - lo + 1)

    def uniform(self):
        return self.below(2 ** 30) / 2 ** 30

    def small_rational(self, size=5):
        return Fr(self.between(-size, size), self.between(1, size))


# ---------------------------------------------------------------------------
# Quaternions (exact or floating point, the same code)
# ---------------------------------------------------------------------------

def qmul(a, b):
    w, x, y, z = a
    W, X, Y, Z = b
    return (w * W - x * X - y * Y - z * Z,
            w * X + x * W + y * Z - z * Y,
            w * Y - x * Z + y * W + z * X,
            w * Z + x * Y - y * X + z * W)


def mul(*qs):
    out = qs[0]
    for q in qs[1:]:
        out = qmul(out, q)
    return out


def conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def add(*qs):
    return tuple(sum(t) for t in zip(*qs))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c * x for x in a)


def inner(a, b):
    return sum(x * y for x, y in zip(a, b))


def real(c):
    return (c, 0 * c, 0 * c, 0 * c)


def imag(q):
    return (0 * q[0], q[1], q[2], q[3])


ONE = (Fr(1), Fr(0), Fr(0), Fr(0))
QI = (Fr(0), Fr(1), Fr(0), Fr(0))
QJ = (Fr(0), Fr(0), Fr(1), Fr(0))
QK = (Fr(0), Fr(0), Fr(0), Fr(1))


def to_float(q):
    return tuple(float(x) for x in q)


def to_float_matrix(M):
    return tuple(tuple(float(x) for x in row) for row in M)


def gate(ux, uy, q):
    return mul(ux, q, conj(uy))


def gate_return(ua, ub, v):
    """G(v) = conj(u_a) u_b u_a v conj(u_b), the differential return along the broken route."""
    return mul(conj(ua), ub, ua, v, conj(ub))


def arc_end(p, q, v):
    """Closed form of Levi-Civita transport along the quarter arc from p to q (Lemma G)."""
    return sub(v, scale(inner(q, v), add(p, q)))


def loop_transport(q0, q1, q2, v):
    return arc_end(q2, q0, arc_end(q1, q2, arc_end(q0, q1, v)))


# ---------------------------------------------------------------------------
# Rational points and samples
# ---------------------------------------------------------------------------

def rational_s3(gen, size=4):
    """Inverse stereographic projection of a small rational point of Q^3 to the unit sphere S^3."""
    x = [gen.small_rational(size) for _ in range(3)]
    n = sum(t * t for t in x)
    return (2 * x[0] / (n + 1), 2 * x[1] / (n + 1), 2 * x[2] / (n + 1), (n - 1) / (n + 1))


def rational_s2(gen, size=4):
    x, y = gen.small_rational(size), gen.small_rational(size)
    n = x * x + y * y
    return (2 * x / (n + 1), 2 * y / (n + 1), (n - 1) / (n + 1))


def rational_circle(gen, size=5):
    t = gen.small_rational(size)
    return ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))


def pure(v):
    return (Fr(0), Fr(v[0]), Fr(v[1]), Fr(v[2]))


def frame(w):
    """The rational positively oriented frame (B, D, E) = (w i w*, w j w*, w k w*) for a unit w."""
    return mul(w, QI, conj(w)), mul(w, QJ, conj(w)), mul(w, QK, conj(w))


def build_reunion(al, be, ga, r, w, t):
    """A strict orthogonal reunion with real parts (al, be, ga): u_b = -B a', u_c = -D a',
    u_a = m a' m*, q0 = u_a* m with a' = al + be B + ga D + r E and m = x + y Im(u_b), x^2+y^2 s^2 = 1."""
    B, D, E = frame(w)
    ap = add(real(al), scale(be, B), scale(ga, D), scale(r, E))
    ub = scale(-1, qmul(B, ap))
    uc = scale(-1, qmul(D, ap))
    s2 = 1 - be * be
    x = (1 - s2 * t * t) / (1 + s2 * t * t)
    y = 2 * t / (1 + s2 * t * t)
    m = add(real(x), scale(y, imag(ub)))
    ua = mul(m, ap, conj(m))
    q0 = qmul(conj(ua), m)
    return ua, ub, uc, q0


def sample_parts(gen):
    """A rational point (alpha, beta, gamma, r) of S^3 with |beta| < 1."""
    while True:
        p = rational_s3(gen)
        order = gen.below(4)
        p = p[order:] + p[:order]
        if abs(p[1]) < 1:
            return p


# ---------------------------------------------------------------------------
# 3 x 3 matrices (tuples of rows) and body coordinates
# ---------------------------------------------------------------------------

def mat(rows):
    return tuple(tuple(r) for r in rows)


def mmul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def mT(A):
    return tuple(tuple(A[j][i] for j in range(3)) for i in range(3))


def madd(*Ms):
    return tuple(tuple(sum(M[i][j] for M in Ms) for j in range(3)) for i in range(3))


def mscale(c, A):
    return tuple(tuple(c * A[i][j] for j in range(3)) for i in range(3))


def trace(A):
    return A[0][0] + A[1][1] + A[2][2]


def det(A):
    return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))


def mvec(A, v):
    return tuple(sum(A[i][k] * v[k] for k in range(3)) for i in range(3))


def outer(u, v):
    return tuple(tuple(u[i] * v[j] for j in range(3)) for i in range(3))


IDENT = mat([[Fr(1), 0, 0], [0, Fr(1), 0], [0, 0, Fr(1)]])
QUARTER = mat([[0, -1, 0], [1, 0, 0], [0, 0, 1]])   # B -> D, D -> -B, E -> E


def conj_matrix(u):
    """Matrix of x -> u x u* on Im H in the basis i, j, k (|u|^2 times a rotation)."""
    cols = [mul(u, e, conj(u))[1:] for e in (QI, QJ, QK)]
    return tuple(tuple(cols[j][i] for j in range(3)) for i in range(3))


def body_matrices(ua, ub, uc, q0):
    """Matrices of L and G in the basis q1 = q0 B, q2 = q0 D, q0 E of the tangent space at q0."""
    q1 = gate(ua, ub, q0)
    q2 = gate(ua, uc, q0)
    B = qmul(conj(q0), q1)
    D = qmul(conj(q0), q2)
    E = qmul(B, D)
    basis = [q1, q2, qmul(q0, E)]
    Lcols = [loop_transport(q0, q1, q2, v) for v in basis]
    Gcols = [gate_return(ua, ub, v) for v in basis]
    L = tuple(tuple(inner(basis[i], Lcols[j]) for j in range(3)) for i in range(3))
    G = tuple(tuple(inner(basis[i], Gcols[j]) for j in range(3)) for i in range(3))
    return L, G, (q1, q2, B, D, E)


def loss_matrix(L, G):
    I3 = IDENT if isinstance(L[0][0], (int, Fr)) else mat([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]])
    A = madd(L, mscale(-1, I3))
    C = madd(G, mscale(-1, I3))
    return madd(mmul(mT(A), A), mmul(mT(C), C))


def charpoly(M):
    """Coefficients (c2, c1, c0) of det(lambda I - M) = lambda^3 - c2 lambda^2 + c1 lambda - c0."""
    c2 = trace(M)
    c1 = (M[0][0] * M[1][1] - M[0][1] * M[1][0] + M[0][0] * M[2][2] - M[0][2] * M[2][0]
          + M[1][1] * M[2][2] - M[1][2] * M[2][1])
    return c2, c1, det(M)


def poly_from_roots_cubic(t, q2, q1):
    """det(lambda I - M) = (lambda - t)(lambda^2 - q2 lambda + q1) in the format of charpoly."""
    return t + q2, t * q2 + q1, t * q1


def predicted_charpoly(be, ga):
    """Theorem 3: eigenvalues t = 6 - 4b^2 and the roots of (lambda - (3 - 2b^2))^2 = (1-2b^2)^2 + 8g^2."""
    t = 6 - 4 * be * be
    mid = 3 - 2 * be * be
    disc = (1 - 2 * be * be) ** 2 + 8 * ga * ga
    return poly_from_roots_cubic(t, 2 * mid, mid * mid - disc)


def group_closure(gens, cap):
    """Elements of the group generated by finitely many exact matrices, or None beyond cap."""
    seen = {IDENT}
    frontier = [IDENT]
    while frontier:
        nxt = []
        for X in frontier:
            for g in gens:
                Y = mmul(g, X)
                if Y not in seen:
                    seen.add(Y)
                    nxt.append(Y)
                    if len(seen) > cap:
                        return None
        frontier = nxt
    return seen


def size(group):
    return None if group is None else len(group)


def element_order(X, limit=50):
    Y = X
    for n in range(1, limit + 1):
        if Y == IDENT:
            return n
        Y = mmul(X, Y)
    return None


def order_profile(group):
    if group is None:
        return None
    profile = {}
    for X in group:
        n = element_order(X)
        profile[n] = profile.get(n, 0) + 1
    return tuple(sorted(profile.items()))


CUBE = {tuple(tuple(s[i] if perm[i] == j else 0 for j in range(3)) for i in range(3))
        for perm in permutations(range(3)) for s in product((1, -1), repeat=3)}
CUBE = {M for M in CUBE if det(M) == 1}
OCTAHEDRAL_PROFILE = ((1, 1), (2, 9), (3, 8), (4, 6))


def float_group_order(gens, cap=400):
    def key(M):
        return tuple(round(M[i][j], 7) + 0.0 for i in range(3) for j in range(3))
    ident = mat([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    seen = {key(ident)}
    frontier = [ident]
    while frontier:
        nxt = []
        for X in frontier:
            for g in gens:
                Y = mmul(g, X)
                k = key(Y)
                if k not in seen:
                    seen.add(k)
                    nxt.append(Y)
                    if len(seen) > cap:
                        return None
        frontier = nxt
    return len(seen)


def rational_sqrt(q):
    if q < 0:
        return None
    n, d = q.numerator, q.denominator
    a, b = math.isqrt(n), math.isqrt(d)
    return Fr(a, b) if a * a == n and b * b == d else None


def jacobi_eigenvalues(A, sweeps=60):
    """Eigenvalues of a symmetric 3 x 3 float matrix by cyclic Jacobi rotations."""
    a = [list(map(float, row)) for row in A]
    for _ in range(sweeps):
        if sum(a[i][j] ** 2 for i in range(3) for j in range(3) if i != j) < 1e-30:
            break
        for p in range(3):
            for q in range(p + 1, 3):
                if a[p][q] == 0.0:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(3):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(3):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
    return sorted(a[i][i] for i in range(3))


# ---------------------------------------------------------------------------
# Part A: which real parts occur
# ---------------------------------------------------------------------------

def part_a(gen):
    ok_units = ok_witness = 0
    n = 0
    for _ in range(150):
        al, be, ga, r = sample_parts(gen)
        ua = (al, be, ga, r)
        ub = scale(-1, qmul(QI, ua))
        uc = scale(-1, qmul(QJ, ua))
        q0 = conj(ua)
        q1, q2 = gate(ua, ub, q0), gate(ua, uc, q0)
        n += 1
        if (inner(ua, ua), inner(ub, ub), inner(uc, uc)) == (1, 1, 1) and (ua[0], ub[0], uc[0]) == (al, be, ga):
            ok_units += 1
        if (q1 == conj(ub) and q2 == conj(uc) and gate(ub, uc, q1) == q2 and inner(q0, q0) == 1
                and inner(q0, q1) == 0 and inner(q0, q2) == 0 and inner(q1, q2) == 0
                and ub == (be, -al, r, -ga) and uc == (ga, -r, -al, be)):
            ok_witness += 1
    check("T1(d) witness u_a = al+be i+ga j+r k, u_b = -i u_a, u_c = -j u_a: unit gates with real parts al, be, ga (%d sampled rational points of S^3)" % n,
          ok_units, n)
    check("T1(d) witness: q0 = u_a* gives q1 = u_b*, q2 = u_c*, G_bc(q1) = q2, pairwise orthogonal (%d samples)" % n,
          ok_witness, n)
    # the general construction used in Parts C to E
    ok = 0
    for _ in range(150):
        al, be, ga, r = sample_parts(gen)
        w = rational_s3(gen)
        t = gen.small_rational()
        ua, ub, uc, q0 = build_reunion(al, be, ga, r, w, t)
        q1, q2 = gate(ua, ub, q0), gate(ua, uc, q0)
        if ((inner(ua, ua), inner(ub, ub), inner(uc, uc), inner(q0, q0)) == (1, 1, 1, 1)
                and (ua[0], ub[0], uc[0]) == (al, be, ga) and gate(ub, uc, q1) == q2
                and (inner(q0, q1), inner(q0, q2), inner(q1, q2)) == (0, 0, 0)):
            ok += 1
    check("Lemma F converse: the normal-form construction in a random rational frame with a rational middle factor gives a strict reunion with the prescribed real parts (150 samples)",
          ok, 150)


# ---------------------------------------------------------------------------
# Part B: given gates
# ---------------------------------------------------------------------------

def kernel(rows):
    A = [list(r) for r in rows]
    pivots = []
    row = 0
    for col in range(4):
        piv = next((i for i in range(row, 4) if A[i][col] != 0), None)
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        pv = A[row][col]
        A[row] = [x / pv for x in A[row]]
        for i in range(4):
            if i != row and A[i][col] != 0:
                f = A[i][col]
                A[i] = [a - f * b for a, b in zip(A[i], A[row])]
        pivots.append(col)
        row += 1
    basis = []
    for f in [c for c in range(4) if c not in pivots]:
        v = [Fr(0)] * 4
        v[f] = Fr(1)
        for i, pc in enumerate(pivots):
            v[pc] = -A[i][f]
        basis.append(tuple(v))
    return basis


def reunion_map(ua, ub, uc):
    """Matrix of q -> G_bc(G_ab(q)) - G_ac(q), whose kernel is the set of reunion points."""
    E4 = [ONE, QI, QJ, QK]
    cols = [sub(gate(ub, uc, gate(ua, ub, e)), gate(ua, uc, e)) for e in E4]
    return [[cols[k][i] for k in range(4)] for i in range(4)]


def form(f, v1, v2):
    """Coefficients (a, b, c) of f(x v1 + y v2) = a x^2 + 2 b x y + c y^2 for a quadratic f."""
    a, c = f(v1), f(v2)
    b = (f(add(v1, v2)) - a - c) / 2
    return a, b, c


def classify_form(a, b, c):
    if a == b == c == 0:
        return "circle"
    disc = b * b - a * c
    return "two" if disc > 0 else ("one" if disc == 0 else "none")


def predicted_class(al, be, ga):
    S = al * al + be * be + ga * ga
    if S > 1:
        return "none"
    if S < 1:
        return "two"
    return "one" if (1 - al * al - be * be) * (1 - be * be - ga * ga) > 0 else "circle"


def projective_roots(a, b, c):
    disc = b * b - a * c
    root = rational_sqrt(disc)
    if root is None:
        return None
    if a != 0:
        pts = [(-b + root, a), (-b - root, a)]
    elif b != 0:
        pts = [(Fr(1), Fr(0)), (c, -2 * b)]
    else:
        pts = [(Fr(1), Fr(0))]
    out = []
    for p in pts:
        if all(p[0] * q[1] != p[1] * q[0] for q in out):
            out.append(p)
    return out


def normal_form_holds(ua, ub, uc, q0):
    """Theorem 2 normal form at an unnormalised reunion point q0 (everything is scale invariant)."""
    al, be, ga = ua[0], ub[0], uc[0]
    n0 = inner(q0, q0)
    q1, q2 = gate(ua, ub, q0), gate(ua, uc, q0)
    B = scale(1 / n0, qmul(conj(q0), q1))
    D = scale(1 / n0, qmul(conj(q0), q2))
    E = qmul(B, D)
    if B[0] != 0 or D[0] != 0 or inner(B, B) != 1 or inner(D, D) != 1 or inner(B, D) != 0:
        return False
    if det(mat([B[1:], D[1:], E[1:]])) != 1:
        return False
    r = inner(D, ub)
    nb = add(real(be), scale(-al, B), scale(r, D), scale(-ga, E))
    nc = add(real(ga), scale(-r, B), scale(-al, D), scale(be, E))
    return ub == nb and uc == nc and al * al + be * be + ga * ga + r * r == 1


def conjugate_all(w, *qs):
    return tuple(mul(w, q, conj(w)) for q in qs)


def part_b(gen):
    triples = []   # (family, ua, ub, uc)
    for _ in range(200):          # (i), (ii) by construction: u_a = u_b p, u_c = u_b p'
        while True:
            ub = rational_s3(gen)
            if abs(ub[0]) < 1:
                break
        triples.append(("orthogonal", qmul(ub, pure(rational_s2(gen))), ub, qmul(ub, pure(rational_s2(gen)))))
    for _ in range(80):           # gates of constructed reunions (rational solutions exist)
        al, be, ga, r = sample_parts(gen)
        ua, ub, uc, _ = build_reunion(al, be, ga, r, rational_s3(gen), gen.small_rational())
        triples.append(("constructed", ua, ub, uc))
    for _ in range(30):           # equality alpha^2+beta^2+gamma^2 = 1 with K > 0 (r = 0, all parts nonzero)
        while True:
            al, be, ga = rational_s2(gen)
            if al != 0 and be != 0 and ga != 0 and abs(be) < 1:
                break
        ua = (al, be, ga, Fr(0))
        triples.append(("equality K>0",) + conjugate_all(rational_s3(gen), ua, scale(-1, qmul(QI, ua)), scale(-1, qmul(QJ, ua))))
    for _ in range(30):           # equality with K = 0 (gamma = 0, s = |alpha|)
        while True:
            al, be = rational_circle(gen)
            if al != 0 and abs(be) < 1:
                break
        ua = (al, be, Fr(0), Fr(0))
        triples.append(("equality K=0",) + conjugate_all(rational_s3(gen), ua, scale(-1, qmul(QI, ua)), scale(-1, qmul(QJ, ua))))
    for _ in range(30):           # K = 0 while (iii) fails: u_a = u_b (-bhat), alpha = s
        while True:
            be, s = rational_circle(gen)
            if s != 0:
                break
        bh = pure(rational_s2(gen))
        ub = add(real(be), scale(s, bh))
        ua = add(real(s), scale(-be, bh))
        uc = qmul(ub, pure(rational_s2(gen)))
        if uc[0] != 0:
            triples.append(("K=0, (iii) fails", ua, ub, uc))
    triples.append(("K=0, (iii) fails", ONE, QI, ONE))
    triples_bad = []
    for _ in range(40):           # (i) fails
        while True:
            ub = rational_s3(gen)
            if abs(ub[0]) < 1:
                break
        ua = rational_s3(gen)
        if inner(ua, ub) != 0:
            triples_bad.append((ua, ub, qmul(ub, pure(rational_s2(gen)))))

    ok_kernel = ok_forms = ok_offset = ok_class = 0
    counts = {}
    solved = ok_solutions = ok_normal = n_solutions = 0
    n_good = ok_k = 0
    k_zero = [0, 0]
    for family, ua, ub, uc in triples:
        al, be, ga = ua[0], ub[0], uc[0]
        T = reunion_map(ua, ub, uc)
        ker = kernel(T)
        v1, v2 = conj(ua), qmul(conj(ua), imag(ub))

        def apply(v):
            return tuple(sum(T[i][k] * v[k] for k in range(4)) for i in range(4))
        if len(ker) == 2 and apply(v1) == (0, 0, 0, 0) and apply(v2) == (0, 0, 0, 0):
            ok_kernel += 1
        k1, k2 = ker[0], ker[1]
        f01 = form(lambda q: inner(q, gate(ua, ub, q)), k1, k2)
        f12 = form(lambda q: inner(gate(ua, ub, q), gate(ua, uc, q)), k1, k2)
        nq = form(lambda q: inner(q, q), k1, k2)
        f02 = form(lambda q: inner(q, gate(ua, uc, q)), k1, k2)
        if f01 == (0, 0, 0) and f12 == (0, 0, 0) and nq[1] ** 2 < nq[0] * nq[2]:
            ok_forms += 1
        a, b, c = form(lambda q: inner(q, gate(ua, uc, q)), v1, v2)
        s2 = 1 - be * be
        C0 = (a + c / s2) / 2
        K2 = ((a - c / s2) / 2) ** 2 + b * b / s2
        if (C0 == al * ga / s2 and K2 == (1 - al * al - be * be) * (1 - be * be - ga * ga) / s2 ** 2
                and b * b - a * c == 1 - al * al - be * be - ga * ga):
            ok_offset += 1
        S = al * al + be * be + ga * ga
        ok_k += K2 > 0 if S < 1 else (S > 1 or (K2 > 0) == (al * ga != 0))
        if K2 == 0:
            k_zero[S == 1] += 1
        cls = classify_form(*f02)
        counts[cls] = counts.get(cls, 0) + 1
        if cls == predicted_class(al, be, ga):
            ok_class += 1
        n_good += 1
        roots = projective_roots(*f02) if cls in ("two", "one") else None
        if roots is not None:
            solved += 1
            good = len(roots) == (2 if cls == "two" else 1)
            for x, y in roots:
                n_solutions += 1
                q0 = add(scale(x, k1), scale(y, k2))
                q1, q2 = gate(ua, ub, q0), gate(ua, uc, q0)
                good = good and gate(ub, uc, q1) == q2 and inner(q0, q1) == 0 and inner(q0, q2) == 0 and inner(q1, q2) == 0
                if normal_form_holds(ua, ub, uc, q0):
                    ok_normal += 1
                else:
                    good = False
            ok_solutions += good
    fam = {}
    for t in triples:
        fam[t[0]] = fam.get(t[0], 0) + 1
    desc = ", ".join("%d %s" % (v, k) for k, v in fam.items())
    check("Lemma D: for |beta| < 1 the reunion points form the plane spanned by u_a* and u_a* Im(u_b) (%d gate triples: %s)" % (n_good, desc),
          ok_kernel, n_good)
    check("Lemma E: under (i), (ii) the forms <q0,q1> and <q1,q2> vanish on that plane (%d triples)" % n_good, ok_forms, n_good)
    check("T1(b): constant term alpha gamma/s^2, amplitude K, and discriminant b^2 - ac = 1 - alpha^2 - beta^2 - gamma^2 of <q0,q2> (%d triples)" % n_good,
          ok_offset, n_good)
    check("T1(b): kind of solution set (none / two pairs / one pair / circle) as predicted; found %s" %
          ", ".join("%s %d" % (k, counts[k]) for k in sorted(counts)), ok_class, n_good)
    check("T1(b): all predicted projective solutions found and verified exactly in %d triples with rational roots" % solved,
          ok_solutions, solved)
    check("T1(b): K > 0 if (iii) is strict; at equality K > 0 exactly when alpha gamma is not 0 (%d triples; K = 0 in %d with equality, %d with (iii) failing)"
          % (n_good, k_zero[1], k_zero[0]), ok_k, n_good)
    check("T2 normal form u_b = beta - alpha B + r D - gamma E, u_c = gamma - r B - alpha D + beta E, (B,D,E) oriented, at every solution found (%d)" % n_solutions,
          ok_normal, n_solutions)
    ok_bad = 0
    for ua, ub, uc in triples_bad:
        T = reunion_map(ua, ub, uc)
        k1, k2 = kernel(T)
        f01 = form(lambda q: inner(q, gate(ua, ub, q)), k1, k2)
        nq = form(lambda q: inner(q, q), k1, k2)
        if f01 == tuple(inner(ua, ub) * x for x in nq):
            ok_bad += 1
    check("Lemma E: if (i) fails, <q0,q1> = <u_a,u_b>|q0|^2 on the reunion plane, so there is no strict reunion (%d triples)" % len(triples_bad),
          ok_bad, len(triples_bad))
    # |beta| = 1
    ua, ub, uc = QI, ONE, QJ
    ker = kernel(reunion_map(ua, ub, uc))
    q0 = ONE
    q1, q2 = gate(ua, ub, q0), gate(ua, uc, q0)
    check("T1(c): u_b = 1 makes every point a reunion point; u_a = i, u_c = j, q0 = 1 is a strict reunion",
          (len(ker), gate(ub, uc, q1) == q2, inner(q0, q1), inner(q0, q2), inner(q1, q2)), (4, True, 0, 0, 0))
    ok = n = 0
    for _ in range(40):
        (c1, s1), (c2, s2) = rational_circle(gen), rational_circle(gen)
        sign = 1 - 2 * gen.below(2)
        ub = real(Fr(sign))
        q0 = mul(conj(ua), (c1, s1, Fr(0), Fr(0)), (c2, Fr(0), s2, Fr(0)))
        q1, q2 = gate(ua, ub, q0), gate(ua, uc, q0)
        n += 1
        ok += (gate(ub, uc, q1) == q2 and (inner(q0, q1), inner(q0, q2), inner(q1, q2)) == (0, 0, 0)
               and all(gate_return(ua, ub, v) == v for v in (qmul(q0, QI), qmul(q0, QJ), qmul(q0, QK))))
    check("T1(c): for u_a = i, u_b = +-1, u_c = j all points u_a* exp(s i) exp(t j) of the torus are strict reunions, and there G is the identity (%d sampled points)" % n,
          ok, n)
    # one of (i), (ii) fails and the other two conditions hold
    k1, k2 = kernel(reunion_map(QI, QI, QJ))
    points = [add(k1, scale(Fr(t), k2)) for t in range(-5, 6)]
    fixed = sum(gate(QI, QJ, gate(QI, QI, q)) == gate(QI, QJ, q) and gate(QI, QI, q) == q for q in points)
    q0 = rational_s3(gen)
    q1, q2 = gate(QJ, QI, q0), gate(QJ, QI, q0)
    check("Remark: u_a = u_b = i, u_c = j violate only (i), and q1 = q0 at every reunion point (11 points); u_a = j, u_b = u_c = i violate only (ii), and <q1,q2> = 1",
          ((inner(QI, QI), inner(QI, QJ), fixed), (inner(QJ, QI), inner(QI, QI), inner(q1, q2))), ((1, 0, 11), (0, 1, 1)))
    # u_a = u_c = 1, u_b = i: K = 0 but no reunion is strict
    ok = 0
    for _ in range(20):
        q0 = qmul(conj(ONE), add(real(gen.small_rational()), scale(1 + abs(gen.small_rational()), QI)))
        q1, q2 = gate(ONE, QI, q0), gate(ONE, ONE, q0)
        ok += gate(QI, ONE, q1) == q2 and q2 == q0
    check("Remark: u_a = u_c = 1, u_b = i satisfy (i), (ii) and K = 0, but alpha^2+beta^2+gamma^2 = 2 and q2 = q0 at every reunion point (20 sampled points)",
          (ok, inner(ONE, QI)), (20, 0))
    # the 3/5 example in floating point
    s7 = math.sqrt(7) / 4
    ub = (0.6, 0.8, 0.0, 0.0)
    ua = uc = (0.6, -0.45, s7, 0.0)
    a, b, c = form(lambda q: inner(q, gate(ua, uc, q)), conj(ua), qmul(conj(ua), imag(ub)))
    s2 = 1 - 0.36
    C0 = (a + c / s2) / 2
    K = math.sqrt(((a - c / s2) / 2) ** 2 + b * b / s2)
    check("Remark: u_b = 3/5 + 4i/5, u_a = u_c = 3/5 - 9i/20 + sqrt(7)j/4 satisfy (i), (ii); constant term 9/16 > amplitude 7/16 (float)",
          (abs(inner(ua, ub)) < 1e-15, abs(C0 - 9 / 16) < 1e-12, abs(K - 7 / 16) < 1e-12), (True, True, True))


# ---------------------------------------------------------------------------
# Part C: the two returns
# ---------------------------------------------------------------------------

def rk4_transport(p, q, v, steps=400):
    """Integrate V' = -<V, sigma'> sigma along sigma(t) = cos t p + sin t q, t in [0, pi/2]."""
    def field(t, V):
        sig = add(scale(math.cos(t), p), scale(math.sin(t), q))
        dsig = add(scale(-math.sin(t), p), scale(math.cos(t), q))
        return scale(-inner(V, dsig), sig)
    h = (math.pi / 2) / steps
    V = v
    t = 0.0
    for _ in range(steps):
        k1 = field(t, V)
        k2 = field(t + h / 2, add(V, scale(h / 2, k1)))
        k3 = field(t + h / 2, add(V, scale(h / 2, k2)))
        k4 = field(t + h, add(V, scale(h, k3)))
        V = add(V, scale(h / 6, add(k1, scale(2, k2), scale(2, k3), k4)))
        t += h
    return V


EQUAL_BETA_GAMMA = [tuple(Fr(x) for x in p) for p in (
    (Fr(3, 5), 0, 0, Fr(4, 5)), (Fr(4, 7), Fr(2, 7), Fr(2, 7), Fr(5, 7)), (Fr(4, 7), Fr(-2, 7), Fr(-2, 7), Fr(-5, 7)),
    (Fr(1, 5), Fr(2, 5), Fr(2, 5), Fr(4, 5)), (Fr(-1, 10), Fr(1, 2), Fr(1, 2), Fr(7, 10)),
    (Fr(1, 3), Fr(2, 3), Fr(2, 3), 0), (Fr(7, 9), Fr(-4, 9), Fr(-4, 9), 0))]


def constructed_samples(gen, n):
    out = []
    for i in range(n):
        if i % 5 == 0:            # equal real parts c = 2u/(3u^2+1), r = (1-3u^2)/(1+3u^2)
            u = gen.small_rational()
            c = 2 * u / (3 * u * u + 1)
            parts = (c, c, c, (1 - 3 * u * u) / (1 + 3 * u * u))
        elif i % 5 == 1:          # beta = gamma, from a list of rational points of S^3
            parts = EQUAL_BETA_GAMMA[gen.below(len(EQUAL_BETA_GAMMA))]
        else:
            parts = sample_parts(gen)
        out.append(parts + build_reunion(*parts, rational_s3(gen), gen.small_rational()))
    return out


def part_c(gen, samples):
    n = len(samples)
    # Lemma G by numerical integration
    worst = 0.0
    for al, be, ga, r, ua, ub, uc, q0 in samples[:12]:
        q1 = to_float(gate(ua, ub, q0))
        p = to_float(q0)
        v = to_float(qmul(q0, pure(rational_s2(gen))))
        exact = arc_end(p, q1, v)
        num = rk4_transport(p, q1, v)
        worst = max(worst, max(abs(x - y) for x, y in zip(exact, num)))
    check("Lemma G: Runge-Kutta integration of the parallel transport equation agrees with v - <q,v>(p+q) (12 arcs, error %.1e)" % worst,
          worst < 1e-10, True)
    okL = okG = okT = okAxis = okHalf = 0
    n_eq = n_neq = 0
    for al, be, ga, r, ua, ub, uc, q0 in samples:
        L, G, _ = body_matrices(ua, ub, uc, q0)
        if L == QUARTER:
            okL += 1
        ubody = (be, -al, r, -ga)
        if G == conj_matrix(ubody):
            okG += 1
        if (trace(L), trace(G), trace(mmul(mT(L), G)), trace(mmul(L, G))) == (1, 4 * be * be - 1, 2 * (be - ga) ** 2 - 1, 2 * (be + ga) ** 2 - 1):
            okT += 1
        nvec = (-al, r, -ga)
        A = madd(G, mscale(-1, mT(G)))
        axial = (A[2][1] / 2, A[0][2] / 2, A[1][0] / 2)
        if (mvec(G, nvec) == nvec and axial == tuple(2 * be * x for x in nvec) and nvec[2] == -ga
                and nvec[2] ** 2 / sum(x * x for x in nvec) == ga * ga / (1 - be * be)):
            okAxis += 1
        R = mmul(mT(L), G)
        if be == ga:
            n_eq += 1
            okHalf += (mmul(R, R) == IDENT and R != IDENT)
        else:
            n_neq += 1
            okHalf += trace(R) != -1
    check("Lemma H, T2(a): in the basis q1, q2, q0 E the Levi-Civita return L is the quarter turn B -> D, D -> -B, E -> E (%d sampled reunions)" % n,
          okL, n)
    check("T2(b): in body coordinates the gate return G is conjugation by u_b = (beta, -alpha, r, -gamma) in the frame (B, D, E) (%d)" % n, okG, n)
    check("T2(c): tr L = 1, tr G = 4 beta^2 - 1, tr L^-1 G = 2(beta-gamma)^2 - 1, tr LG = 2(beta+gamma)^2 - 1 (%d)" % n, okT, n)
    check("T2(b),(c): G fixes Im u_b, its oriented axial vector is 2 beta Im u_b, <E, Im u_b> = -gamma, squared axis product gamma^2/(1-beta^2) (%d)" % n,
          okAxis, n)
    check("T2(c): L^-1 G is a half turn iff beta = gamma (%d with beta = gamma, %d without)" % (n_eq, n_neq), okHalf, n)
    ok = 0
    for _ in range(40):           # same (beta, gamma), other (alpha, r): the pairs (L, G) are conjugate
        al, be, ga, r = sample_parts(gen)
        c, s = rational_circle(gen)
        al2, r2 = c * al + s * r, c * r - s * al      # (-al2, r2) is (-al, r) turned by the angle (c, s)
        pairs = []
        for parts in ((al, be, ga, r), (al2, be, ga, r2)):
            ua, ub, uc, q0 = build_reunion(*parts, rational_s3(gen), gen.small_rational())
            pairs.append(body_matrices(ua, ub, uc, q0)[:2])
        turn = mat([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        turned = tuple(mmul(mmul(turn, X), mT(turn)) for X in pairs[0])
        ok += turned == pairs[1]
    check("T2(d): two strict reunions with equal beta and gamma have pairs (L, G) that differ by one rotation about E (40 sampled pairs)", ok, 40)


# ---------------------------------------------------------------------------
# Part D: the loss form
# ---------------------------------------------------------------------------

def float_reunion(gen):
    while True:
        v = [2 * gen.uniform() - 1 for _ in range(4)]
        nv = math.sqrt(sum(x * x for x in v))
        if 0.1 < nv <= 1:
            break
    al, be, ga, r = (x / nv for x in v)
    w = [2 * gen.uniform() - 1 for _ in range(4)]
    nw = math.sqrt(sum(x * x for x in w))
    w = tuple(x / nw for x in w)
    return (al, be, ga, r) + build_reunion(al, be, ga, r, w, 2 * gen.uniform() - 1)


def unit_vectors(gen, n):
    out = []
    while len(out) < n:
        v = [2 * gen.uniform() - 1 for _ in range(3)]
        nv = math.sqrt(sum(x * x for x in v))
        if 0.1 < nv <= 1:
            out.append(tuple(x / nv for x in v))
    return out


def quad(M, v):
    return sum(v[i] * M[i][j] * v[j] for i in range(3) for j in range(3))


def part_d(gen, samples):
    n = len(samples)
    okM = okP = okEq = 0
    n_eq = 0
    for al, be, ga, r, ua, ub, uc, q0 in samples:
        L, G, _ = body_matrices(ua, ub, uc, q0)
        M = loss_matrix(L, G)
        nvec = (-al, r, -ga)
        E = (0, 0, 1)
        pred = madd(mscale(6 - 4 * be * be, IDENT), mscale(-2, outer(E, E)), mscale(-4, outer(nvec, nvec)))
        okM += M == pred
        okP += charpoly(M) == predicted_charpoly(be, ga)
        if al == be == ga:
            c = al
            n_eq += 1
            eig = tuple(x - c * y for x, y in zip(nvec, E))
            okEq += (charpoly(M) == poly_from_roots_cubic(2 - 4 * c * c, 10 - 4 * c * c, 4 * (6 - 4 * c * c))
                     and mvec(M, eig) == tuple((2 - 4 * c * c) * x for x in eig) and 3 * c * c <= 1)
    check("T3: loss form M = (6 - 4 beta^2) I - 2 E E^T - 4 n n^T with n = Im u_b, exactly (%d sampled reunions)" % n, okM, n)
    check("T3: characteristic polynomial (lambda - 6 + 4 beta^2)((lambda - 3 + 2 beta^2)^2 - (1 - 2 beta^2)^2 - 8 gamma^2) (%d)" % n, okP, n)
    check("C4: equal real parts: c^2 <= 1/3, spectrum {2 - 4c^2, 4, 6 - 4c^2}, eigenvector Im u_b - cE for 2 - 4c^2 (%d rational c)" % n_eq,
          okEq, n_eq)
    # the book's point c = 1/2
    al, be, ga, r = Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2)
    ua, ub, uc, q0 = build_reunion(al, be, ga, r, rational_s3(gen), Fr(1, 3))
    L, G, _ = body_matrices(ua, ub, uc, q0)
    check("C4: at c = 1/2 the spectrum is {1, 4, 5}", charpoly(loss_matrix(L, G)), poly_from_roots_cubic(Fr(1), Fr(9), Fr(20)))
    # degenerate case beta^2 = 1/2, gamma = 0: M - 2I has rank one (built from Theorem 3's formula)
    al, r = Fr(-1, 10), Fr(7, 10)
    nvec = (-al, r, Fr(0))
    M = madd(mscale(Fr(4), IDENT), mscale(-2, outer((0, 0, 1), (0, 0, 1))), mscale(-4, outer(nvec, nvec)))
    K = madd(M, mscale(-2, IDENT))
    minors = [K[i][j] * K[k][l] - K[i][l] * K[k][j] for i in range(3) for k in range(3) for j in range(3) for l in range(3)]
    check("T3: at beta^2 = 1/2, gamma = 0 the least eigenvalue 2 has a two-dimensional eigenspace (minimisers form a great circle)",
          (any(x != 0 for row in K for x in row), all(x == 0 for x in minors), charpoly(M)), (True, True, poly_from_roots_cubic(Fr(4), Fr(4), Fr(4))))
    # floating point: independent eigenvalues, the minimum and the bound 1
    worst = 0.0
    ok_min = ok_bound = 0
    nf = 120
    for i in range(nf):
        al, be, ga, r, ua, ub, uc, q0 = float_reunion(gen)
        L, G, _ = body_matrices(ua, ub, uc, q0)
        M = loss_matrix(L, G)
        ev = jacobi_eigenvalues(M)
        root = math.sqrt((1 - 2 * be * be) ** 2 + 8 * ga * ga)
        pred = sorted([6 - 4 * be * be, 3 - 2 * be * be + root, 3 - 2 * be * be - root])
        worst = max(worst, max(abs(x - y) for x, y in zip(ev, pred)))
        mu = 3 - 2 * be * be - math.sqrt((3 - 2 * be * be) ** 2 - 8 * (1 - be * be - ga * ga))
        vals = [quad(M, v) for v in unit_vectors(gen, 60)]
        K = madd(M, mscale(-mu, mat([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]])))
        cand = [(K[0][1] * K[1][2] - K[0][2] * K[1][1], K[0][2] * K[1][0] - K[0][0] * K[1][2], K[0][0] * K[1][1] - K[0][1] * K[1][0]),
                (K[0][1] * K[2][2] - K[0][2] * K[2][1], K[0][2] * K[2][0] - K[0][0] * K[2][2], K[0][0] * K[2][1] - K[0][1] * K[2][0]),
                (K[1][1] * K[2][2] - K[1][2] * K[2][1], K[1][2] * K[2][0] - K[1][0] * K[2][2], K[1][0] * K[2][1] - K[1][1] * K[2][0])]
        e = max(cand, key=lambda x: sum(t * t for t in x))
        ne = math.sqrt(sum(t * t for t in e))
        e = tuple(t / ne for t in e)
        if min(vals) >= mu - 1e-12 and abs(quad(M, e) - mu) < 1e-9 and abs(ev[0] - mu) < 1e-12:
            ok_min += 1
        gap = 3 - 4 * be * be - 8 * ga * ga
        if abs(gap) < 1e-6 or (ev[0] >= 1) == (gap >= 0):
            ok_bound += 1
    check("T3: eigenvalues by Jacobi rotations equal 6 - 4b^2, 3 - 2b^2 +- sqrt((1-2b^2)^2 + 8g^2) (%d float reunions, error %.1e)" % (nf, worst),
          worst < 1e-12, True)
    check("T3: least value of the loss on 60 sampled unit vectors is >= the formula, attained at the eigenvector (%d float reunions)" % nf, ok_min, nf)
    check("T3: minimal loss >= 1 exactly when 8 gamma^2 <= 3 - 4 beta^2 (%d float reunions)" % nf, ok_bound, nf)
    # c^2 = 1/3 attains 2/3 (floats); coaxial case attains 0 (exact)
    c = 1 / math.sqrt(3)
    ua, ub, uc, q0 = build_reunion(c, c, c, 0.0, to_float(rational_s3(gen)), 0.3)
    L, G, _ = body_matrices(ua, ub, uc, q0)
    M = loss_matrix(L, G)
    eig = (-c, 0.0, -2 * c)
    ne = math.sqrt(sum(x * x for x in eig))
    check("C4: at c^2 = 1/3 the least eigenvalue is 2/3 and q0(Im u_b - cE) attains it (float)",
          (abs(jacobi_eigenvalues(M)[0] - 2 / 3) < 1e-12, abs(quad(M, tuple(x / ne for x in eig)) - 2 / 3) < 1e-12), (True, True))
    ua, ub, uc, q0 = build_reunion(Fr(0), Fr(3, 5), Fr(4, 5), Fr(0), rational_s3(gen), Fr(1, 2))
    L, G, _ = body_matrices(ua, ub, uc, q0)
    check("T3: beta^2 + gamma^2 = 1 (beta = 3/5, gamma = 4/5) gives least eigenvalue 0", det(loss_matrix(L, G)), 0)


# ---------------------------------------------------------------------------
# Part E: the generated group
# ---------------------------------------------------------------------------

def scaled_body_gate(u0, lam2):
    """G = conjugation by u = lambda u0 with lambda^2 = lam2: the matrix is lam2 times that of u0."""
    return mscale(lam2, conj_matrix(u0))


def density_certificate(L, G):
    """A word R in L, L^-1, G of length <= 3 with rational cos(angle) not in {0, +-1/2, +-1} and R E != E.
    By Lemma N such an R has infinite order; its axis is not the axis of L."""
    Linv = mT(L)
    words = [G]
    for A in (L, Linv, G):
        words.append(mmul(A, G))
        for B in (L, Linv, G):
            words.append(mmul(mmul(A, B), G))
    for R in words:
        cos = (trace(R) - 1) / 2
        if cos not in (0, Fr(1, 2), Fr(-1, 2), 1, -1) and mvec(R, (0, 0, 1)) != (0, 0, 1):
            return True
    return False


def part_e(gen):
    # Theorem 5(b), Corollary 6: order 8
    res = []
    for al, r in ((Fr(0), Fr(1)), (Fr(0), Fr(-1)), (Fr(3, 5), Fr(4, 5)), (Fr(-5, 13), Fr(12, 13))):
        ua, ub, uc, q0 = build_reunion(al, Fr(0), Fr(0), r, rational_s3(gen), gen.small_rational())
        L, G, _ = body_matrices(ua, ub, uc, q0)
        grp = group_closure([L, G], 100)
        res.append((size(grp), mmul(mmul(G, L), mT(G)) == mT(L), order_profile(grp)))
    check("T5(b), C6: beta = gamma = 0 gives the dihedral group of order 8 with G L G^-1 = L^-1 (alpha = 0, 0, 3/5, -5/13)",
          res, [(8, True, ((1, 1), (2, 5), (4, 2)))] * 4)
    # Corollary 6: c = +-1/2, the cube with face normals q1, q2, q0 E
    res = []
    for c, r in product((Fr(1, 2), Fr(-1, 2)), (Fr(1, 2), Fr(-1, 2))):
        for _ in range(3):
            ua, ub, uc, q0 = build_reunion(c, c, c, r, rational_s3(gen), gen.small_rational())
            L, G, _ = body_matrices(ua, ub, uc, q0)
            res.append(group_closure([L, G], 100) == CUBE)
    check("C6: c = +-1/2 (both signs of r, 12 sampled frames): the group is all 24 signed permutation matrices of determinant 1 in the basis q1, q2, q0 E",
          res, [True] * 12)
    # Theorem 5(c), unequal parts, exact
    res = []
    for be, ga in ((Fr(1, 2), Fr(-1, 2)), (Fr(-1, 2), Fr(1, 2)), (Fr(1, 2), Fr(1, 2))):
        ua, ub, uc, q0 = build_reunion(Fr(-1, 10), be, ga, Fr(7, 10), rational_s3(gen), gen.small_rational())
        L, G, _ = body_matrices(ua, ub, uc, q0)
        grp = group_closure([L, G], 100)
        res.append((size(grp), order_profile(grp)))
    check("T5(c): (beta, gamma) = (1/2, -1/2), (-1/2, 1/2), (1/2, 1/2) with alpha = -1/10: order 24, element orders of the cube group",
          res, [(24, OCTAHEDRAL_PROFILE)] * 3)
    res = []
    for u0 in ((1, Fr(-3, 5), Fr(4, 5), 0), (-1, Fr(4, 5), Fr(3, 5), 0), (0, Fr(-3, 5), Fr(4, 5), -1), (0, 1, 0, 1)):
        G = scaled_body_gate(tuple(Fr(x) for x in u0), Fr(1, 2))
        grp = group_closure([QUARTER, G], 100)
        res.append((size(grp), order_profile(grp)))
    check("T5(c): (beta^2, gamma^2) = (1/2, 0) and (0, 1/2), G from Theorem 2(b): order 24, element orders of the cube group",
          res, [(24, OCTAHEDRAL_PROFILE)] * 4)
    # Theorem 5(a): coaxial
    G = scaled_body_gate((Fr(1), Fr(0), Fr(0), Fr(-1)), Fr(1, 2))
    check("T5(a): (beta, gamma) = (1/sqrt2, 1/sqrt2): cyclic of order lcm(4, 4) = 4", size(group_closure([QUARTER, G], 100)), 4)
    res = []
    for p, q in ((1, 5), (1, 3), (1, 8), (2, 5)):
        be, ga = math.cos(math.pi * p / q), math.sin(math.pi * p / q)
        ua, ub, uc, q0 = build_reunion(0.0, be, ga, 0.0, to_float(rational_s3(gen)), 0.7)
        L, G, _ = body_matrices(ua, ub, uc, q0)
        res.append(float_group_order([L, G]))
    check("T5(a): beta = cos(p pi/q), gamma = sin(p pi/q) for p/q = 1/5, 1/3, 1/8, 2/5: orders lcm(4, q) = 20, 12, 8, 20 (float)",
          res, [20, 12, 8, 20])
    ua, ub, uc, q0 = build_reunion(Fr(0), Fr(3, 5), Fr(4, 5), Fr(0), rational_s3(gen), Fr(2))
    L, G, _ = body_matrices(ua, ub, uc, q0)
    check("T5(a): (beta, gamma) = (3/5, 4/5): L and G commute and fix E, cos of the angle of G is -7/25 (infinite cyclic, closure the circle)",
          (mmul(L, G) == mmul(G, L), mvec(G, (0, 0, 1)), (trace(G) - 1) / 2), (True, (0, 0, 1), Fr(-7, 25)))
    # Lemma M: the step from two nearest axes to a right angle
    ok = 0
    for _ in range(200):
        p, q = rational_s2(gen), rational_s2(gen)
        c = sum(x * y for x, y in zip(p, q))
        cross = (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0])
        a = tuple(x + c * y for x, y in zip(cross, p))        # quarter turn about p applied to q
        b = tuple(x + c * y for x, y in zip(cross, q))        # inverse quarter turn about q applied to p
        turn_p = conj_matrix((Fr(1),) + p)                    # 2 times the quarter turn about p
        turn_q = conj_matrix((Fr(1),) + tuple(-x for x in q))
        ok += (mvec(turn_p, q) == tuple(2 * x for x in a) and mvec(turn_q, p) == tuple(2 * x for x in b)
               and sum(x * y for x, y in zip(a, b)) - c == (1 - c) * (1 - c * c))
    check("Lemma M: for unit vectors p, q with c = p.q the quarter turns give a = pxq + cp, b = pxq + cq and a.b - c = (1-c)(1-c^2) (200 sampled pairs)",
          ok, 200)
    found = {}
    n = 0
    z2s = [0, 1, 1 / 9, 1 / 5, 1 / 4, 1 / 3, 1 / 2, 2 / 3, 3 / 4, 4 / 5, (5 + math.sqrt(5)) / 10, (5 - math.sqrt(5)) / 10]
    for z2 in z2s:
        for m in range(2, 11):
            for k in range(1, m):
                if math.gcd(k, m) != 1:
                    continue
                half = math.pi * k / m
                u = (math.cos(half), math.sin(half) * math.sqrt(1 - z2), 0.0, math.sin(half) * math.sqrt(z2))
                n += 1
                order = float_group_order([to_float_matrix(QUARTER), conj_matrix(u)], 250)
                if order is None:
                    continue
                if z2 == 1:
                    key = "coaxial" if order == 4 * m // math.gcd(4, m) else "wrong"
                else:
                    key = (order, round(4 * u[0] ** 2, 6) + 0.0, round(4 * u[3] ** 2, 6) + 0.0)
                found[key] = found.get(key, 0) + 1
    check("Lemma M, T5: quarter turn with a rotation of order <= 10 about 12 axis positions (%d pairs): the groups with at most 250 elements are coaxial of order lcm(4, m), or have (order, 4 beta^2, 4 gamma^2) = (8,0,0), (24,1,1), (24,2,0), (24,0,2) (float)" % n,
          found, {"coaxial": 31, (8, 0.0, 0.0): 1, (24, 1.0, 1.0): 2, (24, 2.0, 0.0): 2, (24, 0.0, 2.0): 1})
    # the 23 non-identity rotations of the cube with E = e3
    classes = {}
    for R in CUBE:
        if R == IDENT:
            continue
        b2 = Fr(1 + trace(R), 4)
        g2 = Fr(1 + R[2][2] - R[0][0] - R[1][1], 4)
        key = "b2+g2=1" if b2 + g2 == 1 else (b2, g2)
        classes[key] = classes.get(key, 0) + 1
    expected = {"b2+g2=1": 3, (Fr(1, 2), Fr(0)): 4, (Fr(0), Fr(0)): 4, (Fr(1, 4), Fr(1, 4)): 8, (Fr(0), Fr(1, 2)): 4}
    check("T5 proof: (beta^2, gamma^2) of the 23 non-identity cube rotations with E a face normal: 3 coaxial, 4 (1/2,0), 4 (0,0), 8 (1/4,1/4), 4 (0,1/2)",
          classes, expected)
    # density certificates
    special = {(Fr(1, 4), Fr(1, 4)), (Fr(1, 2), Fr(0)), (Fr(0), Fr(1, 2)), (Fr(0), Fr(0))}
    n = ok = 0
    for _ in range(120):
        al, be, ga, r = sample_parts(gen)
        if (be * be, ga * ga) in special or be * be + ga * ga == 1:
            continue
        ua, ub, uc, q0 = build_reunion(al, be, ga, r, rational_s3(gen), gen.small_rational())
        L, G, _ = body_matrices(ua, ub, uc, q0)
        n += 1
        ok += density_certificate(L, G)
    check("T5(d): every sampled rational reunion outside (a)-(c) has a word of length <= 3 of infinite order with axis not E (%d samples)" % n, ok, n)
    found = []
    for parts in ((0, 0, 0, 1), (Fr(3, 5), 0, 0, Fr(4, 5)), (Fr(1, 2),) * 4, (Fr(-1, 2), Fr(-1, 2), Fr(-1, 2), Fr(1, 2)),
                  (Fr(-1, 10), Fr(1, 2), Fr(-1, 2), Fr(7, 10)), (0, Fr(3, 5), Fr(4, 5), 0)):
        ua, ub, uc, q0 = build_reunion(*(Fr(x) for x in parts), rational_s3(gen), gen.small_rational())
        L, G, _ = body_matrices(ua, ub, uc, q0)
        found.append(density_certificate(L, G))
    check("T5: the same search finds no such word in the finite cases (b), (c) and the coaxial case (a) (six rational reunions)", found, [False] * 6)
    n = ok = 0
    for den in range(1, 10):      # equal real parts c = 2u/(3u^2+1) with rational r
        for num in range(-9, 10):
            if num == 0 or math.gcd(num, den) != 1:
                continue
            u = Fr(num, den)
            c = 2 * u / (3 * u * u + 1)
            if abs(c) == Fr(1, 2):
                continue
            ua, ub, uc, q0 = build_reunion(c, c, c, (1 - 3 * u * u) / (1 + 3 * u * u), rational_s3(gen), gen.small_rational())
            L, G, _ = body_matrices(ua, ub, uc, q0)
            n += 1
            ok += 3 * c * c <= 1 and density_certificate(L, G)
    check("C6: for c = 2u/(3u^2+1) with u = p/q, 1 <= |p|, q <= 9, and c not +-1/2, such a word exists (%d reunions with equal real parts)" % n, ok, n)
    res = []
    for c2 in (1 / 3, 1 / 5, 0.01, 0.26):
        c = math.sqrt(c2)
        ua, ub, uc, q0 = build_reunion(c, c, c, math.sqrt(max(0.0, 1 - 3 * c2)), to_float(rational_s3(gen)), 0.4)
        L, G, _ = body_matrices(ua, ub, uc, q0)
        res.append(float_group_order([L, G]))
    check("C6: for c^2 = 1/3, 1/5, 1/100, 13/50 the words in L and G give more than 400 rotations (float, evidence only)", res, [None] * 4)
    # Lemma N: rational values of 2cos(2 pi j/n)
    rat = sorted({round(2 * math.cos(2 * math.pi * j / n_), 9) for n_ in range(1, 200) for j in range(n_)
                  if any(abs(2 * math.cos(2 * math.pi * j / n_) - Fr(a, b)) < 1e-11 for b in range(1, 9) for a in range(-2 * b, 2 * b + 1))})
    check("Lemma N: 2cos(2 pi j/n) for n < 200 is a rational with denominator <= 8 only for the values -2, -1, 0, 1, 2 (float)",
          rat, [-2.0, -1.0, 0.0, 1.0, 2.0])


# ---------------------------------------------------------------------------
# Part F: the case of the book, all real parts 1/2
# ---------------------------------------------------------------------------

def hurwitz(sig):
    return (Fr(1, 2), Fr(sig[0], 2), Fr(sig[1], 2), Fr(sig[2], 2))


HURWITZ_UNITS = ({tuple(Fr(s) if i == k else Fr(0) for i in range(4)) for k in range(4) for s in (1, -1)}
                 | {tuple(Fr(x, 2) for x in s) for s in product((1, -1), repeat=4)})


def part_f(gen):
    ua, ub = hurwitz((-1, -1, -1)), hurwitz((-1, 1, 1))
    check("book: with u_a = (1-i-j-k)/2, u_b = (1-i+j+k)/2 the gates G_ab, G_ba send k -> 1 -> j, and G_aa sends k to j",
          (gate(ua, ub, QK), gate(ub, ua, gate(ua, ub, QK)), gate(ua, ua, QK)), (ONE, QJ, QJ))
    signs = list(product((1, -1), repeat=3))
    ok_ham = True
    triples = []
    for a, b in product(signs, repeat=2):
        orth = inner(hurwitz(a), hurwitz(b)) == 0
        ok_ham = ok_ham and orth == (sum(x != y for x, y in zip(a, b)) == 2)
    for a, b, c in product(signs, repeat=3):
        if inner(hurwitz(a), hurwitz(b)) == 0 and inner(hurwitz(b), hurwitz(c)) == 0:
            triples.append((a, b, c))
    check("book: two of the units (1 +- i +- j +- k)/2 are orthogonal iff their signs differ in two places; 8 * 3 * 3 = 72 triples of gates", (ok_ham, len(triples)), (True, 72))
    ok_count = ok_units = 0
    reunions = []
    for a, b, c in triples:
        ua, ub, uc = hurwitz(a), hurwitz(b), hurwitz(c)
        v1, v2 = conj(ua), qmul(conj(ua), imag(ub))
        A, B, C = form(lambda q: inner(q, gate(ua, uc, q)), v1, v2)
        s2 = Fr(3, 4)
        if ((A + C / s2) / 2, ((A - C / s2) / 2) ** 2 + B * B / s2) == (Fr(1, 3), Fr(4, 9)):
            ok_count += 1
        roots = projective_roots(A, B, C)
        good = roots is not None and len(roots) == 2
        for x, y in roots or []:
            q0 = add(scale(x, v1), scale(y, v2))
            lam = rational_sqrt(inner(q0, q0))
            if lam is None:
                good = False
                continue
            q0 = scale(1 / lam, q0)
            good = good and (q0 in HURWITZ_UNITS)
            reunions.append((ua, ub, uc, q0))
        ok_units += good
    check("T1(b) at real parts 1/2: constant term 1/3 and amplitude 2/3 for all 72 triples, so two projective solutions each", ok_count, 72)
    check("book: for all 72 triples both solutions (up to sign) belong to the 24 Hurwitz units", ok_units, 72)
    ok = 0
    for ua, ub, uc, q0 in reunions:
        q1, q2 = gate(ua, ub, q0), gate(ua, uc, q0)
        L, G, _ = body_matrices(ua, ub, uc, q0)
        R = mmul(mT(L), G)
        conds = (gate(ub, uc, q1) == q2 and inner(q0, q1) == 0 and inner(q0, q2) == 0 and inner(q1, q2) == 0,
                 L == QUARTER, trace(G) == 0, mmul(G, mmul(G, G)) == IDENT,
                 trace(R) == -1 and mmul(R, R) == IDENT,
                 group_closure([L, G], 100) == CUBE,
                 charpoly(loss_matrix(L, G)) == poly_from_roots_cubic(Fr(1), Fr(9), Fr(20)))
        ok += all(conds)
    check("book, proposition: at all %d reunions L is a quarter turn, G a turn by 120 degrees, L^-1 G a half turn, <L,G> the cube group, loss spectrum {1,4,5}" % len(reunions),
          ok, len(reunions))
    ok = 0
    for ua, ub, uc, q0 in reunions:
        L, G, (q1, q2, B, D, E) = body_matrices(ua, ub, uc, q0)
        nb = (inner(B, ub), inner(D, ub), inner(E, ub))
        ok += (nb[0] == Fr(-1, 2) and abs(nb[1]) == Fr(1, 2) and nb[2] == Fr(-1, 2) and nb[2] ** 2 / Fr(3, 4) == Fr(1, 3))
    check("book: in the frame (B, D, E) the axis Im u_b has coordinates (-1/2, +-1/2, -1/2), squared product with E equal to 1/3 (%d)" % len(reunions),
          ok, len(reunions))


def main():
    gen = Generator(20261224)
    part_a(gen)
    part_b(gen)
    samples = constructed_samples(gen, 100)
    part_c(gen, samples)
    part_d(gen, samples)
    part_e(gen)
    part_f(gen)
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
