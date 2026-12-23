"""Finite replay for rational-peter-weyl-three-sphere.md.

B = (a,b) is the quaternion algebra over Q with basis 1, i, j, k = ij, i^2 = a, j^2 = b, ji = -ij.
B^1 is its group of elements of reduced norm 1 and rho_n is the n-th symmetric power of the
two-dimensional representation of B, the representation of spin n/2.  chi_n is its character.
H = (-1,-1) is the algebra of Hamilton quaternions with rational coordinates, 2T the group of its
24 units with integral or half-integral coordinates, w a primitive cube root of 1.

The program tests each theorem of the note on finite instances.  The number at the start of a line
is the number of the theorem.

  1  the Goldman element, the symmetriser, spans of rho_n(B^1) for eight algebras, the trace form
  2  fields of realisation: explicit matrices over Q(sqrt(-d)), three-square sums
  3  polynomial functions on B^1 and forms harmonic for the reduced norm
  4  explicit isomorphisms for Q[Q_8] and Q[2T], and rho_n restricted to 2T
  5  finite and infinite subgroups, and how much of the block they span
  6  norm-one groups of the Hurwitz order over Z[1/p] and of an order over Z[sqrt 2]
  7  the rational models by harmonic forms and by quaternion-valued solutions of the Dirac equation

An element of B^1 is written as a multiple of an integral quaternion.  Rescaling multiplies the
matrix of rho_n by a number, so the span is unchanged.  Ranks are computed exactly, except in the
one line that says "modulo".  There the rank modulo a prime is a lower bound for the true rank.

Standard library only, no input, no random numbers.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/rational-peter-weyl-three-sphere.py
"""

import itertools
import sys
from fractions import Fraction
from math import comb, gcd, isqrt

FAILURES = 0
CHECKS = 0
PRIME = (1 << 61) - 1


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


def scrambled(items):
    """A fixed rearrangement of a list, so that samples are not all of one shape."""
    order = sorted(range(len(items)), key=lambda i: ((i + 1) * 2654435761 % 2**32, i))
    return [items[i] for i in order]


# ---------------------------------------------------------------------------
# Linear algebra
# ---------------------------------------------------------------------------

def integral(row):
    """A positive multiple of a rational row with integer entries."""
    scale = 1
    for x in row:
        q = x.denominator
        scale = scale * q // gcd(scale, q)
    return [int(x * scale) for x in row]


def rank(rows):
    """Exact rank of a matrix of integers or fractions, by fraction-free elimination."""
    rows = [integral(r) for r in rows]
    if not rows:
        return 0
    r, last = 0, 1
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        head = rows[r]
        lead = head[c]
        for i in range(r + 1, len(rows)):
            f = rows[i][c]
            rows[i] = [(lead * x - f * y) // last for x, y in zip(rows[i], head)]
        last = lead
        r += 1
        if r == len(rows):
            break
    return r


def rank_modulo(rows, p):
    """Rank over F_p of an integer matrix.  It never exceeds the rank in characteristic 0."""
    rows = [[x % p for x in r] for r in rows]
    r = 0
    for c in range(len(rows[0])):
        q = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if q is None:
            continue
        rows[r], rows[q] = rows[q], rows[r]
        inverse = pow(rows[r][c], -1, p)
        for i in range(r + 1, len(rows)):
            f = rows[i][c] * inverse % p
            if f:
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[r])]
        r += 1
        if r == len(rows):
            break
    return r


def kernel(rows, width):
    """Basis of {v : row . v = 0 for all rows} and the free columns.

    The basis vector number m has entry 1 in the m-th free column and 0 in the other free columns,
    so the coordinates of a vector of the kernel are its entries in the free columns.
    """
    rows = [[Fraction(x) for x in r] for r in rows]
    pivots, r = [], 0
    for c in range(width):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        lead = rows[r][c]
        rows[r] = [x / lead for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
        pivots.append(c)
        r += 1
    free = [c for c in range(width) if c not in pivots]
    basis = []
    for c in free:
        v = [Fraction(0)] * width
        v[c] = Fraction(1)
        for i, p in enumerate(pivots):
            v[p] = -rows[i][c]
        basis.append(v)
    return basis, free


def signature(matrix):
    """Numbers of positive and negative squares of a rational symmetric form."""
    m = [[Fraction(x) for x in r] for r in matrix]
    positive = negative = 0
    active = list(range(len(m)))
    while active:
        p = next((i for i in active if m[i][i]), None)
        if p is None:
            pair = next(((i, j) for i in active for j in active if m[i][j]), None)
            if pair is None:
                break
            p, j = pair
            for k in active:
                m[p][k] += m[j][k]
            for k in active:
                m[k][p] += m[k][j]
        d = m[p][p]
        positive, negative = positive + (d > 0), negative + (d < 0)
        active.remove(p)
        for i in active:
            f = m[i][p] / d
            if f:
                for k in active:
                    m[i][k] -= f * m[p][k]
    return positive, negative


# ---------------------------------------------------------------------------
# Quaternions.  An element is a tuple (x0,x1,x2,x3) = x0 + x1 i + x2 j + x3 k.
# Numbers of a quadratic field Q(sqrt d) are pairs (p,q) = p + q sqrt d.
# ---------------------------------------------------------------------------

ONE, I, J, K = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
UNITS = (ONE, I, J, K)
HAMILTON = (-1, -1)


def times(alg, x, y):
    a, b = alg
    return (x[0] * y[0] + a * x[1] * y[1] + b * x[2] * y[2] - a * b * x[3] * y[3],
            x[0] * y[1] + x[1] * y[0] - b * x[2] * y[3] + b * x[3] * y[2],
            x[0] * y[2] + x[2] * y[0] + a * x[1] * y[3] - a * x[3] * y[1],
            x[0] * y[3] + x[3] * y[0] + x[1] * y[2] - x[2] * y[1])


def conjugate(x):
    return (x[0], -x[1], -x[2], -x[3])


def norm(alg, x):
    a, b = alg
    return x[0] ** 2 - a * x[1] ** 2 - b * x[2] ** 2 + a * b * x[3] ** 2


def primitive(x):
    g = gcd(*x)
    return tuple(t // g for t in x)


def samples(alg, count):
    """Integral multiples q^2 of the norm-one elements q^2/nrd(q), pairwise not proportional."""
    out, radius = {}, 1
    while len(out) < 2 * count + 100:
        for q in itertools.product(range(-radius, radius + 1), repeat=4):
            if max(map(abs, q)) == radius and norm(alg, q):
                x = primitive(times(alg, q, q))
                if tuple(-t for t in x) not in out:
                    out[x] = None
        radius += 1
    return scrambled(list(out))[:count]


def chi(n, trace, nrd=1):
    """Trace of rho_n(x) for an element x of reduced trace `trace` and reduced norm `nrd`."""
    p, q = 0, 1
    for _ in range(n):
        p, q = q, trace * q - nrd * p
    return q


def pair_times(x, y, d):
    return (x[0] * y[0] + d * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def poly_times(f, g, d):
    out = [(0, 0)] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            z = pair_times(x, y, d)
            out[i + j] = (out[i + j][0] + z[0], out[i + j][1] + z[1])
    return out


def sym(matrix, n, d):
    """rho_n of a 2x2 matrix over Q(sqrt d), in the basis X^(n-k) Y^k, as a list of columns."""
    (p, q), (r, s) = matrix
    first, second = [[(1, 0)]], [[(1, 0)]]
    for _ in range(n):
        first.append(poly_times(first[-1], [p, r], d))
        second.append(poly_times(second[-1], [q, s], d))
    return [poly_times(first[n - l], second[l], d) for l in range(n + 1)]


def two_by_two(alg, x):
    """The matrix of x with i -> diag(s,-s), j -> [[0,b],[1,0]], s^2 = a, and the field used."""
    a, b = alg
    root = isqrt(a) if a > 0 else 0
    if root and root * root == a:
        d, s = 0, (root, 0)
    else:
        d, s = a, (0, 1)

    def num(u, v):
        return (u + v * s[0], v * s[1])
    return [[num(x[0], x[1]), num(b * x[2], b * x[3])], [num(x[2], -x[3]), num(x[0], -x[1])]], d


def rho(alg, x, n):
    """rho_n(x) as a list of 2(n+1)^2 rational coordinates."""
    matrix, d = two_by_two(alg, x)
    return [t for column in sym(matrix, n, d) for entry in column for t in entry]


def span(alg, elements, n):
    """dim_Q of the span of rho_n on a list of elements, exactly."""
    return rank([rho(alg, x, n) for x in elements])


def matrix_times(x, y, d):
    size = len(x)
    return [[tuple(sum(pair_times(x[r][t], y[t][s], d)[u] for t in range(size)) for u in (0, 1))
             for s in range(size)] for r in range(size)]


def is_representation(alg, model, d, top):
    """Do the symmetric powers n <= top of x -> model(x) multiply correctly, with trace chi_n?"""
    pool = samples(alg, 5)
    for n in range(top + 1):
        image = {}
        for x in pool + [times(alg, x, y) for x in pool for y in pool]:
            columns = sym(model(x), n, d)
            image[x] = [[columns[s][r] for s in range(n + 1)] for r in range(n + 1)]
            trace = tuple(sum(image[x][r][r][t] for r in range(n + 1)) for t in (0, 1))
            if trace != (chi(n, 2 * x[0], norm(alg, x)), 0):
                return False
        if any(matrix_times(image[x], image[y], d) != image[times(alg, x, y)] for x in pool for y in pool):
            return False
    return True


ALGEBRAS = [(-1, -1), (-1, -3), (2, 3), (1, 1), (1, -1), (-2, -5), (5, 7), (3, -1)]
squares = lambda top: [(n + 1) ** 2 for n in range(top + 1)]


# ---------------------------------------------------------------------------
# Theorem 1
# ---------------------------------------------------------------------------

def tensor_times(alg, x, y):
    """Product in B^(tensor n); an element is a dictionary from basis words to coefficients."""
    out = {}
    for v, c in x.items():
        for w, d in y.items():
            word, coefficient = [], c * d
            for p, q in zip(v, w):
                z = times(alg, UNITS[p], UNITS[q])
                m = next(t for t in range(4) if z[t])
                word.append(m)
                coefficient *= z[m]
            word = tuple(word)
            out[word] = out.get(word, 0) + coefficient
    return {w: c for w, c in out.items() if c}


for alg in ALGEBRAS[:4]:
    a, b = alg
    square = (1, a, b, -a * b)
    goldman = {(m, m): Fraction(1, 2 * square[m]) for m in range(4)}
    check("1: B = (%d,%d): the Goldman element g has g^2 = 1 and g(x*y) = (y*x)g on 16 basis pairs" % alg,
          (tensor_times(alg, goldman, goldman),
           all(tensor_times(alg, goldman, {(p, q): 1}) == tensor_times(alg, {(q, p): 1}, goldman)
               for p in range(4) for q in range(4))), ({(0, 0): 1}, True))
    top = 4 if alg == HAMILTON else 3
    idempotent, symmetric, traces, corners = [], [], [], []
    for n in range(1, top + 1):
        unit = {(0,) * n: Fraction(1)}
        swaps = [{(0,) * r + (m, m) + (0,) * (n - 2 - r): c for (m, _), c in goldman.items()}
                 for r in range(n - 1)]
        e = unit
        for r in range(1, n):
            partial, word = dict(unit), unit
            for t in range(r - 1, -1, -1):
                word = tensor_times(alg, word, swaps[t])
                for w, c in word.items():
                    partial[w] = partial.get(w, 0) + c
            e = tensor_times(alg, e, {w: c / (r + 1) for w, c in partial.items()})
        idempotent.append(tensor_times(alg, e, e) == e)
        symmetric.append(all(tensor_times(alg, s, e) == e == tensor_times(alg, e, s) for s in swaps))
        traces.append(e[(0,) * n] * 2 ** n)
        if n <= 3:
            words = list(itertools.product(range(4), repeat=n))
            corner = [tensor_times(alg, tensor_times(alg, e, {w: Fraction(1)}), e) for w in words]
            corners.append(rank([[x.get(w, Fraction(0)) for w in words] for x in corner]))
    check("1: B = (%d,%d): the symmetriser e has e^2 = e, se = e = es for the swaps, trace n+1, n <= %d" % (*alg, top),
          (all(idempotent), all(symmetric), traces), (True, True, list(range(2, top + 2))))
    check("1: B = (%d,%d): dim e B^(tensor n) e = (n+1)^2 for n = 1,2,3" % alg, corners, [4, 9, 16])

check("1: the matrices used below for rho_n, n <= 4, multiply correctly and have trace chi_n, eight algebras",
      [alg for alg in ALGEBRAS
       if is_representation(alg, lambda x: two_by_two(alg, x)[0], two_by_two(alg, ONE)[1], 4)], ALGEBRAS)
for alg in ALGEBRAS:
    pool = samples(alg, 42)
    check("1: B = (%d,%d): dim_Q span rho_n(B^1) = (n+1)^2 for n = 0..5" % alg,
          [span(alg, pool[:(n + 1) ** 2 + 6], n) for n in range(6)], squares(5))

for alg in ALGEBRAS:
    pool = samples(alg, 62)
    joint = []
    for top in range(5):
        rows = []
        for q in pool[:sum(squares(top)) + 7]:
            scale = isqrt(norm(alg, q))              # q = scale * u with u in B^1, up to sign
            assert scale * scale == norm(alg, q)
            rows.append([scale ** (top - n) * t for n in range(top + 1) for t in rho(alg, q, n)])
        joint.append(rank(rows))
    check("1: B = (%d,%d): the joint span over n <= N has dimension 1+4+...+(N+1)^2, N = 0..4" % alg,
          joint, [1, 5, 14, 30, 55])

for alg in ALGEBRAS[:4]:
    top = 5 if alg == HAMILTON else 4
    definite = alg[0] < 0 and alg[1] < 0
    got = []
    for n in range(top + 1):
        pool = samples(alg, (n + 1) ** 2 + 6)
        form = [[chi(n, 2 * z[0], norm(alg, z)) for z in (times(alg, x, y) for y in pool)] for x in pool]
        p, m = signature(form)
        got.append((p + m, p - m))
    check("1: B = (%d,%d): the form chi_n(xy) on the span has rank (n+1)^2 and signature %s, n <= %d"
          % (*alg, "(-1)^n (n+1)" if definite else "n+1", top),
          got, [((n + 1) ** 2, (-1) ** n * (n + 1) if definite else n + 1) for n in range(top + 1)])


# ---------------------------------------------------------------------------
# Theorem 2
# ---------------------------------------------------------------------------

def two_squares(d):
    """(alpha, beta) in Q(sqrt(-d)) with alpha^2 + beta^2 = -1, from d = x^2+y^2+z^2, or None."""
    r = isqrt(d)
    for x, y in itertools.product(range(r + 1), repeat=2):
        rest = d - x * x - y * y
        if rest > 0 and isqrt(rest) ** 2 == rest:
            z = isqrt(rest)
            n = y * y + z * z
            return (Fraction(x * z, n), Fraction(y, n)), (Fraction(-x * y, n), Fraction(z, n))
    return None


squarefree = [d for d in range(1, 400) if all(d % (q * q) for q in range(2, 20))]
found = {d: two_squares(d) for d in squarefree}
good = [d for d in squarefree if found[d]]
check("2: for %d squarefree d < 400 an explicit alpha^2 + beta^2 = -1 in Q(sqrt(-d)) is verified" % len(good),
      all(tuple(p + q for p, q in zip(pair_times(x, x, -d), pair_times(y, y, -d))) == (-1, 0)
          for d in good for x, y in [found[d]]), True)
check("2: the other squarefree d < 400 are not sums of three integer squares, and are those with d = 7 mod 8",
      [d for d in squarefree if not found[d]], [d for d in squarefree if d % 8 == 7])
check("2: number of squarefree d < 400 of each kind", (len(good), len(squarefree) - len(good)), (201, 42))


def over_field(x, d):
    """The 2x2 matrix over Q(sqrt(-d)) of x in H, from alpha^2 + beta^2 = -1."""
    alpha, beta = found[d]
    neg = lambda t: (-t[0], -t[1])
    mi = [[alpha, beta], [beta, neg(alpha)]]
    mj = [[(0, 0), (1, 0)], [(-1, 0), (0, 0)]]
    me = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
    mk = [[neg(beta), alpha], [alpha, beta]]                       # the product mi * mj
    return [[tuple(sum(c * m[r][s][t] for c, m in zip(x, (me, mi, mj, mk))) for t in (0, 1))
             for s in (0, 1)] for r in (0, 1)]


for d in (1, 2, 3, 5, 6, 11):
    check("2: over Q(sqrt(-%d)) the matrices of rho_n, n <= 5, multiply correctly and have trace chi_n" % d,
          is_representation(HAMILTON, lambda x: over_field(x, d), -d, 5), True)


# ---------------------------------------------------------------------------
# Polynomials in several variables: dictionaries from exponent tuples to coefficients
# ---------------------------------------------------------------------------

def monomials(degree, variables):
    if variables == 1:
        return [(degree,)]
    return [(k,) + m for k in range(degree, -1, -1) for m in monomials(degree - k, variables - 1)]


def form_times(f, g):
    out = {}
    for v, c in f.items():
        for w, d in g.items():
            u = tuple(map(sum, zip(v, w)))
            out[u] = out.get(u, 0) + c * d
    return out


def substitution(images, degree):
    """images[m] is the linear form put for x_m.  Returns the new forms of all monomials."""
    variables = len(images)
    exps = monomials(1, variables)
    linear = [{exps[t]: c for t, c in enumerate(f) if c} for f in images]
    powers = []
    for f in linear:
        row = [{(0,) * variables: 1}]
        for _ in range(degree):
            row.append(form_times(row[-1], f))
        powers.append(row)
    out = []
    for m in monomials(degree, variables):
        f = {(0,) * variables: 1}
        for t, e in enumerate(m):
            f = form_times(f, powers[t][e])
        out.append(f)
    return out


def second_order(weights, degree):
    """Matrix of sum_m weights[m] (d/dx_m)^2 on forms of the given degree."""
    variables = len(weights)
    source = monomials(degree, variables)
    if degree < 2:
        return []
    target = {m: r for r, m in enumerate(monomials(degree - 2, variables))}
    rows = [[0] * len(source) for _ in target]
    for c, m in enumerate(source):
        for t in range(variables):
            if m[t] >= 2:
                low = m[:t] + (m[t] - 2,) + m[t + 1:]
                rows[target[low]][c] += weights[t] * m[t] * (m[t] - 1)
    return rows


def applied(rows, v):
    return [sum(x * y for x, y in zip(r, v) if x and y) for r in rows]


# ---------------------------------------------------------------------------
# Theorem 3
# ---------------------------------------------------------------------------

check("3: (n+1)^2 + (n-1)^2 + (n-3)^2 + ... = C(n+3,3) for n < 200",
      all(sum((n + 1 - 2 * k) ** 2 for k in range(n // 2 + 1)) == comb(n + 3, 3) for n in range(200)), True)

pool = samples(HAMILTON, 70)
check("3: forms of degree n = 0..5 in four variables restrict injectively to the rational unit sphere",
      [rank([[x[0] ** m[0] * x[1] ** m[1] * x[2] ** m[2] * x[3] ** m[3] for m in monomials(n, 4)]
             for x in pool[:comb(n + 3, 3) + 8]]) for n in range(6)], [comb(n + 3, 3) for n in range(6)])

for alg in ALGEBRAS[:3] + [(-2, -5)]:
    a, b = alg
    dims, stable, characters = [], True, True
    pool = samples(alg, 4)
    for n in range(5):
        operator = second_order((a * b, -b, -a, 1), n)             # a b times the dual Laplacian
        index = {m: r for r, m in enumerate(monomials(n, 4))}
        basis, free = kernel(operator, len(index))
        dims.append(len(basis))
        for x, y in ((pool[0], pool[1]), (pool[2], pool[3]), (pool[1], pool[1])):
            columns = [times(alg, times(alg, conjugate(x), e), y) for e in UNITS]
            moved = substitution([[columns[s][r] for s in range(4)] for r in range(4)], n)
            trace = 0
            for v, position in zip(basis, free):
                image = [0] * len(index)
                for c, f in zip(v, moved):
                    if c:
                        for m, t in f.items():
                            image[index[m]] += c * t
                stable = stable and not any(applied(operator, image))
                trace += image[position]
            characters = characters and trace == (chi(n, 2 * x[0], norm(alg, x)) * chi(n, 2 * y[0], norm(alg, y)))
    check("3: B = (%d,%d): the harmonic forms of degree n <= 4 have dimension (n+1)^2" % alg, dims, squares(4))
    check("3: B = (%d,%d): f(x) -> f(u^-1 x v) preserves them, with trace chi_n(u) chi_n(v), 3 pairs" % alg,
          (stable, characters), (True, True))


# ---------------------------------------------------------------------------
# Theorem 4.  Elements of 2T are stored with doubled, integral coordinates.
# ---------------------------------------------------------------------------

Q8 = [tuple(2 * s * t for t in e) for e in UNITS for s in (1, -1)]
T24 = Q8 + list(itertools.product((1, -1), repeat=4))


def half_times(x, y):
    return tuple(t // 2 for t in times(HAMILTON, x, y))


C = (1, 1, 1, 1)                                                   # c = (1+i+j+k)/2
coset = {g: 0 for g in Q8}
for g in Q8:
    coset[half_times(C, g)] = 1
    coset[half_times(half_times(C, C), g)] = 2

W = [(1, 0), (0, 1), (-1, -1)]                                     # w^k as a pair p + q w


def w_times(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])


def w_matrix(x, y):
    return [[tuple(map(sum, zip(*(w_times(x[r][t], y[t][s]) for t in (0, 1))))) for s in (0, 1)] for r in (0, 1)]


neg = lambda t: (-t[0], -t[1])
SI = [[W[1], W[2]], [W[2], neg(W[1])]]
SJ = [[(0, 0), (1, 0)], [(-1, 0), (0, 0)]]
SE = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
SK = w_matrix(SI, SJ)
minus = [[(-1, 0), (0, 0)], [(0, 0), (-1, 0)]]
check("4: I = [[w,w^2],[w^2,-w]] and J = [[0,1],[-1,0]] satisfy I^2 = J^2 = -1 and IJ = -JI",
      (w_matrix(SI, SI), w_matrix(SJ, SJ), w_matrix(SJ, SI)),
      (minus, minus, [[neg(t) for t in r] for r in SK]))


def rotation(g):
    """The matrix of x -> g x g^-1 on pure quaternions."""
    columns = [times(HAMILTON, times(HAMILTON, g, e), conjugate(g)) for e in (I, J, K)]
    return tuple(tuple(columns[s][r] // 4 for s in range(3)) for r in (1, 2, 3))


def five_blocks(g):
    k = W[coset[g]]
    x = [Fraction(t, 2) for t in g]
    small = [[tuple(sum(c * m[r][s][t] for c, m in zip(x, (SE, SI, SJ, SK))) for t in (0, 1))
              for s in (0, 1)] for r in (0, 1)]
    return (1, k, rotation(g), tuple(x), [[w_times(k, t) for t in r] for r in small])


def five_times(x, y):
    turn = tuple(tuple(sum(x[2][r][t] * y[2][t][s] for t in range(3)) for s in range(3)) for r in range(3))
    return (1, w_times(x[1], y[1]), turn, times(HAMILTON, x[3], y[3]), w_matrix(x[4], y[4]))


def flat(x):
    return [x[0], *x[1], *(t for r in x[2] for t in r), *x[3], *(t for r in x[4] for s in r for t in s)]


check("4: 2T has 24 elements, is closed, and 2T -> 2T/Q_8 = Z/3 is a homomorphism (576 products)",
      (len(set(T24)), all(coset.get(half_times(x, y)) == (coset[x] + coset[y]) % 3 for x in T24 for y in T24)),
      (24, True))
image = {g: five_blocks(g) for g in T24}
check("4: g -> (1, w^p(g), R(g), g, w^p(g) s(g)) is multiplicative on 2T (576 products)",
      all(flat(five_times(image[x], image[y])) == flat(image[half_times(x, y)]) for x in T24 for y in T24), True)
check("4: it maps Q[2T] bijectively onto Q x Q(w) x M_3(Q) x H x M_2(Q(w)), of dimension 1+2+9+4+8",
      (len(flat(image[T24[0]])), rank([flat(image[g]) for g in T24])), (24, 24))


def eight(g):
    m = next(t for t in range(4) if g[t])
    return [1] + [1 if m in (0, t) else -1 for t in (1, 2, 3)] + [t // 2 for t in g]


check("4: Q[Q_8] -> Q^4 x H is multiplicative (64 products) and bijective",
      (all([p * q for p, q in zip(eight(x)[:4], eight(y)[:4])] + list(times(HAMILTON, eight(x)[4:], eight(y)[4:]))
           == eight(half_times(x, y)) for x in Q8 for y in Q8), rank([eight(g) for g in Q8])), (True, 8))


def class_counts(group):
    """Numbers of conjugacy classes and of classes of cyclic subgroups."""
    label, count = {}, 0
    for g in group:
        if g not in label:
            for h in group:
                label[half_times(half_times(h, g), conjugate(h))] = count
            count += 1
    rational = set()
    for g in group:
        powers = [g]
        while powers[-1] != (2, 0, 0, 0):
            powers.append(half_times(powers[-1], g))
        rational.add(frozenset(label[powers[k - 1]] for k in range(1, len(powers) + 1) if gcd(k, len(powers)) == 1))
    return count, len(rational)


check("4: conjugacy classes, and classes of cyclic subgroups: Q_8 has (5,5), 2T has (7,5)",
      (class_counts(Q8), class_counts(T24)), ((5, 5), (7, 5)))

NAMES = ("1", "w", "w'", "3", "2", "2w", "2w'")


def irreducible(name, g):
    """Value of an irreducible character of 2T, as a pair p + q w."""
    twist = W[0] if "w" not in name else (W[2 * coset[g] % 3] if "'" in name else W[coset[g]])
    size = {"1": 1, "3": g[0] ** 2 - 1, "2": g[0]}[name[0] if name[0] in "23" else "1"]
    return (size * twist[0], size * twist[1])


bar = lambda x: (x[0] - x[1], -x[1])                               # w -> w^2


def multiplicities(n):
    out = []
    for name in NAMES:
        total = [0, 0]
        for g in T24:
            z, c = bar(irreducible(name, g)), chi(n, g[0])
            total = [total[0] + c * z[0], total[1] + c * z[1]]
        assert total[1] == 0 and total[0] % 24 == 0
        out.append(total[0] // 24)
    return out


table = {n: multiplicities(n) for n in range(61)}
expected = {0: [1, 0, 0, 0, 0, 0, 0], 1: [0, 0, 0, 0, 1, 0, 0], 2: [0, 0, 0, 1, 0, 0, 0],
            3: [0, 0, 0, 0, 0, 1, 1], 4: [0, 1, 1, 1, 0, 0, 0], 5: [0, 0, 0, 0, 1, 1, 1],
            6: [1, 0, 0, 2, 0, 0, 0], 7: [0, 0, 0, 0, 2, 1, 1], 8: [1, 1, 1, 2, 0, 0, 0],
            9: [0, 0, 0, 0, 1, 2, 2], 10: [0, 1, 1, 3, 0, 0, 0], 11: [0, 0, 0, 0, 2, 2, 2]}
check("4: multiplicities of 1, w, w', 3, 2, 2w, 2w' in rho_n restricted to 2T, n = 0..11",
      {n: table[n] for n in range(12)}, expected)
period = ([1, 1, 1, 3, 0, 0, 0], [0, 0, 0, 0, 2, 2, 2])
check("4: rho_(n+12) = rho_n + the part of the regular representation of the same parity, n <= 48",
      all(table[n + 12] == [x + y for x, y in zip(table[n], period[n % 2])] for n in range(49)), True)


def predicted(n):
    """Dimension of the span of rho_n(2T) from the list in Theorem 4."""
    if n % 2:
        return {1: 4, 3: 8}.get(n, 12)
    return {0: 1, 2: 9, 4: 11, 6: 10, 10: 11}.get(n, 12)


got = [rank([[chi(n, half_times(x, y)[0]) for y in T24] for x in T24]) for n in range(25)]
check("4: dim_Q span rho_n(2T) for n = 0..24 agrees with the list of blocks", got, [predicted(n) for n in range(25)])
check("4: the first thirteen dimensions", got[:13], [1, 4, 9, 8, 11, 12, 10, 12, 12, 12, 11, 12, 12])


# ---------------------------------------------------------------------------
# Theorem 5
# ---------------------------------------------------------------------------

def binary_group(d, generators):
    """The group generated in H over Q(sqrt d); coordinates are pairs of fractions."""
    def product(x, y):
        table = [[pair_times(p, q, d) for q in y] for p in x]
        signs = (((0, 0, 1), (1, 1, -1), (2, 2, -1), (3, 3, -1)), ((0, 1, 1), (1, 0, 1), (2, 3, 1), (3, 2, -1)),
                 ((0, 2, 1), (2, 0, 1), (3, 1, 1), (1, 3, -1)), ((0, 3, 1), (3, 0, 1), (1, 2, 1), (2, 1, -1)))
        return tuple(tuple(sum(s * table[p][q][t] for p, q, s in row) for t in (0, 1)) for row in signs)
    zero = (Fraction(0), Fraction(0))
    unit = ((Fraction(1), Fraction(0)), zero, zero, zero)
    group, fresh = {unit}, [unit]
    while fresh:
        following = []
        for g in fresh:
            for h in generators:
                x = product(g, h)
                if x not in group:
                    group.add(x)
                    following.append(x)
        fresh = following
        assert len(group) <= 200
    return group


def character_means(group, d, top):
    """Means over the group of chi_n^2 for n <= top, and of chi_(2k) for k <= top."""
    square, plain = [(0, 0)] * (top + 1), [(0, 0)] * (2 * top + 1)
    for g in group:
        t = (2 * g[0][0], 2 * g[0][1])
        p, q = (0, 0), (1, 0)
        for n in range(2 * top + 1):
            plain[n] = (plain[n][0] + q[0], plain[n][1] + q[1])
            if n <= top:
                s = pair_times(q, q, d)
                square[n] = (square[n][0] + s[0], square[n][1] + s[1])
            z = pair_times(t, q, d)
            p, q = q, (z[0] - p[0], z[1] - p[1])
    size = len(group)
    assert all(x[1] == 0 for x in square + plain)
    return [Fraction(x[0], size) for x in square], [Fraction(x[0], size) for x in plain[::2]]


half, quarter, zero = Fraction(1, 2), Fraction(1, 4), (Fraction(0), Fraction(0))
c_unit = ((half, Fraction(0)),) * 4
i_unit = (zero, (Fraction(1), Fraction(0)), zero, zero)
eighth = ((Fraction(0), half), (Fraction(0), half), zero, zero)    # (1+i)/sqrt 2
fifth = ((quarter, quarter), (-quarter, quarter), (half, Fraction(0)), zero)
# fifth is (t + (t-1) i + j)/2 with t = (1 + sqrt 5)/2, an element of order 10.
for name, d, generators, order, last, invariants in (
        ("2T", 2, [c_unit, i_unit], 24, 2, [1, 0, 0, 1, 1, 0, 2]),
        ("2O", 2, [c_unit, i_unit, eighth], 48, 3, [1, 0, 0, 0, 1, 0, 1]),
        ("2I", 5, [c_unit, i_unit, fifth], 120, 5, [1, 0, 0, 0, 0, 0, 1])):
    group = binary_group(d, generators)
    means, invariant = character_means(group, d, 40)
    check("5: %s has %d elements" % (name, order), len(group), order)
    check("5: rho_n restricted to %s is irreducible for n <= %d and for no other n <= 40" % (name, last),
          [n for n in range(41) if means[n] == 1], list(range(last + 1)))
    check("5: harmonic forms of degree 0..6 in x_1, x_2, x_3 invariant under %s: dimensions" % name,
          invariant[:7], invariants)


def words(alg, generators, count):
    """Integral multiples of group elements, breadth first."""
    out, fresh = {ONE: None}, [ONE]
    while len(out) < count:
        following = []
        for g in fresh:
            for h in generators:
                x = primitive(times(alg, g, h))
                if x not in out:
                    out[x] = None
                    following.append(x)
        fresh = following
    return list(out)


SPLIT = (1, 1)                                                     # M_2(Q): i = diag(1,-1), j = [[0,1],[1,0]]


def as_quaternion(p, q, r, s):
    """The matrix [[p,q],[r,s]], doubled."""
    return primitive((p + s, p - s, q + r, q - r))


assert two_by_two(SPLIT, (1 + 7, 1 - 7, 3 + 5, 3 - 5))[0] == [[(2, 0), (6, 0)], [(10, 0), (14, 0)]]
A5, B5 = (3, 4, 0, 0), (3, 0, 4, 0)                                # five times (3+4i)/5 and (3+4j)/5
for label, alg, generators, top, want in (
        ("<i, j, (1+i+j+k)/2, (3+4i)/5>, dense", HAMILTON, [I, J, C, A5, conjugate(A5)], 6, squares(6)),
        ("<(3+4i)/5, (3+4j)/5>, dense", HAMILTON, [A5, B5, conjugate(A5), conjugate(B5)], 5, squares(5)),
        ("SL_2(Z), dense", SPLIT, [as_quaternion(1, 1, 0, 1), as_quaternion(0, 1, -1, 0)], 5, squares(5)),
        ("<[[1,5],[0,1]], [[1,0],[5,1]]>, dense", SPLIT,
         [as_quaternion(1, 5, 0, 1), as_quaternion(1, 0, 5, 1), as_quaternion(1, -5, 0, 1),
          as_quaternion(1, 0, -5, 1)], 5, squares(5)),
        ("<(3+4i)/5, j>, normaliser of a torus", HAMILTON, [A5, conjugate(A5), J], 6, [1, 4, 5, 8, 9, 12, 13]),
        ("<5+4j+2k, i+j+k> in (2,3), normaliser of a torus", (2, 3),
         [(5, 0, 4, 2), (5, 0, -4, -2), (0, 1, 1, 1)], 5, [1, 4, 5, 8, 9, 12]),
        ("<diag(2,1/2), [[1,1],[0,1]]>, upper triangular", SPLIT,
         [as_quaternion(4, 0, 0, 1), as_quaternion(1, 0, 0, 4), as_quaternion(1, 1, 0, 1)], 5,
         [(n + 1) * (n + 2) // 2 for n in range(6)])):
    pool = words(alg, generators, 260)
    pool = pool[:40] + scrambled(pool[40:])[:30]
    check("5: dimension of the span of rho_n, n = 0..%d, for %s" % (top, label),
          [span(alg, pool, n) for n in range(top + 1)], want)


# ---------------------------------------------------------------------------
# Theorem 6
# ---------------------------------------------------------------------------

def hurwitz(m):
    """All Hurwitz quaternions of reduced norm m, with doubled coordinates."""
    out = []
    bound = isqrt(4 * m)
    for parity in (0, 1):
        values = [t for t in range(-bound, bound + 1) if t % 2 == parity]
        for x, y, z in itertools.product(values, repeat=3):
            rest = 4 * m - x * x - y * y - z * z
            if rest >= 0 and isqrt(rest) ** 2 == rest and rest % 2 == parity:
                t = isqrt(rest)
                out += [(x, y, z, s) for s in {t, -t}]
    return out


for k in range(4):
    whole = {tuple(Fraction(t, 2 ** k) for t in q) for q in hurwitz(4 ** k)}
    check("6: the Hurwitz quaternions of norm 4^%d, divided by 2^%d, are the 24 elements of 2T" % (k, k),
          whole == set(T24), True)
for p in (3, 5, 7, 13):
    points = hurwitz(p)
    q = next(x for x in points if x[0] % 2 == 0 and x[0])
    u = times(HAMILTON, q, q)                                       # u/(4p) has norm 1 and trace 2 u0/(4p)
    pool = [times(HAMILTON, x, conjugate(y)) for x in points[:7] for y in points[-8:]]
    pool = list(dict.fromkeys(map(primitive, pool + [times(HAMILTON, u, g) for g in T24])))
    check("6: S = {%d}: 24(p+1) Hurwitz quaternions of norm p, and q^2/p has a trace outside Z" % p,
          (len(points), norm(HAMILTON, u) == 16 * p * p, Fraction(2 * u[0], 4 * p).denominator > 1),
          (24 * (p + 1), True, True))
    check("6: S = {%d}: the norm-one group of the Hurwitz order over Z[1/%d] spans (n+1)^2, n = 0..5" % (p, p),
          [span(HAMILTON, pool, n) for n in range(6)], squares(5))

# F = Q(sqrt 2), B = (-1, sqrt 2)_F, the order Z[sqrt 2]<1,i,j,k>.  B is split at the place
# sqrt 2 > 0 and definite at the other one.  Modulo 2^61 - 1 the number 2^31 is a square root of 2.
ring = list(itertools.product(range(-3, 4), repeat=2))
root = 2 ** 31
first = {}
for x, y in itertools.product(ring, repeat=2):                     # x^2 + y^2 = 1 + sqrt2 (z^2 + t^2)
    p, q = pair_times(x, x, 2), pair_times(y, y, 2)
    first.setdefault((p[0] + q[0], p[1] + q[1]), []).append((x, y))
unit_group = []
for z, t in itertools.product(ring, repeat=2):
    p, q = pair_times(z, z, 2), pair_times(t, t, 2)
    s = (p[0] + q[0], p[1] + q[1])
    unit_group += [(x, y, z, t) for x, y in first.get((1 + 2 * s[1], s[0]), [])]
pool = scrambled(unit_group)[:60]
got = []
for n in range(6):
    rows = []
    for g in pool:
        x = [(t[0] + t[1] * root) % PRIME for t in g]
        matrix = [[(x[0], x[1]), (root * x[2], root * x[3])], [(x[2], -x[3]), (x[0], -x[1])]]
        rows.append([t % PRIME for column in sym(matrix, n, -1) for entry in column for t in entry])
    got.append(rank_modulo(rows, PRIME))
check("6: F = Q(sqrt 2), B = (-1, sqrt 2): units of an order over Z[sqrt 2] reach rank (n+1)^2 modulo 2^61-1, n <= 5",
      (root * root % PRIME, got), (2, squares(5)))


# ---------------------------------------------------------------------------
# Theorem 7.  Operators are multiplied by a*b to stay integral.
# ---------------------------------------------------------------------------

def rotated(alg, x, degree):
    """Coefficient vectors of f(x^-1 X x) * nrd(x)^degree for all monomials f."""
    columns = [times(alg, times(alg, conjugate(x), e), x) for e in (I, J, K)]
    index = {m: r for r, m in enumerate(monomials(degree, 3))}
    out = []
    for f in substitution([[columns[s][r] for s in range(3)] for r in (1, 2, 3)], degree):
        v = [0] * len(index)
        for m, c in f.items():
            v[index[m]] += c
        out.append(v)
    return out


def dirac(alg, degree):
    """Matrix of a*b*D on B-valued forms; the coordinate 4*r + t is the unit t times monomial r."""
    a, b = alg
    source = monomials(degree, 3)
    if degree < 1:
        return []
    target = {m: r for r, m in enumerate(monomials(degree - 1, 3))}
    rows = [[0] * (4 * len(source)) for _ in range(4 * len(target))]
    for r, m in enumerate(source):
        for s, (weight, e) in enumerate(((b, I), (a, J), (-1, K))):
            if m[s]:
                low = target[m[:s] + (m[s] - 1,) + m[s + 1:]]
                for t in range(4):
                    for u, c in enumerate(times(alg, e, UNITS[t])):
                        rows[4 * low + u][4 * r + t] += weight * m[s] * c
    return rows


for alg in ALGEBRAS[:4]:
    a, b = alg
    dims, spans, good = [], [], True
    for l in range(4):
        operator = second_order((b, a, -1), l)
        size = comb(l + 2, 2)
        basis, free = kernel(operator, size)
        dims.append(len(basis))
        rows = []
        for x in samples(alg, (2 * l + 1) ** 2 + 6):
            moved = rotated(alg, x, l)
            matrix = []
            for v in basis:
                image = [sum(c * f[r] for c, f in zip(v, moved) if c) for r in range(size)]
                good = good and not any(applied(operator, image))
                matrix.append([image[r] for r in free])
            good = good and (sum(matrix[r][r] for r in range(len(basis))) == chi(2 * l, 2 * x[0], norm(alg, x)))
            rows.append([t for r in matrix for t in r])
        spans.append(rank(rows))
    check("7: B = (%d,%d): harmonic forms W_l, l <= 3: dimension 2l+1, stable, character chi_2l" % alg,
          (dims, good), ([1, 3, 5, 7], True))
    check("7: B = (%d,%d): B^1 spans End(W_l) = M_(2l+1)(Q), l = 0..3" % alg, spans, [1, 9, 25, 49])

    dims, spans, good, linear = [], [], True, True
    for l in range(3):
        operator = dirac(alg, l)
        size = comb(l + 2, 2)
        basis, free = kernel(operator, 4 * size)
        dims.append(len(basis))

        def act(x, v, moved):
            image = [0] * (4 * size)
            for r in range(size):
                if any(v[4 * r:4 * r + 4]):
                    q = times(alg, x, v[4 * r:4 * r + 4])
                    for s, c in enumerate(moved[r]):
                        if c:
                            for t in range(4):
                                image[4 * s + t] += c * q[t]
            return image

        def right(v, y):
            return [t for r in range(size) for t in times(alg, v[4 * r:4 * r + 4], y)]
        rows = []
        for number, x in enumerate(samples(alg, (2 * l + 2) ** 2 + 6)):
            moved = rotated(alg, x, l)
            matrix = []
            for v in basis:
                image = act(x, v, moved)
                good = good and not any(applied(operator, image))
                if number < 3:
                    for y in UNITS:
                        linear = linear and not any(applied(operator, right(v, y)))
                        linear = linear and act(x, right(v, y), moved) == right(image, y)
                matrix.append([image[r] for r in free])
            # With nrd(x) = s^2 both sides are s^(2l+1) times their value at the unit x/s.
            good = good and (sum(matrix[r][r] for r in range(len(basis)))
                             == 2 * chi(2 * l + 1, 2 * x[0], norm(alg, x)))
            rows.append([t for r in matrix for t in r])
        spans.append(rank(rows))
    check("7: B = (%d,%d): solutions M_l of Df = 0, l <= 2: dimension 4(l+1), stable, character 2 chi_(2l+1)" % alg,
          (dims, good), ([4, 8, 12], True))
    check("7: B = (%d,%d): M_l is stable under right multiplication by B, which commutes with B^1" % alg, linear, True)
    check("7: B = (%d,%d): B^1 spans End_B(M_l) = M_(l+1)(B), of dimension 4(l+1)^2, l = 0..2" % alg,
          spans, [4, 16, 36])

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
