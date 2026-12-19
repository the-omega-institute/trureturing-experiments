#!/usr/bin/env python3
"""Replay of the finite exact computations in section 38.36 (rank collapse at 4096).

Checks, with exact rational / Gaussian-rational / GF(2) arithmetic: the
Cayley-Dickson octonion and sedenion multiplication facts, the 22 + 42 rank
split of the cross-shell pairs e_i +- e_{8+j}, the 84 singular pairs and 336
ordered zero-product pairs with rank(L_a L_b) = 8, the witness kernels and
tensor-cube ranks, the relative field-trace ranks [12, 6, 3], the 64 x 64
Liouville / Choi ranks of the listed channels, and the jet-shift ranks.

Run: python3 experiments/quantum-geometry/ch38-s33-s41-ledgers/s36.py
"""
import itertools
import random
import sys
from fractions import Fraction as Fr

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


# ---------------------------------------------------------------------------
# Exact linear algebra
# ---------------------------------------------------------------------------

def rank(rows):
    """Rank of a dense matrix (list of rows) over the field of its entries.
    Entries must support +, -, *, / and comparison with 0 (Fraction, QI)."""
    m = [list(r) for r in rows]
    if not m:
        return 0
    r = 0
    ncols = len(m[0])
    for c in range(ncols):
        piv = None
        for i in range(r, len(m)):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        pv = m[r][c]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c] / pv
                m[i] = [x - f * y for x, y in zip(m[i], m[r])]
        r += 1
    return r


def sparse_rank(rows):
    """Rank over Q of a matrix given as a list of dicts {column: Fraction}."""
    pivots = {}  # pivot column -> reduced row with that leading column
    r = 0
    for row in rows:
        row = {c: v for c, v in row.items() if v != 0}
        while row:
            c = min(row)
            if c not in pivots:
                pivots[c] = row
                r += 1
                break
            prow = pivots[c]
            f = row[c] / prow[c]
            for cc, vv in prow.items():
                nv = row.get(cc, 0) - f * vv
                if nv == 0:
                    row.pop(cc, None)
                else:
                    row[cc] = nv
    return r


def matmul(a, b):
    n, m, p = len(a), len(b), len(b[0])
    return [[sum(a[i][k] * b[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def apply(mat, v):
    return [sum(mat[r][c] * v[c] for c in range(len(v))) for r in range(len(mat))]


def kron(a, b):
    rb, cb = len(b), len(b[0])
    return [[a[i // rb][j // cb] * b[i % rb][j % cb]
             for j in range(len(a[0]) * cb)] for i in range(len(a) * rb)]


def identity(n):
    return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]


def cube_sparse_rows(mat):
    """Rows of mat (x) mat (x) mat as sparse dicts, without forming the dense matrix."""
    n = len(mat)
    sp = [{c: mat[r][c] for c in range(n) if mat[r][c] != 0} for r in range(n)]
    rows = []
    for r1, r2, r3 in itertools.product(range(n), repeat=3):
        row = {}
        for c1, v1 in sp[r1].items():
            for c2, v2 in sp[r2].items():
                for c3, v3 in sp[r3].items():
                    row[(c1 * n + c2) * n + c3] = v1 * v2 * v3
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Cayley-Dickson algebras. An element of dimension 2^m is a list of Fractions;
# the first half is the "a" component and the second half the "b" component
# of the pair (a, b). Conjugation: conj(a, b) = (conj a, -b).
#
# Convention "std" (the one fixed in the section):
#     (a, b)(c, d) = (a c - conj(d) b,  d a + b conj(c))
# Convention "alt":
#     (a, b)(c, d) = (a c - d conj(b),  conj(a) d + c b)
# ---------------------------------------------------------------------------

def conj(x):
    if len(x) == 1:
        return list(x)
    h = len(x) // 2
    return conj(x[:h]) + [-t for t in x[h:]]


def vadd(x, y):
    return [p + q for p, q in zip(x, y)]


def vsub(x, y):
    return [p - q for p, q in zip(x, y)]


def vscale(s, x):
    return [s * t for t in x]


def mul(x, y, conv):
    if len(x) == 1:
        return [x[0] * y[0]]
    h = len(x) // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    if conv == "std":
        return (vsub(mul(a, c, conv), mul(conj(d), b, conv))
                + vadd(mul(d, a, conv), mul(b, conj(c), conv)))
    if conv == "alt":
        return (vsub(mul(a, c, conv), mul(d, conj(b), conv))
                + vadd(mul(conj(a), d, conv), mul(c, b, conv)))
    raise ValueError(conv)


CONVS = ("std", "alt")

_TABLES = {}


def product_table(n, conv):
    """Structure constants: table[p][q] = (coefficient, index) with
    e_p e_q = coefficient * e_index, computed from the recursive definition."""
    key = (n, conv)
    if key not in _TABLES:
        table = []
        for p in range(n):
            row = []
            for q in range(n):
                ep = [Fr(int(t == p)) for t in range(n)]
                eq = [Fr(int(t == q)) for t in range(n)]
                prod = mul(ep, eq, conv)
                support = [t for t in range(n) if prod[t] != 0]
                if len(support) != 1:
                    raise ValueError("basis product is not a signed basis element")
                row.append((prod[support[0]], support[0]))
            table.append(row)
        _TABLES[key] = table
    return _TABLES[key]


def fmul(x, y, conv):
    """Bilinear product through the structure constants (same result as mul)."""
    n = len(x)
    table = product_table(n, conv)
    out = [Fr(0)] * n
    for p in range(n):
        if x[p] == 0:
            continue
        for q in range(n):
            if y[q] == 0:
                continue
            c, k = table[p][q]
            out[k] += c * x[p] * y[q]
    return out


def basis(i, n=16):
    v = [Fr(0)] * n
    v[i] = Fr(1)
    return v


def elem(terms, n=16):
    """elem([(coef, index), ...])"""
    v = [Fr(0)] * n
    for c, i in terms:
        v[i] += Fr(c)
    return v


def is_zero(v):
    return all(t == 0 for t in v)


def norm2(v):
    return sum(t * t for t in v)


def left_matrix(a, conv):
    """Matrix M with M[row][col] = coefficient of e_row in a * e_col."""
    n = len(a)
    cols = [fmul(a, basis(p, n), conv) for p in range(n)]
    return [[cols[p][r] for p in range(n)] for r in range(n)]


def eps(p, q, conv, n=16):
    """Sign with e_p e_q = eps * e_{p xor q} (checked separately)."""
    return mul(basis(p, n), basis(q, n), conv)[p ^ q]


def cross_pairs():
    """D_sigma = {e_i + sigma e_{8+j} : 0 <= i, j <= 7}, keyed (sigma, i, j)."""
    d = {}
    for s in (1, -1):
        for i in range(8):
            for j in range(8):
                d[(s, i, j)] = vadd(basis(i), vscale(Fr(s), basis(8 + j)))
    return d


def associator(x, y, z, conv):
    return vsub(mul(mul(x, y, conv), z, conv), mul(x, mul(y, z, conv), conv))


def check_octonions(conv):
    tag = "[%s]" % conv
    n = 8
    # basis products are signed basis elements with xor index (dimension 16)
    xor_ok = True
    for p in range(16):
        for q in range(16):
            prod = mul(basis(p), basis(q), conv)
            support = [k for k in range(16) if prod[k] != 0]
            if support != [p ^ q] or prod[p ^ q] not in (1, -1):
                xor_ok = False
    check("§38.36 %s e_p e_q = +-e_(p xor q) for all p, q < 16" % tag, xor_ok, True)

    # alternativity of O8, exhaustive via polarization on basis triples:
    # [x, x, z] = 0 for all x iff [e_p, e_p, z] = 0 and [e_p, e_q, z] + [e_q, e_p, z] = 0
    left_alt = True
    right_alt = True
    for p in range(n):
        for q in range(n):
            for r in range(n):
                ep, eq, er = basis(p, n), basis(q, n), basis(r, n)
                if not is_zero(vadd(associator(ep, eq, er, conv), associator(eq, ep, er, conv))):
                    left_alt = False
                if not is_zero(vadd(associator(er, ep, eq, conv), associator(er, eq, ep, conv))):
                    right_alt = False
    check("§38.36 %s O8 is left alternative (all basis triples)" % tag, left_alt, True)
    check("§38.36 %s O8 is right alternative (all basis triples)" % tag, right_alt, True)
    nonassoc = any(not is_zero(associator(basis(p, n), basis(q, n), basis(r, n), conv))
                   for p in range(n) for q in range(n) for r in range(n))
    check("§38.36 %s O8 is not associative" % tag, nonassoc, True)

    # norm multiplicativity in O8: fixed-seed sample (a sample, not a proof)
    rng = random.Random(3608)
    norm_ok = True
    for _ in range(200):
        x = [Fr(rng.randint(-5, 5)) for _ in range(n)]
        y = [Fr(rng.randint(-5, 5)) for _ in range(n)]
        if norm2(mul(x, y, conv)) != norm2(x) * norm2(y):
            norm_ok = False
    check("§38.36 %s O8 |xy|^2 = |x|^2 |y|^2 on 200 sampled pairs" % tag, norm_ok, True)

    # all 16 cross-shell octonion pairs e_i + e_{4+j} have left rank 8
    ranks = sorted(rank(left_matrix(vadd(basis(i, n), basis(4 + j, n)), conv))
                   for i in range(4) for j in range(4))
    check("§38.36 %s O8 cross-shell pairs e_i + e_(4+j): 16 of 16 have rank 8" % tag,
          ranks, [8] * 16)


def check_sedenion_census(conv):
    """Census of D_+ and D_- under one convention. Returns the zero-product pairs."""
    tag = "[%s]" % conv
    rng = random.Random(3607)
    same = True
    for _ in range(30):
        x = [Fr(rng.randint(-3, 3)) for _ in range(16)]
        y = [Fr(rng.randint(-3, 3)) for _ in range(16)]
        if fmul(x, y, conv) != mul(x, y, conv):
            same = False
    check("§38.36 %s table product agrees with recursive product (30 sampled pairs)" % tag,
          same, True)
    d = cross_pairs()
    rank_of = {key: rank(left_matrix(v, conv)) for key, v in d.items()}
    for s in (1, -1):
        full = sum(1 for (ss, i, j), r in rank_of.items() if ss == s and r == 16)
        sing = sum(1 for (ss, i, j), r in rank_of.items() if ss == s and r == 12)
        check("§38.36 %s sigma=%+d: number of pairs of rank 16" % (tag, s), full, 22)
        check("§38.36 %s sigma=%+d: number of pairs of rank 12" % (tag, s), sing, 42)
        other = sum(1 for (ss, i, j), r in rank_of.items() if ss == s and r not in (12, 16))
        check("§38.36 %s sigma=%+d: no pair has a rank other than 12 or 16" % (tag, s), other, 0)
        brk = (sum(1 for (ss, i, j), r in rank_of.items() if ss == s and r == 16 and i == 0),
               sum(1 for (ss, i, j), r in rank_of.items() if ss == s and r == 16 and j == 0 and i > 0),
               sum(1 for (ss, i, j), r in rank_of.items() if ss == s and r == 16 and i == j > 0))
        check("§38.36 %s sigma=%+d: full-rank pairs split i=0 / j=0,i>0 / i=j>0 as 8+7+7"
              % (tag, s), brk, (8, 7, 7))
    singular = sorted(k for k, r in rank_of.items() if r == 12)
    expected_singular = sorted((s, i, j) for s in (1, -1) for i in range(1, 8)
                               for j in range(1, 8) if i != j)
    check("§38.36 %s singular pairs are exactly 1 <= i != j <= 7 (both signs)" % tag,
          singular, expected_singular)
    check("§38.36 %s number of singular signed pairs in D+ u D-" % tag, len(singular), 84)

    # zero-product pairs (a, b) in (D+ u D-)^2
    pairs = []
    kernel_counts = []
    for ka in singular:
        mem = [kb for kb, vb in d.items() if is_zero(fmul(d[ka], vb, conv))]
        kernel_counts.append(len(mem))
        pairs.extend((ka, kb) for kb in mem)
    check("§38.36 %s each singular a has exactly 4 signed pairs b with ab = 0" % tag,
          sorted(set(kernel_counts)), [4])
    full_keys = [k for k, r in rank_of.items() if r == 16]
    full_zero = sum(1 for ka in full_keys for vb in d.values() if is_zero(fmul(d[ka], vb, conv)))
    check("§38.36 %s full-rank pairs have no zero product inside D+ u D-" % tag, full_zero, 0)
    check("§38.36 %s ordered zero-product pairs in (D+ u D-)^2" % tag, len(pairs), 336)
    plus_plus = sum(1 for ka, kb in pairs if ka[0] == 1 and kb[0] == 1)
    check("§38.36 %s ordered zero-product pairs inside D+^2" % tag, plus_plus, 84)

    comp_ranks = set()
    nonzero_comp = True
    for ka, kb in pairs:
        prod = matmul(left_matrix(d[ka], conv), left_matrix(d[kb], conv))
        if all(t == 0 for row in prod for t in row):
            nonzero_comp = False
        comp_ranks.add(rank(prod))
    check("§38.36 %s L_a L_b is not the zero matrix for all 336 pairs" % tag, nonzero_comp, True)
    check("§38.36 %s rank(L_a L_b) over all 336 zero-product pairs" % tag, comp_ranks, {8})
    return pairs


def check_block_structure():
    """2x2 block decomposition of L_a for the std convention, as written in the section."""
    d = cross_pairs()
    conv = "std"
    formula_ok = True
    dets = set()
    det_sigma_free = True
    block_profile = {}
    mats_by_key = {key: left_matrix(v, conv) for key, v in d.items()}
    for (s, i, j), v in d.items():
        mat = mats_by_key[(s, i, j)]
        k = i ^ (8 + j)
        reps = sorted({min(p, p ^ k) for p in range(16)})
        n_rank2 = 0
        for p in reps:
            q = p ^ k
            blk = [[eps(i, p, conv), s * eps(8 + j, q, conv)],
                   [s * eps(8 + j, p, conv), eps(i, q, conv)]]
            actual = [[mat[i ^ p][p], mat[i ^ p][q]], [mat[i ^ q][p], mat[i ^ q][q]]]
            if actual != blk:
                formula_ok = False
            det = blk[0][0] * blk[1][1] - blk[0][1] * blk[1][0]
            # same block read from the actual matrix of the opposite sign
            other = mats_by_key[(-s, i, j)]
            det_other_sign = (other[i ^ p][p] * other[i ^ q][q]
                              - other[i ^ p][q] * other[i ^ q][p])
            if det != det_other_sign:
                det_sigma_free = False
            dets.add(det)
            if det != 0:
                n_rank2 += 1
        rk = rank(mat)
        block_profile.setdefault(rk, set()).add(n_rank2)
    check("§38.36 [std] block B_p formula equals the entries of L_a for all 128 pairs",
          formula_ok, True)
    check("§38.36 [std] det B_p takes values in {0, +-2}", dets, {Fr(-2), Fr(0), Fr(2)})
    check("§38.36 [std] det B_p is the same for sigma = +1 and sigma = -1", det_sigma_free, True)
    check("§38.36 [std] rank-16 pairs have 8 nonsingular blocks", block_profile.get(16), {8})
    check("§38.36 [std] rank-12 pairs have exactly 4 nonsingular blocks", block_profile.get(12), {4})

    # doubling equation a(c, d) = (e_i c - sigma conj(d) e_j, d e_i + sigma e_j conj(c))
    rng = random.Random(3609)
    eq_ok = True
    for _ in range(40):
        s = rng.choice((1, -1))
        i, j = rng.randrange(8), rng.randrange(8)
        c = [Fr(rng.randint(-3, 3)) for _ in range(8)]
        dd = [Fr(rng.randint(-3, 3)) for _ in range(8)]
        lhs = mul(d[(s, i, j)], c + dd, conv)
        ei, ej = basis(i, 8), basis(j, 8)
        rhs = (vsub(mul(ei, c, conv), vscale(Fr(s), mul(conj(dd), ej, conv)))
               + vadd(mul(dd, ei, conv), vscale(Fr(s), mul(ej, conj(c), conv))))
        if lhs != rhs:
            eq_ok = False
    check("§38.36 [std] doubling equation for a = e_i + sigma e_(8+j) (40 sampled inputs)",
          eq_ok, True)


def check_witness():
    conv = "std"
    # Fano triples fixed by the std convention
    triples = [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]
    got = [mul(basis(p, 8), basis(q, 8), conv) == basis(r, 8) for p, q, r in triples]
    check("§38.36 [std] Fano triples e_p e_q = +e_r for the seven listed triples", got, [True] * 7)

    signs = [eps(1, 4, conv), eps(1, 15, conv), eps(10, 4, conv), eps(10, 15, conv)]
    check("§38.36 [std] signs eps(1,4), eps(1,15), eps(10,4), eps(10,15)", signs, [1, -1, -1, 1])
    terms = [mul(basis(1), basis(4), conv), mul(basis(1), vscale(Fr(-1), basis(15)), conv),
             mul(basis(10), basis(4), conv), mul(basis(10), vscale(Fr(-1), basis(15)), conv)]
    check("§38.36 [std] e1 e4 = +e5", terms[0], elem([(1, 5)]))
    check("§38.36 [std] e1 (-e15) = +e14", terms[1], elem([(1, 14)]))
    check("§38.36 [std] e10 e4 = -e14", terms[2], elem([(-1, 14)]))
    check("§38.36 [std] e10 (-e15) = -e5", terms[3], elem([(-1, 5)]))

    a = elem([(1, 1), (1, 10)])
    b = elem([(1, 4), (-1, 15)])
    check("§38.36 |a|^2 for a = e1 + e10", norm2(a), 2)
    check("§38.36 |b|^2 for b = e4 - e15", norm2(b), 2)
    for c in CONVS:
        check("§38.36 [%s] (e1 + e10)(e4 - e15) = 0" % c, is_zero(mul(a, b, c)), True)
        # failure of alternativity and of norm multiplicativity in S16 at the witness
        lhs = mul(mul(a, a, c), b, c)
        rhs = mul(a, mul(a, b, c), c)
        check("§38.36 [%s] S16 not alternative: (aa)b != a(ab) at the witness" % c, lhs != rhs, True)
        check("§38.36 [%s] S16 norm not multiplicative: |ab|^2 vs |a|^2|b|^2" % c,
              (norm2(mul(a, b, c)), norm2(a) * norm2(b)), (0, 4))

    la = left_matrix(a, conv)
    lb = left_matrix(b, conv)
    check("§38.36 [std] rank L_a for a = e1 + e10", rank(la), 12)
    ker_basis = [elem([(1, 7), (1, 12)]), elem([(1, 6), (-1, 13)]),
                 elem([(1, 5), (1, 14)]), elem([(1, 4), (-1, 15)])]
    check("§38.36 [std] listed ker L_a vectors are annihilated",
          [is_zero(apply(la, v)) for v in ker_basis], [True] * 4)
    check("§38.36 [std] listed ker L_a vectors are independent", rank(ker_basis), 4)
    d = cross_pairs()
    members = sorted(tuple(v) for v in d.values() if is_zero(mul(a, v, conv)))
    check("§38.36 [std] ker L_a meets D+ u D- in exactly the four listed vectors",
          members, sorted(tuple(v) for v in ker_basis))

    # block determinants for k = 1 xor 10 = 11
    k = 1 ^ 10
    dets = []
    for p in range(8):
        q = p ^ k
        blk = [[la[1 ^ p][p], la[1 ^ p][q]], [la[1 ^ q][p], la[1 ^ q][q]]]
        dets.append(abs(blk[0][0] * blk[1][1] - blk[0][1] * blk[1][0]))
    check("§38.36 [std] |det| of witness blocks for column pairs {p, p xor 11}, p = 0..7",
          dets, [2, 2, 2, 2, 0, 0, 0, 0])
    check("§38.36 [std] output rows of block p are {1 xor p, 10 xor p}",
          all({1 ^ p, 1 ^ (p ^ k)} == {1 ^ p, 10 ^ p} for p in range(8)), True)

    lb_e3 = apply(lb, basis(3))
    check("§38.36 [std] L_b(e3) = -e7 + e12", lb_e3, elem([(-1, 7), (1, 12)]))
    check("§38.36 [std] L_a(L_b(e3)) = -2 e6 - 2 e13", apply(la, lb_e3), elem([(-2, 6), (-2, 13)]))
    lab = matmul(la, lb)
    ker_comp = [basis(0), basis(1), basis(2), basis(8), basis(9), basis(10),
                elem([(1, 6), (1, 13)]), elem([(-1, 5), (1, 14)])]
    check("§38.36 [std] listed ker(L_a L_b) vectors are annihilated",
          [is_zero(apply(lab, v)) for v in ker_comp], [True] * 8)
    check("§38.36 [std] listed ker(L_a L_b) vectors are independent", rank(ker_comp), 8)
    check("§38.36 [std] rank(L_a L_b) for the witness pair", rank(lab), 8)

    # tensor cubes, computed by exact sparse elimination on the 4096 x 4096 matrices
    r_la3 = sparse_rank(cube_sparse_rows(la))
    check("§38.36 [std] rank of L_a^(x3) for the witness a", r_la3, 1728)
    check("§38.36 [std] nullity of L_a^(x3) for the witness a", 4096 - r_la3, 2368)
    r_lab3 = sparse_rank(cube_sparse_rows(lab))
    check("§38.36 [std] rank of (L_a L_b)^(x3) for the witness pair", r_lab3, 512)
    check("§38.36 [std] nullity of (L_a L_b)^(x3) for the witness pair", 4096 - r_lab3, 3584)
    full = left_matrix(elem([(1, 0), (1, 8)]), conv)
    check("§38.36 [std] rank of L_a^(x3) for the full-rank pair a = e0 + e8",
          sparse_rank(cube_sparse_rows(full)), 4096)
    # L_a^(x3) kills (ker L_a)^(x3): image of each product kernel vector is zero
    kills = True
    la3 = cube_sparse_rows(la)
    for u, v, w in itertools.product(ker_basis, repeat=3):
        t = {}
        for x in range(16):
            for y in range(16):
                for z in range(16):
                    c = u[x] * v[y] * w[z]
                    if c != 0:
                        t[(x * 16 + y) * 16 + z] = c
        for row in la3:
            if sum(val * t.get(col, 0) for col, val in row.items()) != 0:
                kills = False
                break
        if not kills:
            break
    check("§38.36 [std] L_a^(x3) annihilates the 64 product vectors of (ker L_a)^(x3)", kills, True)
    return a, b, la, ker_basis


def check_stabilizer(a, b, la):
    """phi_r(h1, h2) = (h1, r h2) on O8 = H + H e4, lifted diagonally to S16."""
    conv = "std"

    def phi(h, r):
        return h[:4] + mul(r, h[4:], conv)

    def lift(x, r):
        return phi(x[:8], r) + phi(x[8:], r)

    units = {"e1": basis(1, 4), "e2": basis(2, 4), "e3": basis(3, 4),
             "(1+e1+e2+e3)/2": [Fr(1, 2)] * 4, "(3+4e2)/5": [Fr(3, 5), Fr(0), Fr(4, 5), Fr(0)]}
    expected_image = {"e1": elem([(1, 5), (1, 14)]), "e2": elem([(1, 6), (-1, 13)]),
                      "e3": elem([(1, 7), (1, 12)])}
    for name, r in units.items():
        aut_o = all(phi(mul(basis(p, 8), basis(q, 8), conv), r)
                    == mul(phi(basis(p, 8), r), phi(basis(q, 8), r), conv)
                    for p in range(8) for q in range(8))
        check("§38.36 [std] phi_r is an automorphism of O8, r = %s" % name, aut_o, True)
        aut_s = all(lift(mul(basis(p), basis(q), conv), r)
                    == mul(lift(basis(p), r), lift(basis(q), r), conv)
                    for p in range(16) for q in range(16))
        check("§38.36 [std] diagonal lift of phi_r is an automorphism of S16, r = %s" % name,
              aut_s, True)
        check("§38.36 [std] phi_r fixes e1 and e2, r = %s" % name,
              (phi(basis(1, 8), r), phi(basis(2, 8), r)), (basis(1, 8), basis(2, 8)))
        check("§38.36 [std] lifted phi_r fixes a = e1 + e10, r = %s" % name, lift(a, r), a)
        # b = ((0, 1), (0, -e3)) maps to ((0, r), (0, -r e3))
        target = [Fr(0)] * 4 + r + [Fr(0)] * 4 + vscale(Fr(-1), mul(r, basis(3, 4), conv))
        check("§38.36 [std] lifted phi_r maps b to ((0, r), (0, -r e3)), r = %s" % name,
              lift(b, r), target)
        check("§38.36 [std] image of b under phi_r lies in ker L_a, r = %s" % name,
              is_zero(apply(la, lift(b, r))), True)
        if name in expected_image:
            check("§38.36 [std] phi_r maps b to the listed kernel pair, r = %s" % name,
                  lift(b, r), expected_image[name])
    check("§38.36 [std] b = e4 - e15 has components ((0, 1), (0, -e3))",
          b, [Fr(0)] * 4 + basis(0, 4) + [Fr(0)] * 4 + vscale(Fr(-1), basis(3, 4)))
    images = [lift(b, r) for r in (basis(0, 4), basis(1, 4), basis(2, 4), basis(3, 4))]
    check("§38.36 [std] images of b for r = 1, e1, e2, e3 span the 4-dim ker L_a",
          rank(images), 4)


# ---------------------------------------------------------------------------
# GF(16) = GF(2)[z]/(z^4 + z + 1); elements are 4-bit ints, bit t = coefficient of z^t.
# Bases: (1, z, z^2, z^3) on each of the three axes, axis 0 in the low bits.
# GF(4) inside GF(16) is {0, 1, 6, 7}; coordinates on GF(4) use the basis (1, 6).
# ---------------------------------------------------------------------------

MODPOLY = 0b10011


def gmul(x, y):
    r = 0
    while y:
        if y & 1:
            r ^= x
        y >>= 1
        x <<= 1
        if x & 0b10000:
            x ^= MODPOLY
    return r


def gpow(x, n):
    r = 1
    for _ in range(n):
        r = gmul(r, x)
    return r


def tr_16_4(z):
    return z ^ gpow(z, 4)


def tr_16_2(z):
    return z ^ gpow(z, 2) ^ gpow(z, 4) ^ gpow(z, 8)


def tr_4_2(z):
    return z ^ gpow(z, 2)


def f4_coords(x):
    """Coordinates (c0, c1) with x = c0 * 1 + c1 * 6 for x in {0, 1, 6, 7}."""
    table = {0: (0, 0), 1: (1, 0), 6: (0, 1), 7: (1, 1)}
    return table[x]


def gf2_rank(rows):
    """Rank over GF(2) of a matrix whose rows are int bitmasks."""
    rows = list(rows)
    r = 0
    for bit in range(64):
        piv = None
        for i in range(r, len(rows)):
            if rows[i] >> bit & 1:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i] >> bit & 1:
                rows[i] ^= rows[r]
        r += 1
    return r


def gf2_matrix(images, out_bits):
    """Rows of the matrix whose column c is images[c] (an out_bits-bit int)."""
    rows = []
    for rbit in range(out_bits):
        mask = 0
        for c, img in enumerate(images):
            if img >> rbit & 1:
                mask |= 1 << c
        rows.append(mask)
    return rows


def check_traces():
    z = 2
    order = next(n for n in range(1, 16) if gpow(z, n) == 1)
    check("§38.36 z has multiplicative order 15 in GF(2)[z]/(z^4+z+1)", order, 15)
    no_zero_div = all(gmul(x, y) != 0 for x in range(1, 16) for y in range(1, 16))
    check("§38.36 GF(2)[z]/(z^4+z+1) has no zero divisors (is a field)", no_zero_div, True)

    check("§38.36 Tr_16/4 images of basis (1, z, z^2, z^3) as bitmasks",
          [tr_16_4(1 << t) for t in range(4)], [0, 1, 1, 0b0111])
    check("§38.36 Tr_16/2 images of basis (1, z, z^2, z^3)",
          [tr_16_2(1 << t) for t in range(4)], [0, 0, 0, 1])
    img4 = sorted({tr_16_4(x) for x in range(16)})
    check("§38.36 image of Tr_16/4 is {0, 1, 6, 7}", img4, [0, 1, 6, 7])
    check("§38.36 {0, 1, 6, 7} is closed under multiplication (the subfield GF(4))",
          all(gmul(x, y) in img4 for x in img4 for y in img4), True)
    check("§38.36 Tr_4/2 o Tr_16/4 = Tr_16/2 on GF(16)",
          all(tr_4_2(tr_16_4(x)) == tr_16_2(x) for x in range(16)), True)

    def axis_images(f, width, encode):
        cols = []
        for ax in range(3):
            for t in range(4):
                cols.append(encode(f(1 << t)) << (width * ax))
        return cols

    enc16 = lambda x: x
    enc4 = lambda x: f4_coords(x)[0] | (f4_coords(x)[1] << 1)
    enc2 = lambda x: x
    m_id = gf2_matrix(axis_images(lambda x: x, 4, enc16), 12)
    m_164 = gf2_matrix(axis_images(tr_16_4, 2, enc4), 6)
    m_162 = gf2_matrix(axis_images(tr_16_2, 1, enc2), 3)
    cols_42 = []
    for ax in range(3):
        for basis_el in (1, 6):
            cols_42.append(tr_4_2(basis_el) << ax)
    m_42 = gf2_matrix(cols_42, 3)
    check("§38.36 matrix shapes id, Tr_16/4^x3, Tr_16/2^x3, Tr_4/2^x3 (rows x cols)",
          [(len(m_id), 12), (len(m_164), 12), (len(m_162), 12), (len(m_42), 6)],
          [(12, 12), (6, 12), (3, 12), (3, 6)])
    ranks = [gf2_rank(m_id), gf2_rank(m_164), gf2_rank(m_162)]
    check("§38.36 GF(2) ranks of id, Tr_16/4^x3, Tr_16/2^x3", ranks, [12, 6, 3])
    check("§38.36 GF(2) nullities of id, Tr_16/4^x3, Tr_16/2^x3",
          [12 - r for r in ranks], [0, 6, 9])
    check("§38.36 GF(2) rank of the 3 x 6 matrix Tr_4/2^x3", gf2_rank(m_42), 3)

    # image sizes and fibres by enumeration of all 4096 states
    def image_and_fibres(f, domain):
        counts = {}
        for t in itertools.product(domain, repeat=3):
            key = tuple(f(x) for x in t)
            counts[key] = counts.get(key, 0) + 1
        return len(counts), sorted(set(counts.values()))

    sizes = []
    fibres = []
    for f in (lambda x: x, tr_16_4, tr_16_2):
        size, fib = image_and_fibres(f, range(16))
        sizes.append(size)
        fibres.append(fib)
    check("§38.36 image sizes of id, Tr_16/4^x3, Tr_16/2^x3", sizes, [4096, 64, 8])
    check("§38.36 cumulative fibre sizes (all fibres equal)", fibres, [[1], [64], [512]])
    step2 = image_and_fibres(tr_4_2, [0, 1, 6, 7])
    check("§38.36 step Tr_4/2^x3 on GF(4)^3: image size and fibre", step2, (8, [8]))
    check("§38.36 2^rank * 2^nullity for Tr_16/2^x3",
          (2 ** ranks[2], 2 ** (12 - ranks[2]), 2 ** ranks[2] * 2 ** (12 - ranks[2])),
          (8, 512, 4096))
    check("§38.36 2^nullity(Tr_16/2^x3) = 169 + 343", 2 ** (12 - ranks[2]), 169 + 343)


# ---------------------------------------------------------------------------
# Gaussian rationals for the Liouville / Choi matrices
# ---------------------------------------------------------------------------

class QI:
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = Fr(re)
        self.im = Fr(im)

    def __add__(self, o):
        o = qi(o)
        return QI(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = qi(o)
        return QI(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return qi(o) - self

    def __neg__(self):
        return QI(-self.re, -self.im)

    def __mul__(self, o):
        o = qi(o)
        return QI(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = qi(o)
        n = o.re * o.re + o.im * o.im
        return QI((self.re * o.re + self.im * o.im) / n, (self.im * o.re - self.re * o.im) / n)

    def conj(self):
        return QI(self.re, -self.im)

    def __eq__(self, o):
        o = qi(o)
        return self.re == o.re and self.im == o.im

    def __ne__(self, o):
        return not self.__eq__(o)

    def __hash__(self):
        return hash((self.re, self.im))

    def __repr__(self):
        return "QI(%s, %s)" % (self.re, self.im)


def qi(x):
    return x if isinstance(x, QI) else QI(x)


N8 = 8


def qmat(rows):
    return [[qi(x) for x in r] for r in rows]


def qid(n):
    return [[QI(int(i == j)) for j in range(n)] for i in range(n)]


def qinv(a):
    n = len(a)
    m = [list(a[i]) + qid(n)[i] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        pv = m[c][c]
        m[c] = [x / pv for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [row[n:] for row in m]


def dagger(a):
    return [[a[j][i].conj() for j in range(len(a))] for i in range(len(a[0]))]


def unit_matrix(i, j):
    m = [[QI(0)] * N8 for _ in range(N8)]
    m[i][j] = QI(1)
    return m


def vec_rm(x):
    """Row-major vectorisation vec(|i><j|) = |i, j>, index 8 i + j."""
    return [x[i][j] for i in range(N8) for j in range(N8)]


def liouville(phi):
    cols = [vec_rm(phi(unit_matrix(i, j))) for i in range(N8) for j in range(N8)]
    return [[cols[c][r] for c in range(64)] for r in range(64)]


def choi(phi):
    """J = sum_{i,j} E_ij (x) Phi(E_ij)."""
    j_mat = [[QI(0)] * 64 for _ in range(64)]
    for i in range(N8):
        for j in range(N8):
            y = phi(unit_matrix(i, j))
            for k in range(N8):
                for l in range(N8):
                    if y[k][l] != 0:
                        j_mat[i * N8 + k][j * N8 + l] = j_mat[i * N8 + k][j * N8 + l] + y[k][l]
    return j_mat


def trace(x):
    s = QI(0)
    for i in range(len(x)):
        s = s + x[i][i]
    return s


def sample_unitary():
    """Cayley transform U = (I - S)(I + S)^(-1) of a skew-Hermitian S with
    Gaussian-rational entries (fixed seed). This is one sample unitary, not all U."""
    rng = random.Random(3610)
    s = [[QI(0)] * N8 for _ in range(N8)]
    for i in range(N8):
        s[i][i] = QI(0, Fr(rng.randint(-2, 2), rng.randint(1, 3)))
        for j in range(i + 1, N8):
            v = QI(Fr(rng.randint(-2, 2), rng.randint(1, 3)), Fr(rng.randint(-2, 2), rng.randint(1, 3)))
            s[i][j] = v
            s[j][i] = -v.conj()
    ident = qid(N8)
    minus = [[ident[i][j] - s[i][j] for j in range(N8)] for i in range(N8)]
    plus = [[ident[i][j] + s[i][j] for j in range(N8)] for i in range(N8)]
    return matmul(minus, qinv(plus))


def check_liouville_choi():
    u = sample_unitary()
    ud = dagger(u)
    check("§38.36 sample U is unitary (U U^dagger = I)", matmul(u, ud) == qid(N8), True)
    check("§38.36 sample U is not real (so U* != U is tested)",
          any(x.im != 0 for row in u for x in row), True)

    def ad_u(x):
        return matmul(matmul(u, x), ud)

    def pinch(x):
        return [[x[i][j] if i == j else QI(0) for j in range(N8)] for i in range(N8)]

    def walsh(x):
        t = trace(x) / 8
        return [[t if i == j else QI(0) for j in range(N8)] for i in range(N8)]

    g0 = 3  # any fixed reset target; the claims do not depend on it

    def reset(x):
        t = trace(x)
        return [[t if (i == g0 and j == g0) else QI(0) for j in range(N8)] for i in range(N8)]

    g = 7

    def luders(x):
        return [[x[i][j] if (i == g and j == g) else QI(0) for j in range(N8)] for i in range(N8)]

    def ident_ch(x):
        return x

    channels = [
        ("id_8", ident_ch, 64, 1),
        ("Ad_U", ad_u, 64, 1),
        ("P_GR", pinch, 8, 8),
        ("P_GR o Ad_U", lambda x: pinch(ad_u(x)), 8, 8),
        ("W_8", walsh, 1, 64),
        ("reset_g0", reset, 1, 8),
        ("Luders P_g", luders, 1, 1),
        ("W_8 o P_GR o Ad_U", lambda x: walsh(pinch(ad_u(x))), 1, 64),
        ("reset o P_GR o Ad_U", lambda x: reset(pinch(ad_u(x))), 1, 8),
        ("Luders o P_GR o Ad_U", lambda x: luders(pinch(ad_u(x))), 1, 1),
    ]
    mats = {}
    for name, phi, exp_t, exp_j in channels:
        t_mat = liouville(phi)
        j_mat = choi(phi)
        mats[name] = (t_mat, j_mat)
        rt = rank(t_mat)
        check("§38.36 rank T(%s)" % name, rt, exp_t)
        check("§38.36 nullity T(%s)" % name, 64 - rt, 64 - exp_t)
        check("§38.36 rank J(%s)" % name, rank(j_mat), exp_j)
    for name in ("id_8", "Ad_U", "P_GR", "W_8", "reset_g0"):
        check("§38.36 Tr J(%s) = 8 (trace preserving)" % name, trace(mats[name][1]), QI(8))

    omega = [QI(1) if r // 8 == r % 8 else QI(0) for r in range(64)]
    check("§38.36 <Omega_8|Omega_8> = 8", sum((x.conj() * x for x in omega), QI(0)), QI(8))
    check("§38.36 Omega_8 = vec(I_8)", omega, vec_rm(qid(N8)))
    proj_omega = [[omega[r] * omega[c] for c in range(64)] for r in range(64)]
    ident64 = qid(64)
    check("§38.36 T(id_8) = I_64", mats["id_8"][0], ident64)
    check("§38.36 J(id_8) = |Omega_8><Omega_8|", mats["id_8"][1], proj_omega)
    u_conj = [[x.conj() for x in row] for row in u]
    check("§38.36 T(Ad_U) = U (x) U* (row-major vec)", mats["Ad_U"][0], kron(u, u_conj))
    i8 = qid(N8)
    check("§38.36 J(Ad_U) = (I (x) U)|Omega><Omega|(I (x) U^dagger)",
          mats["Ad_U"][1], matmul(matmul(kron(i8, u), proj_omega), kron(i8, ud)))
    diag_proj = [[QI(1) if (r == c and r // 8 == r % 8) else QI(0) for c in range(64)]
                 for r in range(64)]
    check("§38.36 T(P_GR) = sum_i |i,i><i,i|", mats["P_GR"][0], diag_proj)
    check("§38.36 J(P_GR) = sum_i |i,i><i,i|", mats["P_GR"][1], diag_proj)
    kept = [r for r in range(64) if mats["P_GR"][0][r][r] != 0]
    check("§38.36 P_GR keeps row-major positions 9 i", kept, [9 * i for i in range(8)])
    check("§38.36 P_GR is idempotent: T(P_GR)^2 = T(P_GR)",
          matmul(mats["P_GR"][0], mats["P_GR"][0]), mats["P_GR"][0])
    check("§38.36 T(W_8) = |Omega_8><Omega_8| / 8", mats["W_8"][0],
          [[x / 8 for x in row] for row in proj_omega])
    check("§38.36 J(W_8) = I_64 / 8", mats["W_8"][1], [[x / 8 for x in row] for row in ident64])
    gg = 9 * g0
    check("§38.36 T(reset) = |g0,g0><Omega_8|", mats["reset_g0"][0],
          [[omega[c] if r == gg else QI(0) for c in range(64)] for r in range(64)])
    p_g0 = [[QI(int(i == j == g0)) for j in range(N8)] for i in range(N8)]
    check("§38.36 J(reset) = I_8 (x) P_g0", mats["reset_g0"][1], kron(i8, p_g0))
    single = [[QI(int(r == c == 9 * g)) for c in range(64)] for r in range(64)]
    check("§38.36 T(Luders P_g) = |g,g><g,g|", mats["Luders P_g"][0], single)
    check("§38.36 J(Luders P_g) = |g,g><g,g|", mats["Luders P_g"][1], single)
    t_p = mats["P_GR"][0]
    for name in ("W_8", "reset_g0", "Luders P_g"):
        check("§38.36 Phi_2 o P_GR = Phi_2 for Phi_2 = %s" % name,
              matmul(mats[name][0], t_p), mats[name][0])

    # Morton index W4(G, P) = sum_k (2 g_k + p_k) 4^k  (bit k of G and of P;
    # this is the convention of section 38.27)
    def w4(gv, pv):
        return sum((2 * ((gv >> k) & 1) + ((pv >> k) & 1)) * 4 ** k for k in range(3))

    check("§38.36 Morton diagonal slots W4(i, i)", [w4(i, i) for i in range(8)],
          [0, 3, 12, 15, 48, 51, 60, 63])
    check("§38.36 Now = W4(7, 0)", w4(7, 0), 42)


def check_jet():
    # basis (1, eta, eta^2); column c is the image of basis element c under J -> eta J
    n_eta = [[Fr(0)] * 3 for _ in range(3)]
    for c in range(3):
        if c + 1 < 3:
            n_eta[c + 1][c] = Fr(1)
    check("§38.36 N_eta matrix in basis (1, eta, eta^2)", n_eta,
          [[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    power = identity(3)
    ranks = []
    cube_ranks = []
    for _ in range(4):
        ranks.append(rank(power))
        cube_ranks.append(rank(kron(kron(power, power), power)))
        power = matmul(n_eta, power)
    check("§38.36 rank N_eta^k, k = 0..3", ranks, [3, 2, 1, 0])
    check("§38.36 nullity N_eta^k, k = 0..3", [3 - r for r in ranks], [0, 1, 2, 3])
    check("§38.36 rank (N_eta^k)^(x3), k = 0..3", cube_ranks, [27, 8, 1, 0])


def main():
    for conv in CONVS:
        check_octonions(conv)
    for conv in CONVS:
        check_sedenion_census(conv)
    check_block_structure()
    a, b, la, _ = check_witness()
    check_stabilizer(a, b, la)
    check_traces()
    check_liouville_choi()
    check_jet()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
