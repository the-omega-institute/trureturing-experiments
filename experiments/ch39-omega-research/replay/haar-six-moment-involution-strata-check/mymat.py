"""The matrix D(g, h) rebuilt from the moment conditions of the book, without harmonic polynomials.

Book (Appendix A of OMEGA unification): labels are the eight Hurwitz rays c = (1 +- i +- j +- k)/2 and the two new
labels g, h; a symmetric law p(x, y) = p(y, x) of total weight 1; the address (x, y) ends on the ray of x*conj(y).
"p realises the sixth moment" means  sum p(x,y) m(x ybar) = H_m  for the 84 monomials m of degree 6 (unit representatives).

A linear consequence of the 84 equations is a polynomial phi of degree 6 in the four coordinates:
      sum_{x,y} p(x,y) phi(x ybar)/|x ybar|^6 = Haar average of phi.
Unknowns: 55 numbers p(x,y) (x <= y).  The note keeps 13 combinations:
      Z_x = sum_c p(x,c) R_c^T   (x = g, h; zero diagonal, six numbers each)   and   p(g,h).
The remaining combinations are p(c,c'), p(g,g), p(h,h) and the sums of p(x,c) over the two cosets of the Klein group V.

PHI := all phi (coefficients not depending on g, h) whose equation contains only the 13 numbers.  That means
      phi(t) = 0 at the twelve rays t of T                                    (addresses c cbar', 1)
      sum over v in V of phi(x c v) = 0 for all x, c                          (coset sums of p(x,c); T normalises V)
      phi(qbar) = phi(q)                                                      (only the symmetric part matters)
This is an exact linear system on the 84 coefficients.  Its solution space is computed here, dimension 27 is a RESULT.

D_mine(g,h) has 27 rows (a basis of PHI) and 13 columns:
      column (x; p,l):  sum_c w_c [phi(x cbar) + phi(c xbar)]/|x cbar|^6   with sum_c w_c R_c^T = E_pl, coset sums zero
      last column:      [phi(g hbar) + phi(h gbar)]/|g hbar|^6 .
Nothing here is taken from the note or from its programs."""
from fractions import Fraction
from itertools import product

from flint import fmpq, fmpq_mat, fmpz, fmpz_mat

MONS = [(i, j, k, 6 - i - j - k) for i in range(7) for j in range(7 - i) for k in range(7 - i - j)]
assert len(MONS) == 84
INDEX = {m: n for n, m in enumerate(MONS)}
OFF = [(p, l) for p in range(3) for l in range(3) if p != l]


def qmul(p, r):
    a, b, c, d = p
    e, f, g, h = r
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def norm(p):
    return p[0]*p[0] + p[1]*p[1] + p[2]*p[2] + p[3]*p[3]


def rot(q):
    """|q|^2 R_q, columns q i qbar, q j qbar, q k qbar"""
    cols = [qmul(qmul(q, e), conj(q))[1:] for e in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
    return [[cols[p][i] for p in range(3)] for i in range(3)]


V = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
C = [(1, s1, s2, s3) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]      # twice the eight labels, norm 4
T = V + C
COSET = [[c for c in C if c[1]*c[2]*c[3] == s] for s in (1, -1)]                 # the two cosets of V in T \ V


def moments(q):
    """the 84 monomials of degree 6 at q"""
    pw = [[1]*7 for _ in range(4)]
    for i in range(4):
        for e in range(1, 7):
            pw[i][e] = pw[i][e - 1]*q[i]
    return [pw[0][a]*pw[1][b]*pw[2][c]*pw[3][d] for (a, b, c, d) in MONS]


def right_translation(v):
    """matrix A with moments(q v) = A moments(q), for v in V: q -> q v is a signed permutation of the coordinates"""
    img = []
    basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    cols = [qmul(e, v) for e in basis]                         # q v = sum q_i (e_i v)
    for k in range(4):                                         # coordinate k of q v = sum_i q_i cols[i][k]
        nz = [(i, cols[i][k]) for i in range(4) if cols[i][k]]
        assert len(nz) == 1
        img.append(nz[0])
    rows = []
    for m in MONS:
        e = [0]*4
        s = 1
        for k in range(4):
            i, sg = img[k]
            e[i] += m[k]
            if sg < 0 and m[k] % 2:
                s = -s
        rows.append((INDEX[tuple(e)], s))
    return rows


def build_phi():
    """basis (rows, integers) of the space PHI; also returns the dimensions met on the way"""
    eqs = []
    # coset sums: sum_v phi(q v) = 0 as a polynomial in q; phi = sum_m x_m m; sum_v m(q v) = sum_v sign * monomial
    acc = [[0]*84 for _ in range(84)]                          # acc[target monomial][m]
    for v in V:
        for m, (n, s) in enumerate(right_translation(v)):
            acc[n][m] += s
    eqs_right = [r for r in acc if any(r)]
    # symmetry under conjugation: phi(qbar) = phi(q): monomials with odd total degree in b, c, d must have coefficient 0
    eqs_sym = []
    for n, m in enumerate(MONS):
        if (m[1] + m[2] + m[3]) % 2:
            r = [0]*84
            r[n] = 1
            eqs_sym.append(r)
    eqs_T = [moments(t) for t in T]
    dims = {}
    for name, e in (('right', eqs_right), ('right+sym', eqs_right + eqs_sym), ('right+sym+T', eqs_right + eqs_sym + eqs_T)):
        M = fmpz_mat(e)
        dims[name] = 84 - M.rank()
    M = fmpz_mat(eqs_right + eqs_sym + eqs_T)
    X, nullity = M.nullspace()
    basis = []
    for j in range(nullity):
        col = [int(X[i, j]) for i in range(84)]
        g = 0
        from math import gcd
        for c in col:
            g = gcd(g, c)
        basis.append([c//g for c in col])
    return basis, dims


def weights():
    """w[(p,l)][c], rational: sum_c w_c R_c^T = E_pl and both coset sums zero (unique)"""
    rows = []
    for i in range(3):
        for j in range(3):
            rows.append([Fraction(rot(c)[j][i], 4) for c in C])           # (R_c^T)[i][j]
    for cos in COSET:
        rows.append([Fraction(1 if c in cos else 0) for c in C])
    A = fmpq_mat(11, 8, [fmpq(x.numerator, x.denominator) for r in rows for x in r])
    out = {}
    AtA = A.transpose()*A
    assert AtA.rank() == 8
    for (p, l) in OFF:
        b = fmpq_mat(11, 1, [fmpq(1 if n < 9 and divmod(n, 3) == (p, l) else 0) for n in range(11)])
        x = AtA.solve(A.transpose()*b)
        assert A*x == b
        out[(p, l)] = [Fraction(int(x[i, 0].p), int(x[i, 0].q)) for i in range(8)]
    return out


PHI, DIMS = build_phi()
W = weights()
WDEN = 1
for v in W.values():
    for x in v:
        WDEN = WDEN*x.denominator//__import__('math').gcd(WDEN, x.denominator)
WI = {z: [int(x*WDEN) for x in v] for z, v in W.items()}
PHIM = fmpz_mat(PHI)                                            # 27 x 84


def D_mine(g, h):
    """27 x 13 integer matrix; columns are scaled by positive constants (|x|^6 and |g|^6|h|^6 cleared)"""
    qs = [qmul(x, conj(c)) for x in (g, h) for c in C] + [qmul(g, conj(h))]
    mom = fmpz_mat([moments(q) for q in qs]).transpose()        # 84 x 17
    val = PHIM*mom                                              # 27 x 17 : phi(x cbar), phi(g hbar)
    comb = [[0]*13 for _ in range(17)]
    for n, z in enumerate(OFF):
        for m in range(8):
            comb[m][n] = WI[z][m]
            comb[8 + m][6 + n] = WI[z][m]
    comb[16][12] = 1
    return val*fmpz_mat(comb)                                   # phi(qbar) = phi(q), so the factor 2 is dropped


def sigma(kind, v, w, g):
    h = qmul(qmul(v, g), conj(v))
    return h if kind == 'I' else qmul(h, w)


E1 = {'i': (0, 1, 0, 0), 'j': (0, 0, 1, 0), 'k': (0, 0, 0, 1)}
MAPS = [('I', v, v) for v in 'ijk'] + [('II', v, w) for v in 'ijk' for w in 'ijk' if v != w]


def h_of(mp, g):
    kind, v, w = mp
    return sigma(kind, E1[v], E1[w], g)


def cond(g):
    """the three conditions of the theorem, for exact numbers"""
    a, b, c, d = g
    c1 = any(a + s1*b + s2*c + s3*d == 0 for s1, s2, s3 in product((1, -1), repeat=3))
    z = sum(1 for x in g if x == 0)
    c2 = z >= 2
    c3 = z == 1 and len({abs(x) for x in g if x != 0}) == 1
    return c1, c2, c3


if __name__ == '__main__':
    print('dimensions of the space of equations:', DIMS, ' -> rows', len(PHI))
    print('weights denominators', WDEN, 'weights', {z: [str(x) for x in v] for z, v in W.items()})
    # facts used in the definition
    for c in C:
        R = rot(c)
        assert all(R[i][i] == 0 for i in range(3))
        assert sorted(sum(abs(x) for x in r) for r in R) == [4, 4, 4]
    print('R_c: signed 3-cycles with zero diagonal, for all eight labels')
    import random
    rnd = random.Random(1)
    for _ in range(5):
        g = tuple(rnd.randint(-20, 20) for _ in range(4))
        h = tuple(rnd.randint(-20, 20) for _ in range(4))
        print(g, h, 'rank', D_mine(g, h).rank())
