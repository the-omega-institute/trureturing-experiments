"""look for a sparse global certificate in a basis adapted to the tetrahedral group.

Test functions in Q = R_q (all vanish on T and have Haar mean zero), before averaging over q -> conj(q), q -> i q conj(i):
  even:  P[r]  = Q[r'][r''] Q[r''][r']                    (r = 0,1,2)     "odd-position product"
         C[r]  = Q[r][r] - Q[r][r]^3
         H1[r] = Q[r][r] (Q[r'][r]^2 - Q[r''][r]^2)
         G[r]  = the fourth F-type function on the diagonal, see below
         O[k]  = sum_i Q[i][k-i]^2 - 1   (k = 0,1,2; their sum is zero)
  odd :  the same with position (1,2) / (2,1), W[p] = Q[1][p] Q[2][p], pi = Q00 Q01 Q02, al = the f-component
Multipliers: products of entries of R = R_g of degree <= 4 with the right behaviour under V x V.
usage: python3 sparse_search.py TYPE
"""
import random
import sys
from itertools import product
from flint import nmod_mat, fmpq, fmpq_mat
from cert_search import P, rot, points, eval_monos, exponents, independent
from book_defs import mul, conj, n2, OLD, QI
from reduced import partner


def tests(Q):
    """dict name -> value; Q is a 3 x 3 rotation (list of rows), entries in a ring"""
    s = [[x * x for x in r] for r in Q]
    f = {}
    for r in range(3):
        a, b = (r + 1) % 3, (r + 2) % 3
        f[f'P{r}{r}'] = Q[a][b] * Q[b][a]
        f[f'C{r}{r}'] = Q[r][r] - Q[r][r] * s[r][r]
        f[f'H{r}{r}'] = Q[r][r] * (s[a][r] - s[b][r])
        # invariant of degree three in the (f, f) block:  u (sum of signed squares) + 2 ... - 2u, as in Lambda_3
        i, p, i1, i2, p1, p2 = r, r, a, b, a, b
        f[f'L{r}{r}'] = (Q[i][p] * (s[i1][p1] - s[i2][p1] - s[i1][p2] + s[i2][p2])
                         + 2 * Q[i][p1] * (Q[i1][p] * Q[i1][p1] - Q[i2][p] * Q[i2][p1])
                         - 2 * Q[i][p2] * (Q[i1][p] * Q[i1][p2] - Q[i2][p] * Q[i2][p2]) - 2 * Q[i][p])
    for k in range(3):
        f[f'O{k}'] = s[0][k % 3] + s[1][(k - 1) % 3] + s[2][(k - 2) % 3] - 1
    for i, p in ((1, 2), (2, 1)):
        i1, i2, p1, p2 = (i + 1) % 3, (i + 2) % 3, (p + 1) % 3, (p + 2) % 3
        f[f'P{i}{p}'] = Q[i1][p2] * Q[i2][p1]
        f[f'C{i}{p}'] = Q[i][p] - Q[i][p] * s[i][p]
        f[f'H{i}{p}'] = Q[i][p] * (s[i1][p] - s[i2][p])
        f[f'L{i}{p}'] = (Q[i][p] * (s[i1][p1] - s[i2][p1] - s[i1][p2] + s[i2][p2])
                         + 2 * Q[i][p1] * (Q[i1][p] * Q[i1][p1] - Q[i2][p] * Q[i2][p1])
                         - 2 * Q[i][p2] * (Q[i1][p] * Q[i1][p2] - Q[i2][p] * Q[i2][p2]) - 2 * Q[i][p])
    for p in range(3):
        f[f'W{p}'] = Q[1][p] * Q[2][p]
    f['pi'] = Q[0][0] * Q[0][1] * Q[0][2]
    f['al'] = Q[0][0] * (Q[1][1] * Q[1][2] - Q[2][1] * Q[2][2]) + Q[0][1] * (Q[1][0] * Q[1][2] - Q[2][0] * Q[2][2]) \
        + Q[0][2] * (Q[1][0] * Q[1][1] - Q[2][0] * Q[2][1])
    return f


def perm(Q):
    return sum(Q[0][i] * Q[1][j] * Q[2][k] for i, j, k in
               ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)))


EVEN = [f'{n}{r}{r}' for n in 'PCHL' for r in range(3)] + ['O0', 'O1', 'O2']
ODD = ['P12', 'P21', 'C12', 'C21', 'L12', 'L21', 'H12', 'H21', 'W0', 'W1', 'W2', 'pi', 'al']


def symm(q):
    c = [q, mul(mul(QI, q), conj(QI))]
    return c + [conj(x) for x in c]


def sym_tests(q, mod):
    """tests averaged over the four images (values mod P or fmpq); returns dict and averaged 1 - perm"""
    N = n2(q)
    if mod:
        iN = pow(N % P, -1, P)
        Q = [[x * iN % P for x in r] for r in rot(q)]
        E = (1, -1, -1)
        out = None
        k = 0
        for X in (Q, [[Q[j][i] for j in range(3)] for i in range(3)]):
            for sg in (0, 1):
                Y = [[X[i][j] * (E[i] * E[j] if sg else 1) for j in range(3)] for i in range(3)]
                t = tests(Y)
                out = t if out is None else {a: out[a] + t[a] for a in t}
                k += 1 - perm(Y)
        return {a: v % P for a, v in out.items()}, k % P
    Q = [[fmpq(x) / N for x in r] for r in rot(q)]
    E = (1, -1, -1)
    out = None
    k = fmpq(0)
    for X in (Q, [[Q[j][i] for j in range(3)] for i in range(3)]):
        for sg in (0, 1):
            Y = [[X[i][j] * (E[i] * E[j] if sg else 1) for j in range(3)] for i in range(3)]
            t = tests(Y)
            out = t if out is None else {a: out[a] + t[a] for a in t}
            k += 1 - perm(Y)
    return out, k


if __name__ == '__main__':
    typ = sys.argv[1]
    # sanity: the symmetrised tests span 23 dimensions, vanish on T
    for t in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)] + OLD:
        v, k = sym_tests(t, True)
        assert all(x == 0 for x in v.values()) and k == 0
    pts = points(80, 3)
    M = nmod_mat(80, len(EVEN) + len(ODD), [sym_tests(g, True)[0][n] for g, N in pts for n in EVEN + ODD], P)
    print('dimension of the span of the tests:', M.rank())
    ME = nmod_mat(80, len(EVEN), [sym_tests(g, True)[0][n] for g, N in pts for n in EVEN], P)
    MO = nmod_mat(80, len(ODD), [sym_tests(g, True)[0][n] for g, N in pts for n in ODD], P)
    print('even', ME.rank(), 'odd', MO.rank())
