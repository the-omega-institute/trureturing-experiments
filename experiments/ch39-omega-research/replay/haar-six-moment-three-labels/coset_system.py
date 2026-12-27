"""Three labels g_x h^{e_x}: the coset-uniform symmetric system, solved exactly.
g_x = a_x + b_x i is a rotation about the i-axis (integer a_x, b_x), h = (1+i+j+k)/2, x = 1, 2, 3.
As rotations the twelve Hurwitz lines are T = K u hK u h^2 K (K the four lines 1, i, j, k); the eight old labels
are hK u h^2 K.  A label y gives the left cosets y hK, y h^2 K (addresses y conj(u)) and their inverses
(addresses u conj(y)).  Unknowns: one weight per line for each of the three cosets of T and for each of the six
pairs (left coset, its inverse); the weight is the same on all lines of a coset pair, so the law is symmetric.
The program solves the 84 moment equations exactly over Q for these nine unknowns and checks them again with
fractions.  It prints the weights for a few triples; the first one has denominators 13, 10, 10.
usage: python3 coset_system.py"""
import sys
from fractions import Fraction as Fr
from flint import fmpq, fmpq_mat
from triples import mul, conj, ray, OLD, addresses, col, B, MONO
h = (1, 1, 1, 1); h2 = (1, -1, -1, -1); P = {0: (1, 0, 0, 0), 1: h, 2: h2}
K = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
def nsq(r): return sum(x*x for x in r)
def coset(x): return frozenset(ray(mul(x, k)) for k in K)          # x K as four lines
def inv(S): return frozenset(ray(conj(q)) for q in S)
def mom(S):                                                          # sum over the lines of the unit-norm moment vectors, times 192
    v = [Fr(0)] * 84
    for q in S:
        n3 = nsq(q) ** 3; c = col(q)
        for i in range(84): v[i] += Fr(192 * c[i], n3)
    return v
def solve(gs, es):
    labels = [ray(mul(g, P[e])) for g, e in zip(gs, es)]
    A = addresses(OLD + labels)
    cos = [('T', j, coset(P[j])) for j in range(3)]
    for x, y in enumerate(labels):
        for j in (1, 2):
            C = coset(mul(y, P[j])); assert C <= A, 'coset not made of addresses'
            cos.append(('L', (x, j), C)); assert inv(C) <= A
    # symmetric law: the right coset inv(C) carries the same weight as C.  Unknowns: 3 + 6.
    cols = []
    for kind, tag, C in cos:
        m = mom(C)
        if kind == 'L': m2 = mom(inv(C)); m = [u + v for u, v in zip(m, m2)]
        cols.append(m)
    n = len(cols)
    M = fmpq_mat(84, n, [fmpq(cols[j][i].numerator, cols[j][i].denominator) for i in range(84) for j in range(n)])
    Mb = fmpq_mat(84, n + 1, [(fmpq(cols[j][i].numerator, cols[j][i].denominator) if j < n else fmpq(B[i])) for i in range(84) for j in range(n + 1)])
    r, rb = M.rank(), Mb.rank()
    if r != rb: return labels, None, (r, rb, n)
    # solve by eliminating on the augmented matrix
    R, rank = Mb.rref()
    piv = []
    for i in range(rank):
        for j in range(n + 1):
            if R[i, j] != 0: piv.append(j); break
    w = [Fr(0)] * n
    for i, j in enumerate(piv): w[j] = Fr(int(R[i, n].p), int(R[i, n].q))
    # exact check of the 84 equations and of the total mass
    for i in range(84):
        assert sum(w[j] * cols[j][i] for j in range(n)) == B[i]
    return labels, [(cos[j][0], cos[j][1], w[j]) for j in range(n)], (r, rb, n, n - r)
if __name__ == '__main__':
    A = (4, 3, 0, 0); Ai = (4, -3, 0, 0); Bq = (12, 5, 0, 0)
    for gs, es in [((Bq, A, Ai), (0, 1, 2)), ((A, Ai, Bq), (0, 1, 2)), ((A, Ai, Bq), (0, 0, 1)), ((A, Ai, mul(A, A)), (0, 1, 2))]:
        labels, sol, info = solve(gs, es)
        print('labels', labels, '| denominators', [int(nsq(l) ** 0.5 + 0.5) for l in labels], '| e', es, '| (rank, rank with Haar, unknowns[, free]) =', info)
        if sol is None: print('   no K-uniform symmetric law'); continue
        tot = Fr(0)
        for kind, tag, wj in sol:
            lines = 4 if kind == 'T' else 8
            tot += wj * lines
            print('   ', kind, tag, 'weight per line', wj, '| lines', lines)
        print('    total mass', tot, '| smallest weight per line', min(wj for _, _, wj in sol))
