"""The twelve quartic equations of section 9.3 of the note, typed from the printed table (columns Z01 Z02 Z10 Z12 Z20 Z21 al be, right side last).
Every row is multiplied by N^2, so the entries are quartic forms in g and the right side is rhs * N^2."""
from q190 import *
QCOL = ['Z01', 'Z02', 'Z10', 'Z12', 'Z20', 'Z21', 'al', 'be']; QORDER = ['a1', 'a4', 'c1', 'c2', 'c3', 'c4', 'f1', 'f2', 'f3', 'e1', 'e2', 'e3']; QRHS = {k: 0 for k in QORDER}; QRHS['c2'] = 1; QRHS['c3'] = -2
def table(M, n):
    """M = n R_g (3x3 list), n = |g|^2; works for ints, polynomials, numpy arrays, field elements."""
    s = [[x*x for x in r] for r in M]; Pi = lambda i, j: M[UP1[i]][UP2[j]]*M[UP2[i]][UP1[j]]; n2 = n*n; R = M
    return {
     'a1': dict(Z10=n*R[0][1], Z20=n*R[0][2], Z01=n*R[1][0], Z21=n*R[1][2]),
     'a4': dict(Z02=n*(R[0][0] - R[1][0]), Z12=n*(R[0][1] - R[1][1]), Z10=n*R[2][1], Z20=n*R[2][2], Z01=-n*R[2][0], Z21=-n*R[2][2]),
     'c1': dict(Z10=Pi(0, 1), Z20=Pi(0, 2), Z01=Pi(1, 0), Z21=Pi(1, 2)),
     'c2': dict(Z02=Pi(2, 0), Z12=Pi(2, 1)),
     'c3': dict(Z01=Pi(0, 0), Z21=Pi(0, 2), Z10=Pi(1, 1), Z20=Pi(1, 2)),
     'c4': dict(Z02=Pi(0, 0) - Pi(1, 0), Z12=Pi(0, 1) - Pi(1, 1), Z10=Pi(2, 1), Z20=Pi(2, 2), Z01=-Pi(2, 0), Z21=-Pi(2, 2)),
     'f1': dict(Z02=n*R[2][0], Z12=n*R[2][1], al=s[2][0], be=s[2][1]),
     'f2': dict(al=s[0][1] + s[1][2] - 2*s[2][0], be=s[0][2] + s[1][0] - 2*s[2][1]),
     'f3': dict(Z01=n*R[0][0], Z21=n*R[0][2], Z10=n*R[1][1], Z20=n*R[1][2], al=s[2][0] - n2, be=s[2][1] - n2),
     'e1': dict(Z02=R[2][2]*R[2][1], Z12=R[2][2]*R[2][0], al=R[0][0]*R[1][0], be=R[0][1]*R[1][1]),
     'e2': dict(Z10=R[0][2]*R[0][0], Z20=R[0][0]*R[0][1], Z01=-R[1][1]*R[1][2], Z21=-R[1][0]*R[1][1], al=R[1][1]*R[2][1] - R[2][2]*R[0][2], be=R[1][2]*R[2][2] - R[2][0]*R[0][0]),
     'e3': dict(Z10=R[1][2]*R[1][0], Z20=R[1][0]*R[1][1], Z01=-R[0][1]*R[0][2], Z21=-R[0][0]*R[0][1], al=R[1][2]*R[2][2] - R[2][1]*R[0][1], be=R[1][0]*R[2][0] - R[2][2]*R[0][2])}
def qrows(M, n, zero=0):
    T = table(M, n); return [[T[k].get(x, zero) for x in QCOL] for k in QORDER]
def qpoly():
    M = [[lift(x) for x in r] for r in Mmat(G)]; return [[lift(x) for x in r] for r in qrows(M, NN)]
def qsolvable(g):
    """exact, for an integer ray g"""
    n = norm(g); A = qrows(Mmat(g), n); b = [QRHS[k]*n*n for k in QORDER]; return fmpz_mat(A).rank() == fmpz_mat([r + [x] for r, x in zip(A, b)]).rank()
