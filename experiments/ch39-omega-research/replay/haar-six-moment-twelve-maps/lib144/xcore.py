"""Exact (integer) core of the Delta system in the orthonormal rational form.
For an integer quaternion q (not normalized) with N = |q|^2 and M = N*R(q) integer:
Lmap_s(q) = 2 N^3 * Lmap(R(q)), a 27x9 integer matrix acting on vec(Z) (row-major).
Rows: E2 (6), E3 (6), E4 (6) = sym(Lam_m Z) upper-triangular entries; E34 (9) = B Z + Z^T C^T.
Entries are homogeneous of degree 6 in q.  Works with Python ints or sympy expressions."""
P1 = [1, 2, 0]; P2 = [2, 0, 1]
SYMI = [(i, j) for i in range(3) for j in range(3) if i <= j]
OFF = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
OFFIDX = [3*i + j for (i, j) in OFF]

def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
            a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0)

def cj(a): return (a[0], -a[1], -a[2], -a[3])
def nrm(q): return q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]

def Mof(q):
    w, x, y, z = q
    return [[w*w + x*x - y*y - z*z, 2*(x*y - w*z), 2*(x*z + w*y)],
            [2*(x*y + w*z), w*w - x*x + y*y - z*z, 2*(y*z - w*x)],
            [2*(x*z - w*y), 2*(y*z + w*x), w*w - x*x - y*y + z*z]]

def blocks_s(q, post=lambda v: v):
    """Return 2N^3 * (Lam2, Lam3, Lam4, B, C) as 3x3 lists."""
    M = Mof(q); N = nrm(q); N2 = N*N
    def U(a, ap): return M[a][ap]
    def V(a, ap): return M[a][P1[ap]]
    def W(a, ap): return M[a][P2[ap]]
    L2 = [[None]*3 for _ in range(3)]; L3 = [[None]*3 for _ in range(3)]; L4 = [[None]*3 for _ in range(3)]
    B = [[None]*3 for _ in range(3)]; C = [[None]*3 for _ in range(3)]
    for a in range(3):
        b, c = P1[a], P2[a]
        for ap in range(3):
            u_a, u_b, u_c = U(a, ap), U(b, ap), U(c, ap)
            v_a, v_b, v_c = V(a, ap), V(b, ap), V(c, ap)
            w_a, w_b, w_c = W(a, ap), W(b, ap), W(c, ap)
            F22 = v_b*w_c + w_b*v_c                                   # N^2 F22
            L2[a][ap] = post(2*(N*F22 - N2*u_a))
            F33x2 = (u_a*(v_b*v_b - v_c*v_c - w_b*w_b + w_c*w_c)
                     + 2*v_a*(u_b*v_b - u_c*v_c) - 2*w_a*(u_b*w_b - u_c*w_c))  # 2 N^3 F33
            L3[a][ap] = post(F33x2 - 2*N2*u_a)
            L4[a][ap] = post(5*(u_a*u_a*u_a - N2*u_a))
            B[a][ap] = post(2*u_a*(u_b*u_b - u_c*u_c))
            C[a][ap] = post(2*u_a*(v_a*v_a - w_a*w_a))
    return L2, L3, L4, B, C

def Lmap_s(q, post=lambda v: v):
    L2, L3, L4, B, C = blocks_s(q, post)
    rows = []
    for L in (L2, L3, L4):
        for (i, j) in SYMI:
            r = [0]*9
            for p in range(3):
                r[3*p + j] = r[3*p + j] + L[i][p]
                r[3*p + i] = r[3*p + i] + L[j][p]
            rows.append(r)
    for i in range(3):
        for j in range(3):
            r = [0]*9
            for p in range(3):
                r[3*p + j] = r[3*p + j] + B[i][p]
                r[3*p + i] = r[3*p + i] + C[j][p]
            rows.append(r)
    return [[post(v) for v in r] for r in rows]

def Ucols(q):
    L = Lmap_s(q); return [[row[k] for k in OFFIDX] for row in L]

def psi(q):
    L = Lmap_s(q); return [row[0] + row[4] + row[8] for row in L]

def Dmat(g, h):
    Ug = Ucols(g); Uh = Ucols(h); pk = psi(qmul(g, cj(h)))
    return [Ug[r] + Uh[r] + [pk[r]] for r in range(27)]

from flint import fmpz_mat
def rank(rows):
    if not rows or not rows[0]: return 0
    return fmpz_mat(rows).rank()

def hstack(*Ms):
    return [sum((list(M[r]) for M in Ms), []) for r in range(len(Ms[0]))]

def colspace_basis(rows):
    """Integer basis (as column-matrix rows) of the column space, via transposed rref."""
    A = fmpz_mat(rows).transpose()
    R, den, r = A.rref()
    out = [[int(R[i, j]) for j in range(R.ncols())] for i in range(r)]   # r x 27 (scaled rows)
    return [[out[i][j] for i in range(r)] for j in range(len(rows))]     # 27 x r

def intersect(A, B):
    """Column-space intersection of A and B (27 x a, 27 x b integer matrices) -> 27 x k basis."""
    if not A or not A[0] or not B or not B[0]: return [[] for _ in range(len(A))]
    A = colspace_basis(A); B = colspace_basis(B)
    na = len(A[0])
    Mx = fmpz_mat(hstack(A, [[-v for v in r] for r in B]))
    X, nul = Mx.nullspace()
    vecs = []
    for c in range(nul):
        coef = [X[i, c] for i in range(na)]
        vecs.append([sum(A[r][i]*int(coef[i]) for i in range(na)) for r in range(len(A))])
    if not vecs: return [[] for _ in range(len(A))]
    Mv = [[vecs[c][r] for c in range(len(vecs))] for r in range(len(A))]
    return colspace_basis(Mv)

def dimcol(M): return rank(M) if M and M[0] else 0
