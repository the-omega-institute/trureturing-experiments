"""Section 9.2 of the reviewed note: equations (9.1)-(9.3) as polynomial identities in g, and the case analysis on explicit real rotations.
The case analysis itself is redone by hand in the review; here every formula used there is checked with exact arithmetic."""
import random
from rows190 import *
R = Report(); a, b, c, d = G; n = NN; M = Mmat(G); M = [[lift(x) for x in r] for r in M]; mh = [[lift(x) for x in r] for r in Mmat(sigma(G))]
# ---- the two classes
clsA = [x for x in U if all(transpose(Rint(x))[(p + 1) % 3][p] for p in range(3))]; clsB = [x for x in U if all(transpose(Rint(x))[(p + 2) % 3][p] for p in range(3))]
R('4 + 4 labels: right factor cbar moves column p of R_g to +- column p+1 (class A) or p-1 (class B)', len(clsA) == 4 and len(clsB) == 4 and not set(clsA) & set(clsB))
sg = lambda C, k: sorted(tuple(transpose(Rint(x))[(p + k) % 3][p] for p in range(3)) for x in C)
R('in each class the sign patterns are the four with product +1', sg(clsA, 1) == sg(clsB, 2) == sorted(s for s in itertools.product((1, -1), repeat=3) if s[0]*s[1]*s[2] == 1))
R('Z_g = 0 iff p(g,.) is constant on A and on B: the 8 matrices R_c^T have rank 6, relations inside the classes only', fmpz_mat([[v for r in transpose(Rint(x)) for v in r] for x in U]).rank() == 6 and all(fmpz_mat([[v for r in transpose(Rint(x)) for v in r] for x in C]).rank() == 3 and all(sum(Rint(x)[i][j] for x in C) == 0 for i in range(3) for j in range(3)) for C in (clsA, clsB)))
R('sigma exchanges the two classes', {canon(sigma(x)) for x in clsA} == {canon(x) for x in clsB})
# ---- (9.1): with p(g,c) = x on A, y on B, p(h, sigma c) = p(g,c), p symmetric, p(g,h) = 0: the addresses are g cbar, c gbar, h conj(sigma c) = sigma(g cbar), and conjugates
def gamma(q): return [q, conj(q), sigma(q), sigma(conj(q))]
ok = True
for C, other in ((clsA, clsB), (clsB, clsA)):
    for x in C:
        q = mul(G, conj(x)); adr = [q, mul(x, conj(G)), mul(sigma(G), conj(sigma(x))), mul(sigma(x), conj(sigma(G)))]; g4 = gamma(q)
        ok = ok and all(all(lift(u) == lift(v) for u, v in zip(p, r)) for p, r in ((adr[0], g4[0]), (adr[1], g4[1]), (adr[2], g4[2]), (adr[3], g4[3])))
R('(9.1): the 32 addresses of one g are the Gamma-orbits of the eight g cbar', ok)
def perm(A): return sum((A[0][p[0]]*A[1][p[1]]*A[2][p[2]] for p in itertools.permutations(range(3))), PZ if not isinstance(A[0][0], int) else 0)
def classsum(f, C):
    """sum over c in C and over the Gamma-orbit of g cbar of the cubic (or quadratic) form f of |g cbar|^2 R; the scale |cbar|^2 = 4 is removed by using R_c^T."""
    s = PZ
    for x in C:
        A = matmul(M, transpose(Rint(x))); At = transpose(A)
        for B in (A, At, matmul(matmul(P, A), P), matmul(matmul(P, At), P)): s = s + f(B)
    return s
HUR = [Rint(x) for x in U + V]
f1 = lambda A: (n**3 if not isinstance(A[0][0], int) else 1) - perm(A)
R('1 - perm R: zero on the 12 Hurwitz rays, mean 1; class sums 16 (1 - perm R_g): 16 (x + y)(1 - kappa) = 1', all(f1(A) == 0 for A in HUR) and haar(f1(M)) == 1 and all(classsum(f1, C) == 16*(n**3 - perm(M)) for C in (clsA, clsB)))
def Fcoef(A, i, j):
    """coefficient in prod_k (A^T w)_k of w_i^3 (i = j) or of w_i w_j^2 (i != j)"""
    if i == j: return A[i][0]*A[i][1]*A[i][2]
    return A[i][0]*A[j][1]*A[j][2] + A[j][0]*A[i][1]*A[j][2] + A[j][0]*A[j][1]*A[i][2]
ok = True
for i in range(3):
    for j in range(3):
        f = lambda A, i=i, j=j: Fcoef(A, i, j)
        ok = ok and all(f(A) == 0 for A in HUR) and haar(f(M)) == 0 and all(classsum(f, C) == 4*(f(M) + f(mh)) for C in (clsA, clsB))
R('coefficients of w_i^3, w_i w_j^2 of F_q: zero on Hurwitz rays, mean 0, class sums 4 (F_g + F_h)', ok)
C6 = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd', 'w0', 'w1', 'w2'), 'degrevlex'); y = C6.gens(); w = y[4:]; m6 = Mmat(y[:4]); mh6 = Mmat(sigma(y[:4])); PZ6 = C6.from_dict({})
def Fw(A, v):
    r = None
    for k in range(3): t = A[0][k]*v[0] + A[1][k]*v[1] + A[2][k]*v[2]; r = t if r is None else r*t
    return r
Pw = (w[1], w[0], -w[2]); per6 = sum((m6[0][p[0]]*m6[1][p[1]]*m6[2][p[2]] for p in itertools.permutations(range(3))), PZ6)
R('F_h(w) = - F_g(P w)', Fw(mh6, w) == -Fw(m6, Pw))
def cw(e): return {k: v for k, v in ((k_, sum(v_ for m_, v_ in e.to_dict().items() if tuple(int(t) for t in m_[4:]) == k_)) for k_ in {tuple(int(t) for t in m_[4:]) for m_ in e.to_dict()})}
diff = Fw(m6, w) - Fw(m6, Pw); c111 = {}
for m_, v_ in diff.to_dict().items():
    if tuple(int(t) for t in m_[4:]) == (1, 1, 1): c111[tuple(int(t) for t in m_[:4]) + (0, 0, 0)] = int(v_)
R('coefficient of w0 w1 w2 in F_g(w) - F_g(Pw) is 2 kappa', C6.from_dict(c111) == 2*per6)
s_, t_ = w[0], w[2]; ws = (s_, -s_, t_)
prod = PZ6 + 1
for k in range(3): prod = prod*((m6[0][k] - m6[1][k])*s_ + m6[2][k]*t_)
R('F_g(s,-s,t) = prod_k((R_0k - R_1k) s + R_2k t) and P(s,-s,t) = -(s,-s,t), so F_g - F_g o P = 2 F_g there', Fw(m6, ws) == prod and Fw(m6, (ws[1], ws[0], -ws[2])) == -prod)
# F_g(w) - F_g(Pw) = 2 kappa w0w1w2 at (s,-s,t) reads 2 prod = -2 kappa s^2 t: (9.2)
g1 = lambda A: A[0][2]*A[1][2]; g2 = lambda A: A[2][2]*(A[1][2] - A[0][2])
R('(9.3): f = R02 R12 and R22 (R12 - R02): zero on Hurwitz rays, mean 0', all(g1(A) == 0 == g2(A) for A in HUR) and haar(g1(M)*n) == 0 and haar(g2(M)*n) == 0)
R('(9.3): class sums 8 R00 R10, 8 R01 R11; 8 R20 (R10 - R00), 8 R21 (R11 - R01)', classsum(g1, clsA) == 8*M[0][0]*M[1][0] and classsum(g1, clsB) == 8*M[0][1]*M[1][1] and classsum(g2, clsA) == 8*M[2][0]*(M[1][0] - M[0][0]) and classsum(g2, clsB) == 8*M[2][1]*(M[1][1] - M[0][1]))
R('closing identities N -+ N R20, N -+ N R21, N -+ N R22', n - M[2][0] == (a + c)**2 + (b - d)**2 and n + M[2][0] == (a - c)**2 + (b + d)**2 and n - M[2][1] == (a - b)**2 + (c - d)**2 and n + M[2][1] == (a + b)**2 + (c + d)**2 and n - M[2][2] == 2*(b**2 + c**2) and n + M[2][2] == 2*(a**2 + d**2))
# ---- the case kappa = 0 on explicit families over Q(sqrt 2): column c = eps (1,1,0)/sqrt2, the other two columns rotate by an angle with rational cos, sin
class Q2:
    """x + y sqrt2, exact"""
    __slots__ = ('x', 'y')
    def __init__(s, x, y=0): s.x, s.y = Fraction(x), Fraction(y)
    def __add__(s, o): o = o if isinstance(o, Q2) else Q2(o); return Q2(s.x + o.x, s.y + o.y)
    __radd__ = __add__
    def __neg__(s): return Q2(-s.x, -s.y)
    def __sub__(s, o): return s + (-(o if isinstance(o, Q2) else Q2(o)))
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o): o = o if isinstance(o, Q2) else Q2(o); return Q2(s.x*o.x + 2*s.y*o.y, s.x*o.y + s.y*o.x)
    __rmul__ = __mul__
    def __eq__(s, o): o = o if isinstance(o, Q2) else Q2(o); return s.x == o.x and s.y == o.y
    def zero(s): return s.x == 0 and s.y == 0
h2 = Q2(0, Fraction(1, 2)); rnd = random.Random(8); ok = True; cnt = Counter() if False else {}
def solvable(Rm):
    """is there (x,y) with x + y != 0 satisfying (9.3)?  (the scale is fixed by 16 (x+y)(1-kappa) = 1 with kappa = 0)"""
    A = [[Rm[0][0]*Rm[1][0], Rm[0][1]*Rm[1][1]], [Rm[2][0]*(Rm[1][0] - Rm[0][0]), Rm[2][1]*(Rm[1][1] - Rm[0][1])]]
    # x + y = 1: y = 1 - x : A0 x + A1 (1 - x) = 0 for both rows
    r1 = (A[0][0] - A[0][1], -A[0][1]); r2 = (A[1][0] - A[1][1], -A[1][1])          # coefficient * x = right side
    if not (r1[0]*r2[1] - r2[0]*r1[1]).zero(): return False
    for u, v in (r1, r2):
        if not u.zero(): return True
        if not v.zero(): return False
    return True
tot = hit = 0; good = True
for col in range(3):
    for eps in (1, -1):
        for (p0, q0) in [(1, 0), (0, 1), (-1, 0), (0, -1)] + [(Fraction(1 - k*k, 1 + k*k), Fraction(2*k, 1 + k*k)) for k in [Fraction(x, y) for x in range(-7, 8) for y in range(1, 6) if x]] + [(h2, h2), (h2, -h2)]:
            u = [h2*eps, h2*eps, Q2(0)]; e1 = [h2, -h2, Q2(0)]; e2 = [Q2(0), Q2(0), Q2(1)]; p1, q1 = (p0 if isinstance(p0, Q2) else Q2(p0)), (q0 if isinstance(q0, Q2) else Q2(q0))
            v = [p1*e1[i] + q1*e2[i] for i in range(3)]
            w_ = [u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0]]                         # u x v
            cols = [None]*3; cols[col] = u; cols[(col + 1) % 3] = v; cols[(col + 2) % 3] = w_; Rm = [[cols[j][i] for j in range(3)] for i in range(3)]
            assert all(sum((Rm[i][k]*Rm[j][k] for k in range(3)), Q2(0)) == int(i == j) for i in range(3) for j in range(3))
            tot += 1; s = solvable(Rm); pm1 = any(Rm[2][k] == 1 or Rm[2][k] == -1 for k in range(3)); hit += s; good = good and (not s or pm1)
R('kappa = 0: on %d explicit rotations with a column +-(1,1,0)/sqrt2 the pair (9.3) is solvable with x + y != 0 only if row 2 has an entry +-1' % tot, good and hit > 0, '%d solvable' % hit)
R.end()
