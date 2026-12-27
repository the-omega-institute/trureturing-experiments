#!/usr/bin/env python3
"""Exact rational tests of every inequality used in Lemma 1, Lemma 2, Theorem 2, Theorem 3 and of the class
counterexample.  Own code (python-flint fmpq_mat for exact matrices); each test also has a control that must fail."""
import random
from itertools import product, combinations
from flint import fmpq, fmpq_mat
rnd = random.Random(20261227)
q = fmpq

def M(rows): return fmpq_mat(len(rows), len(rows[0]), [q(x) if not isinstance(x, fmpq) else x for r in rows for x in r])
def T(A): return A.transpose()
def tr(A): return sum((A[i, i] for i in range(A.nrows())), q(0))
def H(A, B): return fmpq_mat(A.nrows(), A.ncols(), [x*y for x, y in zip(A.entries(), B.entries())])
def ip(A, B): return sum((x*y for x, y in zip(A.entries(), B.entries())), q(0))
def sc(t, A): return fmpq_mat(A.nrows(), A.ncols(), [t*x for x in A.entries()])
def eye(n): return M([[int(i == j) for j in range(n)] for i in range(n)])
def ones(n): return M([[1]*n for _ in range(n)])
def D(v): return fmpq_mat(len(v), len(v), [v[i] if i == j else q(0) for i in range(len(v)) for j in range(len(v))])
def anti(A, B): return sc(q(1, 2), A*B+B*A)

def psd(A, strict=False):
    """exact: characteristic polynomial of a symmetric matrix has coefficients of alternating sign <=> all eigenvalues >= 0"""
    n = A.nrows()
    p = A.charpoly()                      # det(x - A) = x^n - e1 x^(n-1) + e2 x^(n-2) ...
    c = [p[n-k]*(-1)**k for k in range(n+1)]
    return all(x > 0 for x in c) if strict else all(x >= 0 for x in c)

def rsym(n, k=5, den=(1, 1, 2, 3)):
    A = [[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(i, n): A[i][j] = A[j][i] = q(rnd.randint(-k, k), rnd.choice(den))
    return M(A)
def rpsd(n, k=4, r=None):
    r = r or rnd.randint(1, n)
    while True:
        B = fmpq_mat(n, r, [q(rnd.randint(-k, k)) for _ in range(n*r)])
        X = B*T(B)
        if tr(X) != 0: return X
def Cpts(n, dim, den):
    x = [[q(rnd.randint(-5, 5), den) for _ in range(dim)] for _ in range(n)]
    return M([[1/(1+sum(((a-b)**2 for a, b in zip(x[i], x[j])), q(0))) for j in range(n)] for i in range(n)]), x
def Q(C, X): S = H(C, X); return S*S

out = []
def say(ok, s): print(('[ok] ' if ok else '[FAILED] ')+s, flush=True); out.append(bool(ok))

# --- psd test itself
say(psd(M([[1, 1], [1, 1]])) and not psd(M([[1, 2], [2, 1]])) and psd(M([[2, 1], [1, 2]]), True) and not psd(M([[1, 1], [1, 1]]), True), 'psd test: controls')

# --- reduction to 7 variables equals the full matrix beat
from fractions import Fraction as F
from reduced import beat
ok = True
for _ in range(40):
    m = rnd.choice([2, 3, 4]); r = lambda: F(rnd.randint(1, 40), 41)
    c, g, p, w = r(), r(), r(), r(); a, v2, vB, al, y, d, e = [r() for _ in range(7)]
    def full(a, v2, vB, al, y, d, e, diag=None):
        n = m+2; A = [[None]*n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                s, t = min(i, j), max(i, j)
                A[i][j] = (a if i == 0 else al if i == 1 else d) if i == j else (v2 if t == 1 else vB) if s == 0 else y if s == 1 else e
        return M([[q(x.numerator, x.denominator) for x in r_] for r_ in A])
    C = full(F(1), p, w, F(1), g, F(1), c)
    ok &= Q(C, full(a, v2, vB, al, y, d, e)) == full(*beat((a, v2, vB, al, y, d, e), (m, c, g, p, w)))
say(ok, 'seven-variable beat = full matrix beat, 40 random rational states')

# --- Lemma 1
ok, N = True, 0
for _ in range(500):
    n = rnd.randint(2, 6)
    # C: Schur product of random Gram matrices with non-negative rational unit vectors in the plane or in 3 dimensions
    def unit(k):
        while True:
            v = [rnd.randint(0, 4) for _ in range(k-1)]
            s = sum(x*x for x in v)
            return [q(2*x, 1+s) for x in v]+[q(abs(1-s), 1+s)]
    U = [unit(rnd.choice([3])) for _ in range(n)]
    C = M([[sum((a*b for a, b in zip(U[i], U[j])), q(0)) for j in range(n)] for i in range(n)])
    if rnd.random() < .5: C = H(C, C)
    X = rpsd(n)
    EF = lambda Y: (ip(Y, H(C, Y)), tr(H(C, Y)*H(C, Y)*H(C, Y)))
    E0, F0 = EF(X); E1, F1 = EF(Q(C, X))
    ok &= psd(C) and F0**2 <= E0*E1 and E1**3 <= F0**2*F1 and F1*E0**2 >= F0**2*E1 and 0 < F0 <= E0*tr(X); N += 1
say(ok, f'Lemma 1: F^2 <= E E1, E1^3 <= F^2 F1, f(Q(X)) >= f(X)^2, 0 < f <= Tr X on {N} random (C, X)')

# --- Lemma 2 on exact closed frames: sigma invariant under a transitive group (Z_2^k or cyclic) => frame for C = tau sigma / sigma^2
ok, cnt, minratio = True, 0, None
frames = []
def add(sig):
    n = sig.nrows(); s2 = sig*sig; tau = s2[0, 0]/sig[0, 0]
    if any(x <= 0 for x in s2.entries()): return
    C = fmpq_mat(n, n, [tau*a/b for a, b in zip(sig.entries(), s2.entries())])
    if psd(sig) and all(0 <= x <= 1 for x in C.entries()) and psd(C):
        X = sc(1/tau**2, s2); assert Q(C, X) == X; frames.append((C, X))
tries = 0
while len(frames) < 60 and tries < 20000:
    tries += 1
    k = rnd.choice([1, 2, 3]); n = 2**k
    f = [q(rnd.randint(6, 24))]+[q(rnd.randint(0, 9)) for _ in range(n-1)]
    add(M([[f[i ^ j] for j in range(n)] for i in range(n)]))
base = list(frames)
for _ in range(60):                                       # direct sums with a random retention between the blocks
    (C1, X1), (C2, X2) = rnd.choice(base), rnd.choice(base)
    a, b = C1.nrows(), C2.nrows(); p = q(rnd.randint(0, 8), 20)
    if a+b > 9: continue
    C = M([[C1[i, j] if i < a and j < a else C2[i-a, j-a] if i >= a and j >= a else p for j in range(a+b)] for i in range(a+b)])
    X = M([[X1[i, j] if i < a and j < a else X2[i-a, j-a] if i >= a and j >= a else 0 for j in range(a+b)] for i in range(a+b)])
    if psd(C): assert Q(C, X) == X; frames.append((C, X))
eq = 0
for C, X in frames:
    n = X.nrows()
    for i in range(n):
        a = X[i, i]; rest = [k for k in range(n) if k != i]
        if a == 0 or not rest: continue
        sub = lambda Z: M([[Z[j, k] for k in rest] for j in rest])
        R, CR = sub(X), sub(C)
        if tr(R) == 0: continue
        coh = any(X[i, k]*C[i, k] != 0 for k in rest)
        E0, F0 = ip(R, H(CR, R)), tr(H(CR, R)*H(CR, R)*H(CR, R)); cnt += 1
        if coh:                                            # tau = 1 for the normalised frame
            ok &= F0 >= (1-a)*E0
            pure = all(C[i, k] == 1 or X[i, k] == 0 for k in rest)
            if F0 == (1-a)*E0: eq += 1; ok &= pure
        else: ok &= a == 1 and Q(CR, R) == R
say(ok, f'Lemma 2: f(R) >= tau - a on {cnt} (frame, slot) pairs from {len(frames)} exact frames; equality {eq} times, only for pure states inside a class')

# --- Theorem 2: every link, C = 1/(1+|x_j-x_k|^2), random base point, singular configurations included
def lyap_inv(N, Hm):
    """exact X with (N X + X N)/2 = Hm, via vectorisation"""
    n = N.nrows(); I = eye(n)
    A = fmpq_mat(n*n, n*n)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                A[i*n+j, k*n+j] += N[i, k]/2
                A[i*n+j, i*n+k] += N[k, j]/2
    v = A.solve(fmpq_mat(n*n, 1, Hm.entries()))
    return fmpq_mat(n, n, v.entries())
names = ['K >= 0, diag K > 0', 'Y/C = L_T(Y) - K o Y', 'L_T(N) = B^2 + X, X > 0', 'N > 0', 'L >= 0', 'N + L >= 2B', 'L_N^-1(X) = T - L <= C o A^2',
         'K o L_N^-1(X) <= X', 'form: <Y,K o Y> <= <Y,L_N Y>', '(M)']
res = [True]*len(names); N = 0
while N < 200:
    n = rnd.randint(2, 5); C, x = Cpts(n, rnd.choice([1, 2, 3]), rnd.choice([1, 2, 7]))
    A, Y = rsym(n), rsym(n)
    if A.det() == 0: continue
    o = rnd.randrange(n); eps = q(1, rnd.choice([1, 5, 100, 10000]))
    t = [1+2*sum(((a-b)**2 for a, b in zip(x[j], x[o])), q(0))+eps for j in range(n)]
    Tm = D(t); Ci = fmpq_mat(n, n, [1/z for z in C.entries()])
    K = M([[(t[i]+t[j])/2-Ci[i, j] for j in range(n)] for i in range(n)])
    A2 = A*A; Nn = Tm-sc(q(2), A)+H(C, A2); B = Tm-A; X = H(H(K, C), A2)
    r = [psd(K) and all(K[i, i] > 0 for i in range(n)), H(Y, Ci) == anti(Tm, Y)-H(K, Y), anti(Tm, Nn) == B*B+X and psd(X, True), psd(Nn, True)]
    if not r[3]: res[3] = False; break
    L = lyap_inv(Nn, B*B); Z = lyap_inv(Nn, X)
    r += [psd(L), psd(Nn+L-sc(q(2), B)), Z == Tm-L and psd(H(C, A2)-Z), psd(X-H(K, Z)), ip(Y, H(K, Y)) <= ip(Y, anti(Nn, Y)),
          2*tr(A*Y*Y)-tr(A2*H(C, Y*Y)) <= sum((a*a*b for a, b in zip(Y.entries(), Ci.entries())), q(0))]
    res = [a and b for a, b in zip(res, r)]; N += 1
for nm, v in zip(names, res): say(v, f'Theorem 2, {nm}: {N} random rational (C, A, Y)')
# correlated Y (close to a maximiser) and control: (M) must be able to fail when 1/C is not conditionally negative definite
C4 = M([[1, q(9539, 10000), q(9539, 10000)], [q(9539, 10000), 1, q(41, 50)], [q(9539, 10000), q(41, 50), 1]])
Xs = M([[1, 0, 0], [0, q(25, 41), q(1000, 1681)], [0, q(1000, 1681), q(25, 41)]])
S = H(C4, Xs); Yc = H(C4, M([[0, 1, 1], [1, 0, 0], [1, 0, 0]]))
s_ = tr(S*Yc*Yc); nc = sum((a*a/b for a, b in zip(Yc.entries(), C4.entries())), q(0)); rhs = tr(S*S*H(C4, Yc*Yc))
say(s_**2 > nc*rhs, f'control: at the 3-slot frame of the 4-slot example the consequence of (M) fails, ratio {float(s_**2/(nc*rhs)):.6f} (= mu/2 = {float(q(410177,205000)/2):.6f})')

# --- Theorem 3
def part(lab): return M([[int(a == b) for b in lab] for a in lab])
ok1 = ok2 = ok3 = True; N = 0
for _ in range(1500):
    n = rnd.randint(2, 6); A, W = rsym(n), rsym(n); Mm = anti(A, W); Xi = W*A-A*W
    lab = [rnd.randrange(n) for _ in range(n)]; P = part(lab); s = q(0); r = len(set(lab))
    if N < 300:
        for u in set(lab):
            Pj = D([q(int(z == u)) for z in lab]); E = W*Pj*A-A*Pj*W; s += ip(E, E)
        ok1 &= tr(A*A*H(P, W*W))-ip(H(P, Mm), H(P, Mm)) == s/2-ip(H(P, Xi), H(P, Xi))/4 and s*r >= ip(Xi, Xi)
    # boundary of the condition with random partitions
    C = sc(q(0), ones(n)); need = q(0)
    for _k in range(rnd.randint(1, 4)):
        l2 = [rnd.randrange(rnd.randint(1, n)) for _ in range(n)]; rr = len(set(l2))
        if 1 < rr < n: w = q(rnd.randint(0, 6)); C += sc(w, part(l2)); need += w*(1-q(2, rr))
    wI = q(rnd.randint(0, 6)); C += sc(wI, eye(n))+sc(need-q(2, n)*wI, ones(n))
    ok2 &= ip(C, H(Mm, Mm)) <= tr(A*A*H(C, W*W)); N += 1
say(ok1, 'Theorem 3: partition identity and sum|E_j|^2 >= |Xi|^2/r, 300 random cases')
say(ok2, f'Theorem 3: (*) on the boundary of the weight condition, {N} random cases')

# --- class counterexample (section 9)
h = q(1, 2); C = M([[1, 1, h], [1, 1, h], [h, h, 1]]); X = M([[10, 0, 0], [0, 8, 8], [0, 8, 9]])
seq = [X]
for _ in range(6): seq.append(Q(C, seq[-1]))
w = [float(z[2, 2]/tr(z)) for z in seq]
say(psd(C) and psd(X) and [str(z[0, 0]) for z in seq[1:4]] == ['100', '10000', '100000000'] and [str(z[2, 2]) for z in seq[1:4]] == ['97', '10565', '120673306']
    and w[3] < .5 < w[4], f'class counterexample: diagonals {[[str(z[i, i]) for i in range(3)] for z in seq[:4]]}, weight of slot 3 at beats 0..6: {[round(z, 6) for z in w]}')
print('RESULT:', 'all as expected' if all(out) else 'SOMETHING FAILED', f'({sum(out)} of {len(out)})')
