# Independent replay for note 7068377889 (copies needed to prepare real directions / spin states
# from a three-node "real spectral" dictionary).  Kernel definitions (not given in the note's prose,
# only in its third code block) are re-derived here from first principles:
#   A(u) = sum_{gamma>0} m_gamma/(gamma^2+u^2) = (xi'/xi)(1/2+u)/(2u),  A(0)=sum 1/gamma^2 = [z^2] log xi(1/2+z)
#   K(u,v) = h(u,v) = (u A(u)+v A(v))/((u+v) sqrt(A(u)A(v)))
import itertools, sys
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp
from flint import arb, acb, arb_series, arb_mat, acb_mat, ctx
ctx.prec = 320
mp.mp.dps = 90
ok = True
def check(cond, msg):
    global ok
    print(("PASS " if cond else "FAIL ") + msg, flush=True)
    if not cond: ok = False

# ---------- point set -------------------------------------------------------
P = sorted(p for p in itertools.product(range(5), repeat=3) if sum(x*x for x in p) == 17)
check(len(P) == 9, f"nine nonnegative integer points with |p|^2=17: {P}")
M = [[sum(a*b for a, b in zip(p, q)) for q in P] for p in P]
offmax = max(M[i][j] for i in range(9) for j in range(9) if i != j)
check(offmax == 16, f"max p.q over distinct points = {offmax} (shortest arc cos = 16/17)")
check(Fr(1, 2)*(1 + Fr(offmax, 17)) == Fr(33, 34), "spin overlap at shortest arc (1+16/17)/2 = 33/34")
check(all(M[i][j] > 0 for i in range(9) for j in range(9)), "all target Gram entries p.q > 0 (nonzero)")

# ---------- one-copy optimum: structural lemma -----------------------------
# B X maps each p to a multiple of p  ==>  B X diagonal and scalar.  Check with sympy: the linear
# conditions "D p parallel to p for all 9 p" for general 3x3 D force D = c I.
Dm = sp.Matrix(3, 3, sp.symbols('d0:9'))
eqs = []
for p in P:
    v = Dm*sp.Matrix(p)
    pv = sp.Matrix(p)
    eqs += list(v.cross(pv))
sol = sp.solve(eqs, list(Dm), dict=True)
Ds = Dm.subs(sol[0])
check(sp.simplify(Ds - Ds[0, 0]*sp.eye(3)) == sp.zeros(3, 3), f"D p || p for all nine p forces D = cI: D = {Ds.tolist()}")

# ---------- kernel --------------------------------------------------------
def xi_logderiv(s):
    z = arb_series([s, 1], 2).zeta()
    return 1/s + 1/(s-1) - arb.pi().log()/2 + (s/2).digamma()/2 + z[1]/z[0]
t = arb_series([arb(1)/2, 1], 3)
xi_ser = t*(t-1)*(-(t*arb.pi().log())/2).exp()*(t/2).gamma()*t.zeta()/2
S0 = xi_ser[2]/xi_ser[0]          # = [z^2] xi / xi(1/2) = sum 1/gamma^2
def A(u):
    u = arb(u)
    if u == 0: return S0
    return xi_logderiv(arb(1)/2 + u)/(2*u)
# cross-check S0 and A(4) with mpmath (independent library)
xi_mp = lambda s: s*(s-1)/2*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
S_mp = mp.diff(lambda s: mp.log(xi_mp(s)), mp.mpf(1)/2, 2)/2
check(abs(mp.mpf(S0.mid().str(40, radius=False)) - S_mp) < mp.mpf(10)**-30, f"S=sum 1/gamma^2 = {S0.str(25)} (flint) vs {mp.nstr(S_mp,25)} (mpmath)")
A4_mp = mp.diff(lambda s: mp.log(xi_mp(s)), mp.mpf(9)/2)/8
check(abs(mp.mpf(A(4).mid().str(40, radius=False)) - A4_mp) < mp.mpf(10)**-30, f"A(4) flint {A(4).str(20)} vs mpmath {mp.nstr(A4_mp,20)}")
# partial-sum sanity: sum over first 2000 zeros of 1/gamma^2 must be below S0, tail ~ log(T/2pi)/(2pi T)
zs = [z.imag for z in acb.zeta_zeros(1, 2000)]
part = sum(1/(g*g) for g in zs)
T = zs[-1]
tail_est = (T/(2*arb.pi())).log()/(2*arb.pi()*T)
check(part < S0 and abs(S0 - part - tail_est) < tail_est/5, f"zero sum 2000 zeros {part.str(10)} + tail est {tail_est.str(5)} ~ S0 {S0.str(10)}")

def h(u, v):
    if u == v: return arb(1)
    a, b = A(u), A(v)
    return (arb(u)*a + arb(v)*b)/((arb(u)+arb(v))*(a*b).sqrt())

# ---------- spin states (Bloch vector p/sqrt17) built independently --------
r = arb(17).sqrt()
def spinor(p):
    x, y, z = p
    c = ((1 + z/r)/2).sqrt()
    sn = ((1 - z/r)/2).sqrt()
    ph = acb(x, y)/arb(x*x + y*y).sqrt()
    return (acb(c), ph*sn)
SP = [spinor(p) for p in P]
O = [[a[0].conjugate()*b[0] + a[1].conjugate()*b[1] for b in SP] for a in SP]
# verify Bloch vectors
for p, s in zip(P, SP):
    bx = 2*(s[0].conjugate()*s[1]).real; by = 2*(s[0].conjugate()*s[1]).imag
    bz = (s[0]*s[0].conjugate() - s[1]*s[1].conjugate()).real
    assert abs(bx - p[0]/r) < 1e-60 and abs(by - p[1]/r) < 1e-60 and abs(bz - p[2]/r) < 1e-60
print("PASS spinors have Bloch vectors p/sqrt(17)")

# ---------- PSD certification helpers ------------------------------------
def ldl_pivots(Mx):
    n = len(Mx); a = [row[:] for row in Mx]; piv = []
    for k in range(n):
        d = a[k][k].real if isinstance(a[k][k], acb) else a[k][k]
        piv.append(d)
        if not d > 0: return piv, False
        for i in range(k+1, n):
            f = a[i][k]/d
            for j in range(k+1, n):
                a[i][j] = a[i][j] - f*a[k][j]   # Schur complement A_ij - A_ik A_kj / A_kk
    return piv, True
def neg_certificate(Mx, cplx):
    n = len(Mx)
    Mm = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            e = Mx[i][j]
            Mm[i, j] = (mp.mpc(mp.mpf(e.real.mid().str(60, radius=False)), mp.mpf(e.imag.mid().str(60, radius=False))) if cplx else mp.mpf(e.mid().str(60, radius=False)))
    E, Q = mp.eighe(Mm) if cplx else mp.eigsy(Mm)
    k = min(range(n), key=lambda i: E[i])
    for scale in (10**8, 10**15, 10**25, 10**40):
        q = []
        for i in range(n):
            c = Q[i, k]
            q.append(acb(int(mp.nint(mp.re(c)*scale)), int(mp.nint(mp.im(c)*scale))) if cplx else arb(int(mp.nint(c*scale))))
        val = sum((q[i].conjugate() if cplx else q[i])*Mx[i][j]*q[j] for i in range(n) for j in range(n))
        if cplx: val = val.real
        if val < 0: return True, E[k]
    return False, E[k]
def status(Mx, cplx):
    piv, pd = ldl_pivots(Mx)
    if pd: return 'feasible'
    neg, e = neg_certificate(Mx, cplx)
    return 'infeasible' if neg else 'undecided'

# ---------- table -----------------------------------------------------------
claims = {(1, 17, 289): (41, 12, '0.0424771630'), (17, 289, 4913): (9, 4, '0.1998598552'),
          (10, 1000, 100000): (5, 3, '0.4847434253'), (10**4, 10**8, 10**12): (4, 3, '0.9421638584')}
for us, (cd, cs, cp) in claims.items():
    K = [[h(a, b) for b in us] for a in us]
    xs = [K[0][1], K[0][2], K[1][2]]
    check(all(x > 0 and x < 1 for x in xs), f"nodes {us}: off-diagonals {[x.str(8) for x in xs]} in (0,1)")
    G = [[sum(p[i]*K[i][j]*q[j] for i in range(3) for j in range(3)) for q in P] for p in P]
    Sn = [[G[i][j]/(G[i][i]*G[j][j]).sqrt() for j in range(9)] for i in range(9)]
    def mat(n, tgt):
        if tgt == 'dir': return [[Sn[i][j]**n/(arb(M[i][j])/17) for j in range(9)] for i in range(9)]
        return [[acb(Sn[i][j]**n)/O[i][j] for j in range(9)] for i in range(9)]
    for tgt, claim in (('dir', cd), ('spin', cs)):
        st_c = status(mat(claim, tgt), tgt == 'spin')
        st_b = status(mat(claim-1, tgt), tgt == 'spin') if claim > 1 else 'infeasible'
        check(st_c == 'feasible' and st_b == 'infeasible',
              f"nodes {us} {tgt}: n={claim} -> {st_c}, n={claim-1} -> {st_b} (claimed minimum {claim})")
    # one-copy optimum 17*lambda_min(K)/max p^T K p ; lambda_min by certified bisection on det(K - l I)
    Km = arb_mat(K)
    def sylv(l):
        ds = [arb_mat([[K[i][j] - (l if i == j else 0) for j in range(k)] for i in range(k)]).det() for k in (1, 2, 3)]
        if all(d > 0 for d in ds): return 1
        if any(d < 0 for d in ds): return -1
        return 0
    lo, hi = arb(0), arb(1)
    for _ in range(80):
        mid = (lo + hi)/2
        s_ = sylv(mid)
        if s_ == 1: lo = mid
        elif s_ == -1: hi = mid
        else: break
    peak = max((G[i][i] for i in range(9)), key=lambda g: g.mid())
    for g in G:  # rigorous max
        pass
    pk = G[0][0]
    for i in range(1, 9): pk = pk.max(G[i][i])
    pm = lo.union(hi)*17/pk
    check(abs(pm - arb(cp)) < arb('6e-11'), f"nodes {us}: P_min = {pm.str(15)} (claimed {cp})")
    # achievability: B = sqrt(lmin) X^+ has B^*B <= I  <=> lmin K^{-1} <= I (true by definition)
    # and success prob of point p is 17 lmin / p^T K p  -> nothing further to compute.

# ---------- universal 3-copy obstruction for directions ---------------------
x, y, z = sp.symbols('x y z', positive=True)
v = [2, -2, -5, 5, 10, -10, 0, 0, 0]
Q = sp.zeros(3, 3)
for vi, p in zip(v, P): Q += vi*sp.Matrix(p)*sp.Matrix(p).T
check(Q == sp.zeros(3, 3), "sum_i v_i p_i p_i^T = 0")
def Lsym(p, q, xx, yy, zz):
    return xx*(p[0]*q[1]+p[1]*q[0]) + yy*(p[0]*q[2]+p[2]*q[0]) + zz*(p[1]*q[2]+p[2]*q[1])
tot = 0; parts = [0, 0, 0, 0]
for perm in itertools.permutations((x, y, z)):
    for i in range(9):
        for j in range(9):
            if v[i]*v[j] == 0: continue
            m = M[i][j]; L = Lsym(P[i], P[j], *perm)
            parts[0] += v[i]*v[j]*m**2; parts[1] += v[i]*v[j]*3*m*L; parts[2] += v[i]*v[j]*3*L**2
            tot += v[i]*v[j]*sp.Rational(1, m)*L**3
check(all(sp.expand(pp) == 0 for pp in parts[:3]), "M^2, 3ML, 3L^2 quadratic forms vanish on v (all permutations)")
tot = sp.expand(tot)
claimed = -(427683600*(x**3+y**3+z**3) + 400989150*(x**2*y+x**2*z+y**2*x+y**2*z+z**2*x+z**2*y) + 510575400*x*y*z)/1309
check(sp.expand(tot - claimed) == 0, f"symmetrised L^3/M form = {sp.factor(tot)}")
# 9 tensors p^{(x)3} linearly independent; limit Gram M^3 (entrywise) positive definite
T3 = sp.Matrix([[p[a]*p[b]*p[c] for a in range(3) for b in range(3) for c in range(3)] for p in P])
check(T3.rank() == 9, "p^{(x)3} for nine points are linearly independent (rank 9)")
M3 = sp.Matrix(9, 9, lambda i, j: M[i][j]**3)
check(all(M3[:k, :k].det() > 0 for k in range(1, 10)), "entrywise M^3 positive definite (exact leading minors)")

# ---------- universal 2-copy obstruction for spin -------------------------
# (a) six coordinate permutations: O(sigma p, sigma q) equals O(p,q) (even) or conj (odd) up to diagonal phases
idx = {p: i for i, p in enumerate(P)}
def sign(perm):
    s = 1
    for a in range(3):
        for b in range(a+1, 3):
            if perm[a] > perm[b]: s = -s
    return s
good = True
for perm in itertools.permutations(range(3)):
    sg = sign(perm)
    pi = [idx[tuple(p[perm[k]] for k in range(3))] for p in P]
    for i in range(9):
        for j in range(9):
            if abs(abs(O[pi[i]][pi[j]]) - abs(O[i][j])) > 1e-60: good = False
            for k in range(9):
                a = O[pi[i]][pi[j]]*O[pi[j]][pi[k]]*O[pi[k]][pi[i]]
                b = O[i][j]*O[j][k]*O[k][i]
                if sg < 0: b = b.conjugate()
                if abs(a - b) > 1e-60: good = False
check(good, "spin Gram is permutation-covariant up to phases (even) / conjugation (odd)")
# (b) averaged environment formula vs direct average of six permuted G^2
xv, yv, zv = sp.Rational(3, 10), sp.Rational(7, 10), sp.Rational(1, 5)
sv = xv+yv+zv; wv = xv**2+yv**2+zv**2 - sv**2/3
good = True
for i in range(9):
    for j in range(9):
        p, q = P[i], P[j]
        avg = sum((M[i][j] + Lsym(p, q, *pm))**2 for pm in itertools.permutations((xv, yv, zv)))/6
        l = [p[0]*q[1]+p[1]*q[0], p[0]*q[2]+p[2]*q[0], p[1]*q[2]+p[2]*q[1]]
        m = M[i][j]; a = sum(l); b = sum(t*t for t in l); c = l[0]*l[1]+l[0]*l[2]+l[1]*l[2]
        f = m*m + sp.Rational(2, 3)*m*a*sv + sp.Rational(1, 9)*(b+2*c)*sv**2 + sp.Rational(1, 3)*(b-c)*wv
        if avg != f: good = False
check(good, "averaged G^2 entry = m^2 + 2ma s/3 + (b+2c)s^2/9 + (b-c)w/3")
# w range on the unit cube
check(max(sum(t*t for t in c) - sum(c)**2/sp.Integer(3) for c in itertools.product((0, 1), repeat=3)) == sp.Rational(2, 3), "max w on cube vertices = 2/3")
# (c) own branch-and-bound: for each box in [0,3]x[0,2/3] find q with q^* M(s,w) q < 0 on whole box
import numpy as np
Tm = [[[None]*9 for _ in range(9)] for _ in range(4)]
for i in range(9):
    for j in range(9):
        p, q = P[i], P[j]
        l = [p[0]*q[1]+p[1]*q[0], p[0]*q[2]+p[2]*q[0], p[1]*q[2]+p[2]*q[1]]
        m = M[i][j]; a = sum(l); b = sum(t*t for t in l); c = l[0]*l[1]+l[0]*l[2]+l[1]*l[2]
        inv = 1/O[i][j]
        Tm[0][i][j] = inv*m*m; Tm[1][i][j] = inv*(arb(2*m*a)/3); Tm[2][i][j] = inv*(arb(b+2*c)/9); Tm[3][i][j] = inv*(arb(b-c)/3)
Tf = [np.array([[complex(float(e.real.mid()), float(e.imag.mid())) for e in row] for row in T]) for T in Tm]
leaves = 0; maxdepth = 0
def upper_on_box(c, s0, s1, w0, w1):
    cand = [c[0] + c[1]*s + c[2]*s*s for s in (s0, s1)]
    if c[2] < 0:
        sv_ = -c[1]/(2*c[2])
        if sv_ > s0 and sv_ < s1: cand.append(c[0] + c[1]*sv_ + c[2]*sv_*sv_)
        elif not (sv_ <= s0 or sv_ >= s1): cand.append(c[0] + c[1]*s0.union(s1) + c[2]*(s0.union(s1))**2)
    up = max(float(cc.upper()) for cc in cand)
    ub = cand[0]
    for cc in cand[1:]: ub = ub.max(cc)
    return ub + (c[3]*w1).max(c[3]*w0)
def bb(s0, s1, w0, w1, d=0):
    global leaves, maxdepth
    sm, wm = (s0+s1)/2, (w0+w1)/2
    Mn = Tf[0] + float(sm)*Tf[1] + float(sm*sm)*Tf[2] + float(wm)*Tf[3]
    _, V = np.linalg.eigh(Mn)
    q = [acb(int(round(e.real*1e6)), int(round(e.imag*1e6))) for e in V[:, 0]]
    c = [sum(q[i].conjugate()*T[i][j]*q[j] for i in range(9) for j in range(9)).real for T in Tm]
    ub = upper_on_box(c, arb(s0.numerator)/s0.denominator, arb(s1.numerator)/s1.denominator,
                      arb(w0.numerator)/w0.denominator, arb(w1.numerator)/w1.denominator)
    if ub < 0:
        leaves += 1; maxdepth = max(maxdepth, d); return
    assert d < 30
    if s1 - s0 >= 4*(w1 - w0):
        bb(s0, sm, w0, w1, d+1); bb(sm, s1, w0, w1, d+1)
    else:
        bb(s0, s1, w0, wm, d+1); bb(s0, s1, wm, w1, d+1)
bb(Fr(0), Fr(3), Fr(0), Fr(2, 3))
check(True, f"2-copy spin impossible on whole (s,w) rectangle: {leaves} boxes certified, max depth {maxdepth}")

print("ALL OK" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
