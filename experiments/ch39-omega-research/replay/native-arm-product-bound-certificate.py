"""Certificate for the arm-product bound of the four-point radial cone graph (appendix D.8.2).

Theorem.  Arms (x_a,1,z_a) (hidden point h -- terminal a) and terminal edges (X_p,1,Z_p) all satisfy
x >= 1 >= z >= 0.  For every pair of terminals a != b,
        lambda_eff(ab) := P(r_ab = 0) - P(r_ab = 2)/3  >=  lambda_a * lambda_b ,
        lambda_a := (x_a - z_a)/(x_a + 3 z_a + 8).
Under the three fixed tables (23/200, 9/40) the left side equals 1/25, so a feasible configuration has
        lambda_a lambda_b <= 1/25  for all a != b.

Proof:
 (i)  random-cluster (FK) form: given the 12-ray labels, an edge whose ends carry the same ray is open
      independently with probability 1 - z_e/x_e; P(same ray) = P(T-conn) + P(same coset, not conn)/4,
      hence P(t_a <-> t_b) = P(r=0) - P(r=2)/3.
 (ii) P(t_a <-> t_b) >= P(arm a, arm b open) = pi_a pi_b P(t_a = h = t_b),  pi = 1 - z/x.
 (iii) Lemma A: for a star with three arms in {x >= 1 >= z >= 0}, the star sum s_r is largest at r = 000.
      Hence the tilt W = e_ab * Y (Y = star sum around the third terminal) is maximal on {t_a = h = t_b},
      so P_G(t_a = h = t_b) >= P_series(t_a = h = t_b) = x_a x_b /(d_a d_b),  d = x + 3z + 8.
 (iv) pi_a x_a / d_a = lambda_a.
This program checks (a) the model (counts, star sums), (b) Lemma A exactly (Bernstein coefficients,
rational arithmetic), (c) the target value 1/25, (d) on random rational K4 instances, by exhaustive
enumeration of labels AND open-edge sets, the FK identity (i), the inequalities (ii)-(iii) and the
conclusion, (e) sharpness: the two stars of D.8.2 have lambda = 1/5 on every arm.
Exact arithmetic only (fractions, sympy).  Prints [ok]/[FAIL]; last line RESULT; exit 0 iff all pass."""
import sys, itertools, random
from fractions import Fraction as Fr
from math import comb
import sympy as sp
FAILS = []
def check(name, cond):
    print(('[ok] ' if cond else '[FAIL] ') + name); 
    if not cond: FAILS.append(name)

# ---------------- (a) model ----------------
PTS = [(k, i) for k in range(3) for i in range(4)]          # 3 cosets x 4 rays
def rel(a, b): return 0 if a == b else (2 if a[0] == b[0] else 1)
CL = [(0,0,0),(0,1,1),(0,2,2),(1,0,1),(1,1,0),(1,1,1),(1,1,2),(1,2,1),(2,0,2),(2,1,1),(2,2,0),(2,2,2)]
NK = [12,96,36,96,96,384,288,288,36,288,36,72]
cnt, rep = {}, {}
for t in itertools.product(PTS, repeat=3):
    r = (rel(t[0],t[1]), rel(t[0],t[2]), rel(t[1],t[2])); cnt[r] = cnt.get(r,0)+1; rep.setdefault(r, t)
check('12 terminal classes with counts %s' % NK, sorted(cnt) == sorted(CL) and all(cnt[r] == n for r, n in zip(CL, NK)))
X = sp.symbols('x1:4'); Z = sp.symbols('z1:4')
def w(a, rr): return X[a] if rr == 0 else (sp.Integer(1) if rr == 1 else Z[a])
S = {r: sp.expand(sum(sp.Mul(*[w(a, rel(h, rep[r][a])) for a in range(3)]) for h in PTS)) for r in CL}
# class sums are well defined (independent of representative): rational test point, all 1728 triples
random.seed(7); val = {v: Fr(random.randint(1, 50), random.randint(1, 13)) for v in X + Z}
def wn(a, rr): return val[X[a]] if rr == 0 else (Fr(1) if rr == 1 else val[Z[a]])
Sv = {r: Fr(str(S[r].subs(val))) for r in CL}
check('star sums depend only on the relation class (all 1728 terminal triples)',
      all(sum((wn(0,rel(h,t[0]))*wn(1,rel(h,t[1]))*wn(2,rel(h,t[2])) for h in PTS), Fr(0)) ==
          Sv[(rel(t[0],t[1]), rel(t[0],t[2]), rel(t[1],t[2]))] for t in itertools.product(PTS, repeat=3)))

# ---------------- (b) Lemma A:  s_000 - s_r >= 0 on x_a = 1 + a_a (a_a >= 0), z_a = 1 - b_a (b_a in [0,1]) ----
A = sp.symbols('a1:4'); B = sp.symbols('b1:4')
sub = {X[i]: 1 + A[i] for i in range(3)}; sub.update({Z[i]: 1 - B[i] for i in range(3)})
def bernstein_nonneg(poly_b):
    """poly in b1,b2,b3 (sympy) -> all Bernstein coefficients on [0,1]^3 are >= 0"""
    P = sp.Poly(poly_b, *B); degs = [max(1, P.degree(v)) for v in B]
    coeffs = {m: Fr(str(c)) for m, c in P.terms()}
    for idx in itertools.product(*[range(d+1) for d in degs]):
        s = Fr(0)
        for m, c in coeffs.items():
            if all(m[i] <= idx[i] for i in range(3)):
                f = Fr(1)
                for i in range(3): f *= Fr(comb(idx[i], m[i]), comb(degs[i], m[i]))
                s += f*c
        if s < 0: return False
    return True
okA = True
for r in CL:
    d = sp.Poly(sp.expand((S[(0,0,0)] - S[r]).subs(sub)), *A)
    for mon, cf in d.terms():                    # group by monomial in a (a >= 0)
        if not bernstein_nonneg(sp.expand(cf)): okA = False; print('   negative Bernstein coefficient: class', r, 'a-monomial', mon)
check('Lemma A: s_000 >= s_r for all 12 classes whenever x_a >= 1 >= z_a >= 0 (each a-monomial coefficient has '
      'nonnegative Bernstein coefficients in b on [0,1]^3)', okA)

# ---------------- (c) target value ----------------
check('target lambda_eff = 23/200 - (9/40)/3 = 1/25', Fr(23,200) - Fr(9,40)/3 == Fr(1,25))
lam = lambda x, z: (x - z)/(x + 3*z + 8)
check('identity pi*x/d = lambda: (1 - z/x) * x/(x+3z+8) == (x-z)/(x+3z+8)',
      sp.simplify((1 - Z[0]/X[0])*X[0]/(X[0] + 3*Z[0] + 8) - (X[0]-Z[0])/(X[0]+3*Z[0]+8)) == 0)

# ---------------- (d) exhaustive check of the argument on random rational K4 instances ----------------
# vertices: 0 = h, 1,2,3 = terminals;  edges: arms (0,a), terminal edges (1,2),(1,3),(2,3)
EDGES = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def rand_cone():
    x = 1 + Fr(random.randint(0, 40), random.randint(1, 9)); z = Fr(random.randint(0, 12), 12)
    return (x, Fr(1), z)
def connected(u, v, open_edges):
    comp = {u}; ch = True
    while ch:
        ch = False
        for (a, b) in open_edges:
            if (a in comp) != (b in comp): comp |= {a, b}; ch = True
    return v in comp
def instance_check(wts, pair=(1,2)):
    a, b = pair; third = ({1,2,3} - {a, b}).pop()
    Ztot = Fr(0); P0 = Fr(0); P2 = Fr(0); Pconn = Fr(0); PE = Fr(0)
    # fix terminal 1 = (0,0) by group invariance (all relations are invariant under left translation)
    for lab in itertools.product(PTS, repeat=3):              # labels of h, t2, t3 ; t1 fixed
        L = {1: (0,0), 0: lab[0], 2: lab[1], 3: lab[2]}
        wt = Fr(1)
        for e, (u, v) in enumerate(EDGES): wt *= wts[e][rel(L[u], L[v])]
        if wt == 0: continue
        Ztot += wt
        rr = rel(L[a], L[b])
        if rr == 0: P0 += wt
        if rr == 2: P2 += wt
        if L[0] == L[a] == L[b]: PE += wt
        # FK: same-ray edges open independently with prob 1 - z/x
        same = [e for e, (u, v) in enumerate(EDGES) if L[u] == L[v]]
        pc = Fr(0)
        for k in range(len(same) + 1):
            for S_ in itertools.combinations(same, k):
                pr = Fr(1)
                for e in same:
                    pe = 1 - wts[e][2]/wts[e][0]
                    pr *= pe if e in S_ else (1 - pe)
                if connected(a, b, [EDGES[e] for e in S_]): pc += pr
        Pconn += wt*pc
    P0 /= Ztot; P2 /= Ztot; Pconn /= Ztot; PE /= Ztot
    xa, za = wts[a-1][0], wts[a-1][2]; xb, zb = wts[b-1][0], wts[b-1][2]
    ser = xa*xb/((xa+3*za+8)*(xb+3*zb+8))
    return dict(fk=(Pconn == P0 - P2/3), conn_ge=(Pconn >= (1-za/xa)*(1-zb/xb)*PE), E_ge=(PE >= ser),
                concl=(P0 - P2/3 >= lam(xa,za)*lam(xb,zb)), gap=float(P0 - P2/3 - lam(xa,za)*lam(xb,zb)))
random.seed(20261223)
res = []
for it in range(6):
    wts = [rand_cone() for _ in range(6)]
    for pair in [(1,2),(1,3),(2,3)]:
        res.append(instance_check(wts, pair))
check('FK identity P(conn) = P(r=0) - P(r=2)/3 (6 random rational K4 instances x 3 pairs, exhaustive)', all(r['fk'] for r in res))
check('(ii) P(conn) >= pi_a pi_b P(t_a = h = t_b) on the same instances', all(r['conn_ge'] for r in res))
check('(iii) P(t_a = h = t_b) >= x_a x_b/(d_a d_b) on the same instances', all(r['E_ge'] for r in res))
check('conclusion lambda_eff(ab) >= lambda_a lambda_b on the same instances (min gap %.3e)' % min(r['gap'] for r in res),
      all(r['concl'] for r in res))

# ---------------- (e) sharpness at the two stars of D.8.2 ----------------
for (x_, y_, z_) in [(30, 9, 6), (26, 11, 2)]:
    xx, zz = Fr(x_, y_), Fr(z_, y_)
    check('star (%d,%d,%d): every arm has lambda = 1/5, so lambda_a lambda_b = 1/25 (the bound is sharp)' % (x_, y_, z_),
          lam(xx, zz) == Fr(1,5))
print('RESULT: as stated' if not FAILS else 'RESULT: %d check(s) failed' % len(FAILS))
sys.exit(0 if not FAILS else 1)
