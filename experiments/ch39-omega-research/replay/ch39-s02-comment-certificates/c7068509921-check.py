# Independent replay for note 7068509921 (finite exact sampling: identifiability threshold m <= K).
import itertools, random, sys
import sympy as sp
from fractions import Fraction as Fr
ok = True
def check(c, msg):
    global ok
    print(("PASS " if c else "FAIL ") + msg, flush=True)
    ok &= bool(c)
random.seed(20261215)
u = sp.symbols('u')

# 1. Every square submatrix of A_ij = (u_i+b_j)^{-2} (distinct u_i>=0, distinct b_j>0) is invertible
bad = 0; tested = 0
for trial in range(60):
    K = random.randint(1, 5); m = random.randint(1, 6)
    us = sorted(random.sample(range(0, 60), K)); us = [Fr(x, random.randint(1, 4)) for x in us]
    us = sorted(set(us)); K = len(us)
    bs = sorted(set(Fr(random.randint(1, 400), random.randint(1, 7)) for _ in range(m))); m = len(bs)
    A = sp.Matrix(K, m, lambda i, j: sp.Rational(1)/(sp.Rational(us[i].numerator, us[i].denominator)+sp.Rational(bs[j].numerator, bs[j].denominator))**2)
    for k in range(1, min(K, m)+1):
        for R in itertools.combinations(range(K), k):
            for C in itertools.combinations(range(m), k):
                tested += 1
                if A.extract(list(R), list(C)).det() == 0: bad += 1
check(bad == 0, f"all {tested} square submatrices of random A matrices are nonsingular (exact rationals)")

# 1b. the stronger zero-count lemma, s=2 and s=3, checked by exact real-root counting of the numerator
def zero_count(cs, bs, s):
    num = sum(c*sp.prod([(u+b)**s for b2, _ in zip(bs, bs) for b in [b2] if b != bj]) for c, bj in zip(cs, bs))
    num = sp.Poly(sp.expand(num), u)
    if num.is_zero: return None
    return len([r for r in sp.real_roots(num) if r >= 0 and len(set(sp.real_roots(num))) > 0])
viol = 0; n = 0
for trial in range(80):
    r = random.randint(1, 4); s = random.choice([2, 3])
    bs = [sp.Rational(x) for x in random.sample(range(1, 30), r)]
    # build c so that the sum vanishes at r-1 prescribed nodes (maximal), then also random c
    cs = [sp.Rational(random.randint(-9, 9)) for _ in range(r)]
    if all(c == 0 for c in cs): continue
    num = sp.Poly(sp.expand(sum(c*sp.prod([(u+b)**s for b in bs if b != bj]) for c, bj in zip(cs, bs))), u)
    if num.is_zero: continue
    roots = set(rt for rt in sp.real_roots(num) if rt >= 0)
    n += 1
    if len(roots) > r-1: viol += 1
# maximal configurations: kernel of (r-1) x r matrix gives exactly r-1 zeros, never r
for trial in range(30):
    r = random.randint(2, 4)
    bs = [sp.Rational(x) for x in random.sample(range(1, 30), r)]
    nodes = [sp.Rational(x) for x in random.sample(range(0, 25), r-1)]
    A = sp.Matrix(r-1, r, lambda i, j: 1/(nodes[i]+bs[j])**2)
    c = A.nullspace()[0]
    num = sp.Poly(sp.expand(sum(c[j]*sp.prod([(u+b)**2 for b in bs if b != bs[j]]) for j in range(r))), u)
    roots = set(rt for rt in sp.real_roots(num) if rt >= 0)
    n += 1
    if len(roots) != r-1: viol += 1
check(viol == 0, f"zero-count lemma (<= r-1 nonnegative zeros) holds in {n} exact tests, attained in maximal cases")

# 2. Construction with zeta-like data: K nodes including 0, m = K+1 atoms near gamma_n^2
gam = [sp.Rational(s) for s in ('14.134725', '21.022040', '25.010858', '30.424876', '32.935062')]
bs = [g*g for g in gam]                       # m = 5 atoms
nodes = [sp.Rational(0), sp.Rational(3), sp.Rational(10), sp.Rational(50)]   # K = 4
K, m = len(nodes), len(bs)
A = sp.Matrix(K, m, lambda i, j: 1/(nodes[i]+bs[j])**2)
check(A.rank() == K, f"rank A = K = {K}, so ker A has dimension m-K = {m-K}")
c = A.nullspace()[0]; c = c/c[0]*(-1)       # choose c_1 < 0 to lower the first ordinate
check(all(ci != 0 for ci in c), f"kernel vector has every component nonzero: {[float(ci) for ci in c]}")
P = sp.prod([u+b for b in bs])
# partial-fraction uniqueness Q/P = 1 + sum c_j/(u+b_j) for a random monic Q
Qr = sp.expand(P + sum(sp.Rational(j+1, 3)*u**j for j in range(m)))
cj = [sp.simplify((Qr/P - 1)*(u+b)).subs(u, -b) for b in bs]
check(sp.simplify(Qr/P - 1 - sum(cc/(u+b) for cc, b in zip(cj, bs))) == 0, "monic Q of same degree: Q/P = 1 + sum c_j/(u+b_j)")
R = sp.prod([u+sp.Rational(k*k+1000) for k in range(3)])     # a fixed 'rest of spectrum'
read = lambda Poly, x: (sp.diff(Poly, u)/Poly).subs(u, x)
for tval in (sp.Rational(1, 10**6), sp.Rational(1, 10**4), sp.Rational(1, 3)):
    Qt = sp.expand(P + tval*sum(c[j]*sp.cancel(P/(u+bs[j])) for j in range(m)))
    same = all(sp.simplify(read(R*Qt, x) - read(R*P, x)) == 0 for x in nodes)
    roots = sp.Poly(Qt, u).nroots(n=40)
    real_neg = all(abs(sp.im(r)) < 1e-30 and sp.re(r) < 0 for r in roots)
    check(same, f"t={tval}: readings (R Q_t)'/(R Q_t) = (R P)'/(R P) exactly at all {K} nodes incl. 0 (so S = L(0) unchanged)")
    if real_neg:
        newb = sorted(-sp.re(r) for r in roots)
        print(f"     t={tval}: roots real negative, new atoms {[float(x) for x in newb]} vs old {[float(b) for b in bs]}")
    else:
        print(f"     t={tval}: roots not all real negative (t too large for local statement)")
# derivative b_j'(0) = c_j via small t
eps = sp.Rational(1, 10**12)
Qe = sp.expand(P + eps*sum(c[j]*sp.cancel(P/(u+bs[j])) for j in range(m)))
ro = sorted([-sp.re(r) for r in sp.Poly(Qe, u).nroots(n=60)])
der = [(ro[j]-bs[j])/eps for j in range(m)]
check(all(abs(der[j]-c[j]) < 1e-6*abs(c[j]) for j in range(m)), f"b_j'(0) = c_j: {[float(d) for d in der]}")
check(ro[0] < bs[0], f"first ordinate lowered: {float(ro[0])} < {float(bs[0])}")
# m <= K: A has full column rank, so only c = 0
A2 = A[:, :K]
check(A2.rank() == K, "m = K: A square nonsingular -> unique (Q = P)")
print("ALL OK" if ok else "SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
