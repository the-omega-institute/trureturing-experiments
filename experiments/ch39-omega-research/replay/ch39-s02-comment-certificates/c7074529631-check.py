# Independent replay for note 7074529631 (how many signed distance readings determine a degree<=d source).
# Theorems are about an infinite positive spectrum; numerics below use the first N zeta heights with
# weights p=1/(S g^2) as a finite positive spectrum (the finite-dimensional arguments apply verbatim).
import mpmath as mp, sympy as sp, itertools, random
from math import comb
from flint import acb, arb, arb_series, ctx
mp.mp.dps = 90
random.seed(7)
# --- integral representation of the kernels
x, g, t = sp.symbols('x g t', positive=True)
k1 = sp.simplify(g**2*sp.integrate(t*sp.exp(-t*g), (t, x, sp.oo)))
k2 = sp.simplify(g**2/3*sp.integrate(t*(1+t*g)*sp.exp(-t*g), (t, x, sp.oo)))
assert sp.simplify(k1 - (1+x*g)*sp.exp(-x*g)) == 0
assert sp.simplify(k2 - (1+x*g+(x*g)**2/3)*sp.exp(-x*g)) == 0
print('OK g^2 int_x^oo t e^{-tg} = (1+xg)e^{-xg};  g^2/3 int_x^oo t(1+tg)e^{-tg} = q(xg)')
q = lambda s: (1+s+s*s/3)*mp.exp(-s)
kers = {'exp': lambda s: mp.exp(-s), 'lin': lambda s: (1+s)*mp.exp(-s), 'q': q}
# --- strict sign of kernel determinants
cnt = 0
for n in range(1, 7):
    for trial in range(40):
        xs = sorted(mp.mpf(random.uniform(0.02, 3)) for _ in range(n))
        gs = sorted(mp.mpf(random.uniform(0.1, 40)) for _ in range(n))
        for name, K in kers.items():
            d = mp.det(mp.matrix([[K(xi*gj) for gj in gs] for xi in xs]))
            assert d != 0 and mp.sign(d) == (-1)**(n*(n-1)//2), (n, name, d)
            cnt += 1
print('OK %d random kernel determinants (n<=6, three kernels) have sign (-1)^{n(n-1)/2}' % cnt)

# --- finite positive spectrum from zeta zeros
ctx.prec = 300
sser = arb_series([arb(1)/2, 1], 3)
xi = sser*(sser-1)/2*(-sser*arb.pi().log()/2).exp()*(sser/2).gamma()*sser.zeta()
S = mp.mpf((xi[2]/xi[0]).mid().str(80, radius=False))
G = [mp.mpf(z.imag.mid().str(80, radius=False)) for z in acb.zeta_zeros(1, 300)]
Pw = [1/(S*h*h) for h in G]
def F(coef, xx):  # coef = [1, a1, ..., ad]; F_P(x) = 1 - sum p P(g^2)^2 q(x g)
    return 1 - mp.fsum(p*mp.polyval(coef[::-1], h*h)**2*q(xx*h) for p, h in zip(Pw, G))
def Amat(xs, n):
    return mp.matrix([[mp.fsum(p*q(xx*h)*h**(2*k) for p, h in zip(Pw, G)) for k in range(1, n+1)] for xx in xs])

# --- sufficiency: 2d distances, A nonsingular with sign of Cauchy-Binet, recover P
for d in (1, 2, 3):
    xs = sorted(mp.mpf(random.uniform(0.05, 0.4)) for _ in range(2*d))
    A = Amat(xs, 2*d); dA = mp.det(A)
    assert dA != 0 and mp.sign(dA) == (-1)**((2*d)*(2*d-1)//2)
    coef = [mp.mpf(1)] + [mp.mpf(random.uniform(-1, 1))*mp.mpf(10)**(-3*k) for k in range(1, d+1)]
    data = mp.matrix([F(coef, xx) - F([1], xx) for xx in xs])
    c2 = mp.lu_solve(A, -data)        # coefficients of P^2-1 on t..t^{2d}
    # recover P from P^2 by power-series square root with P(0)=1
    sq = [mp.mpf(1)] + [c2[i] for i in range(2*d)]
    rec = [mp.mpf(1)]
    for k in range(1, d+1):
        rec.append((sq[k] - mp.fsum(rec[i]*rec[k-i] for i in range(1, k)))/2)
    errc = max(abs(rec[k]-coef[k])/abs(coef[k]) for k in range(1, d+1))
    print('d=%d: det A sign ok (%s), relative recovery error %s' % (d, mp.nstr(dA, 5), mp.nstr(errc, 5)))
    assert errc < mp.mpf(10)**-30
print('OK sufficiency: 2d distances recover P exactly (finite-spectrum model)')

# --- necessity: 2d-1 distances admit two sources; build them as in the note, d=2 and d=3
for d in (2, 3):
    m = 2*d - 1
    xs = sorted(mp.mpf(random.uniform(0.05, 0.4)) for _ in range(m))
    A = Amat(xs, 2*d)  # m x 2d
    # null vector: fix last coefficient 1
    sub = mp.matrix([[A[i, j] for j in range(m)] for i in range(m)])
    rhs = mp.matrix([-A[i, m] for i in range(m)])
    sol = mp.lu_solve(sub, rhs)
    Dc = [mp.mpf(0)] + [sol[i] for i in range(m)] + [mp.mpf(1)]   # D(t)=sum Dc[k] t^k
    roots = mp.polyroots(Dc[::-1], maxsteps=400, extraprec=400)
    pos = sorted([mp.re(r) for r in roots if abs(mp.im(r)) < mp.mpf(10)**-40 and mp.re(r) > mp.mpf(10)**-40])
    assert len(pos) == m, roots
    # sign changes of D(g^2) along the spectrum
    sg = [mp.sign(mp.polyval(Dc[::-1], h*h)) for h in G]
    ch = sum(1 for a, b in zip(sg, sg[1:]) if a*b < 0)
    print('d=%d: null D has %d positive roots %s; sign changes on spectrum: %d' % (d, len(pos), [mp.nstr(r, 6) for r in pos], ch))
    assert ch >= m
    # split: B has root 0 and d-1 positive roots; C has d positive roots with C(0)=2; BC=D
    Croots = pos[:d]; Broots = pos[d:]
    Cpoly = mp.mpf(2)
    Cc = [mp.mpf(1)]
    for r in Croots: Cc = [a - r*b for a, b in zip([0]+Cc, Cc+[0])]  # multiply by (t - r)
    Cc = [c*2/Cc[0] for c in Cc]
    Bc = [mp.mpf(0), mp.mpf(1)]
    for r in Broots: Bc = [a - r*b for a, b in zip([0]+Bc, Bc+[0])]
    lead = Dc[-1]/(Cc[-1]*Bc[-1]); Bc = [b*lead for b in Bc]
    Pc = [(a+b)/2 for a, b in zip(Cc, Bc)]; Qc = [(a-b)/2 for a, b in zip(Cc, Bc)]
    assert Pc[0] == 1 and Qc[0] == 1
    diffs = [abs(F(Pc, xx) - F(Qc, xx)) for xx in xs]
    y = mp.mpf('0.6'); dy = F(Pc, y) - F(Qc, y)
    print('   P=%s\n   P~=%s\n   max |F_P-F_P~| at the %d distances = %s ; at x=0.6: %s' % ([mp.nstr(c, 6) for c in Pc], [mp.nstr(c, 6) for c in Qc], m, mp.nstr(max(diffs), 5), mp.nstr(dy, 6)))
    assert max(diffs) < mp.mpf(10)**-40 and abs(dy) > mp.mpf(10)**-12
print('OK necessity: two distinct normalized real sources agree exactly on 2d-1 signed readings')

# --- unsigned readings: 2d-point failing layout for d=2 (P_pm = L +- a K)
d = 2; m = 3
xs = [mp.mpf('0.08'), mp.mpf('0.15'), mp.mpf('0.25')]
A = Amat(xs, 4)
sub = mp.matrix([[A[i, j] for j in range(3)] for i in range(3)]); sol = mp.lu_solve(sub, mp.matrix([-A[i, 3] for i in range(3)]))
Dc = [mp.mpf(0)] + [sol[i] for i in range(3)] + [mp.mpf(1)]
pos = sorted([mp.re(r) for r in mp.polyroots(Dc[::-1], maxsteps=400, extraprec=400) if mp.re(r) > mp.mpf(10)**-40])
Cc = [mp.mpf(1)]
for r in pos[:2]: Cc = [a - r*b for a, b in zip([0]+Cc, Cc+[0])]
Cc = [c*2/Cc[0] for c in Cc]
Bc = [mp.mpf(0), mp.mpf(1)]
for r in pos[2:]: Bc = [a - r*b for a, b in zip([0]+Bc, Bc+[0])]
Lc = [c/2 for c in Cc]; Kc = [b/2 for b in Bc]
y = mp.mpf('0.8')
FL = F(Lc, y); assert FL > 0
K2 = mp.fsum(p*mp.polyval(Kc[::-1], h*h)**2*q(y*h) for p, h in zip(Pw, G))
a = mp.sqrt(FL/K2)
Pp = [l + a*k for l, k in zip(Lc, Kc)]; Pm = [l - a*k for l, k in zip(Lc, Kc)]
same = max(abs(F(Pp, xx) - F(Pm, xx)) for xx in xs)
fp, fm = F(Pp, y), F(Pm, y)
print('unsigned d=2: max signed diff on 3 distances %s; at 4th distance F+=%s F-=%s' % (mp.nstr(same, 5), mp.nstr(fp, 10), mp.nstr(fm, 10)))
assert same < mp.mpf(10)**-40 and abs(fp + fm) < mp.mpf(10)**-40 and abs(fp) > mp.mpf(10)**-6
print('OK a 2d-point layout fails for |readings| (opposite signs at the extra distance)')

# --- d=1 unsigned two-distance failure; also r(x)=U/V increasing
def UV(xx):
    return (mp.fsum(p*h**2*q(xx*h) for p, h in zip(Pw, G)), mp.fsum(p*h**4*q(xx*h) for p, h in zip(Pw, G)))
xx, yy = mp.mpf('0.07'), mp.mpf('0.2')
(Ux, Vx), (Uy, Vy) = UV(xx), UV(yy)
assert Uy/Vy > Ux/Vx > 0
c0 = -Ux/Vx
F1 = lambda c, z: F([1, c], z)
assert F1(c0, yy) > F1(0, yy) > 0
a = mp.sqrt(F1(c0, yy)/Vy)
print('d=1: F(c+,x)-F(c-,x)=%s, F(c+,y)+F(c-,y)=%s, F(c+,y)=%s' % (mp.nstr(F1(c0+a, xx)-F1(c0-a, xx), 5), mp.nstr(F1(c0+a, yy)+F1(c0-a, yy), 5), mp.nstr(F1(c0+a, yy), 8)))
assert abs(F1(c0+a, xx)-F1(c0-a, xx)) < mp.mpf(10)**-50 and abs(F1(c0+a, yy)+F1(c0-a, yy)) < mp.mpf(10)**-50
rs = [ (lambda u: u[0]/u[1])(UV(mp.mpf(z))) for z in ('0.03','0.06','0.1','0.2','0.4','0.8')]
assert all(a < b for a, b in zip(rs, rs[1:]))
print('OK d=1 two-distance |reading| failure; U/V increasing in x')

# --- stability bound pieces: |a_k| <= C(n,k) M(L); M(D) <= ||D||_2; M(P+Q) >= |value at 0|
def mahler(c):
    r = mp.polyroots(c[::-1], maxsteps=300, extraprec=300) if len(c) > 1 else []
    v = abs(c[-1])
    for z in r: v *= max(1, abs(z))
    return v
for trial in range(200):
    n = random.randint(1, 6)
    c = [mp.mpf(random.gauss(0, 1)) for _ in range(n+1)]
    M = mahler(c)
    assert all(abs(c[k]) <= comb(n, k)*M*(1+mp.mpf(10)**-30) for k in range(n+1))
    assert M <= mp.sqrt(mp.fsum(v*v for v in c))*(1+mp.mpf(10)**-30)
    assert M >= abs(c[0])*(1-mp.mpf(10)**-30)
print('OK coefficient/Mahler/Landau inequalities on 200 random polynomials')
# full stability inequality for random P,Q with d=2,3
for d in (2, 3):
    xs = sorted(mp.mpf(random.uniform(0.05, 0.4)) for _ in range(2*d))
    W = Amat(xs, 2*d)
    smin = min(mp.svd_r(W, compute_uv=False))
    for trial in range(10):
        Pc = [mp.mpf(1)] + [mp.mpf(random.uniform(-1, 1))*mp.mpf(10)**(-2*k) for k in range(1, d+1)]
        Qc = [mp.mpf(1)] + [mp.mpf(random.uniform(-1, 1))*mp.mpf(10)**(-2*k) for k in range(1, d+1)]
        lhs = mp.sqrt(mp.fsum((a-b)**2 for a, b in zip(Pc, Qc)))
        rhs = mp.sqrt(comb(2*d-2, d-1))/(2*smin)*mp.sqrt(mp.fsum((F(Pc, z)-F(Qc, z))**2 for z in xs))
        assert lhs <= rhs
    print('d=%d: stability bound holds on 10 random pairs (sigma_min=%s)' % (d, mp.nstr(smin, 5)))
print('ALL CHECKS PASSED')
