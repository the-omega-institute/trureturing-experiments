# Independent replay for note 7073579437 (static exchange kernel, triplet splitting F(x)).
import sympy as sp, mpmath as mp
from flint import arb, acb, arb_series, ctx
ctx.prec = 200
print('--- symbolic checks')
R, mu, r, s, M, g = sp.symbols('R mu r s M gamma', positive=True)
def Bop(G): return sp.simplify(sp.diff(G, R, 2) - sp.diff(G, R)/R)
q = (1 + s + s**2/3)*sp.exp(-s); f = 1 - q
assert sp.simplify(Bop(1/R) - 3/R**3) == 0
assert sp.simplify(Bop(sp.exp(-mu*R)/R) - 3/R**3*q.subs(s, mu*R)) == 0
print('OK B[1/R]=3/R^3, B[e^{-mu R}/R]=3/R^3 q(mu R)  => B = 3r/(4 pi R^3) * sum p f(gamma x) when sum p = 1')
# Hessian of radial function in 3D
x1,x2,x3 = sp.symbols('x1 x2 x3', real=True); Rr = sp.sqrt(x1**2+x2**2+x3**2)
Gf = sp.exp(-2*Rr)/Rr; X=[x1,x2,x3]
Hs = sp.Matrix(3,3,lambda i,j: sp.diff(Gf, X[i], X[j]))
Gp = sp.diff(sp.exp(-2*R)/R, R); Gpp = sp.diff(Gp, R)
pt = {x1:sp.Rational(1,3), x2:sp.Rational(2,5), x3:sp.Rational(-1,2)}
Rv = Rr.subs(pt); n = sp.Matrix([pt[x1],pt[x2],pt[x3]])/Rv
pred = (Gp/R).subs(R,Rv)*sp.eye(3) + (Gpp - Gp/R).subs(R,Rv)*n*n.T
assert all(abs(sp.N((Hs.subs(pt)-pred)[i], 30)) < 1e-25 for i in range(9))
print('OK radial Hessian = (G\'/R) I + (G\'\'-G\'/R) n n^T')
assert sp.simplify(sp.diff(f, s) - s*(s+1)*sp.exp(-s)/3) == 0
assert f.subs(s,0) == 0 and sp.limit(f, s, sp.oo) == 1
assert sp.simplify(sp.series(f, s, 0, 3).removeO() - s**2/6) == 0
print("OK f(0)=0, f(oo)=1, f'(s)=s(s+1)e^{-s}/3, f ~ s^2/6")
expr = 4 - s**2*(s+1)/(s**2+3*s+3)
assert sp.simplify(sp.diff(s**2*(s+1)/(s**2+3*s+3), s)) .subs(s,6) > 0
num = sp.factor(sp.together(expr)); print('4 - s^2(s+1)/(s^2+3s+3) =', num, ' at s=6:', expr.subs(s,6))
assert expr.subs(s,6) < 0
# numerator -s^3+3s^2+12s+12 is decreasing for s>=6 (derivative -3s^2+6s+12<0) and negative at 6
assert sp.diff(-s**3+3*s**2+12*s+12, s).subs(s,6) < 0 and sp.solve(sp.diff(-s**3+3*s**2+12*s+12,s), s)[-1] < 6
print('OK gamma*dlog[(1+c g^2)^2 q(x g)]/dg <= 4 - s^2(s+1)/(s^2+3s+3) < 0 for s>=6')
# Mellin: int_0^oo s^{q-2} f(s) ds = Gamma(q+1)(q+2)/(3(1-q)) for -1<q<1
mp.mp.dps = 50
fm = lambda t: -mp.expm1(-t) - (t + t*t/3)*mp.exp(-t)
for qq in [mp.mpf('-0.7'), mp.mpf('-0.2'), 0, mp.mpf('0.4'), mp.mpf('0.9')]:
    val = mp.quad(lambda t: t**(qq-2)*fm(t), [0, mp.mpf('1e-6'), mp.mpf('1e-3'), 1, 10]) + mp.mpf(10)**(qq-1)/(1-qq) - mp.quad(lambda t: t**(qq-2)*(1+t+t*t/3)*mp.exp(-t), [10, 50, mp.inf])
    rhs = mp.gamma(qq+1)*(qq+2)/(3*(1-qq))
    print('  Mellin q=%s: quad=%s formula=%s' % (qq, mp.nstr(val,20), mp.nstr(rhs,20)))
    assert abs(val - rhs) < mp.mpf(10)**-12*abs(rhs)
Q = sp.symbols('q')
I = sp.gamma(Q+1)*(Q+2)/(3*(1-Q))
I0 = sp.simplify(I.subs(Q,0)); I1 = sp.simplify(sp.diff(I,Q).subs(Q,0))
assert I0 == sp.Rational(2,3) and sp.simplify(I1 - sp.Rational(2,3)*(sp.Rational(3,2)-sp.EulerGamma)) == 0
print('OK I(0)=2/3, I\'(0)=(2/3)(3/2-gamma_E) => F(x) ~ x/(3 pi S)[log(1/x)-log(2pi)+3/2-gamma_E]')

print('--- arithmetic spectrum (Arb)')
sser = arb_series([arb(1)/2, 1], 3)
xi = sser*(sser-1)/2*(-sser*arb.pi().log()/2).exp()*(sser/2).gamma()*sser.zeta()
S = xi[2]/xi[0]          # xi''(1/2)/2 / xi(1/2) = xi''/(2 xi)
print('S =', S.str(25))
# independent mpmath cross-check of S
mp.mp.dps = 40
xim = lambda z: z*(z-1)/2*mp.pi**(-z/2)*mp.gamma(z/2)*mp.zeta(z)
Sm = mp.diff(xim, mp.mpf(1)/2, 2)/(2*xim(mp.mpf(1)/2))
print('S (mpmath diff) =', mp.nstr(Sm, 25)); assert abs(Sm - float(S.mid())) < 1e-15
# identity S = (2 + gamma_E - log 4 pi)/2 - sum ... not needed; check S vs sum 1/gamma^2 of zeros + tail
N = 1500
H = [z.imag for z in acb.zeta_zeros(1, N)]
assert all(H[i] < H[i+1] for i in range(N-1))  # distinct heights (simple in this range)
P = [1/(S*h*h) for h in H]
mass = sum(P); tailmass = 1 - mass
print('sum_{k<=%d} p_k =' % N, mass.str(20), ' tail mass =', tailmass.str(10))
assert tailmass > 0 and tailmass < arb('0.03')

def qa(t): return (1 + t + t*t/3)*(-t).exp()
def Fbounds(x, w=None):
    """rigorous [lo, hi] for F(x)=1-sum p w q(x g); requires w q decreasing in g past g_N"""
    ws = w if w else [arb(1)]*N
    terms = sum(p*wi*qa(x*h) for p,wi,h in zip(P,ws,H))
    hi = 1 - terms
    lo = hi - tailmass*ws[-1]*qa(x*H[-1])
    return lo, hi
a, b = arb('0.0511674095'), arb('0.0511674100')
la, ha = Fbounds(a); lb, hb = Fbounds(b)
print('F(0.0511674095) in [%s, %s]; F(0.0511674100) in [%s, %s]' % (la.str(15), ha.str(15), lb.str(15), hb.str(15)))
assert ha < arb('0.5') < lb
print('OK half-value MR_1/2 in (0.0511674095, 0.0511674100)')
# bisection for a tighter bracket
lo_, hi_ = arb('0.0511674095'), arb('0.0511674100')
for _ in range(10):
    m = (lo_+hi_)/2
    l, h = Fbounds(m)
    if h < 0.5: lo_ = m
    elif l > 0.5: hi_ = m
    else: break
print('tighter bracket MR_1/2 in', lo_.str(15), hi_.str(15))
l2, _ = Fbounds(2*a); _, h2 = Fbounds(2*b)
print('F(2 MR_1/2) in [%s, %s]' % (l2.str(15), h2.str(15)))
assert arb('0.70732674') < l2 and h2 < arb('0.70732676')
print('OK 0.70732674 < F(2 MR_1/2) < 0.70732676')

# single mass: f(s)=1/2
fa = lambda t: 1 - qa(t)
a1, b1 = arb('2.33025619215'), arb('2.33025619216')
assert fa(a1) < arb('0.5') < fa(b1)
print('single mass: f(2.33025619215)=%s f(2.33025619216)=%s ; f(2a)=%s f(2b)=%s' % (fa(a1).str(15), fa(b1).str(15), fa(2*a1).str(12), fa(2*b1).str(12)))
assert arb('0.87793915') < fa(2*a1) and fa(2*b1) < arb('0.87793917')
print('OK single-mass half-value and doubled-distance value 0.87793915..0.87793917')

# short-distance asymptotic (heuristic numeric: tail estimated by smooth Riemann-von Mangoldt density)
mp.mp.dps = 30
Sf = mp.mpf(S.mid().str(30, radius=False)); Hm = [mp.mpf(h.mid().str(30, radius=False)) for h in H]
def Fnum(x):
    x = mp.mpf(x)
    tot = mp.fsum(mp.mpf(1)/(Sf*h*h)*(1 - (1+x*h+(x*h)**2/3)*mp.exp(-x*h)) for h in Hm)
    T = (Hm[-1]+Hm[-2])/2
    tail = mp.quad(lambda t: (1 - (1+x*t+(x*t)**2/3)*mp.exp(-x*t))/(Sf*t*t)*mp.log(t/(2*mp.pi))/(2*mp.pi), [T, 10*T, mp.inf])
    return tot + tail
print('  x      F(x)        main term     (F-main)/(x^2 log(1/x))')
for x in ['0.04','0.02','0.01','0.005']:
    x = mp.mpf(x); Fx = Fnum(x)
    main = x/(3*mp.pi*Sf)*(mp.log(1/x) - mp.log(2*mp.pi) + mp.mpf(3)/2 - mp.euler)
    print('  %s %s %s %s' % (mp.nstr(x,4), mp.nstr(Fx,12), mp.nstr(main,12), mp.nstr((Fx-main)/(x*x*mp.log(1/x)),8)))
print('(heuristic) ratio stays bounded, consistent with O(x^2 log(1/x))')

# ell M = 0.01 node
c = arb('0.0001')
Wt = [(1 + c*h*h)**2 for h in H]
xa, xb = arb('0.0297945'), arb('0.0297947')
assert xa*H[-1] >= 6
la, ha = Fbounds(xa, Wt); lb, hb = Fbounds(xb, Wt)
print('F_ell(0.0297945) in [%s,%s]; F_ell(0.0297947) in [%s,%s]' % (la.str(8), ha.str(8), lb.str(8), hb.str(8)))
assert ha < 0 < lb
print('OK ell M=0.01: unique zero MR_* in (0.0297945, 0.0297947)')

# finite non-contact weight forces P=1: term p*P(g^2)^2 ~ g^{4 deg P - 2}; check deg 1 terms do not tend to 0
t1 = [ (P[k]*(1+H[k]**2)**2).mid() for k in (0, 99, 999)]
print('p_k (1+g_k^2)^2 at k=1,100,1000 (must not ->0):', [x.str(6, radius=False) for x in t1])
assert t1[2] > t1[1] > t1[0]
print('ALL CHECKS PASSED')
