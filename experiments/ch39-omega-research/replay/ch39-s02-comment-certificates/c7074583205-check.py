# Independent replay for note 7074583205 (finite exact readings matched by strictly positive higher-degree sources;
# short-distance asymptotics identifying degree and mass scale).
import mpmath as mp, sympy as sp, random
from flint import acb, arb, arb_series, ctx
random.seed(3)
# --- I_k and b_k
s, k = sp.symbols('s k', positive=True)
q = (1+s+s**2/3)*sp.exp(-s)
Ik = sp.simplify(sp.integrate(s**(k-1)*q, (s, 0, sp.oo), conds='none'))
assert sp.simplify(sp.gammasimp(Ik - sp.gamma(k)*(k+1)*(k+3)/3)) == 0
dlog = sp.simplify(sp.diff(sp.log(sp.gamma(k)*(k+1)*(k+3)/3), k))
assert sp.simplify(dlog - (sp.polygamma(0, k) + 1/(k+1) + 1/(k+3))) == 0
print('OK I_k = Gamma(k)(k+1)(k+3)/3, dI_k/dk / I_k = psi(k)+1/(k+1)+1/(k+3)')
mp.mp.dps = 40
for kk in (3, 7, 11):
    num = mp.quad(lambda u: u**(kk-1)*(1+u+u*u/3)*mp.exp(-u)*mp.log(u), [0, 1, 10, 50, mp.inf])
    Ikv = mp.gamma(kk)*(kk+1)*(kk+3)/3
    assert abs(num/Ikv - (mp.digamma(kk)+mp.mpf(1)/(kk+1)+mp.mpf(1)/(kk+3))) < mp.mpf(10)**-25
print('OK int s^{k-1} q log s = I_k (psi(k)+1/(k+1)+1/(k+3)) for k=3,7,11 (quadrature)')
# substitution x = beta*rho in the asymptotic: x^{-k}[log(1/x) - log 2pi + I'/I] = beta^{-k} rho^{-k}[log(1/rho)+b_k-log beta]
rho, beta = sp.symbols('rho beta', positive=True)
lhs = (beta*rho)**(-k)*(sp.log(1/(beta*rho)) - sp.log(2*sp.pi) + dlog)
bk = sp.polygamma(0, k) + 1/(k+1) + 1/(k+3) - sp.log(2*sp.pi)
rhs = beta**(-k)*rho**(-k)*(sp.log(1/rho) + bk - sp.log(beta))
assert sp.simplify(sp.expand_log(lhs - rhs, force=True)) == 0
print('OK constants C=a_d^2 I_k/(2 pi S beta^k), b_k = psi(k)+1/(k+1)+1/(k+3)-log(2pi)')

# --- spectrum
ctx.prec = 300
sser = arb_series([arb(1)/2, 1], 3)
xi = sser*(sser-1)/2*(-sser*arb.pi().log()/2).exp()*(sser/2).gamma()*sser.zeta()
mp.mp.dps = 80
S = mp.mpf((xi[2]/xi[0]).mid().str(80, radius=False))
G = [mp.mpf(z.imag.mid().str(60, radius=False)) for z in acb.zeta_zeros(1, 1500)]
Pw = [1/(S*h*h) for h in G]
qf = lambda u: (1+u+u*u/3)*mp.exp(-u)
G300, P300 = G[:300], Pw[:300]   # finite positive spectrum model for the implicit-function construction
def F(coef, x, GG=G300, PP=P300):
    return 1 - mp.fsum(p*mp.polyval(coef[::-1], h*h)**2*qf(x*h) for p, h in zip(PP, GG))

# --- implicit-function family: m readings equal to P=1, degree m+1, positive on t>=0
for m in (1, 2, 3):
    xs = sorted(mp.mpf(random.uniform(0.06, 0.4)) for _ in range(m))
    base = [F([1], x) for x in xs]
    J = mp.matrix([[-2*mp.fsum(p*qf(x*h)*h**(2*kk) for p, h in zip(P300, G300)) for kk in range(1, m+1)] for x in xs])
    assert mp.det(J) != 0
    zs = []
    e = 2
    while len(zs) < 3 and e < 60:
        delta = mp.mpf(10)**(-e); e += 1
        a = mp.matrix(m, 1)
        ok = True
        for it in range(80):   # Newton on the m readings
            coef = [mp.mpf(1)] + [a[i] for i in range(m)] + [delta]
            r = mp.matrix([F(coef, x) - b for x, b in zip(xs, base)])
            if mp.norm(r) < mp.mpf(10)**-70: break
            Jc = mp.matrix([[-2*mp.fsum(p*qf(x*h)*mp.polyval(coef[::-1], h*h)*h**(2*kk) for p, h in zip(P300, G300)) for kk in range(1, m+1)] for x in xs])
            a = a - mp.lu_solve(Jc, r)
        coef = [mp.mpf(1)] + [a[i] for i in range(m)] + [delta]
        res = max(abs(F(coef, x) - b) for x, b in zip(xs, base))
        if res > mp.mpf(10)**-60: continue
        crit = [mp.re(z) for z in mp.polyroots([c*(i) for i, c in enumerate(coef)][1:][::-1], maxsteps=400, extraprec=400) if abs(mp.im(z)) < mp.mpf(10)**-30 and mp.re(z) > 0]
        minP = min([mp.polyval(coef[::-1], t) for t in crit + [mp.mpf(0)]])
        if minP <= 0:
            print('m=%d delta=%s: Newton converged but P not positive (min %s) -> smaller delta' % (m, mp.nstr(delta,3), mp.nstr(minP,6)))
            continue
        lo, hi = mp.mpf(10)**-12, xs[0]
        if not (F(coef, lo) < 0 < F(coef, hi)):
            print('m=%d delta=%s: positive source, but finite 300-point model has no crossing above 1e-12 (truncation artefact)' % (m, mp.nstr(delta,3)))
            break
        for _ in range(200):
            mid = (lo+hi)/2
            if F(coef, mid) < 0: lo = mid
            else: hi = mid
        xz = lo
        print('m=%d delta=%s: reading residual %s, min_{t>=0} P = %s, a=%s, zero-splitting x = %s (min x_i = %s)' % (m, mp.nstr(delta, 3), mp.nstr(res, 3), mp.nstr(minP, 12), [mp.nstr(a[i],6) for i in range(m)], mp.nstr(xz, 8), mp.nstr(xs[0], 6)))
        assert xz < xs[0]
        zs.append(xz)
    assert len(zs) >= 2 and all(u > v for u, v in zip(zs, zs[1:]))
print('OK degree m+1 sources, strictly positive on t>=0, reproduce m exact baseline readings; zero crossing lies inside the sampled range and moves to 0 as delta->0')

# --- short-distance asymptotics, d=1 (k=3), P=1+a t  (heuristic: zeros + smooth Riemann-von Mangoldt tail)
a = mp.mpf('0.7')
T = (G[-1] + G[-2])/2
def one_minus_F(x):
    body = mp.fsum(p*(1+a*h*h)**2*qf(x*h) for p, h in zip(Pw, G))
    tail = mp.quad(lambda t: (1+a*t*t)**2*qf(x*t)/(S*t*t)*mp.log(t/(2*mp.pi))/(2*mp.pi), [T, 3*T, 10*T, mp.inf])
    return body + tail
k3 = 3; I3 = mp.gamma(k3)*(k3+1)*(k3+3)/3; b3 = mp.digamma(k3)+mp.mpf(1)/(k3+1)+mp.mpf(1)/(k3+3)-mp.log(2*mp.pi)
print('I_3 =', I3)
prev = None
for x in ('0.04', '0.02', '0.01', '0.005'):
    x = mp.mpf(x)
    val = one_minus_F(x)
    pred = a*a*I3/(2*mp.pi*S)*x**(-3)*(mp.log(1/x) + b3)
    rel = val/pred - 1
    print('  x=%s  1-F=%s  leading=%s  rel.diff=%s  rel.diff/(x log(1/x))=%s' % (mp.nstr(x,3), mp.nstr(val,12), mp.nstr(pred,12), mp.nstr(rel,6), mp.nstr(rel/(x*mp.log(1/x)),6)))
    assert abs(rel) < x*mp.log(1/x)   # remainder O(x^{1-k} log(1/x)) relative to leading x^{-k}
    prev = rel
print('(heuristic) relative error stays below x log(1/x), consistent with the stated o(1) remainder')
print('ALL CHECKS PASSED')
