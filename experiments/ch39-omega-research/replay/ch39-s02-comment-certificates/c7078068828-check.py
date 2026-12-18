# Independent replay for note 7078068828 (finite-frequency necessary condition, full-tower variance, Matsubara bound)
from flint import arb, arb_series, acb, ctx
import mpmath as mp
import sympy as sp
ctx.prec = 256

def xi_series(h, n):
    z = arb_series([arb(1)/2 + h, 1], n)
    return z*(z-1)/2 * (-z*arb.pi().log()/2).exp() * (z/2).gamma() * z.zeta()

S = xi_series(0, 5).log()[2]
print("S =", S.str(20))

def hF_series(h):          # h F(h^2) = (log xi)'(1/2+h)/(2S)
    x = xi_series(arb(h), 2)
    return x[1]/(2*S*x[0])

def hF_digamma(h):         # independent route: (log xi)'(s) = 1/s+1/(s-1) - log(pi)/2 + psi(s/2)/2 + zeta'/zeta(s)
    s = arb(1)/2 + h
    zs = arb_series([s, 1], 2).zeta()
    return (1/s + 1/(s-1) - arb.pi().log()/2 + (s/2).digamma()/2 + zs[1]/zs[0])/(2*S)

# 1. |omega| D <= V: pointwise 2|w|E <= E^2+w^2
E, w = sp.symbols('E w', positive=True)
assert sp.expand(E**2 + w**2 - 2*w*E - (E - w)**2) == 0
# Fourier convention: int e^{-E|tau|} e^{i w tau} dtau = 2E/(E^2+w^2); int D dw/2pi = 1
t = sp.symbols('t', positive=True)
ft = 2*sp.integrate(sp.exp(-E*t)*sp.cos(w*t), (t, 0, sp.oo))
assert sp.simplify(ft - 2*E/(E**2 + w**2)) == 0
assert sp.simplify(sp.integrate(2*E/(E**2 + w**2), (w, -sp.oo, sp.oo))/(2*sp.pi)) == 1
print("Fourier pair and |w|*2E/(E^2+w^2) <= 1 verified")

claimed = {16: 12.485224101095, 64: 25.705569017008}
for h in (16, 64):
    a, b = hF_series(h), hF_digamma(h)
    print("h=%d  hF(h^2) = %s  (digamma route %s)" % (h, a.str(18), b.str(18)))
    assert abs(a - b) < arb(10)**-40
    assert abs(float(a) - claimed[h]) < 1e-11
# cross-check with zeros: F(u) = S^-1 sum 1/(u+gamma^2) (approximate tail)
g = [float(q.imag) for q in acb.zeta_zeros(1, 3000)]
H = (g[-1] + g[-2])/2
Ns = lambda tt: tt/(2*mp.pi)*mp.log(tt/(2*mp.pi*mp.e)) + mp.mpf(7)/8
for h in (16, 64):
    f = lambda tt: 1/(h*h + tt*tt)
    tail = -(len(g)-1)*f(H) + mp.quad(lambda tt: Ns(tt)*2*tt/(h*h+tt*tt)**2, [H, mp.inf])
    val = h*(sum(f(y) for y in g[:-1]) + tail)/float(S)
    print("  zero-sum check h=%d: %s" % (h, mp.nstr(val, 12)))
    assert abs(val - claimed[h]) < 1e-6

# 2. Asymptotic hF(h^2) = log(h/2pi)/(4S) + O(1/h): h*(difference) should stay bounded
prev = None
for h in (64, 256, 1024, 4096, 16384):
    d = (hF_digamma(h) - (arb(h)/(2*arb.pi())).log()/(4*S))*h
    print("  h=%6d  h*(hF - log(h/2pi)/(4S)) = %s" % (h, d.str(10)))
    if prev is not None:
        assert abs(d - prev) < 0.5
    prev = d
# derivation: 1/s+1/(s-1) ~ 2/h ; psi(s/2)/2 ~ log(h/2)/2 + 1/(4h) - 1/(2h) ; so (log xi)' - log(h/2pi)/2 ~ 7/(4h)
lim = arb(7)/(8*S)
print("  predicted limit 7/(8S) =", lim.str(10))
assert abs(prev - lim) < 0.01

# 3. Full-tower variance: int dw/2pi D0/S * 1/(w^2/M^2+gamma^2) = D0 M/(2 S gamma)
M, gm, om = sp.symbols('M gamma omega', positive=True)
assert sp.simplify(sp.integrate(1/(om**2/M**2 + gm**2), (om, -sp.oo, sp.oo))/(2*sp.pi) - M/(2*gm)) == 0
print("int dw/2pi 1/(w^2/M^2+gamma^2) = M/(2 gamma)")
# sum_{gamma<=H} 1/gamma - log^2(H/2pi)/(4pi) stays bounded (numerical evidence)
vals = []
acc = 0.0
idx = 0
G = [float(q.imag) for q in acb.zeta_zeros(1, 8000)]
for n, y in enumerate(G, 1):
    acc += 1/y
    if n in (100, 1000, 4000, 8000):
        Hc = y
        r = acc - float(mp.log(Hc/(2*mp.pi))**2/(4*mp.pi))
        vals.append(r)
        print("  N=%5d H=%.1f  sum 1/gamma - log^2(H/2pi)/(4pi) = %.6f" % (n, Hc, r))
assert max(vals) - min(vals) < 0.05

# 4. Matsubara: single line E, bosonic: (1/beta) sum_n 2E/(E^2+nu_n^2) = coth(beta E/2) = C(0)
mp.mp.dps = 30
for beta, EE in ((1.0, 0.7), (2.5, 3.0)):
    s = mp.nsum(lambda n: 2*EE/(EE**2 + (2*mp.pi*n/beta)**2), [-mp.inf, mp.inf])/beta
    print("  beta=%s E=%s: (1/beta) sum_n D(nu_n) = %s, coth(beta E/2) = %s" % (beta, EE, mp.nstr(s, 18), mp.nstr(mp.coth(beta*EE/2), 18)))
    assert abs(s - mp.coth(beta*EE/2)) < 1e-12
print("Matsubara sum rule (1/beta) sum_n D(nu_n) = C(0) verified for single lines; all D(nu_n) >= 0")
# main term of (2/beta) sum_{n<=N} D0 F(nu_n^2/M^2), with beta*M = 1, against D0 M log^2 N/(8 pi S)
Sf = float(S)
def hF_f(h):
    s = 0.5 + h
    return float((1/s + 1/(s-1) - mp.log(mp.pi)/2 + mp.digamma(s/2)/2 + mp.diff(mp.zeta, s)/mp.zeta(s))/(2*Sf))
mp.mp.dps = 15
tot = 0.0
res = []
checkpoints = (1000, 10000, 100000)
for n in range(1, 100001):
    h = 2*mp.pi*n
    # F(h^2) = hF/h; nu_n/M = 2 pi n ; (2/beta) D0 F with beta=1/M -> 2 M D0 F
    if h > 200:
        hf = (mp.log(h/2/mp.pi) + 3.5/h)/(4*Sf)  # asymptotic with the O(1/h) constant 7/(8S h); zeta'/zeta ~ 2^-h negligible
        hf = float(hf)
    else:
        hf = hF_f(h)
    tot += 2*hf/h
    if n in checkpoints:
        main = float(mp.log(n)**2/(8*mp.pi*Sf))
        res.append((tot - main)/float(mp.log(n)))
        print("  N=%6d  sum/(D0 M) = %.3f  main log^2N/(8 pi S) = %.3f  (diff)/logN = %.4f" % (n, tot, main, res[-1]))
assert max(res) - min(res) < 0.5
print("ALL CHECKS PASSED")
