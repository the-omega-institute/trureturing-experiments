# Independent replay for note 7071323177 (theta reciprocity, Mellin completion, first two Jacobi couplings).
import sys
import mpmath as mp
from flint import arb, arb_series, acb, ctx
ctx.prec = 256; ctx.cap = 8
mp.mp.dps = 50
ok = True
def check(c, msg):
    global ok
    print(("PASS " if c else "FAIL ") + msg, flush=True); ok &= bool(c)

# 1. theta reciprocity with unit weights
for tt in ('0.3', '1.7', '5'):
    t = mp.mpf(tt)
    l = mp.nsum(lambda n: mp.exp(-mp.pi*t*n*n), [-mp.inf, mp.inf]); r = mp.nsum(lambda n: mp.exp(-mp.pi*n*n/t), [-mp.inf, mp.inf])/mp.sqrt(t)
    check(abs(l - r) < 1e-40, f"sum e^(-pi t n^2) = t^(-1/2) sum e^(-pi n^2/t) at t={tt}")
# a perturbed even weight (w_{+-1} = 2) violates it
t = mp.mpf('0.7')
w = lambda n: 2 if abs(n) == 1 else 1
l = mp.fsum(w(n)*mp.exp(-mp.pi*t*n*n) for n in range(-60, 61)); r = mp.fsum(w(n)*mp.exp(-mp.pi*n*n/t) for n in range(-60, 61))/mp.sqrt(t)
check(abs(l - r) > 1e-3, f"weights w_(+-1)=2 break reciprocity (difference {mp.nstr(l-r, 6)})")
# 2. comb counterexample a = sqrt2: (Delta_a + a^-1 Delta_{1/a})/(1+a^-1)
a = mp.sqrt(2)
def comb(t):
    s1 = mp.nsum(lambda n: mp.exp(-mp.pi*t*(a*n)**2), [-mp.inf, mp.inf])
    s2 = mp.nsum(lambda n: mp.exp(-mp.pi*t*(n/a)**2), [-mp.inf, mp.inf])
    return (s1 + s2/a)/(1 + 1/a)
for tt in ('0.25', '1', '3.3'):
    t = mp.mpf(tt)
    check(abs(comb(t) - comb(1/t)/mp.sqrt(t)) < 1e-40, f"self-dual comb with a=sqrt2 satisfies the heat reciprocity at t={tt} (zero-mode weight 1, non-integer frequencies)")
# 3. Mellin: int_0^inf H(t) t^{s/2-1} dt = pi^{-s/2} Gamma(s/2) zeta(s)
def Hd(t): return mp.fsum(mp.exp(-mp.pi*n*n*t) for n in range(1, 40))
def Hf(t):   # for t<1 evaluate via the reciprocity verified in part 1
    return Hd(t) if t >= 1 else ((1 + 2*Hd(1/t))/mp.sqrt(t) - 1)/2
for s in (mp.mpf(3), mp.mpf('2.5')):
    mp.mp.dps = 30
    I = mp.quad(lambda t: Hf(t)*t**(s/2-1), [0, 0.01, 0.1, 1, mp.inf])
    mp.mp.dps = 50
    check(abs(I - mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)) < 1e-20, f"Mellin of H at s={s}")
# 4. X(z) = xi(1/2+z) = 1/2 + 2(z^2-1/4) int_0^inf e^{v/2} H(e^{2v}) cosh(zv) dv
xi = lambda s: s*(s-1)/2*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
def Hv(v):
    q = mp.exp(-mp.pi*mp.exp(2*v)); return mp.fsum(q**(n*n) for n in range(1, 12))   # v>=0 so terms n>=12 < e^{-450}
for z in (mp.mpf(0), mp.mpf('0.3'), mp.mpf(2), mp.mpc(0, 14), mp.mpc('0.7', '25')):
    X = mp.mpf(1)/2 + 2*(z*z - mp.mpf(1)/4)*mp.quad(lambda v: mp.exp(v/2)*Hv(v)*mp.cosh(z*v), [0, 0.5, 1, 2, 3, 4, 6])
    check(abs(X - xi(mp.mpf(1)/2 + z)) < 1e-25*max(1, abs(xi(mp.mpf(1)/2 + z))), f"integral formula equals xi(1/2+z) at z={mp.nstr(z, 4)}")
# 5. log X coefficients from flint series of xi (independent of the integral)
t = arb_series([arb(1)/2, 1], 8)
X = t*(t-1)*(-(t*arb.pi().log())/2).exp()*(t/2).gamma()*t.zeta()/2
lg = (X/X[0]).log()
h2, h4, h6 = lg[2], lg[4], lg[6]
check(abs(lg[1]) < arb('1e-60') and abs(lg[3]) < arb('1e-60') and abs(lg[5]) < arb('1e-60'), "odd coefficients of log xi(1/2+z) vanish")
S = h2; mu1 = -2*h4/S; mu2 = 3*h6/S; b1 = (mu2 - mu1*mu1).sqrt()
print("     S =", S.str(25), " mu1 =", mu1.str(25), " b1 =", b1.str(25))
check(abs(mu1 - arb('0.0016088556745971409753')) < arb('1e-22'), "mu1 = 0.0016088556745971409753...")
check(abs(b1 - arb('0.0019108977920880258769')) < arb('1e-22'), "b1 = sqrt(mu2-mu1^2) = 0.0019108977920880258769...")
# mu1 = sum gamma^-4/S, mu2 = sum gamma^-6/S: cross-check with zeros (fast convergence)
from flint import acb as _acb
zs = [z.imag for z in _acb.zeta_zeros(1, 1500)]
s4 = sum(1/g**4 for g in zs); s6 = sum(1/g**6 for g in zs)
check(abs(s4/S - mu1) < arb('1e-8') and abs(s6/S - mu2) < arb('1e-12'), f"zero sums: sum g^-4/S = {(s4/S).str(12)}, sum g^-6/S = {(s6/S).str(12)}")
# 6. same numbers from the heat-kernel integral, re-implemented (all heat terms, full v range)
mp.mp.dps = 45
def I(j):
    return mp.quad(lambda v: v**(2*j)/mp.factorial(2*j)*mp.exp(v/2)*Hv(v), [0, 0.25, 0.5, 1, 2, 3, 5])
Ij = [I(j) for j in range(4)]
Xc = [(1 - Ij[0])/2] + [2*Ij[j-1] - Ij[j]/2 for j in range(1, 4)]
# log series of 1 + c1 z^2 + c2 z^4 + c3 z^6
c1, c2, c3 = Xc[1]/Xc[0], Xc[2]/Xc[0], Xc[3]/Xc[0]
H2 = c1; H4 = c2 - c1**2/2; H6 = c3 - c1*c2 + c1**3/3
m1 = -2*H4/H2; m2 = 3*H6/H2
check(abs(m1 - mp.mpf(mu1.mid().str(40, radius=False))) < 1e-35 and abs(mp.sqrt(m2 - m1**2) - mp.mpf(b1.mid().str(40, radius=False))) < 1e-33,
      f"heat-kernel integral gives mu1 = {mp.nstr(m1, 25)}, b1 = {mp.nstr(mp.sqrt(m2-m1**2), 25)}")
print("ALL OK" if ok else "SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
