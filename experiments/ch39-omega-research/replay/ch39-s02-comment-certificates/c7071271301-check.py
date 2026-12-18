# Independent replay for note 7071271301 (generalised free field with masses M*gamma; Euclidean two-point ratio).
import sys
import mpmath as mp
from flint import arb, acb, arb_series, ctx
ctx.prec = 200
mp.mp.dps = 40
ok = True
def check(c, msg):
    global ok
    print(("PASS " if c else "FAIL ") + msg, flush=True); ok &= bool(c)

# S = sum_{gamma>0} 1/gamma^2 = (1/2) (log xi)''(1/2): computed here with mpmath (independent of flint)
xi = lambda s: s*(s-1)/2*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
S_mp = mp.diff(lambda s: mp.log(xi(s)), mp.mpf(1)/2, 2)/2
t = arb_series([arb(1)/2, 1], 3)
xs = t*(t-1)*(-(t*arb.pi().log())/2).exp()*(t/2).gamma()*t.zeta()/2
S = xs[2]/xs[0]
check(abs(float(S) - float(S_mp)) < 1e-15, f"S = {S.str(20)} (flint) = {mp.nstr(S_mp, 20)} (mpmath)")

# zeros: flint, first three cross-checked against mpmath.zetazero
N = 6000
zs = [z.imag for z in acb.zeta_zeros(1, N)]
check(all(abs(float(zs[k]) - float(mp.zetazero(k+1).imag)) < 1e-25 for k in range(3)), "first zeros agree with mpmath.zetazero")
k = lambda v: v*v.bessel_k(1)

# Kernel bound: K1(v) <= e^{U-v} K1(U) for v>=U, and v^3 e^{-v} decreasing for v>=3
okb = True
for U in (3, 5, 10, 40):
    for dv in (0, 0.5, 2, 10, 50):
        v = mp.mpf(U) + dv
        if mp.besselk(1, v) > mp.e**(U - v)*mp.besselk(1, U)*(1 + mp.mpf(10)**-30): okb = False
check(okb, "K1(v) <= e^{U-v} K1(U) (spot checks)")
check(all((3 - v)*v*v <= 0 for v in [3, 3.1, 5, 100]), "d/dv v^3 e^{-v} = (3-v) v^2 e^{-v} <= 0 for v >= 3")

def interval(a, n=512):
    A = sum(k(a*y) for y in zs[:n])
    H = zs[n-1]
    assert a*H >= 3
    return A, A + S*H*H*k(a*H)          # tail bound S H^2 k(aH)
g1 = zs[0]
L1, U1 = interval(1/g1); L2, U2 = interval(2/g1)
lo, hi = L2/(4*U1), U2/(4*L1)
print("     C(2r)/C(r) in [", lo.str(25), ",", hi.str(25), "]")
check(lo > arb('0.05293078803893837160') and hi < arb('0.05293078803893837162'), "0.05293078803893837160 < C(2r)/C(r) < 0.05293078803893837162 (512 zeros + tail bound)")
# same with 3000 zeros (tail essentially zero) as independent consistency check
L1b, U1b = interval(1/g1, 3000); L2b, U2b = interval(2/g1, 3000)
check(abs(L2b/(4*L1b) - (lo+hi)/2) < arb('1e-21'), f"3000-zero value {(L2b/(4*L1b)).str(25)} agrees")
single = (arb(2).bessel_k(1))/(2*arb(1).bessel_k(1))
check(abs(single - arb('0.11618558043462179')) < arb('1e-17'), f"single pole K1(2)/(2K1(1)) = {single.str(20)}")
check(abs(single - k(arb(2))/(4*k(arb(1)))) < arb('1e-50'), "single-pole ratio = (1/4) k(2)/k(1)")

# Mellin integrals
I1 = mp.quad(lambda u: u*mp.besselk(1, u), [0, 1, mp.inf])
I2 = mp.quad(lambda u: u*mp.besselk(1, u)*mp.log(u), [0, 1, mp.inf])
check(abs(I1 - mp.pi/2) < 1e-30, f"int u K1(u) du = {mp.nstr(I1, 20)} = pi/2")
check(abs(I2 - mp.pi/2*(1 - mp.euler - mp.log(2))) < 1e-30, f"int u K1(u) log u du = {mp.nstr(I2, 20)} = (pi/2)(1-gamma_E-log 2)")
check(mp.diff(lambda u: u*mp.besselk(1, u), mp.mpf(3)) + 3*mp.besselk(0, 3) < 1e-30, "k'(u) = -u K0(u)")

# Short distance: sum m k(a gamma) vs (1/(4a)) [log(1/(2 pi a)) + 1 - gamma_E - log 2]; error should be O(log(1/a))
prev = None
print("     a        sum k(a gamma)       main term          diff        diff/log(1/a)")
rows = []
for a in (0.04, 0.02, 0.01, 0.005):
    aa = arb(a)
    s = sum(k(aa*y) for y in zs)
    tail = S*zs[-1]**2*k(aa*zs[-1])
    main = ((1/(2*arb.pi()*aa)).log() + 1 - arb.const_euler() - arb(2).log())/(4*aa)
    d = s - main
    rows.append((a, float(s), float(main), float(d), float(d)/mp.log(1/a), float(tail)))
    print(f"     {a:<8} {float(s):<20.10f} {float(main):<18.10f} {float(d):<+11.5f} {float(d)/float(mp.log(1/a)):+.5f}   (tail bound {float(tail):.1e})")
check(all(abs(r[4]) < 1.0 for r in rows), "difference to main term is O(log(1/a)) on the tested range (|diff|/log(1/a) < 1)")
for a in (0.01, 0.005):
    aa = arb(a)
    c1 = sum(k(aa*y) for y in zs); c2 = sum(k(2*aa*y) for y in zs)/4
    ratio = c2/c1
    print(f"     a={a}: C(2r)/C(r) = {float(ratio):.6f} (-> 1/8), log(1/a)(1-8 ratio) = {float((1/aa).log()*(1-8*ratio)):.4f} (-> log 2 = 0.6931, slow 1/log convergence)")
print("ALL OK" if ok else "SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
