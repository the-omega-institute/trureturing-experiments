# Independent replay for note 7075783754 (xi as a tilted positive scale density W; mean scale m(h)).
import mpmath as mp, sympy as sp
from flint import arb, acb, acb_series, arb_series, ctx
mp.mp.dps = 45
# --- symbolic: W = A'' - A/4 for A = e^{u/2} e^{-pi n^2 e^{2u}}
u, n = sp.symbols('u n', positive=True)
y = sp.pi*n**2*sp.exp(2*u)
A1 = sp.exp(u/2)*sp.exp(-y)
W1 = sp.diff(A1, u, 2) - A1/4
assert sp.simplify(W1 - sp.exp(u/2)*(4*y**2 - 6*y)*sp.exp(-y)) == 0
print('OK termwise W = e^{u/2} sum (4y^2-6y) e^{-y}, y = pi n^2 e^{2u}')
Dm = (sp.exp(-u/2) - sp.exp(u/2))/2
assert sp.simplify(sp.diff(Dm, u, 2) - Dm/4) == 0
print("OK (e^{-u/2}-e^{u/2})/2 is annihilated by d^2-1/4, so W(u)-W(-u)=0")
# --- numeric: reciprocity A(u)-A(-u)
psi = lambda t: (mp.jtheta(3, 0, mp.exp(-mp.pi*t)) - 1)/2
A = lambda uu: mp.exp(uu/2)*psi(mp.exp(2*uu))
for uu in (mp.mpf('0.1'), mp.mpf('0.7'), mp.mpf('1.3')):
    assert abs(A(uu) - A(-uu) - (mp.exp(-uu/2) - mp.exp(uu/2))/2) < mp.mpf(10)**-40
print('OK A(u)-A(-u) = (e^{-u/2}-e^{u/2})/2 at u=0.1,0.7,1.3')
def Wpos(uu):  # u >= 0
    uu = abs(uu); s = mp.mpf(0); k = 1
    while True:
        yy = mp.pi*k*k*mp.exp(2*uu); term = (4*yy*yy - 6*yy)*mp.exp(-yy)
        s += term
        if term < mp.mpf(10)**(-mp.mp.dps-10): break
        k += 1
    return mp.exp(uu/2)*s
# W via theta numerics directly (finite differences of A) on negative u to confirm evenness
for uu in (mp.mpf('-0.4'), mp.mpf('-1.1')):
    Wd = mp.diff(A, uu, 2) - A(uu)/4
    assert abs(Wd - Wpos(uu)) < mp.mpf(10)**-30
print('OK W(-u) computed from A matches series at |u| (evenness), u=-0.4,-1.1')
assert all(Wpos(mp.mpf(k)/10) > 0 for k in range(0, 40))
print('OK W>0 on grid; 4y^2-6y>0 for y>=pi')
# --- xi(1/2+h) = int e^{hu} W(u) du, including complex h and a zero
def xi(z): return z*(z-1)/2*mp.pi**(-z/2)*mp.gamma(z/2)*mp.zeta(z)
def Zint(h, power=0):
    f = lambda uu: (uu**power)*(mp.exp(h*uu) + (-1)**power*mp.exp(-h*uu))*Wpos(uu)
    return mp.quad(f, [0, 0.25, 0.5, 1, 1.5, 2, 2.5, 3.5])
for h in (mp.mpf(0), mp.mpf('0.45'), mp.mpf(2), mp.mpc(1, 1), mp.mpc(0, 5)):
    lhs = Zint(h); rhs = xi(mp.mpf(1)/2 + h)
    print('  h=%s: int e^{hu}W = %s, xi(1/2+h) = %s' % (mp.nstr(h, 4), mp.nstr(lhs, 20), mp.nstr(rhs, 20)))
    assert abs(lhs - rhs) < mp.mpf(10)**-30*max(1, abs(rhs))
g1 = mp.zetazero(1).imag
z1 = Zint(mp.mpc(0, g1)); print('  h=i*gamma_1: integral =', mp.nstr(z1, 5)); assert abs(z1) < mp.mpf(10)**-30
print('OK xi(1/2+h) = int e^{hu} W(u) du (real, complex, and at a zero)')
# --- m(h) in two independent ways and the stated values
stated = {'0.45': '0.020787724413536145', '4': '0.18035695572736009', '16': '0.57694203380053053'}
ctx.prec = 200
for hs, val in stated.items():
    h = mp.mpf(hs)
    m_int = Zint(h, 1)/Zint(h, 0)
    z = acb_series([acb(arb(1)/2 + arb(hs)), 1], 2)
    xs = z*(z-1)/2*(-z*arb.pi().log()/2).exp()*(z/2).gamma()*z.zeta()
    m_arb = (xs[1]/xs[0]).real
    print('  m(%s): integral=%s  arb xi\'/xi=%s  stated=%s' % (hs, mp.nstr(m_int, 25), m_arb.str(25), val))
    assert abs(m_int - mp.mpf(m_arb.mid().str(40, radius=False))) < mp.mpf(10)**-35
    nd = len(val.split('.')[1])
    assert abs(m_int - mp.mpf(val)) < 6*mp.mpf(10)**(-nd)
print('OK stated m(h) values reproduced (both methods agree to >35 digits)')
# --- chi_0 = Var_0(u) = xi''/xi(1/2) = 2S ; F(h^2)=m/(h chi0) equals sum (1/S)/(gamma^2+h^2)
sser = arb_series([arb(1)/2, 1], 3)
xs = sser*(sser-1)/2*(-sser*arb.pi().log()/2).exp()*(sser/2).gamma()*sser.zeta()
S = xs[2]/xs[0]; chi0_arb = 2*S
var0 = Zint(mp.mpf(0), 2)/Zint(mp.mpf(0), 0)
print('  Var_0(u) by integral =', mp.nstr(var0, 25), ' 2S =', chi0_arb.str(25))
assert abs(var0 - mp.mpf(chi0_arb.mid().str(40, radius=False))) < mp.mpf(10)**-35
Sm = mp.mpf(S.mid().str(40, radius=False)); chi0 = 2*Sm
H = [mp.mpf(z.imag.mid().str(40, radius=False)) for z in acb.zeta_zeros(1, 1500)]
for hs in ('0.45', '4', '16'):
    h = mp.mpf(hs); Fh = (Zint(h, 1)/Zint(h, 0))/(h*chi0)
    T = (H[-1]+H[-2])/2
    # use sum_j a_j/b_j = 1 exactly: F(s) = 1 - sum (1/S) s/(g^2 (g^2+s)); tail of this sum <= s/T^2 * tailmass
    body = mp.fsum(h*h/(Sm*g*g*(g*g + h*h)) for g in H)
    tailmass = 1 - mp.fsum(1/(Sm*g*g) for g in H)
    lo, hi = 1 - body - tailmass*h*h/(T*T), 1 - body
    print('  F(h^2) h=%s: m/(h chi0)=%s  Stieltjes form via zeros in [%s, %s]' % (hs, mp.nstr(Fh, 15), mp.nstr(lo, 15), mp.nstr(hi, 15)))
    assert lo - mp.mpf(10)**-30 <= Fh <= hi + mp.mpf(10)**-30
print('OK F(h^2)=m(h)/(h chi0) lies inside rigorous-tail enclosure of the Stieltjes form sum a_j/(s+b_j) (zeros from Arb, mpmath 45 digits)')
# --- slope identity F + 2 s F' = Var_h/Var_0 > 0
for hs in ('0.45', '4', '16'):
    h = mp.mpf(hs)
    Z0, Z1, Z2 = Zint(h, 0), Zint(h, 1), Zint(h, 2)
    varh = Z2/Z0 - (Z1/Z0)**2
    Ffun = lambda ss: (Zint(mp.sqrt(ss), 1)/Zint(mp.sqrt(ss), 0))/(mp.sqrt(ss)*chi0)
    sv = h*h
    lhs = Ffun(sv) + 2*sv*mp.diff(Ffun, sv)
    print('  h=%s: F+2sF\' = %s, Var_h/Var_0 = %s' % (hs, mp.nstr(lhs, 15), mp.nstr(varh/chi0, 15)))
    assert abs(lhs - varh/chi0) < mp.mpf(10)**-20 and varh > 0
print('OK slope identity')
sv, b, c = sp.symbols('s b c', positive=True)
term = c/(b+sv)
assert sp.simplify(term + 2*sv*sp.diff(term, sv) - c*(b-sv)/(b+sv)**2) == 0
print('OK finite Stieltjes term contributes c(b-s)/(b+s)^2 (<0 for s>b)')
hh = sp.symbols('h', real=True)
Zc = sp.cosh(hh); mc = sp.diff(sp.log(Zc), hh)
assert sp.simplify(sp.diff(mc, hh) - 1/sp.cosh(hh)**2) == 0
print('OK two-point u=+-1: Z=cosh h, Var_h = sech^2 h > 0')
print('ALL CHECKS PASSED')
