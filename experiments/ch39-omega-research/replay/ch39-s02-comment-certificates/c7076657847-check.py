# Independent replay for note 7076657847 (W'(u)<0 for u>0; radial lift of the xi scale law to R^3).
import sympy as sp, mpmath as mp
from fractions import Fraction as Fr
from flint import arb, ctx
y, u = sp.symbols('y u', positive=True)
# recursion e^{-u/2} W^{(j)} = sum e^{-y} P_j(y), with dy/du = 2y
P0 = 4*y**2 - 6*y
rec = lambda Pj: sp.expand(2*y*sp.diff(Pj, y) + (sp.Rational(1, 2) - 2*y)*Pj)
P1 = rec(P0); P2 = rec(P1)
assert sp.expand(P1 - (-8*y**3 + 30*y**2 - 15*y)) == 0
assert sp.expand(P2 - (16*y**4 - 112*y**3 + 165*y**2 - sp.Rational(75, 2)*y)) == 0
n = sp.symbols('n', positive=True); Y = sp.pi*n**2*sp.exp(2*u)
term = sp.exp(u/2)*(4*Y**2-6*Y)*sp.exp(-Y)
for j, Pj in ((1, P1), (2, P2)):
    assert sp.simplify(sp.diff(term, u, j) - sp.exp(u/2)*sp.exp(-Y)*Pj.subs(y, Y)) == 0
print('OK recursion; P1=-8y^3+30y^2-15y, P2=16y^4-112y^3+165y^2-75y/2 (checked against direct differentiation)')
# P1<0 for y>=16/5
Q = 8*y**2 - 30*y + 15
assert Q.subs(y, sp.Rational(16, 5)) == sp.Rational(23, 25) and sp.solve(sp.diff(Q, y), y)[0] < sp.Rational(16, 5)
print('OK 8y^2-30y+15 = 23/25 > 0 at y=16/5 and increasing beyond 15/8 -> P1(y_n)<0 when y_1>=16/5')
# P2 bound on [pi, 16/5] using 3.14 < pi
b = Fr(16)*Fr(16, 5)**4 + 165*Fr(16, 5)**2 - 112*Fr(314, 100)**3 - Fr(75, 2)*Fr(314, 100)
print('rational bound for P2 on [pi,3.2]:', b, '=', float(b)); assert b < -217
# finer check: true max of P2 on [pi,3.2]
mp.mp.dps = 30
mx = max(float(P2.subs(y, mp.pi + (mp.mpf(16)/5 - mp.pi)*k/1000)) for k in range(1001))
print('actual max of P2 on [pi,3.2] (grid) =', mx); assert mx < -217
ctx.prec = 120
v = 217*(-arb(16)/5).exp(); print('217 e^{-16/5} =', v.str(10)); assert v > 8
a2 = (16*arb(12)**4 + 165*arb(12)**2)*(-arb(12)).exp(); print('a_2 =', a2.str(10)); assert a2 < arb('2.3')
rt = (arb(3)/2)**8*(-arb(15)).exp(); print('(3/2)^8 e^{-15} =', rt.str(10)); assert rt < arb('0.001')
tailb = a2/(1-rt); print('tail bound a_2/(1-ratio) =', tailb.str(10)); assert tailb < 3
assert 3 < mp.pi and 3*1 <= mp.pi  # y_n = pi n^2 e^{2u} >= 3 n^2
print('OK first term < -8, tail < 3 -> W\'\' < 0 on y_1 in [pi, 16/5]')
# numeric confirmation of W'<0 on u>0 and W''<0 on [0, log(3.2/pi)/2]
mp.mp.dps = 40
def Wd(uu, j):
    s = mp.mpf(0); k = 1; Pj = [P0, P1, P2][j]
    f = sp.lambdify(y, Pj, 'mpmath')
    while True:
        yy = mp.pi*k*k*mp.exp(2*uu); t = mp.exp(-yy)*f(yy); s += t
        if abs(t) < mp.mpf(10)**-60 and k > 2: break
        k += 1
    return mp.exp(uu/2)*s
u0 = mp.log(mp.mpf(16)/5/mp.pi)/2
assert all(Wd(u0*k/50, 2) < 0 for k in range(51))
assert all(Wd(mp.mpf(k)/100, 1) < 0 for k in range(1, 400))
print('OK numeric: W\'\'<0 on [0,u0], u0=%s; W\'<0 on (0,4) grid' % mp.nstr(u0, 6))
# radial lift
xi12 = mp.mpf(1)/2*(-mp.mpf(1)/2)/2*mp.pi**(-mp.mpf(1)/4)*mp.gamma(mp.mpf(1)/4)*mp.zeta(mp.mpf(1)/2)
assert abs(xi12 - mp.mpf('0.497120778188314109912')) < 1e-20
f = lambda uu: Wd(abs(uu), 0)/xi12
fp = lambda uu: Wd(uu, 1)/xi12
g = lambda r: -2*r*fp(r)
tot = mp.quad(g, [0, 0.5, 1, 2, 4]); print('int_0^oo g(r) dr =', mp.nstr(tot, 30)); assert abs(tot - 1) < mp.mpf(10)**-25
for uu in (mp.mpf('0.1'), mp.mpf('0.6'), mp.mpf('1.4')):
    proj = mp.quad(lambda r: g(r)/(2*r), [uu, 1, 2, 4])
    assert abs(proj - f(uu)) < mp.mpf(10)**-25
print('OK projection density int_{|u|}^oo g(r)/(2r) dr = f(u) at u=0.1,0.6,1.4; f integrates to 1 (via int g = 2 int_0^oo f)')
# Archimedes: projection of uniform S^2 onto an axis is uniform on [-1,1]; S^3 is not
th = sp.symbols('theta', positive=True); z = sp.symbols('z')
cdf = sp.integrate(sp.sin(th), (th, 0, sp.acos(z)))/2   # P(cos theta >= z)
assert sp.simplify(sp.diff(-cdf, z) - sp.Rational(1, 2)) == 0
print('OK uniform direction on S^2 has axis projection uniform on [-1,1] (density 1/2)')
print('ALL CHECKS PASSED')
