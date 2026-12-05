"""Exact native profile reduction and Arb certificate for the one-time threshold.

No shared-checkout writes, numerical optimization, or formal build is used.
"""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path
from flint import arb, ctx
from sympy import Poly, QQ, Rational

BASE = Path(__file__).resolve().parent
ctx.prec = 180
old = run_path(str(BASE/'native-seam-turn-height-order.py'))
src = run_path(str(BASE/'native-seam-height-signatures.py'))
turns = src['hopf']['spatial']['orbit']['turns']
t = turns['T']
factor_one = Poly(2*t**3+t**2+2*t-1,t,domain=QQ).monic()
u = src['cubic_root']((2,1,2,-1))
alpha = u.acos()
beta = (arb(1)/2-u).acos()
L = alpha+beta
R = L+alpha
r = R/L

# Canonical ordered harmonic profiles. The sine entry is encoded by its square
# and its sign, so every equality below is an equality in Q[t]/(2t^3+t^2+2t-1).
def canonical(expression, transform=False):
    if transform:
        expression = expression.subs(t,(1-t)/(1+t))
    return tuple(old['reduce_rational'](expression,factor_one).all_coeffs())

route_pairs = Counter()
numeric_pairs = {}
for phase, coefficients in enumerate(old['PHASES']):
    factor = Poly.from_list(coefficients,t,domain=QQ).monic()
    root, = turns['real_roots'](factor)
    slope = src['cubic_root'](coefficients)
    first, second = old['matched_routes'](turns,root)
    assert sum(map(len, first.values())) == sum(map(len, second.values())) == 32
    assert len(first) == 8 and len(second) == 12 and first.keys() <= second.keys()
    assert sum(len(first[key])*len(second[key]) for key in first) == 64
    @cache
    def token(a,b):
        center, _, start, cross, norm = src['signature']((a,b),t)
        cosine = turns['overlap'](a,b).as_expr()/turns['SCALE'].as_expr()
        sign = turns['sign_at'](old['reduce_rational'](cross,factor),root)
        return (canonical(cosine,bool(phase)),canonical(center,bool(phase)),
                canonical(start-center,bool(phase)),canonical(cross**2/norm,bool(phase)),sign)
    def profile(route): return tuple(token(a,b) for a,b in zip(route,route[1:]))
    for key in first:
        for one in first[key]:
            for two in second[key]:
                pair = (profile(one),profile(two))
                assert turns['hopf_key'](one[-1],factor)[0].is_zero
                assert turns['hopf_key'](two[-1],factor)[0].is_zero
                assert token(one[-1],one[-2])[4] == -1
                route_pairs[pair] += 1
                if phase == 0:
                    numeric_pairs[pair] = tuple(tuple(src['signature'](edge,slope)
                        for edge in zip(route,route[1:])) for route in (one,two))
assert len(route_pairs) == 2
assert sorted(route_pairs.values()) == [64,64]
for pair in route_pairs:
    if pair[0] == pair[1][:2]:
        shallow_key = pair
    else:
        deep_key = pair
assert shallow_key[1] == deep_key[1]
assert [leg[0] for leg in shallow_key[0]] == [canonical(t),canonical(Rational(1,2)-t)]
assert [leg[0] for leg in deep_key[0]] == [canonical(Rational(1,2)-t),canonical(t)]
assert shallow_key[1][2][0] == canonical(t)
Flegs, Qlegs = numeric_pairs[shallow_key]
Dlegs, _ = numeric_pairs[deep_key]
print('PASS: exact reduction of all 128 matches to (F,F+G) and (D,F+G), 64 each.')
print('Exact F tokens (cos length,center,cos coefficient,sine coefficient squared,sign):',shallow_key[0])
print('Exact D tokens:',deep_key[0])
print('Exact G token:',shallow_key[1][2])

# Final shallow arc in backwards distance d and extra arc in forward distance z.
a = -(6*u**2+u+2)/11
b2 = (34-30*u**2-16*u)/121
b = b2.sqrt()
w = (b2-a*a).sqrt()
c = (2*u*u+u)/4
c2 = (4*u*u+4*u+1)/16
v = (c2-c*c).sqrt()
C = c2.sqrt()-c
assert a < -C < 0 < c

def H(d): return a*(1-(2*d).cos())-w*(2*d).sin()
def Hp(d): return 2*a*(2*d).sin()-2*w*(2*d).cos()
def G(z): return c*(1-(2*z).cos())-v*(2*z).sin()
def Gp(z): return 2*c*(2*z).sin()-2*v*(2*z).cos()
def inv(h): return ((-a/b).asin()-((h-a)/b).asin())/2
def d_of(z): return inv(G(z))
def N(z):
    d = d_of(z)
    return d-(L+z)*Gp(z)/Hp(d)

# Prove that the displayed profiles are the exact native coefficients, including
# all signs. With V^2 and sign fixed, the real sine coefficient is unique.
def leg_eval(leg,z):
    center, _, start, cross, norm = leg
    return center+(start-center)*(2*z).cos()+cross/norm.sqrt()*(2*z).sin()
def leg_derivative(leg,z):
    center, _, start, cross, norm = leg
    return -2*(start-center)*(2*z).sin()+2*cross/norm.sqrt()*(2*z).cos()

# Additional exact symbolic identities for the backward and last arc models.
Ftoken = shallow_key[0][1]
Gtoken = shallow_key[1][2]
assert Ftoken[1] == canonical(-(6*t*t+t+2)/11)
def expr(coefficients): return Poly.from_list(coefficients,t,domain=QQ).as_expr()
assert canonical(expr(Ftoken[2])**2+expr(Ftoken[3])) == canonical((34-30*t*t-16*t)/121)
assert Gtoken[1] == canonical((2*t*t+t)/4)
assert Gtoken[2] == canonical(-(2*t*t+t)/4)
assert Gtoken[3] == canonical((4*t*t+4*t+1)/16-((2*t*t+t)/4)**2)
assert Gtoken[4] == -1
for z in (arb(0),arb('0.2'),alpha):
    assert (leg_eval(Qlegs[2],z)-G(z)).contains(0)
for d in (arb(0),arb('0.2'),arb('0.34')):
    assert (leg_eval(Flegs[1],beta-d)-H(d)).contains(0)
assert abs(G(alpha)) < arb('1e-34')
assert abs(Gp(alpha)+Gp(arb(0))) < arb('1e-34')

# The single-height manuscript proves N increases by strict concavity of d(z).
lo, hi = arb('0.53'),arb('0.55')
assert N(lo) < 0 < N(hi)
for _ in range(100):
    mid=(lo+hi)/2
    nm=N(mid)
    if nm < 0: lo=mid
    elif nm > 0: hi=mid
    else: break
zstar=lo.union(hi)
dstar=d_of(zstar)
kstar=(L+zstar)/dstar
lam=(r+(r*r+4*(r-1)*kstar).sqrt())/2
fstar=(lam-r)/(lam-1)
assert arb('2.9094439902') < lam < arb('2.9094439904')
assert arb('0.7641458188') < fstar < arb('0.7641458189')
print('z* =',zstar)
print('d* =',dstar)
print('kappa* =',kstar)
print('lambda* =',lam)
print('fraction* =',fstar)

f0=arb(1379)/2000
lam0=1+(r-1)/(1-f0)
assert arb('2.4504036999') < lam0 < arb('2.4504037000')
assert lam0*f0/(1-f0) < kstar
print('Prescribed 1379/2000 fraction threshold =',lam0)

# Uniform elementary guards for all f in [1379/2000,fstar] on the prefix
# obstruction boundary lambda(f)=1+(r-1)/(1-f).
m0=f0*L/r
n0=f0*L
y0=R-(r-f0)/f0*arb('1.5')
assert arb('1.2511') < m0 < arb('1.2512')
assert arb('1.8146') < n0 < arb('1.8147')
assert arb('2.1617') < y0 < arb('2.1619')
M=L-(1-fstar)*R/lam
assert M < arb('2.33')

def F(x): return leg_eval(Flegs[1],x-alpha)
def D(x):
    if x < beta: return leg_eval(Dlegs[0],x)
    if x > beta: return leg_eval(Dlegs[1],x-beta)
    # Only used on certified subintervals; split at beta below instead.
    raise AssertionError('split at beta')

assert F(m0) < arb('-.688')
assert F(arb('1.5')) < arb('-.73')
assert arb('-.644') < F(n0)
assert leg_eval(Dlegs[0],m0) < arb('-.603')
assert arb('-.389') < F(y0)
assert -C > arb('-.274')
assert leg_derivative(Flegs[1],arb('1.5')-alpha) > 0
assert leg_derivative(Flegs[1],m0-alpha) < 0
assert leg_derivative(Flegs[1],beta) > 0
assert leg_derivative(Dlegs[0],m0) < 0
assert leg_derivative(Dlegs[0],beta) < 0
assert leg_derivative(Dlegs[1],arb(0)) < 0
assert leg_derivative(Dlegs[1],arb('1.5')-beta) < 0

# On an arc of length < pi/2, endpoint derivative signs and positive amplitude
# determine at most one critical point. The above signs prove the initial-region
# bounds; now certify D < F on the remaining region by interval subdivision.
least=arb(1)
for j in range(1000):
    x=(arb('1.5')+arb('0.83')*j/1000).union(arb('1.5')+arb('0.83')*(j+1)/1000)
    diff=F(x)-D(x)
    assert diff > arb('0.07')
    least=min(least,diff.lower())
print('PASS: deep-profile domination on [1.5,2.33], lower bound',least)

# Sharpness continuation: at equal height x=L-d(y), y>=y*, both constant
# pre-time speeds and constant post-time speeds belong to [1,lambda*].
# Concavity bounds d(y)/(R-y) between its value at y* and its endpoint limit.
e0=alpha-zstar
ratio0=dstar/e0
ratio_end=v/w
dC=inv(-C)
assert 1 < (L+zstar)/(L-dstar) < lam
assert R/(L-dC) < arb('1.67') < lam
assert arb('0.52') < ratio0 < arb('0.53')
assert arb('1.22') < ratio_end < arb('1.23')
assert ratio0 < 1 < ratio_end
assert 1/ratio0 < arb('1.93') < lam
assert ratio_end < lam
assert dstar < e0
print('PASS: collision witnesses cover every fraction at lambda*, by continuity.')
print('PASS: exact native profiles, threshold constants and analytical-proof guards.')
