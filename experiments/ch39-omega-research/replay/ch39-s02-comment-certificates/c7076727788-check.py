# Independent replay for note 7076727788 (conserved sources read only the transverse response; Proca tower).
import sympy as sp, mpmath as mp, random
random.seed(5)
k = sp.symbols('k0:4', real=True); s = sum(ki**2 for ki in k)
Ff = sp.Function('F')
# potential Lambda with gradient k F(k^2): Lambda = Phi(k^2)/2 with Phi' = F
Phi = sp.Function('Phi')
Lam = Phi(s)/2
grad = [sp.diff(Lam, ki) for ki in k]
Hs = sp.Matrix(4, 4, lambda i, j: sp.diff(Lam, k[i], k[j]))
sym = sp.Symbol('s')
pred = sp.Matrix(4, 4, lambda i, j: sp.Subs(sp.Derivative(Phi(sym), sym), sym, s).doit()*(1 if i == j else 0)
                 + 2*sp.Subs(sp.Derivative(Phi(sym), sym, 2), sym, s).doit()*k[i]*k[j])
assert sp.simplify(Hs - pred) == sp.zeros(4, 4)
print("OK Hessian of isotropic potential with gradient k F(k^2) is F delta + 2F' k k")
# numeric contraction tests with a concrete F (arbitrary smooth): F(s)=sum a/(s+b)
a_ = [sp.Rational(3, 10), sp.Rational(1, 2), sp.Rational(1, 5)]; b_ = [sp.Rational(2), sp.Rational(5), sp.Rational(9)]
norm = sum(ai/bi for ai, bi in zip(a_, b_)); a_ = [ai/norm for ai in a_]
assert sum(ai/bi for ai, bi in zip(a_, b_)) == 1
sv = sp.Symbol('s', positive=True)
F = sum(ai/(sv+bi) for ai, bi in zip(a_, b_)); Fp = sp.diff(F, sv)
for trial in range(5):
    kv = sp.Matrix([sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for _ in range(4)])
    if kv.dot(kv) == 0: continue
    ss = kv.dot(kv)
    H = F.subs(sv, ss)*sp.eye(4) + 2*Fp.subs(sv, ss)*kv*kv.T
    D = sum((ai*(sp.eye(4) + kv*kv.T/bi)/(ss+bi) for ai, bi in zip(a_, b_)), sp.zeros(4, 4))
    # conserved sources: k.J = 0
    J = sp.Matrix([sp.Rational(random.randint(-9, 9), 3) for _ in range(4)]); J = J - kv*(kv.dot(J))/ss
    Jp = sp.Matrix([sp.Rational(random.randint(-9, 9), 7) for _ in range(4)]); Jp = Jp - kv*(kv.dot(Jp))/ss
    assert sp.simplify((J.T*H*Jp)[0] - F.subs(sv, ss)*J.dot(Jp)) == 0
    assert sp.simplify((J.T*D*Jp)[0] - F.subs(sv, ss)*J.dot(Jp)) == 0
    assert sp.simplify(kv.T*H - (F + 2*sv*Fp).subs(sv, ss)*kv.T) == sp.zeros(1, 4)
    assert sp.simplify(kv.T*D - kv.T) == sp.zeros(1, 4)
    assert sp.simplify(D - (F.subs(sv, ss)*sp.eye(4) + (1-F.subs(sv, ss))/ss*kv*kv.T)) == sp.zeros(4, 4)
print('OK J.H.J\' = J.D.J\' = F J.J\' for conserved J; k.H = L(s) k with L=F+2sF\'; k.D = k (longitudinal eigenvalue 1); D = F delta + (1-F)/s kk')
# general algebra: sum a/(b(s+b)) = (sum a/b - F)/s
aa, bb = sp.symbols('a b', positive=True)
assert sp.simplify(aa/(bb*(sv+bb)) - (aa/bb - aa/(sv+bb))/sv) == 0
print('OK termwise a/(b(s+b)) = (a/b - a/(s+b))/s, so kk-coefficient = (1-F)/s when sum a/b = 1')
# Euclidean Proca propagator inverts the Proca kernel
m2 = sp.Symbol('m2', positive=True)
kv = sp.Matrix(k)
Kop = (s + m2)*sp.eye(4) - kv*kv.T
Dp = (sp.eye(4) + kv*kv.T/m2)/(s + m2)
assert sp.simplify(Kop*Dp - sp.eye(4)) == sp.zeros(4, 4)
print('OK Euclidean Proca: [(k^2+m^2) delta - k k]^{-1} = (delta + k k/m^2)/(k^2+m^2)')
# arithmetic normalization: a_j/b_j = m_j/(S gamma_j^2) = p_j sums to 1 (checked numerically via S and zeros in other replays)
# limit s->0 of (1-F)/s = -F'(0) finite
lim = sp.limit((1-F)/sv, sv, 0); assert sp.simplify(lim + Fp.subs(sv, 0)) == 0
print('OK s->0 limit of (1-F)/s is -F\'(0) (finite)')

# --- auxiliary (external claim): does an isotropic 4-component law with 1D marginal f=W/xi(1/2) exist?
# For isotropic X in R^4 with radial law mu, the marginal is f(u)=int (2/(pi r^2)) sqrt(r^2-u^2) dmu(r).
# A sufficient condition is that f(u) is convex as a function of v=u^2 (then the Abel inversion gives a positive measure).
mp.mp.dps = 30
def Wd(uu, j):
    P = [lambda y: 4*y*y-6*y, lambda y: -8*y**3+30*y**2-15*y, lambda y: 16*y**4-112*y**3+165*y**2-mp.mpf(75)/2*y][j]
    tot = mp.mpf(0); n = 1
    while True:
        y = mp.pi*n*n*mp.exp(2*uu); t = mp.exp(-y)*P(y); tot += t
        if abs(t) < mp.mpf(10)**-40 and n > 2: break
        n += 1
    return mp.exp(uu/2)*tot
vals = []
for i in range(1, 300):
    uu = mp.mpf(i)/100
    c = Wd(uu, 2) - Wd(uu, 1)/uu    # sign of d^2 f/dv^2 (times 4u^2 xi(1/2))
    vals.append((uu, c))
neg = [v for v in vals if v[1] <= 0]
print('auxiliary: f\'\'-f\'/u > 0 on u in (0,3) grid?', len(neg) == 0, ('first nonpositive at u=%s' % mp.nstr(neg[0][0], 4)) if neg else '')
print('ALL CHECKS PASSED')
