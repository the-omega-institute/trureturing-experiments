"""Full two-step source cocycle: exact algebra and directed bound certificates.

The analytic source/cocycle and original physical suppliers are premises.
Finite checks do not establish their realization or any physical root pair.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 320
BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
checks = 0

def check(p):
    global checks
    assert p
    checks += 1

def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

zlo, zhi = F('.543237739407233572'), F('.543237739407233574')
slo, shi = (2*zlo-1)/(1-zlo), (2*zhi-1)/(1-zhi)
sb = arb(ball((slo+shi)/2), ball((shi-slo)/2).upper())
Qb, zb, wb = 2+sb, (1+sb)/(2+sb), 1/(1+sb)
beta = arb.pi()**2/48
kappa = (2*arb.pi()).log()-arb.const_euler()
D = lambda t: beta-t*(-t.log()+1-kappa)-t**2/2
Dp = lambda t: t.log()+kappa-t
CD = D(zb)+zb**3*D(wb)
CDp = (Dp(zb)+3*zb**2*D(wb)-zb*Dp(wb))/Qb**2
BJamp = arb(29)/27*beta*zb**3*(1+wb**3)
BJp = beta*(5*zb**2+arb(29)/9*zb**2*wb**3+5*zb*wb**2)/Qb**2
weighted_Dp = 3*Qb**2*CD+Qb**3*CDp
weighted_Jp_bound = 3*Qb**2*BJamp+Qb**3*BJp
weighted_full_bound = abs(weighted_Dp)+weighted_Jp_bound
force_loss = 3*Qb**2*beta+weighted_full_bound
check(BJp < arb(17)/100)
check(weighted_full_bound < arb(973)/200)
check(force_loss < 8)

# Signed kernel total variation, without dropping either complete integral.
x = sp.symbols('x', positive=True)
kernel = 2*(x-3)/x**4
negative = -sp.integrate(kernel, (x, 1, 3))
positive = sp.integrate(kernel, (x, 3, sp.oo))
check(negative == sp.Rational(28,27))
check(positive == sp.Rational(1,27))
check(negative+positive == sp.Rational(29,27))
check(positive-negative == -1)

# The two Gauss steps have positive total orientation and cubic weight Q^-3.
s,t = sp.symbols('s t', positive=True)
Q, h, w = 2+s, (1+s)/(2+s), 1/(1+s)
check(sp.cancel(1/h-1-w) == 0)
check(sp.cancel(1/w-1-s) == 0)
check(sp.cancel(h*w-1/Q) == 0)
check(sp.cancel(sp.diff(h,s)-1/Q**2) == 0)
check(sp.cancel(sp.diff(w,s)+w**2) == 0)
J = sp.Function('J')
BJ = J(h)+h**3*J(w)
formula = (sp.diff(J(t),t).subs(t,h)+3*h**2*J(w)
           -h*sp.diff(J(t),t).subs(t,w))/Q**2
check(sp.simplify(sp.diff(BJ,s)-formula) == 0)

# Both root equations carry the SAME delta. Scaling changes its coefficient.
a,b,delta,be = sp.symbols('a b delta beta', positive=True)
Ca,Cb,ga,gb,fa,fb = sp.symbols('Ca Cb ga gb fa fb')
qa,qb = 2+a,2+b
ea,eb = delta+be+ga-Ca-fa/qa**3, delta+be+gb-Cb-fb/qb**3
check(sp.expand(eb-ea).coeff(delta) == 0)
check(sp.expand(qb**3*eb-qa**3*ea).coeff(delta) == sp.expand(qb**3-qa**3))
matrix = sp.Matrix([[1,-qa**-3,0],[1,0,-qb**-3]])
check(matrix.rank() == 2)
check(matrix*sp.Matrix([1,qa**3,qb**3]) == sp.zeros(2,1))

# Exact two-endpoint transport and root residual for different data/widths.
for n in range(1,25):
    aa = slo+(shi-slo)*F(n,50)
    bb = aa+(shi-slo)*F(1,n+51)
    ha,hb = (1+aa)/(2+aa),(1+bb)/(2+bb)
    wa,wwb = 1/(1+aa),1/(1+bb)
    check(slo < aa < bb < shi)
    check(hb-ha == (bb-aa)/((2+aa)*(2+bb)))
    check(wa-wwb == (bb-aa)/((1+aa)*(1+bb)))
    check(zlo < ha < hb < zhi)
    de,be0,ca,cb = F(n),F(2,7),F(-n,13),F(n+1,17)
    ffa,ffb = F(3*n,41),F(-5*n,43)
    gaa = ca-be0+ffa/(2+aa)**3-de
    gbb = cb-be0+ffb/(2+bb)**3-de
    check(de == ca-be0-gaa+ffa/(2+aa)**3)
    check(de == cb-be0-gbb+ffb/(2+bb)**3)
    check(ffb-ffa == (2+bb)**3*(de+be0+gbb-cb)
          -(2+aa)**3*(de+be0+gaa-ca))

# A concrete terminal rational lies strictly inside the SAME measured box.
c = F(1388436926,7333704279)
check(slo < c < shi)
num,den = c.numerator,c.denominator
digits = []
while num:
    d,rem = divmod(den,num)
    digits.append(d)
    den,num = num,rem
even = digits if len(digits)%2 == 0 else digits[:-1]+[digits[-1]-1,1]
odd = digits if len(digits)%2 == 1 else digits[:-1]+[digits[-1]-1,1]
check(len(even)%2 == 0 and len(odd)%2 == 1)
def cf_matrix(ds):
    p0,p1,q0,q1 = 1,0,0,1
    for d in ds:
        p0,p1,q0,q1 = p1,p0+d*p1,q1,q0+d*q1
    return p0,p1,q0,q1
for ds,sgn in ((even,1),(odd,-1)):
    pp,p,rr,q = cf_matrix(ds)
    check(F(p,q) == c)
    check(pp*q-p*rr == sgn)
    for n in (8,16,32,64):
        tt = F(1,2**n)
        im = F(p+pp*tt,q+rr*tt)
        check(im-c == sgn*tt/(q*(q+rr*tt)))
        if n >= 64:
            check(slo < im < shi)

# Complete physical integrating-factor covariance; no independent error canceled.
S0,S1,ell,e,ep,m = sp.symbols('S0 S1 ell e ep m')
S2 = (2*S0+S1)+(S0+S1)*s
check(sp.cancel(Q*(S0+S1*h)-S2) == 0)
B2 = 3*sp.diff(S2,s)/S2-ell/S2**2
flux = -B2*m*S2**3*e +m*(3*S2**2*sp.diff(S2,s)*e-S2*ep)
check(sp.cancel(flux+m*S2*(ep-ell*e)) == 0)

prior_path = ROOT/'r520/surviving_force.json'
prior = json.loads(prior_path.read_text())
check(prior['same_height'] and prior['same_anchor_delta_retained'])
K = arb(prior['K'])
K2 = ball(2+slo)*K-8
check(K2 > arb(13)/10*arb(10)**4046)
result = {
    'scope':'conditional written mathematics and finite supporting arithmetic; not Lean acceptance',
    'fixed_repository_input':'0e355e3b4a7476672d16046caaed5aa2adb52ef5',
    'r520_sha256':digest(prior_path),
    'same_z_box':[str(zlo),str(zhi)],
    'terminal_s_box':[str(slo),str(shi)],
    'J_kernel_negative_mass':str(negative),
    'J_kernel_positive_mass':str(positive),
    'J_total_variation':str(negative+positive),
    'unscaled_full_J_derivative_bound':str(BJp),
    'weighted_smooth_derivative':str(weighted_Dp),
    'weighted_J_derivative_bound':str(weighted_Jp_bound),
    'weighted_complete_derivative_bound':str(weighted_full_bound),
    'complete_force_loss':str(force_loss),
    'conditional_two_step_force_K2':str(K2),
    'terminal_rational_cusp':str(c),
    'cusp_left_margin':str(c-slo),'cusp_right_margin':str(shi-c),
    'even_cusp_digits':even,'odd_cusp_digits':odd,
    'two_endpoint_anchor_matrix_rank':2,
    'original_anchor_not_rebased':True,
    'both_complete_integrals_and_all_physical_errors_retained':True,
    'physical_root_existence_or_uniqueness_claimed':False,
    'Lean_verification_claimed':False,
    'assertions':checks,
}
(BASE/'complete_two_step.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
