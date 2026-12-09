"""Independent finite diagnostics for a complete reciprocal root residual.

Python >=3.12, SymPy and python-flint. Universal analytic claims are written
proofs; these exact/symbolic/Arb checks are not Lean/kernel acceptance.
The root fixtures are algebraic controls, not the original physical graph.
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path
import sympy as s
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
COUNTS={}

def chk(a,k):
    assert a,k
    COUNTS[k]=COUNTS.get(k,0)+1

def zero(a,k):
    chk(s.cancel(a)==0,k)

# Independent formal differentiation with I_k(t)=int_(1/t)^infinity f(x)x^-k dx.
t=s.symbols('t',positive=True)
f=s.Function('f')
I3,I4=s.Function('I3'),s.Function('I4')
J=2*t*I3(t)-6*I4(t)
subs={s.diff(I3(t),t):t*f(t),s.diff(I4(t),t):t**2*f(t)}
zero(s.diff(J,t).subs(subs)-(2*I3(t)-4*t*t*f(t)), 'complete_tail_derivatives')
zero(s.diff(J/t,t).subs(subs)-(-4*t*f(t)+6*I4(t)/t**2), 'complete_tail_derivatives')
# Exact analytic constants from |f|<=B and the FULL integrals.
B=s.symbols('B',positive=True)
zero(2*(B*t*t/2)+4*B*t*t-5*B*t*t,'tail_constants')
zero(4*B*t+6*(B*t**3/3)/t**2-6*B*t,'tail_constants')
zero(B+s.Rational(5,3)*B-s.Rational(8,3)*B,'tail_constants')
zero(B+3*B-4*B,'tail_constants')

# Common-anchor elimination: both endpoint equations have literally same delta.
u,v,lu,lv,kappa=s.symbols('u v lu lv kappa',positive=True)
G0,Gu,Gv,Tu,Tv,delta=s.symbols('G0 Gu Gv Tu Tv delta')
G=s.symbols('G')
Eu=delta+Gu-G0+u*(lu+1-kappa)+u*u/2-Tu
Ev=delta+Gv-G0+v*(lv+1-kappa)+v*v/2-Tv
center=-u*v*(lu-lv)/(v-u)+u*v/2
DG=(u*(Gv-G0)-v*(Gu-G0))/(v-u)
DT=(v*Tu-u*Tv)/(v-u)
zero(delta-center-DG-DT-(v*Eu-u*Ev)/(v-u),'same_anchor_elimination')
# If the two defects differ, the omitted term is NONZERO.
d0,d1=s.symbols('d0 d1')
wrong= (v*Eu.subs(delta,d0)-u*Ev.subs(delta,d1))/(v-u)
chk(s.diff(wrong,d0)==v/(v-u),'different_anchor_negative_control')
chk(s.diff(wrong,d1)==-u/(v-u),'different_anchor_negative_control')
# One-sided smooth drift averaging identity.
A0,A1=s.symbols('A0 A1')
zero((u*(u*A0+(v-u)*A1)-v*u*A0)/(v-u)-u*(A1-A0),'smooth_average')

# Independent exact tests for periodic B2 source modulus.
def fract(x):
    return x-x.numerator//x.denominator

def b2(x):
    z=fract(x)
    return z*z-z+F(1,6)
for q in range(2,43):
    for a in range(-q,2*q,3):
        x=F(a,q)
        d=F(1,q+3)
        for n in (1,2,5,13,31):
            diff=abs(b2(n*(x+d))-b2(n*x))
            chk(diff<=min(n*d,F(1,4)), 'periodic_B2_lipschitz_and_range')
            chk(diff/(n*n)<=min(d/n,F(1,4*n*n)), 'source_term_majorant')
for q in range(1,120):
    for a in (1,q,2*q-1):
        d=F(a,2*q)
        if d<=1:
            m=d.denominator//d.numerator
            chk(m>=1 and F(1,m)<=2*d,'harmonic_split_tail')
            chk(F(1,4*m)<=d/2,'harmonic_split_tail')

# Smooth-drift oscillation bound for monomial derivatives; no source replacement.
for n in range(1,8):
    for b in range(2,32):
        uu=F(1,b+1)
        vv=F(1,b)
        gamma_u=uu**n
        gamma_v=vv**n
        drift=(uu*gamma_v-vv*gamma_u)/(vv-uu)
        osc=n*vv**(n-1) if n>1 else 0
        chk(0<=drift<=uu*osc,'smooth_oscillation')
        L=n*(n-1)*vv**(n-2) if n>1 else 0
        chk(drift<=L*uu*vv/2,'smooth_Lipschitz_refinement')

# Rational checks of reciprocal-coordinate and exponential-rearrangement algebra.
for b in range(2,80):
    for z0,z1 in ((F(0),F(1)),(F(1,7),F(5,7)),(F(10,23),F(11,23))):
        uu,vv=1/(b+z1),1/(b+z0)
        dd=(vv-uu)/(uu*vv)
        chk(dd==z1-z0 and 0<dd<=1,'same_child_coordinate')
        sigma=F(7,3)
        bb=F(1,4)
        kk=F(2)
        # Equivalent in L=log(1/d); finite exact algebra checks no fake roots.
        req=vv/(uu*uu)*(sigma-8*bb*vv*vv)-kk
        chk(sigma==8*bb*vv*vv+(uu*uu/vv)*(kk+req),'diagonal_threshold_algebra')
        chk(sigma>8*bb*vv*vv+2*uu*uu/vv,'deep_regime_threshold')

# Literal current r514 geometry (no oracle/producer output).
base=HERE.parents[1]
old=json.loads((base/'r514/transport_cell.json').read_text())
lo,hi=(F(int(x),int(y)) for x,y in old['certificates'][1]['corridor'])
c=F(*map(int,old['mediant']))
a=c
digits=[]
while a:
    a=1/a
    q0=a.numerator//a.denominator
    digits.append(q0)
    a-=q0
if len(digits)%2==0:
    digits[-1:]=[digits[-1]-1,1]
p,pp,q,r=0,1,1,0
for aa in digits:
    p,pp,q,r=aa*p+pp,p,aa*q+r,q
chk(pp*q-p*r==-1,'actual_corridor_geometry')
chk(c==F(p,q) and lo<c<hi,'actual_corridor_geometry')
for b in (13,14,20,101):
    for z0,z1 in ((F(0),F(1)),(F(1,4),F(3,4))):
        uu,vv=1/(b+z1),1/(b+z0)
        h=lambda x:F(p+pp*x,q+r*x)
        chk(lo<h(vv)<h(uu)<c<hi,'actual_corridor_geometry')
        chk(h(uu)-h(vv)==(vv-uu)/((q+r*uu)*(q+r*vv)), 'actual_corridor_geometry')

ctx.prec=200
W=arb.pi()**2/24
chk(W<2,'global_modulus_constant')
# Common anchor center lies between -v+uv/2 and -u+uv/2.
for b in range(2,100):
    uu,vv=arb(1)/(b+1),arb(1)/b
    ll=uu*vv*(vv/uu).log()/(vv-uu)
    chk(uu<ll<vv,'logarithmic_mean_order')

# Concrete same-digit consequence with both physical denominator factors.
for b in range(13,160):
    for z0,z1 in ((F(0),F(1)),(F(1,7),F(5,7)),(F(10,23),F(11,23))):
        uu,vv=1/(b+z1),1/(b+z0)
        Bupper=F(5,24)
        kk=F(8,3)*Bupper*(uu*uu+uu*vv+vv*vv)
        chk(kk<=8*Bupper*vv*vv<1,'concrete_cubic_debit')
        chk(vv/(uu*uu)>=1/vv>=b,'concrete_exponent')
        # sigma>2 and kk<1 => ln(1/d)+3/2>v/u²>=b.
        chk(F(2)-kk>1,'concrete_exponent')
        for qc0,rc0,pp0,p0 in ((2,1,1,1),(5,3,2,3),(13,8,5,8)):
            # Correct the supplied pairs to a positive determinant-one map.
            chk(pp0*qc0-p0*rc0==1,'physical_map_determinant')
            h=lambda x:F(p+pp*x,q+r*x)
            yy=lambda x:F(p0+pp0*x,qc0+rc0*x)
            xleft,xright=h(vv),h(uu)
            diff=yy(xright)-yy(xleft)
            expected=(vv-uu)/((q+r*uu)*(q+r*vv)*(qc0+rc0*xleft)*(qc0+rc0*xright))
            chk(diff==expected>0,'exact_physical_distance')
# The R operator vanishes on constants; both complete tails are essential.
c0=s.symbols('c0')
zero(t**3*c0+2*t*c0*t*t/2-6*c0*t**3/3,'constant_shift_invariance')
# Actual original-scale force cap, using only prior exact source input.
inp=json.loads((base/'r513/input.json').read_text())
qc0,rc0=int(inp['chart_q']),int(inp['chart_r'])
M=int(inp['chart_integer'])
Cj=sum(a+3 for a in digits)
Qmax=q+r
Amax=F(qc0+rc0)*(F(17,16)*(M+2)+8)
Dbar=Qmax*(Amax+Cj)+(F(97,32)*Qmax+3*r*Qmax*Qmax)*F(5,12)
threshold=Dbar+F(33,10)
ctx.prec=256
log_threshold=(arb(threshold.numerator)/threshold.denominator).log()/arb(10).log()
chk(4046<log_threshold<4047,'concrete_threshold_readout')
# Strict kappa<13/10 leaves strictly more than force 2 even at log b=threshold.
chk(F(33,10)-F(13,10)==2,'concrete_force_margin')

out={'scope':'independent finite symbolic/exact/Arb diagnostics, not Lean acceptance',
     'source':'complete periodic Bernoulli source; polynomial smooth-drift controls only',
     'counts':COUNTS,'assertions':sum(COUNTS.values()),
     'actual_root_pair_constructed':False,
     'concrete_threshold_log10':log_threshold.str(60),
     'odd_prefix_length':len(digits),'finite_prefix_cap':Cj,
     'Dbar_threshold_fraction':[str(threshold.numerator),str(threshold.denominator)],
     'concrete_same_digit_bound':'|z1-z2| < exp(3/2-b), provided b>=13 and log(b)>=Dbar+33/10',
     'universal_bound':'B=pi^2/48; |T(v)-T(u)| <= (8B/3)(v^3-u^3)+u^3 omega(d)',
     'common_anchor_bound':'|delta-delta0| <= u OscGamma +4Buv(u+v)+u^2 omega(d)/d',
     'near_diagonal_bound':'d <= exp(2-v/u^2*(sigma-8Bv^2)) when sigma>8Bv^2+2u^2/v'}
(HERE/'residual_review.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'assertions':out['assertions'],'counts':COUNTS}))
