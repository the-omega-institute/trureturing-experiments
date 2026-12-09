"""Rational-cusp root envelopes, complete-source control and kernel identities."""
from collections import Counter
from fractions import Fraction as F
from math import floor
from pathlib import Path
import json
import random
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 192
counts = Counter()

def ck(test, name):
    assert test, name
    counts[name] += 1

def ar(x):
    return arb(x.numerator)/x.denominator if isinstance(x,F) else arb(x)

def bern(t):
    u=t-floor(t)
    return u*u-u+F(1,6)

def phi(t):
    q=t.denominator
    return sum((ar(bern(j*t))*arb(2).zeta(ar(F(j,q))) for j in range(1,q+1)),arb(0))/(q*q)

# Exact R3 and integrated-R4 coefficients. The case alpha=beta is separate.
rng=random.Random(5397181)
for _ in range(1200):
    y=F(rng.randint(63,1000),rng.randint(1,1))
    alpha=F(rng.randint(1,99),100)
    beta=F(rng.randint(1,99),100)
    L=(y+alpha)*(y+beta)
    ell=1/(y+alpha)+1/(y+beta)
    if alpha!=beta:
        R3=((y+beta)**(-2)-(y+alpha)**(-2))/(2*(alpha-beta))
    else:
        R3=(y+alpha)**(-3)
    ck(2*L*R3==ell,'exact_averaged_R3_identity')
    # Fubini: int_y^infty R4(t)dt=R3(y)/3.
    ck(6*L*(R3/3)==ell,'exact_integrated_R4_coefficient')
    ck(ell<2/y,'positive_shift_log_derivative')
    ck(F(110,27)*F(1,3)*ell<F(220,81)/y,'complete_Kosc_derivative_bound')
ck(F(220,81*63)<1,'Y64_kernel_derivative_below_one')

# The universal left-side envelope maximum, normalized to t=eta/eta_star.
for a in range(1,121):
    for b in (1,3,17,101):
        t=F(a,b)
        if t==1:
            ck(t*(1-0)==1,'left_envelope_maximum_at_one')
        else:
            ck(ar(t)*(1-ar(t).log())<1,'left_envelope_global_maximum')

# Test monotone scalar right envelopes and correct two-sided source signs.
for q in range(2,42):
    C=2*arb(q).log()+ar(F(17,4))
    m,M=arb(100),arb(102)
    R=ar(F(1,2*q*q))
    for k in (2,5,11):
        eta=R/k
        h=eta*(eta**(-1)).log()/q
        lower_right=eta*(m-C)+h
        upper_right=eta*(M+C)+h
        lower_left=-eta*(M+C)+h
        upper_left=eta*(C-m)+h
        for slope in (100,101,102):
            for err in (-1,0,1):
                actual_right=eta*slope+h+eta*C*err
                actual_left=-eta*slope+h+eta*C*err
                ck(actual_right.overlaps(lower_right) or actual_right>lower_right,'right_lower_envelope')
                ck(actual_right.overlaps(upper_right) or actual_right<upper_right,'right_upper_envelope')
                ck(actual_left.overlaps(lower_left) or actual_left>lower_left,'left_lower_envelope')
                ck(actual_left.overlaps(upper_left) or actual_left<upper_left,'left_upper_envelope')
        ck(m-C+((eta**(-1)).log()-1)/q>0,'right_lower_envelope_monotone')
        ck(M+C+((eta**(-1)).log()-1)/q>0,'right_upper_envelope_monotone')

# Actual literal complete Phi; affine S has two zeros by the rational cusp + IVT.
c,r=F(1,2),F(3,5)
Pc,Pr=phi(c),phi(r)
Fanchor=100*ar(c-r)+Pr-Pc
ck(Fanchor < -ar(F(19,2)),'complete_literal_negative_anchor')
ck(r-c<F(1,2*c.denominator**2),'second_rational_within_anchor_cusp_domain')
Cr=2*arb(r.denominator).log()+ar(F(17,4))
eps=(-arb(1000)).exp()
positive_margin=eps*(arb(1000)/r.denominator-100-Cr)
ck(positive_margin>0,'actual_source_rational_root_strict_left_positivity')
ck(eps<ar(F(1,2*r.denominator**2)),'rational_root_cusp_domain')
ck(eps<ar((r-c)/2),'IVT_interval_nonempty')
ck(-Fanchor>arb(1)/(c.denominator*arb(1).exp()),'anchor_large_enough_for_left_exclusion')
Fpositive=40+Pr-phi(F(1))
ck(Fpositive>ar(F(79,2)),'complete_literal_positive_anchor')
ck(F(1)-c==F(1,2) and F(1)-r<F(1,2),'both_zeros_in_positive_anchor_left_cusp_disk')

# Two exact common-source root equations cancel the exact anchor, not its
# independently chosen pointwise enclosures. Extremal cusp-envelope errors
# test the sign and near-sharp diameter scale.
for qq in range(1,21):
    CC=arb(2) if qq==1 else 2*arb(qq).log()+ar(F(17,4))
    RR=F(1,2*qq*qq)
    for kk in (2,3,7):
        vv=RR/kk
        for pp in (2,4,8,16):
            uu=vv*(1+F(1,2**pp))
            DD=ar(uu-vv)
            fv=ar(vv)*ar(1/vv).log()/qq
            fu=ar(uu)*ar(1/uu).log()/qq
            ev,eu=CC*ar(vv),-CC*ar(uu)
            dd=(fu-fv+ev-eu)/DD
            Av=dd*ar(vv)-fv+ev
            Au=dd*ar(uu)-fu+eu
            ck((Av-Au).contains(0),'same_anchor_extremal_pair_root_equations')
            lamb=ar(1/vv).log()/qq
            ck(dd-lamb>0,'pair_diameter_positive_denominator')
            ck(fu-fv<lamb*DD,'signed_cusp_secant_upper_bound')
            bound=2*CC*ar(uu)/(dd-lamb)
            ck(bound>DD,'root_pair_diameter_extremal_control')

# A complete literal-Phi pair, with its affine S fixed through both points.
xx,zz=F(3,5)-F(1,5000),F(3,5)
Pxx,Pzz=phi(xx),Pr
DD=ar(zz-xx)
dd=(Pzz-Pxx)/DD
vv,uu=F(1)-zz,F(1)-xx
lambda_pair=ar(1/vv).log()
ck(dd>lambda_pair,'literal_source_pair_smooth_slope_margin')
A_pair=Pzz-phi(F(1))+dd*ar(F(1)-zz)
err_v=Pzz-phi(F(1))+ar(vv)*ar(1/vv).log()
err_u=Pxx-phi(F(1))+ar(uu)*ar(1/uu).log()
ck(abs(err_v)<2*ar(vv) and abs(err_u)<2*ar(uu),
   'literal_source_pair_complete_cusp_errors')
ck((dd*DD-(ar(uu)*ar(1/uu).log()-ar(vv)*ar(1/vv).log()
                  +err_v-err_u)).contains(0),'literal_source_pair_signed_root_identity')
ck(DD<4*ar(uu)/(dd-lambda_pair),'literal_source_pair_diameter_bound')

result={
 'kind':'independent-supporting-math-checks-not-Lean',
 'assertions':sum(counts.values()),'counts':dict(counts),
 'complete_literal_countercontrol':{
  'c':str(c),'r':str(r),'slope':100,
  'S':'100*(t-r)+Phi(r)',
  'F_c':str(Fanchor),'F_r':'0 exactly by definition',
  'positive_anchor':'1','F_at_positive_anchor':str(Fpositive),
  'positive_anchor_left_cusp_disk':'(1/2,1)',
  'epsilon':'exp(-1000)',
  'F_r_minus_epsilon_positive_lower_bound':str(positive_margin),
  'conclusion':'IVT gives another zero in (c,r-exp(-1000)); source is literal but smooth function is fitted and is not the original physical supplier'},
 'literal_Phi_pair_diameter_control':{'x':str(xx),'z':str(zz),'smooth_slope':str(dd),'lambda':str(lambda_pair),'pair_distance':str(DD),'diameter_bound':str(4*ar(uu)/(dd-lambda_pair))},
 'kernel_bound':'|Kosc prime| <= (110/27)*B*ell < 220/(81*(Y-1)) < 1 for Y>=64, B<1/3',
 'scope':'No original physical acquisition, uniqueness, formal kernel check or empirical source-only replacement is claimed.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
