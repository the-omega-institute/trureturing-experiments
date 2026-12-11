"""Exact algebra and finite directed support for two conditional shift55 refinements.

The AC integration and original suppliers remain mathematical premises.
No physical-source realization, original-pair exclusion or Lean claim.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys
import sympy as sp
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COUNTS=Counter()
def ck(v,k):
    assert v,k
    COUNTS[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=60000
    a,b,C,fb,I1a,I1b,I2a,I2b=sp.symbols('a b C fb I1a I1b I2a I2b')
    Kab=(a*a+a*b+b*b)*fb+2*I1a+(-6*(I2b-I2a)+2*b*(I1b-I1a))/(b-a)
    Rb=b**3*fb-6*I2b+2*b*I1b
    joint=a*b*(a+b)*fb+6*I2a+a/(b-a)*(2*b*(I1b-I1a)-6*(I2b-I2a))
    ck(sp.cancel(b*Kab-Rb-joint)==0,'joint_endpoint_cancellation_identity')
    s=sp.symbols('s')
    kernel=2*b*s-6*s*s
    d=sp.symbols('d',nonnegative=True)
    ck(sp.expand((-kernel).subs(s,a+d)-(2*(a+d)*(3*a-b)+6*d*(a+d)))==0,'kernel_nonnegative_given_b_less_three_a')
    kint=sp.integrate(-kernel,(s,a,b))
    ck(sp.expand(kint-(b-a)*(b*b+a*b+2*a*a))==0,'exact_single_sign_kernel_integral')
    joint_bound=C*a*b*(a+b)+2*C*a**3+C*a/(b-a)*kint
    sharp=C*a*(2*b*b+2*a*b+4*a*a)
    ck(sp.cancel(joint_bound-sharp)==0,'all_joint_terms_including_both_endpoint_debits')
    ck(sp.expand((8*C*a*b*b-sharp).subs(b,a+d)-C*a*(10*a*d+6*d*d))==0,'joint_bound_at_most_eight_Cab_squared')
    improved=Q(16,49)+Q(64,7)+Q(4,7)+16
    inherited=Q(192,343)+Q(64,7)+Q(4,7)+16
    ck(improved==Q(1276,49)<Q(9012,343)==inherited<49,'improved_full_common_M_residual')
    ck(Q(1,7)<3*Q(1,8),'entire_original_t_rectangle_has_single_sign_kernel')
    # Closed positive-factor forms certify all coefficient comparisons.
    H,v=sp.symbols('H v',positive=True)
    beta=29675+77057*H
    alpha=1640543+4259994*H
    ck(sp.expand(alpha-55*beta-(8418+21859*H))==0,'alpha_strictly_greater_fiftyfive_beta')
    Astar=alpha*v+beta
    ck(sp.cancel(Astar/alpha-(v+beta/alpha))==0,'same_return_threshold_ratio_identity')
    L,U=Q('.06331420769391'),Q('11.84146502007263')
    ck(0<L<U and L+Q(1,55)<Q(1,12),'coarse_ratio_below_one_twelfth')
    R=2**42
    ck(12*2**46-R==191*R,'actual_derivative_supplier_forces_191_R')
    width=Q(2,573*R)
    rectangle=1/L-1/U
    ck(rectangle>width>0,'full_rectangle_extension_contradicts_range_supplier')
    # Native original-H/Y inputs verify the quantitative premise used above.
    paths=['r611/native_child.json','r558/joint_supplier.json','r686/refined_source.json']
    native,sup,source=[json.loads((ROOT/p).read_text()) for p in paths]
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    B=5*q+q0;HH=Q(34*q+7*q0,B)
    Y=arb(sup['physical']['fresh_Y_ball_absolute_precision_retained'])
    lam0=arb(B)*(Y-2-arb(B).log())
    aa=Q(1640543)+4259994*HH;bb=Q(29675)+77057*HH
    star=aa*L+bb
    ck(6<HH<7 and bb>0 and aa>55*bb,'actual_positive_coefficient_domain')
    ck(star/aa<L+Q(1,55)<Q(1,12),'actual_return_threshold_ratio')
    ck(ab(star)*lam0>2**46,'original_observed_threshold_still_passes')
    ck(ab(aa)*lam0-R>191*R,'actual_stronger_K13_derivative_threshold')
    ck(source['physical_realization_verified'] is False and source['original_pair_excluded'] is False and source['Lean_acceptance_claimed'] is False,'source_still_unverified')
    out={'scope':'two conditional same-return refinements; original AC/source suppliers remain premises',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},
         'joint_endpoint_identity_verified':True,
         'joint_endpoint_bound':'C*a*(2*b^2+2*a*b+4*a^2)<=8*C*a*b^2',
         'improved_E0_upper':'1276/49','previous_E0_upper':'9012/343',
         'actual_Astar_over_alpha':str(star/aa),'coarse_Astar_over_alpha_upper':str(L+Q(1,55)),
         'K13_derivative_lower':'191*2^42',
         'actual_image_width_upper':str(width),'actual_image_width_upper_ball':st(ab(width)),
         'rectangle_image_width':st(ab(rectangle)),
         'actual_image_only':True,'rectangle_supplier_extension_valid':False,
         'actual_gap_floor_proved':False,'original_pair_excluded':False,
         'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'return_refinements.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['program_sha256','improved_E0_upper','actual_image_width_upper_ball','rectangle_image_width','total_assertions']},indent=2))
if __name__=='__main__':main()
