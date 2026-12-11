"""Complete conditional shifted negative return at the original V14 parent55 of the literal two-root problem.

Requires Python >=3.12, python-flint 0.8.0 and SymPy. Install with
python -m pip install python-flint==0.8.0 sympy. Inputs are resolved relative
to this file; no particular working directory or shell setup is required.

Exact algebra and directed finite evidence. Infinite physical realization,
reciprocity, mixed-grid quadrature and actual AC suppliers remain premises.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import math
import sys
import sympy as sy
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
NS = [(4259994,77057),(1640543,29675),(978908,17707),(661635,11968),
      (317273,5739),(27089,490),(19294,349),(7795,141),(3704,67),(387,7),
      (221,4),(166,3),(55,1),(1,0),(0,1)]

def ck(v, name):
    assert v, name
    COUNT[name] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator
def st(x): return x.str(180, more=True)
def nums(x): return [a*x+b for a,b in NS]
def ratios(x):
    n=nums(x)
    return [n[i+1]/n[i] for i in range(14)]
def pairs(l,u):
    rl,ru=ratios(l),ratios(u)
    return [(rl[i],ru[i]) if i%2==0 else (ru[i],rl[i]) for i in range(14)]
def xi(x):
    return math.prod(ratios(x)[::2])

def symbolic():
    u,H=sy.symbols('u H',positive=True)
    physical_ratio=(1000*u+1)/(2001*u+2)
    ck(sy.cancel(sy.diff(physical_ratio,u)+1/(2001*u+2)**2)==0,
       'literal_original_H_argument_negative_derivative')
    A=(1640543+4259994*H)*u+29675+77057*H
    ns=nums(u); t=ns[0]/A
    ck(sy.cancel(t-(77057*(55+1/u)+21859)/((29675+77057*H)*(55+1/u)+8418+21859*H))==0,'literal_original_t_coordinate')
    ck(sy.cancel(sy.diff(t,u)+1/A**2)==0,'negative_original_physical_orientation')
    # The integer shift is a single parametric family, not a new reciprocal depth.
    k=sy.symbols('k',integer=True,positive=True)
    coefficients=[(77057,21859),(29675,8418),(17707,5023),(11968,3395),
                  (5739,1628),(490,139),(349,99),(141,40),(67,19),
                  (7,2),(4,1),(3,1),(1,0),(0,1)]
    family=[(aa*k+bb)*u+aa for aa,bb in coefficients]+[sy.Integer(1)]
    for j,digit in enumerate([2,1,1,2,11,1,2,2,9,1,1,3,k]):
        ck(sy.expand(family[j]-digit*family[j+1]-family[j+2])==0,
           'universal_integer_shift_same_raw_depth')
    for j,numerator in enumerate(family):
        ck(sy.expand(numerator.subs(k,55)-ns[j])==0,
           'universal_family_specializes_to_shift55')
    for j in range(14):
        determinant=sy.diff(family[j+1],u)*family[j].subs(u,0)-\
                    family[j+1].subs(u,0)*sy.diff(family[j],u)
        ck(sy.expand(determinant-(-1)**j)==0,'universal_shift_all_ratio_determinants')
    Ak=u*((29675+77057*H)*(k+1/u)+8418+21859*H)
    tk=family[0]/Ak
    ck(sy.cancel(sy.diff(tk,u)+1/Ak**2)==0,'universal_shift_negative_physical_orientation')
    ck(sy.cancel((7-H)+1/tk-7-family[1]/family[0])==0,'universal_shift_initial_phase')
    old_u=u/(1+u)
    old_A=(1610868+4182937*H)*old_u+29675+77057*H
    old_t=(4182937*old_u+77057)/old_A
    ck(sy.cancel(t-old_t)==0,'same_physical_t_under_previous_return')
    ck(sy.cancel(A-(1+u)*old_A)==0,'exact_positive_denominator_transition')
    ck(sy.cancel(55+1/u-(54+1/old_u))==0,'same_original_V14_coordinate')
    ck(sy.cancel((7-H)+1/t-7-ns[1]/ns[0])==0,'initial_raw_phase_shift_exact')
    digits=[2,1,1,2,11,1,2,2,9,1,1,3,55]
    for j,digit in enumerate(digits):
        ck(sy.expand(ns[j]-digit*ns[j+1]-ns[j+2])==0,'every_actual_raw_periodic_shift')
    ck(sy.cancel(ns[13]/ns[14]-u)==0,'final_raw_Phi_is_literal_return_coordinate')
    for i in range(14):
        ck(NS[i+1][0]*NS[i][1]-NS[i+1][1]*NS[i][0]==(-1)**i,
           'all_fourteen_ratio_orientations')
    P,p0,ph=sy.symbols('P p0 ph')
    gs=sy.symbols('g0:14')
    ints=[sy.symbols(f'I{i}_1 I{i}_2') for i in range(15)]
    val=ph
    for j in reversed(range(14)):
        r=ns[j+1]/ns[j]; j1,j2=ints[j+1]
        val=p0+gs[j]+r**3*val-6*j2+2*r*j1
    i1,i2=ints[0]
    raw=P-t**3*val+6*i2-2*t*i1
    full=A**3*P+6*A**3*i2-2*ns[0]*A**2*i1
    for j in range(14):
        j1,j2=ints[j+1]
        full += -ns[j]**3*(p0+gs[j])+6*ns[j]**3*j2-2*ns[j+1]*ns[j]**2*j1
    residual=A**3*raw-full+ph
    atoms=[P,p0,ph,*gs,*(z for pp in ints for z in pp)]
    for atom in atoms:
        ck(sy.cancel(sy.diff(residual,atom))==0,'complete_return_coefficient')
    ck(residual.subs(dict.fromkeys(atoms,0))==0,'complete_return_constant')
    for z in [z for pp in ints for z in pp]:
        ck(sy.cancel(sy.diff(full,z))!=0,'all_thirty_integral_coefficients_nonzero')
    ck(sy.diff(full,p0)==-sum(n**3 for n in ns[:-1]),'all_fourteen_raw_offsets')
    K,g,J1,J2=[sy.Function(z) for z in ('K13','g','J1','J2')]
    v=55+1/u
    ret=u**3*(K(v)-p0-g(1/u))+6*u**3*J2(1/u)-2*u**2*J1(1/u)
    derivative=sy.diff(ret,u)
    kp,gp,pv=sy.symbols('kp gp pv')
    subs={z:{K:kp,g:gp,J1:pv/u,J2:pv/u**2}[z.expr.expr.func]
          for z in derivative.atoms(sy.Subs)}
    expected=3*u**2*K(v)-u*kp-3*u**2*(p0+g(1/u))+u*gp+18*u**2*J2(1/u)-4*u*J1(1/u)-4*pv/u
    ck(sy.cancel(derivative.xreplace(subs)-expected)==0,'actual_derivative_without_Phi_derivative')
    c=sy.symbols('c',real=True)
    gr=lambda x:x*(sy.log(x)-c)-x*x/2
    gp=lambda x:sy.log(x)+1-c-x
    ck(sy.simplify(-3*u*u*gr(1/u)+u*gp(1/u)-
       (2*u*sy.log(u)+(2*c+1)*u+sy.Rational(1,2)))==0,
       'broad_reciprocal_smooth_terms_cancel_before_estimating')
    A12=(29675+77057*H)*v+8418+21859*H
    ck(sy.cancel(u*A12-A)==0,'actual_negative_lambda_coefficient')
    l,hi=sy.symbols('l hi',positive=True)
    Af=lambda x:(1640543+4259994*H)*x+29675+77057*H
    tf=lambda x:(4259994*x+77057)/Af(x)
    factor=(xi(hi)/xi(l))**3*Af(hi)**2/Af(l)
    joint=tf(l)/tf(hi)**2
    for d,e in pairs(l,hi): joint*=e/d**2
    ck(sy.factor(joint-factor)==0,'correlated_even_leading_factor')
    for z in ratios(u)[::2]: ck(sy.factor(sy.diff(z,u))>0,'all_seven_xi_factors_increase')
    ck(sy.cancel(factor.subs(hi,l)-Af(l))==0,'sharp_geometric_diagonal_infimum')
    ee=sy.symbols('eps0:15'); cs=sy.symbols('c0:14')
    tr=sum((-1)**i*sy.prod(cs[:i])*(ee[i]+cs[i]*ee[i+1]) for i in range(14))
    ck(sy.expand(tr-ee[0]+sy.prod(cs)*ee[14])==0,'thirteen_internal_errors_cancel_even_final_parity')
    p,f,Ac,M,a,b,E0=sy.symbols('p f Ac M a b E0')
    qs,gg,er=sy.symbols('q2:15'),sy.symbols('g1:15'),sy.symbols('e1:15')
    def couple(start):
        z=start+p*(gg[0]+er[0])
        for i,qx in enumerate(qs,2): z=qx*(z+(-1)**(i+1)*(gg[i-1]+er[i-1]))
        return z
    first,second=couple(f*Ac),couple(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,
       'both_original_equations_with_same_M')
    ck(sy.diff(first,Ac)==f*sy.prod(qs),'actual_minus_S14_positive_leading_factor')
    lam,ha,hb,ea,eb,Rb,Kab=sy.symbols('lam ha hb ea eb Rb Kab')
    Acal=lam+(hb-ha)/(b-a)+(eb-ea)/(b-a)-Kab
    Eactual=(b*Kab-Rb-(a*hb-b*ha)/(b-a)-(a*eb-b*ea)/(b-a))/a**2
    ck(sy.cancel((b*Acal+M+a*a*Eactual).subs(Rb,M+b*lam+hb+eb))==0,
       'same_M_residual_derived_from_original_b_endpoint')
    hf=lambda t:t*(c-sy.log(t))+t*t/(2*sy.symbols('B',positive=True))
    smallB=sy.symbols('B',positive=True)
    smooth_div=(a*hf(b)-b*hf(a))/(b-a)
    smooth_exact=a*b*((sy.log(a)-sy.log(b))/(b-a)+1/(2*smallB))
    ck(sy.cancel(smooth_div-smooth_exact)==0,'exact_original_h_endpoint_divided_difference')
    ck(12*Q(1,4)*Q(1,7)**3/Q(1,8)**2==Q(192,343),
       'endpoint_cubic_debit_recomputed_from_original_bounds')
    ck(Q(192,343)+Q(64,7)+Q(4,7)+16==Q(9012,343)<49,
       'complete_common_M_endpoint_debit_below49')
    d,e,r=sy.symbols('d e r',positive=True)
    kernel=-6*r*r+2*e*r
    split=sy.integrate(kernel,(r,d,e/3))-sy.integrate(kernel,(r,e/3,e))
    ck(sy.expand(split-(29*e**3/sy.Integer(27)+2*d**3-e*d*d))==0,
       'complete_kernel_absolute_integral_when_three_d_le_e')
    total=d*d+d*e+e*e+d*d+split/(e-d)
    ck(sy.cancel(total-56*e**3/(27*(e-d)))==0,'wide_pair_complete_centered_debit')

def main():
    symbolic()
    ctx.prec=60000
    paths=('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r686/refined_source.json',
           'r686/fixed_parent_level.json','r664/twenty_eight_integral_return.json',
           'r686/fixed_parent_level.json','r684/refined_source.json',
           'r661/refined_source.json')
    inp,sm,phy,native,src,band,prev,prior,older,precise=[read(p) for p in paths]
    ck(sha(ROOT/paths[0])==FIXED==src['input_sha256'],'same_literal_original_input')
    ck(sha(ROOT/paths[4])==band['new_complete_source_sha256'],'same_complete_R686_source')
    ck(prev['K13_derivative_error_bound']==2**42,'actual_inherited_K13_supplier')
    ck(sha(ROOT/paths[4])=='1ebb090709d4ecf9ca38f6e024655037e3f5ca42f78e72e83af0e2af44f168ea','fixed_latest_complete_source')
    ck(src['finite_grid']!=older['finite_grid'],'R686_actual_signed_nodes_in_finite_grid')
    for k,val in src['error_components'].items():
        ck(k=='omitted_r606_cutoff_increment' or val==older['error_components'][k],
           'prior_nineteen_allowance_strings_preserved')
    ck(prior['all_twenty_allowances_retained'],'R686_all_twenty_allowances_bound')
    ck(all(arb(v)<1 for v in prior['actual_shift54_return_band']), 'both_saved_original_roots_below_previous_parent')
    ck(sha(ROOT/'r684/refined_source.json')=='461db6345a9ae309fda82c957b569382f6a343f6438496172bacab9971e517fd','fixed_predecessor_source_byte_exact')
    ck(sha(ROOT/'r686/refined_source.json')=='1ebb090709d4ecf9ca38f6e024655037e3f5ca42f78e72e83af0e2af44f168ea','fixed_R686_source_byte_exact')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for val in src['error_components'].values(): ck(arb(val)>0,'every_analytic_debit_positive')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),
       'complete_K496_B512_source_retained')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],
       'complete_current_source_without_obsolete_union')
    ck(src['reconstructed_R630_parts']==precise['reconstructed_R630_parts'],
       'all_precise_finite_leaves_and_actual_reverse_conversion_retained')
    for field in ('reverse_conversion_explicit_radius','reconstructed_R630_parts','reconstruction_stages'):
        ck(src[field]==older[field],'literal_reverse_conversion_and_finite_leaves_retained')
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(Q(*map(int,cc['r']))*q); U1=(U0*q0+1)//q
    B=5*q+q0; H=Q(34*q+7*q0,B)
    D13,P13=2768313*q+569074*q0,2768313*U0+569074*U1
    D14,P14=153042511*q+31460501*q0,153042511*U0+31460501*U1
    ck(U1*q-U0*q0==1 and P14*D13-P13*D14==-1,'literal_negative_full_physical_chart')
    ck(6<H<7,'actual_H_domain')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(math.gcd(int(inp['A']),int(inp['S']))==1,'actual_original_phase_reduced')
    ck(Q(int(inp['A']),int(inp['S']))==yc%1,'actual_original_phase')
    ck(Q(int(inp['a_num']),int(inp['a_den']))==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'both_original_moving_coefficient_denominators')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'original_absolute_precision_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(z).upper() for z in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        d=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*d<1,'actual_original_physical_window')
        transport=abs(d)*(arb(31)/2-abs(d).log())
        return smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    alpha=Q(5*U0+U1,B); fa=level(alpha); Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    invt=lambda t:(77057-(29675+77057*ab(H))*t)/((1640543+4259994*ab(H))*t-4259994)
    ul,uu=invt(thi),invt(tlo)
    for root_t in (tlo,thi):
        ck((1640543+4259994*ab(H))*root_t-4259994>0,'both_inverse_denominators_positive_no_pole')
    saved54=map(arb,prior['actual_shift54_return_band'])
    savedl,savedu=[v/(1-v) for v in saved54]
    ck(abs(ul-savedl)<arb('1e-175') and abs(uu-savedu)<arb('1e-175'),
       'direct_and_saved_outward_endpoint_rounding_measured')
    # Saved values are directed endpoint points, not balls for the same
    # finite expression. Preserve BOTH outward paths rather than test overlap.
    ul,uu=ul.union(savedl),uu.union(savedu)
    L,U=Q('0.06331420769391'),Q('11.84146502007263')
    ck(ab(L)<ul<uu<ab(U) and Q(1,16)<L<U<12,'outward_same_root_shift55_rectangle')
    A=lambda x:(1640543+4259994*H)*x+29675+77057*H
    tf=lambda x:(4259994*x+77057)/A(x)
    phys=lambda x:(P14*x+P13)/(D14*x+D13)
    pb=pairs(L,U); factors=[e/d**2 for d,e in pb]
    Astar,tmax=A(L),tf(L)
    ck(B*A(L)==D14*L+D13 and B*A(U)==D14*U+D13,'both_full_physical_denominators')
    C=arb.pi()**2/48; c=1-(2*arb.pi()).log()+arb.const_euler()
    lam0=arb(B)*(Y-2-arb(B).log()); delta=5*arb(B)/Y
    ck(ab(Q(1,8))<tlo<thi<ab(Q(1,7)) and B>1 and delta<1 and C<arb(1)/4,
       'original_endpoint_domain_for_explicit_E0_bound')
    ck(Q(55)+1/U>Q('35.92986030148792') and Q(55)+1/L<Q('221.046919550555'),
       'same_root_composition_within_inherited_K13_domain')
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'hsec_positive_from_actual_hprime')
    lower=[-1,None,0,None,-2,None,-1,None,-2,None,0,None,-4,None]
    upper=[None,1,None,1,None,1,None,1,None,1,None,0,None,1]
    for i,((d,e),ll,hh) in enumerate(zip(pb,lower,upper)):
        ck(0<d<e,'all_fourteen_ordered_pairs')
        if i<13: ck(3*d>e,'first_thirteen_complete_kernels_have_one_sign')
        else:
            ck(3*d<e,'only_last_rectangle_pair_requires_kernel_split')
            wide=ab(Q(56,27)*e**3/(e-d))
            ck(wide<ab(Q(28,9)*e**2)<8*ab(e)**2,'wide_complete_kernel_bound')
        if ll is not None: ck(ab(d).log()+1-c-ab(e)>ll,'oriented_gsec_lower')
        if hh is not None:
            if i==13:
                ck(-c<1,'last_gsec_global_log_r_le_r_minus_one_bound')
            else:
                ck(ab(e).log()+1-c-ab(d)<hh,'oriented_gsec_upper')
        ck(8*C*ab(e)**2<1 if i<13 else 8*C*ab(e)**2>1,'last_complete_E_is_large_others_less_than_one')
    debit=ab(factors[0])*(1+8*C*ab(pb[0][1])**2); costs=[]
    for i,qx in enumerate(factors[1:],2):
        cost=8*C*ab(pb[i-1][1])**2+(-lower[i-1] if i%2 else upper[i-1])
        costs.append(st(cost)); debit=ab(qx)*(debit+cost)
    tail=1/(2*arb(B)**2*ab(Astar)**2)
    bound=ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    inherited=arb(prev['necessary_gap_log_lower'])
    ck(bound<inherited and bound>0,'new_uniform_bound_weaker_inherited_barrier_retained')
    rlo,rhi=arb(1)/16,arb(12)
    ck(abs(c)<1 and abs(rlo.log())<3 and abs(rhi.log())<3,'broad_log_and_c_bounds')
    upper=Q(12)
    deriv=2*upper**2+upper*2**42+9*upper+Q(1,2)+4*16
    ck(deriv<2**46,'complete_actual_K55_derivative_debit')
    ck(ab(Astar)*lam0>2**46,'actual_K55_decreases_between_same_roots')
    ell=max(abs(ab(L).log()).upper(),abs(ab(U).log()).upper())
    uniform=2*ab(U)**2+ab(U)*2**42+(2*ell+3)*ab(U)+arb(1)/2+4/ab(L)
    ck(uniform<ab(deriv),'uniform_parametric_bound_implies_integer_coarse_bound')
    for i in range(1,13):
        lo=L+(U-L)*Q(i,15)
        for j in range(i+1,15):
            hi=L+(U-L)*Q(j,15); a,b=tf(hi),tf(lo)
            pp=pairs(lo,hi); ff=b/a**2
            for d,e in pp: ff*=e/d**2
            exact=(xi(hi)/xi(lo))**3*A(hi)**2/A(lo)
            ck(ff==exact and xi(hi)/xi(lo)>1 and A(hi)/A(lo)>1,
               'correlated_xi_and_affine_ratio_bounds')
            ck(ff>A(hi)**2/A(lo)>A(hi)>Astar,'sharp_correlated_even_factor')
            ck(all(e/d**2<mm for (d,e),mm in zip(pp,factors)),'all_fourteen_rectangle_factor_bounds')
            gap=phys(lo)-phys(hi)
            ck(gap>0 and B*B*gap==b-a,'same_original_negative_orientation_physical_gap')
            ck(hi-lo==gap*(D14*lo+D13)*(D14*hi+D13),'full_original_gap_denominators')
            prod,cp,dp=Q(1),Q(1),Q(1)
            for d,e in pp: prod*=d*e; cp*=d*d/e; dp*=d**3
            ck(hi-lo==(b-a)/(a*b*prod),'complete_fourteen_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_physical_N')
            tail0=a*b/(4*B*B*N*gap); tail14=tail0*prod
            ck(tail14==1/(4*N*(hi-lo)) and ab(tail14)<tail,'complete_original_N_tail')
            ck(tail0+cp*tail14==a*b*(1+dp)/(4*B*B*N*gap),'complete_endpoint_tail_after_thirteen_cancellations')
    parent_u=Q(1)
    ck(L<parent_u<U,'interior_integer_parent')
    DD,p=D14+D13,P14+P13
    parent=phys(parent_u); w=Q(31460501+569074,153042511+2768313)
    for coordinate in (L,parent_u,U):
        x=phys(coordinate)
        ck(1000*x+1>0,'original_physical_prefactor_first_factor_positive')
        ck(2001*x+2>0,'original_physical_prefactor_second_factor_positive')
    ck(parent==Q(p,DD) and parent==(U0+U1*w)/(q+q0*w),'literal_parent_original_X')
    pinv=D14
    ck(p*pinv%DD==1 and 0<pinv<DD,'actual_negative_parent_full_inverse')
    for x in (L,(L+parent_u)/2,(parent_u+U)/2,U):
        eps=x-parent_u; scaled=DD*DD*(phys(x)-parent)
        ck(scaled==-eps/(1+Q(D14,DD)*eps),'both_original_parent_displacement_branches')
        ck(Q(pinv,DD)+1/scaled==-1/eps,'complete_parent_phase_with_negative_chart')
    value=level(parent); dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'full_parent_straddle_domain')
    threshold=value.upper()
    half_threshold=(value.rad().upper()-abs(value.mid()))/2
    ck(value.mid()<0 and value.contains(0) and threshold>half_threshold>0,
       'negative_parent_requires_full_positive_upper_radius_saving')
    ck((2*half_threshold-threshold).contains(0),
       'legacy_half_upper_threshold_is_insufficient')
    # Compare complete current stage tails; a candidate is unsigned, never a source update.
    budget_path='r563/denominator_discrepancy.py'
    from importlib.util import spec_from_file_location, module_from_spec
    spec=spec_from_file_location('original_prefix_budget_r687',ROOT/budget_path)
    module=module_from_spec(spec);spec.loader.exec_module(module)
    candidates=[];stage_paths=[]
    for stage_round,key in [(672,'omitted_r605_cutoff_increment'),(674,'omitted_r611_cutoff_increment'),
          (676,'omitted_r596_cutoff_increment'),(678,'omitted_r588_cutoff_increment'),
          (686,'omitted_r606_cutoff_increment'),(682,'omitted_new_cutoff_increment'),
          (684,'omitted_r641_cutoff_increment')]:
        stage_path=f'r{stage_round}/acquired_nodes.json'; stage_paths.append(stage_path)
        stage=read(stage_path); ob,nb=int(stage['old_bits']),int(stage['new_bits'])
        old_last=int(stage['j']); budget=module.budget(Q(int(inp['A']),int(inp['S'])),2**nb)
        ck(str(budget['C2'])==stage['C2'] and str(budget['C3'])==stage['C3'],
           'original_all_prefix_budgets_recomputed_for_next_stage')
        n0=arb(2**ob+1); mu=Q(2**nb-2**ob,12*int(inp['S'])**2)
        aq=Q(int(inp['a_num']),int(inp['a_den']))
        Dc=ab(budget['C2'])+ab(mu)+abs(ab(aq))*ab(budget['C3'])/(3*n0)
        def remaining(j):
            T=(arb(j)/90).exp()
            ck(n0*T>3,'whole_unacquired_half_line_monotone')
            return Dc*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
        old_tail=remaining(old_last)
        ck(arb(src['error_components'][key]).contains(old_tail),'current_full_stage_tail_reproduced')
        row={'round':stage_round,'component':key,'old_bits':ob,'new_bits':nb,'old_last_j':old_last,
             'old_complete_tail':st(old_tail),'single_stage_unsigned_separation_possible':bool(old_tail>threshold)}
        if old_tail>threshold:
            nodes=next(n for n in range(1,101) if old_tail-remaining(old_last+n)>threshold)
            new_tail=remaining(old_last+nodes)
            ck(old_tail-remaining(old_last+nodes-1)<threshold<old_tail-new_tail,
               'minimal_nodes_for_unsigned_parent_threshold')
            row.update({'indices':list(range(old_last+1,old_last+nodes+1)),
               'coordinates':[str(Q(j,90)) for j in range(old_last+1,old_last+nodes+1)],
               'weight':'1/360','nodes':nodes,'C2':str(budget['C2']),'C3':str(budget['C3']),
               'new_complete_tail':st(new_tail),'unsigned_radius_saving':st(old_tail-new_tail),
               'full_parent_upper_threshold':st(threshold),
               'unsigned_margin_over_parent_upper':st(old_tail-new_tail-threshold),
               'actual_signed_nodes_acquired':False,'parent_sign_proved':False})
        candidates.append(row)
    candidate=min((r for r in candidates if r['single_stage_unsigned_separation_possible']),
                  key=lambda r:(r['nodes'],r['new_bits']))
    ranked=sorted(((arb(z).upper(),k) for k,z in src['error_components'].items()),reverse=True)
    out={'scope':'conditional complete shifted negative return after original parent55; original pair not excluded',
         'fixed_main_input':'d3677bc9c97ebc98fe37a168dd9973aa61511a75',
         'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
         'dependency_sha256':{p:sha(ROOT/p) for p in (*paths,*stage_paths,budget_path)},
         'next_signed_node_candidate':candidate,'historical_stage_candidates':candidates,
         'universal_integer_shift_raw_family_verified':True,
         'saved_outward_endpoint_union_retained':True,
         'both_original_equations_retained':True,'actual_interval_only':True,
         'original_t_band':[st(tlo.lower()),st(thi.upper())],
         'safe_shifted_return_band':[str(L),str(U)],'actual_shifted_return_band':[st(ul.lower()),st(uu.upper())],
         'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
         'secant_costs_2_through_14':costs,
         'wide_last_pair_e_over_d':st(ab(pb[-1][1]/pb[-1][0])),
         'necessary_gap_log_lower':st(bound.lower()),'ratio_to_inherited':st(bound/inherited),'retained_necessary_gap_log_lower':prev['necessary_gap_log_lower'],
         'literal_N_tail_upper':st(tail.upper()),'K55_derivative_error_bound':2**46,
         'uniform_derivative_debit_evaluated':st(uniform),
         'uniform_derivative_bound':'2*U^2+U*R+(2*max(abs(log L),abs(log U))+3)*U+1/2+4/L',
         'complete_K55_derivative_debit':str(deriv),'next_parent_return_v':str(parent_u),
         'next_parent_native_w':str(w),'parent_modular_inverse':str(pinv),
         'parent_physical_denominator_digits':len(str(DD)),
         'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'parent_level_bounds':[st(value.lower()),st(value.upper())],
         'parent_level_contains_zero':value.contains(0),'parent_straddle_log_window_lower':st(window.lower()),
         'actual_finite_radius':st(arb(src['finite_grid']).rad()),'complete_analytic_radius':st(analytic),
         'single_radius_separation_threshold':st(threshold),
         'insufficient_legacy_half_upper_threshold':st(half_threshold),
         'source_radius_saving_moves_parent_upper_once':True,
         'largest_analytic_components':[[k,st(z)] for z,k in ranked],
         'actual_supplier_threshold':st(ab(Astar)*lam0),
         'supplier_rectangle_extension_claimed':False,
         'explicit_common_M_endpoint_debit':'9012/343',
         'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
         'numerator_chain':NS,'shift_from_V14':55,'all_twenty_allowances_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
         'integral_terms':30,'raw_offsets':14,'physical_orientation':-1,
         'original_pair_excluded':False,'physical_realization_verified':False,
         'Lean_acceptance_claimed':False,'verified_metric_delta':0,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'shift55_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_shifted_return_band','sharp_joint_lambda_coefficient',
        'finite_joint_debit','necessary_gap_log_lower','ratio_to_inherited',
        'complete_K55_derivative_debit','next_parent_native_w','parent_level_bounds',
        'parent_level_contains_zero','single_radius_separation_threshold','total_assertions')},indent=2))

if __name__=='__main__': main()
