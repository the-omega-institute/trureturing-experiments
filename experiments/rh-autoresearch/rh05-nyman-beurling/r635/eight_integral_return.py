"""Fourth complete conditional Bernoulli return, with literal original cutoff.

Exact identities and directed finite arithmetic support the written deductions.
This program does not verify infinite supplier realization or Lean acceptance.
Requires Python 3.12, python-flint and SymPy.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def ck(value, name):
    assert value, name
    COUNT[name] += 1


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path): return json.loads((ROOT/path).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x): return x.str(150, more=True)


def symbolic():
    V, H = s.symbols('V H', positive=True)
    W = 1+1/V
    v = 2+1/W
    d = 1+H*v
    t = v/d
    P, p0, g0, g1, g2, ph = s.symbols('P p0 g0 g1 g2 ph')
    I1, I2, A1, A2, B1, B2, C1, C2 = s.symbols('I1 I2 A1 A2 B1 B2 C1 C2')
    phiW = p0+g2+ph/V**3-6*C2+2*C1/V
    phiv = p0+g1+phiW/W**3-6*B2+2*B1/W
    phiOrig = p0+g0+phiv/v**3-6*A2+2*A1/v
    Z = P-t**3*phiOrig+6*I2-2*t*I1
    K = d**3*P-v**3*(p0+g0)+6*v**3*A2-2*v*v*A1+6*d**3*I2-2*v*d*d*I1
    K2 = W**3*(K-p0-g1)+6*W**3*B2-2*W*W*B1
    K3 = V**3*(K2-p0-g2)+6*V**3*C2-2*V*V*C1
    D = (1+3*H)*V+(1+2*H)
    ck(s.cancel(D**3*Z-K3+ph) == 0, 'complete_eight_integral_function_identity')
    ck(s.cancel(V*W*d-D) == 0, 'positive_literal_cubic_multiplier')
    ck(s.cancel(t-(3*V+2)/D) == 0, 'unchanged_original_t_chart')
    for item in (I1,I2,A1,A2,B1,B2,C1,C2):
        ck(s.diff(K3,item) != 0, 'all_eight_integral_coefficients_nonzero')
    KF, G, J1, J2 = [s.Function(n) for n in ('K2','g','J1','J2')]
    full = V**3*(KF(W)-p0-G(1/V))+6*V**3*J2(1/V)-2*V*V*J1(1/V)
    deriv = s.diff(full,V)
    kp,gp,pv = s.symbols('kp gp pv')
    changes = {}
    for sub in deriv.atoms(s.Subs):
        changes[sub] = {KF:kp,G:gp,J1:pv/V,J2:pv/V**2}[sub.expr.expr.func]
    expected = (3*V*V*KF(W)-V*kp-3*V*V*(p0+G(1/V))+V*gp
                +18*V*V*J2(1/V)-4*V*J1(1/V)-4*pv/V)
    ck(s.cancel(deriv.xreplace(changes)-expected) == 0, 'full_K3_derivative_no_Phi_derivative')
    ck(s.cancel(V*((1+2*H)*W+H)-D)==0, 'positive_variable_lambda_coefficient')
    alpha,beta=s.symbols('alpha beta',positive=True)
    R=V*(3*V+2)/(V+1)
    DD=alpha*V+beta
    numerator=s.cancel((3*s.diff(R,V)*DD-R*s.diff(DD,V))*(V+1)**2)
    want=alpha*(6*V**3+13*V*V+4*V)+beta*(9*V*V+18*V+6)
    ck(s.expand(numerator-want)==0, 'sharp_joint_coefficient_monotonicity_positive_polynomial')
    # Alternating composition cancels both intermediate signed truncation errors.
    e0,e1,e2,e3,a,b,c=s.symbols('e0 e1 e2 e3 a b c')
    composed=(-e0-a*e1)-a*(-e1-b*e2)+a*b*(-e2-c*e3)
    ck(s.expand(composed+e0+a*b*c*e3)==0, 'all_intermediate_signed_errors_cancel')
    # Complete reciprocity remainder secants for arbitrary monomial sources.
    j,k=s.symbols('j k',positive=True)
    for degree in range(10):
        J1p=lambda z:z**(degree+2)/(degree+2)
        J2p=lambda z:z**(degree+3)/(degree+3)
        Rop=lambda z:z**(degree+3)-6*J2p(z)+2*z*J1p(z)
        rem=(j*j+j*k+k*k)*k**degree+2*J1p(j)+(-6*(J2p(k)-J2p(j))+2*k*(J1p(k)-J1p(j)))/(k-j)
        ck(s.cancel((Rop(k)-Rop(j))/(k-j)+j**3*(j**degree-k**degree)/(k-j)-rem)==0,
           'complete_remainder_secant_monomial_controls')


def main():
    symbolic()
    ctx.prec=60000
    inp,sm,phy,native,src,band=[read(p) for p in (
        'r519/input.json','r519/smooth.json','r558/joint_supplier.json',
        'r611/native_child.json','r634/refined_source.json','r634/fixed_parent_level.json')]
    ck(sha(ROOT/'r519/input.json')==src['input_sha256']==FIXED,'unchanged_original_input')
    ck(band['source_sha256']==sha(ROOT/'r634/refined_source.json'),'complete_source_bound_to_actual_band')
    ck(len(src['error_components'])==15 and all(arb(x)>0 for x in src['error_components'].values()),'all_fifteen_allowances_positive_and_retained')
    ck((src['K_bits'],src['B_bits'],src['left'],src['h'],src['strip_half_width'])==(480,496,29845,'1/90','3*pi/8'),'unchanged_K480_B496_grid')
    ck(sm['smooth_floor_places']==4037 and src['reverse_conversion_explicit_radius']==read('r630/refined_source.json')['reverse_conversion_explicit_radius'],'unchanged_smooth_floor_and_conversion_radius')
    center=native['centers'][-1]
    q,q0=int(center['q']),int(center['qprev'])
    U0=int(Q(*map(int,center['r']))*q)
    U1=(U0*q0+1)//q
    B=5*q+q0
    P=5*U0+U1
    D7,P7=34*q+7*q0,34*U0+7*U1
    D2,P2=2*D7+B,2*P7+P
    D3,P3=D2+D7,P2+P7
    H=Q(D7,B)
    ck(U1*q-U0*q0==1 and P3*D2-P2*D3==1,'same_full_physical_chart_positive_orientation')
    ck((D3,P3)==(107*q+22*q0,107*U0+22*U1),'full_chart_coefficients')
    L,U=Q('1.67559726932287'),Q('1.67618462769900')
    ck(arb(band['W_strip'][0])>ab(L) and arb(band['W_strip'][1])<ab(U),'outward_native_W_band')
    vl,vh=1/(U-1),1/(L-1)
    ck(1<vl<vh<Q(3,2) and L>Q(5,3),'next_residual_domain_below_three_halves')
    A=lambda z:(1+3*H)*z+(1+2*H)
    Astar=A(vl)
    oldvl,oldvh=2+1/U,2+1/L
    pmax=oldvh**2/oldvl
    qmax=(oldvh-2)/(oldvl-2)**2
    tmax=oldvh/(1+H*oldvh)
    newqmax=(U-1)/(L-1)**2
    C=arb.pi()**2/48
    cc=1-(2*arb.pi()).log()+arb.const_euler()
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    lam0=arb(B)*(Y-2-arb(B).log())
    delta=5*arb(B)/Y
    ck(ab(L-1).log()+1-cc-ab(U-1)>0,'new_gsec_positive_on_complete_residual_band')
    ck(8*C*ab(U-1)**2<1,'new_complete_centered_remainder_below_one')
    # Existing two-return errors cost 2*qmax*(pmax+1). New gsec>=0 and K>=-1.
    debit=ab(newqmax)*(2*ab(qmax)*(ab(pmax)+1)+1)
    tail=1/(2*arb(B)**2*ab(Astar)**2)
    bound=ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    supplier_bound=ab(Astar)*lam0-8193-tail
    derivative_budget=4+2*2048+28+6+2+Q(2,3)+Q(4,3)
    ck(derivative_budget==4138 and derivative_budget<8192,'complete_actual_K3_derivative_debit')
    ck(ab((1+2*H)*L+H)*lam0>2048,'actual_K2_is_decreasing_between_original_roots')
    ck(ab(Astar)*lam0>8192,'actual_K3_is_increasing_between_original_roots')
    ck(bound>arb('5.12048241688401e4088'),'strict_necessary_gap_gain')
    ck(8192-debit-ab(Astar)*(delta+8*C*ab(tmax)**2)>0,'joint_original_equations_sharper_than_supplier_only_bound')
    phys=lambda V:Q(P3*V+P2,D3*V+D2)
    for i in range(1,11):
        vm=vl+(vh-vl)*Q(i,12)
        for k in range(i+1,12):
            vp=vl+(vh-vl)*Q(k,12)
            wm,wp=1+1/vp,1+1/vm
            v1,v2=2+1/wp,2+1/wm
            aa,bb=v1/(1+H*v1),v2/(1+H*v2)
            x,u=1/v2,1/v1
            r,z=v1-2,v2-2
            j,kk=wm-1,wp-1
            p=u/x**2
            qr=z/r**2
            qnew=kk/j**2
            f1=p*bb/aa**2
            f3=qnew*qr*f1
            ratio=((vp/vm)*((vm+1)/(vp+1))*((3*vp+2)/(3*vm+2)))**3*A(vm)/A(vp)
            ck(f3/A(vm)==ratio and f3>A(vm)>Astar,'joint_lambda_coefficient_exact_ratio_and_infimum')
            ck(p<pmax and qr<qmax and qnew<newqmax,'all_correlated_finite_debits_bounded')
            gap=phys(vp)-phys(vm)
            ck(gap>0 and B*B*gap==bb-aa,'same_two_original_roots_positive_physical_gap')
            ck(vp-vm==gap*(D3*vm+D2)*(D3*vp+D2),'full_original_denominator_gap_identity')
            ck(vp-vm==(bb-aa)/(aa*bb*x*u*r*z*j*kk),'all_three_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_cutoff_N')
            e0=aa*bb/(4*B*B*N*gap)
            e1=x*u*e0
            e2=r*z*e1
            e3=j*kk*e2
            ck(e3==1/(4*N*(vp-vm)) and ab(e3)<tail,'literal_N_new_tail_in_physical_coordinates')
            alpha,beta,gamma=x*x/u,r*r/z,j*j/kk
            ck(e0+alpha*beta*gamma*e3==aa*bb*(1+x**3*r**3*j**3)/(4*B*B*N*gap),'complete_composed_tail_after_signed_cancellation')
    # Smallest-denominator rational parent in this native V band; not a source refit.
    parentV=Q(37,25)
    ck(vl<parentV<vh and all(not any(vl<Q(n,d)<vh for n in range(d,2*d)) for d in range(1,25)),'first_interior_rational_denominator')
    parent=phys(parentV)
    pD=37*P3+25*P2
    DD=37*D3+25*D2
    inv=34*D3+23*D2
    ck(parent==Q(pD,DD) and DD==5784*q+1189*q0,'actual_parent_X_1189_over_5784')
    ck(pD*inv%DD==1,'literal_physical_parent_inverse')
    for vv in (vl,vh):
        eps=vv-parentV
        scaled=DD*DD*(phys(vv)-parent)
        ck(scaled==625*eps/(1+Q(25*D3,DD)*eps),'actual_parent_physical_distance')
        ck(Q(inv,DD)+1/scaled==Q(23,25)+1/(625*eps),'actual_parent_reciprocal_phase')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    dd=ab(parent-yc)
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    transport=abs(dd)*(arb(31)/2-abs(dd).log())
    level=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
    ck(-1<arb(sm['original_window_coordinate'])+Y*dd<1,'same_T0_original_parent_window')
    dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-cc-1
    Kp=-2*arb(DD).log()+cc+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and bound>2*arb(DD).log()+arb(4).log(),'same_original_parent_straddle_domain')
    ck(level.contains(0),'next_actual_parent_level_not_separated')
    out={'scope':'conditional complete eight-integral return; original-pair exclusion remains unproved',
         'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
         'supplier_sha256':{p:sha(ROOT/p) for p in ('r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r634/refined_source.json','r634/fixed_parent_level.json')},
         'safe_W_band':[str(L),str(U)],'new_V_band':[st(ab(vl)),st(ab(vh))],
         'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
         'necessary_gap_log_lower':st(bound.lower()),'supplier_only_gap_log_lower':st(supplier_bound.lower()),
         'gain_over_r633':st(bound/arb('5.12048241688401e4088')),'new_literal_N_tail_upper':st(tail.upper()),
         'K3_derivative_error_bound':8192,'complete_K3_debit':str(derivative_budget),
         'next_actual_parent_V':'37/25','next_actual_parent_native_w':'1189/5784',
         'parent_physical_denominator_digits':len(str(DD)),
         'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'same_T0_parent_level_bounds':[st(level.lower()),st(level.upper())],
         'parent_negative_level_log_inverse_lower':st(window.lower()),
         'parent_level_contains_zero':True,'all_fifteen_allowances_retained':True,
         'fixed_T0_changed':False,'literal_N_changed':False,'integral_terms':8,
         'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'eight_integral_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('new_V_band','sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower','gain_over_r633','same_T0_parent_level_bounds','total_assertions')},indent=2))


if __name__=='__main__': main()
