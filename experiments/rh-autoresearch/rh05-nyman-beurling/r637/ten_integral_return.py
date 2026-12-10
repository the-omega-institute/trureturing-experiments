"""Complete fifth conditional reciprocity return with the original physical cutoff.

Finite symbolic and directed-arithmetic support; no infinite realization or Lean
acceptance is certified. Requires Python >=3.12, python-flint and SymPy.
Paths derive from this file; run from any working directory.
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


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator

def st(x): return x.str(150, more=True)


def symbolic():
    R,H=s.symbols('R H',positive=True)
    V=1+1/R; W=1+1/V; v=2+1/W; d=1+H*v; t=v/d
    A4=(2+5*H)*R+(1+3*H)
    P,p0,gA,gB,gC,gD,ph=s.symbols('P p0 gA gB gC gD ph')
    I1,I2,A1,A2,B1,B2,C1,C2,D1,D2=s.symbols('I1 I2 A1 A2 B1 B2 C1 C2 D1 D2')
    phiV=p0+gD+ph/R**3-6*D2+2*D1/R
    phiW=p0+gC+phiV/V**3-6*C2+2*C1/V
    phiv=p0+gB+phiW/W**3-6*B2+2*B1/W
    phiOrig=p0+gA+phiv/v**3-6*A2+2*A1/v
    Z=P-t**3*phiOrig+6*I2-2*t*I1
    k1=d**3*P-v**3*(p0+gA)+6*v**3*A2-2*v*v*A1+6*d**3*I2-2*v*d*d*I1
    k2=W**3*(k1-p0-gB)+6*W**3*B2-2*W*W*B1
    k3=V**3*(k2-p0-gC)+6*V**3*C2-2*V*V*C1
    k4=R**3*(k3-p0-gD)+6*R**3*D2-2*R*R*D1
    nA,nB,nC=5*R+3,2*R+1,R+1
    expanded=(A4**3*P-nA**3*(p0+gA)-nB**3*(p0+gB)-nC**3*(p0+gC)-R**3*(p0+gD)
              +6*A4**3*I2-2*nA*A4**2*I1
              +6*nA**3*A2-2*nB*nA**2*A1
              +6*nB**3*B2-2*nC*nB**2*B1
              +6*nC**3*C2-2*R*nC**2*C1
              +6*R**3*D2-2*R**2*D1)
    ck(s.cancel(A4**3*Z-k4+ph)==0,'complete_ten_integral_identity')
    ck(s.cancel(k4-expanded)==0,'all_four_reciprocity_offsets_and_ten_integrals')
    ck(s.cancel(t-nA/A4)==0 and s.cancel(R*V*W*d-A4)==0,'literal_original_t_and_full_cubic_multiplier')
    for item in (I1,I2,A1,A2,B1,B2,C1,C2,D1,D2):
        ck(s.cancel(s.diff(k4,item))!=0,'all_ten_integral_coefficients_nonzero')
    KF,G,J1,J2=[s.Function(n) for n in ('K3','g','J1','J2')]
    full=R**3*(KF(V)-p0-G(1/R))+6*R**3*J2(1/R)-2*R*R*J1(1/R)
    derivative=s.diff(full,R)
    kp,gp,pv=s.symbols('kp gp pv')
    changes={sub:{KF:kp,G:gp,J1:pv/R,J2:pv/R**2}[sub.expr.expr.func]
             for sub in derivative.atoms(s.Subs)}
    expected=(3*R*R*KF(V)-R*kp-3*R*R*(p0+G(1/R))+R*gp
              +18*R*R*J2(1/R)-4*R*J1(1/R)-4*pv/R)
    ck(s.cancel(derivative.xreplace(changes)-expected)==0,'complete_K4_derivative_without_Phi_derivative')
    ck(s.cancel(R*((1+3*H)*V+(1+2*H))-A4)==0,'actual_negative_variable_lambda_coefficient')
    l,u=s.symbols('l u',positive=True)
    A=lambda x:(1+3*H)*x+(1+2*H)
    rho=lambda x:x*(3*x+2)/(x+1)
    f3=(rho(u)/rho(l))**3*A(l)**2/A(u)
    f4=(u-1)/(l-1)**2*f3
    fact=((u-1)*A(l)/((l-1)*A(u)))**2*(rho(u)/rho(l))**3
    ck(s.cancel(f4/(A(u)/(u-1))-fact)==0,'sharp_joint_coefficient_factorization')
    ck(s.cancel(A(l)/(l-1)-A(u)/(u-1)-(2+5*H)*(u-l)/((l-1)*(u-1)))==0,'first_sharpness_factor_strictly_positive')
    ck(s.cancel(rho(u)-rho(l)-(u-l)*(3*l*u+3*l+3*u+2)/((l+1)*(u+1)))==0,'second_sharpness_factor_strictly_positive')
    ee=s.symbols('e0:5'); cc=s.symbols('c0:4')
    E=[ee[i]+cc[i]*ee[i+1] for i in range(4)]
    joined=E[0]-cc[0]*E[1]+cc[0]*cc[1]*E[2]-cc[0]*cc[1]*cc[2]*E[3]
    ck(s.expand(joined-ee[0]+s.prod(cc)*ee[4])==0,'all_three_intermediate_signed_truncation_errors_cancel')
    # Carry the same original M and both root equations through the new return.
    p,q2,q3,q4,f,Ac,M,a,b,E0,g1,e1,g2,e2,g3,e3,g4,e4=s.symbols('p q2 q3 q4 f Ac M a b E0 g1 e1 g2 e2 g3 e3 g4 e4')
    minusS4=q4*(q3*(q2*(f*Ac+p*(g1+e1)-g2-e2)+g3+e3)-g4-e4)
    sameM=q4*(q3*(q2*(p*(-M/a**2+g1+e1-E0)-g2-e2)+g3+e3)-g4-e4)
    ck(s.diff(minusS4,Ac)==q4*q3*q2*f,'complete_same_lambda_coupled_equation')
    ck(s.diff(sameM,M)==-q4*q3*q2*p/a**2,'complete_same_original_M_coupled_equation')
    ck(s.cancel((minusS4-sameM).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,'both_original_equations_share_same_M_before_bounding')


def main():
    symbolic()
    ctx.prec=60000
    paths=('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r636/refined_source.json','r636/fixed_parent_level.json')
    inp,sm,phy,native,src,band=[read(p) for p in paths]
    ck(sha(ROOT/paths[0])==FIXED==src['input_sha256'],'unchanged_original_input')
    ck(band['source_sha256']==sha(ROOT/paths[4]),'actual_band_bound_to_complete_source')
    ck(len(src['error_components'])==15 and all(arb(x)>0 for x in src['error_components'].values()),'all_fifteen_allowances_positive_and_retained')
    ck((src['K_bits'],src['B_bits'],src['left'],src['h'],src['strip_half_width'])==(480,496,29845,'1/90','3*pi/8'),'unchanged_source_cutoffs_and_grid')
    ck(sm['smooth_floor_places']==4037,'unchanged_original_smooth_floor')
    ck(src['reverse_conversion_explicit_radius']==read('r630/refined_source.json')['reverse_conversion_explicit_radius'],'unchanged_reverse_conversion_radius')
    center=native['centers'][-1]
    q,q0=int(center['q']),int(center['qprev'])
    U0=int(Q(*map(int,center['r']))*q); U1=(U0*q0+1)//q
    B=5*q+q0; D7=34*q+7*q0
    D2,P2=73*q+15*q0,73*U0+15*U1
    D3,P3=107*q+22*q0,107*U0+22*U1
    D4,P4=D3+D2,P3+P2
    H=Q(D7,B)
    ck(U1*q-U0*q0==1 and P4*D3-P3*D4==-1,'full_physical_chart_negative_determinant')
    ck((D4,P4)==(180*q+37*q0,180*U0+37*U1) and 6<H<7,'full_original_chart_coefficients')
    L,U=Q('1.47906421196744'),Q('1.47999350242598')
    ck(ab(L)<arb(band['V_strip'][0]) and arb(band['V_strip'][1])<ab(U),'outward_actual_native_V_band')
    Rlo,Rhi=1/(U-1),1/(L-1)
    ck(2<Rlo<Rhi<3,'new_R_domain_preserves_integer_cell')
    A=lambda R:(2+5*H)*R+(1+3*H)
    A3=lambda V:(1+3*H)*V+(1+2*H)
    Astar=A(Rlo)
    ck(Astar==A3(U)/(U-1),'exact_sharp_joint_lambda_coefficient')
    Wlo,Whi=1+1/U,1+1/L
    vlo,vhi=2+1/Whi,2+1/Wlo
    pmax=vhi*vhi/vlo; q2max=(vhi-2)/(vlo-2)**2
    q3max=(Whi-1)/(Wlo-1)**2; q4max=(U-1)/(L-1)**2
    tmax=vhi/(1+H*vhi)
    C=arb.pi()**2/48; c=1-(2*arb.pi()).log()+arb.const_euler()
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    lam0=arb(B)*(Y-2-arb(B).log()); delta=5*arb(B)/Y
    ck(ab(L-1).log()+1-c-ab(U-1)>0,'new_complete_gsec_positive')
    ck(ab(U-1).log()+1-c-ab(L-1)<1,'new_complete_gsec_below_one')
    ck(8*C*ab(U-1)**2<1,'new_complete_centered_remainder_below_one')
    ck(ab(Wlo-1).log()+1-c-ab(Whi-1)>0,'inherited_positive_gsec_retained')
    xlo,xhi=1/vhi,1/vlo
    rlo,rhi=vlo-2,vhi-2
    ck(ab(xlo).log()+1-c-ab(xhi)>-1,'complete_first_gsec_lower')
    ck(ab(rhi).log()+1-c-ab(rlo)<1,'complete_second_gsec_upper')
    for hi in (xhi,rhi,Whi-1):
        ck(8*C*ab(hi)**2<1,'inherited_complete_centered_remainder_below_one')
    ck(arb(1)/2*(arb(3).log()+abs(c))+arb(1)/8<2,'new_full_g_uniform_bound')
    ck(arb(3).log()+abs(1-c)+arb(1)/2<3,'new_full_gprime_uniform_bound')
    # Earlier secants retain their two complete +/-1 remainders; the new
    # subtracted gsec and centered remainder EACH cost at most one.
    debit=ab(q4max)*(ab(q3max)*(2*ab(q2max)*(ab(pmax)+1)+1)+2)
    tail=1/(2*arb(B)**2*ab(Astar)**2)
    bound=ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    supplier=ab(Astar)*lam0-32769-tail
    deriv_debit=9+3*8192+63+9+1+Q(1,3)+Q(2,3)
    ck(deriv_debit==24659 and deriv_debit<32768,'complete_actual_K4_derivative_debit')
    ck(ab(Astar)*lam0>32768,'actual_K4_strictly_decreasing_between_same_roots')
    ck(bound>arb('8.23970691203605e4088'),'strict_necessary_log_gap_gain')
    ck(32768-debit-ab(Astar)*(delta+8*C*ab(tmax)**2)>0,'joint_original_equations_sharper_than_supplier_only_bound')
    phys=lambda R:(P4*R+P3)/(D4*R+D3)
    for i in range(1,15):
        rm=Rlo+(Rhi-Rlo)*Q(i,16)
        for k in range(i+1,16):
            rp=Rlo+(Rhi-Rlo)*Q(k,16)
            vm,vp=1+1/rp,1+1/rm
            wm,wp=1+1/vp,1+1/vm
            v1,v2=2+1/wp,2+1/wm
            a,b=v1/(1+H*v1),v2/(1+H*v2)
            x,uu=1/v2,1/v1; r,ss=v1-2,v2-2
            j,kk=wm-1,wp-1; m,nn=vm-1,vp-1
            p=uu/x**2; q2=ss/r**2; q3=kk/j**2; q4=nn/m**2
            f4=q4*q3*q2*p*b/a**2
            factor=(((vp-1)*A3(vm)/((vm-1)*A3(vp)))**2
                    *(vp*(3*vp+2)/(vp+1)/(vm*(3*vm+2)/(vm+1)))**3)
            ck(f4/(A3(vp)/(vp-1))==factor and factor>1 and f4>Astar,'exact_joint_coefficient_and_geometric_infimum')
            ck(p<pmax and q2<q2max and q3<q3max and q4<q4max,'complete_correlated_finite_debits_bounded')
            gap=phys(rm)-phys(rp)
            ck(gap>0 and B*B*gap==b-a,'same_original_physical_gap_negative_R_orientation')
            ck(rp-rm==gap*(D4*rm+D3)*(D4*rp+D3),'full_physical_denominator_gap')
            ck(rp-rm==(b-a)/(a*b*x*uu*r*ss*j*kk*m*nn),'all_four_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_N_not_returned_cutoff')
            e0=a*b/(4*B*B*N*gap); e4=x*uu*r*ss*j*kk*m*nn*e0
            ck(e4==1/(4*N*(rp-rm)) and ab(e4)<tail,'new_tail_preserves_literal_original_N')
            prod=(x*x/uu)*(r*r/ss)*(j*j/kk)*(m*m/nn)
            ck(e0+prod*e4==a*b*(1+x**3*r**3*j**3*m**3)/(4*B*B*N*gap),'complete_endpoint_debit_after_correlated_cancellation')
    parentR=Q(48,23)
    ck(Rlo<parentR<Rhi and all(not any(Rlo<Q(n,d)<Rhi for n in range(2*d,3*d)) for d in range(1,23)),'smallest_interior_rational_denominator')
    parent=phys(parentR); DD=48*D4+23*D3; pD=48*P4+23*P3
    inv=23*D4+11*D3
    ck(parent==Q(pD,DD) and DD==11101*q+2282*q0,'actual_new_parent_X_2282_over_11101')
    ck(pD*inv%DD==1 and inv==5317*q+1093*q0,'literal_original_parent_modular_inverse')
    for RR in (Rlo,Rhi):
        eps=RR-parentR; scaled=DD*DD*(phys(RR)-parent)
        ck(scaled==-529*eps/(1+Q(23*D4,DD)*eps),'negative_parent_physical_orientation')
        ck(Q(inv,DD)+1/scaled==Q(11,23)-1/(529*eps),'complete_next_parent_reciprocal_phase')
    yc=Q(int(inp['y_num']),int(inp['y_den'])); dd=ab(parent-yc)
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    transport=abs(dd)*(arb(31)/2-abs(dd).log())
    level=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
    ck(-1<arb(sm['original_window_coordinate'])+Y*dd<1,'same_original_fixed_T0_window')
    dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and bound>2*arb(DD).log()+arb(4).log(),'complete_original_parent_straddle_domain')
    out={'scope':'conditional complete ten-integral return; original-pair exclusion remains unproved',
         'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
         'supplier_sha256':{p:sha(ROOT/p) for p in paths},'safe_V_band':[str(L),str(U)],
         'new_R_band':[st(ab(Rlo)),st(ab(Rhi))],
         'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
         'necessary_gap_log_lower':st(bound.lower()),'supplier_only_gap_log_lower':st(supplier.lower()),
         'gain_over_r635_displayed':st(bound/arb('8.23970691203605e4088')),
         'new_literal_N_tail_upper':st(tail.upper()),'K4_derivative_error_bound':32768,'complete_K4_debit':str(deriv_debit),
         'next_actual_parent_R':'48/23','next_actual_parent_native_w':'2282/11101',
         'parent_physical_denominator_digits':len(str(DD)),
         'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'same_T0_parent_level_bounds':[st(level.lower()),st(level.upper())],
         'parent_negative_level_log_inverse_lower':st(window.lower()),
         'parent_level_contains_zero':level.contains(0),'all_fifteen_allowances_retained':True,
         'fixed_T0_changed':False,'literal_N_changed':False,'integral_terms':10,
         'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'ten_integral_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('new_R_band','sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower','gain_over_r635_displayed','same_T0_parent_level_bounds','parent_level_contains_zero','total_assertions')},indent=2))


if __name__=='__main__': main()
