"""Independent exact checks of the complete fourth actual-root return.

These finite checks do not establish the inherited infinite suppliers,
root existence, or Lean/kernel acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
import sympy as s
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(value,key):
    assert value,key
    COUNT[key]+=1
def read(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator
def st(a): return a.str(130,more=True)

def symbolic():
    V,H=s.symbols('V H',positive=True)
    W=1+1/V
    v=2+1/W
    d=1+H*v
    t=v/d
    M,L,h,e,p0,g1,g2,g3,phiV=s.symbols('M L h e p0 g1 g2 g3 phiV')
    I1,I2,A1,A2,B1,B2,C1,C2=s.symbols('I1 I2 A1 A2 B1 B2 C1 C2')
    phiW=p0+g3+phiV/V**3-6*C2+2*C1/V
    phiv=p0+g2+phiW/W**3-6*B2+2*B1/W
    source=p0+g1+phiv/v**3-6*A2+2*A1/v
    Z=M+L*t+h+e-t**3*source+6*I2-2*t*I1
    K=d**3*(M+L*t+h+e)-v**3*(p0+g1)+6*v**3*A2-2*v*v*A1+6*d**3*I2-2*v*d*d*I1
    K2=W**3*(K-p0-g2)+6*W**3*B2-2*W*W*B1
    K3=V**3*(K2-p0-g3)+6*V**3*C2-2*V*V*C1
    A3=(1+3*H)*V+(1+2*H)
    ck(s.cancel(A3**3*Z-K3+phiV)==0,'full_eight_integral_identity')
    ck(s.cancel(V*W*d-A3)==0,'actual_positive_multiplier')
    for J in (I1,I2,A1,A2,B1,B2,C1,C2):
        ck(s.diff(K3,J)!=0,'every_eight_integral_coefficient_present')
    ck(s.cancel(s.diff(A3**3*Z,phiV)+1)==0,'literal_returned_source_coefficient')
    KF,G,J1,J2=[s.Function(n) for n in ('K2','g','J1','J2')]
    full=V**3*(KF(1+1/V)-p0-G(1/V))+6*V**3*J2(1/V)-2*V*V*J1(1/V)
    deriv=s.diff(full,V)
    kp,gp,pv=s.symbols('K2prime gprime PhiV')
    rules={}
    for sub in deriv.atoms(s.Subs):
        rules[sub]={KF:kp,G:gp,J1:pv/V,J2:pv/V**2}[sub.expr.expr.func]
    target=3*V*V*KF(1+1/V)-V*kp-3*V*V*(p0+G(1/V))+V*gp+18*V*V*J2(1/V)-4*V*J1(1/V)-4*pv/V
    ck(s.cancel(deriv.xreplace(rules)-target)==0,'actual_K3_derivative_without_Phi_derivative')
    ck(s.cancel(V*((1+2*H)*(1+1/V)+H)-A3)==0,'positive_variable_leading_supplier')
    # Direct residual decomposition: separate endpoint Phi(1/r) secant.
    for n in range(1,13):
        j,k=s.Rational(50+n,100),s.Rational(60+n,100)
        for power in range(8):
            gamma=lambda z:z**power
            F1=lambda z:z**(power+2)/(power+2)
            F2=lambda z:z**(power+3)/(power+3)
            R=lambda z:z**3*gamma(z)-6*F2(z)+2*z*F1(z)
            rem=(j*j+j*k+k*k)*gamma(k)+2*F1(j)+(-6*(F2(k)-F2(j))+2*k*(F1(k)-F1(j)))/(k-j)
            ck(s.cancel((R(k)-R(j))/(k-j)-j**3*(gamma(k)-gamma(j))/(k-j)-rem)==0,'complete_residual_secant')
    # The two intermediate errors cancel before any absolute bound.
    e0,e1,e2,e3,a,b,c=s.symbols('e0 e1 e2 e3 a b c')
    expr=(e0+a*e1)-a*(e1+b*e2)+a*b*(e2+c*e3)
    ck(s.expand(expr-a*b*c*e3-e0)==0,'all_intermediate_truncation_errors_cancel')
    # Both leading and same-M formulas after a third coupled substitution.
    q,r,p,f,A,gx,kx,gy,ky,gz,kz,M0,aa,E0=s.symbols('q r p f A gx kx gy ky gz kz M aa E0')
    minusS2=q*(f*A+p*(gx+kx)-gy-ky)
    S3=r*(minusS2+gz+kz)
    ck(s.expand(S3-r*q*f*A-r*(q*(p*(gx+kx)-gy-ky)+gz+kz))==0,'same_original_lambda_equation')
    common=r*(q*(p*(-M0/aa**2+gx+kx-E0)-gy-ky)+gz+kz)
    ck(s.diff(common,M0)==-r*q*p/aa**2,'same_fixed_M_equation')

def main():
    symbolic()
    ctx.prec=6000
    inp,native,phy,src,band,sm=[read(p) for p in ('r519/input.json','r611/native_child.json','r558/joint_supplier.json','r634/refined_source.json','r634/fixed_parent_level.json','r519/smooth.json')]
    fixed='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    ck(sha(ROOT/'r519/input.json')==src['input_sha256']==fixed,'unchanged_original_input')
    ck(band['source_sha256']==sha(ROOT/'r634/refined_source.json'),'actual_r634_source_binding')
    ck(len(src['error_components'])==15 and all(arb(v)>0 for v in src['error_components'].values()),'all_fifteen_nonzero_allowances')
    ck((src['K_bits'],src['B_bits'],src['left'],src['h'],src['strip_half_width'])==(480,496,29845,'1/90','3*pi/8'),'complete_source_parameters')
    ck(sm['smooth_floor_places']==4037,'original_smooth_floor')
    cent=native['centers'][-1]
    q,q0=int(cent['q']),int(cent['qprev'])
    U0=int(Q(*map(int,cent['r']))*q)
    U1=(U0*q0+1)//q
    B,P=5*q+q0,5*U0+U1
    D7,P7=34*q+7*q0,34*U0+7*U1
    D2,P2=2*D7+B,2*P7+P
    D3,P3=D2+D7,P2+P7
    H=Q(D7,B)
    ck(U1*q-U0*q0==1 and H==7-Q(q,B),'same_unimodular_phase')
    ck(D3==107*q+22*q0 and P3==107*U0+22*U1 and P3*D2-P2*D3==1,'full_next_positive_physical_chart')
    l,u=Q('1.67559726932287'),Q('1.67618462769900')
    ck(arb(band['W_strip'][0])>ab(l) and arb(band['W_strip'][1])<ab(u),'outward_r634_band')
    L,U=1/(u-1),1/(l-1)
    ck(1<L<U<Q(3,2),'new_V_inside_one_to_three_halves')
    Amin=((1+2*H)*u+H)/(u-1)
    C=arb.pi()**2/48
    cc=1-(2*arb.pi()).log()+arb.const_euler()
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    lam0=arb(B)*(Y-2-arb(B).log())
    delta=5*arb(B)/Y
    derivative_bound=ab(Amin)*lam0-8193-1/(2*arb(B)**2*ab(Amin)**2)
    ck(C<arb(1)/4 and delta<arb(1)/4,'same_complete_operator_and_smooth_constants')
    # Complete K2 derivative debit => actual decreasing K2 => |K2|<1/3.
    debit=4+2*2048+28+6+2+Q(2,3)+Q(4,3)
    ck(debit==4138 and debit<8192 and lam0*ab((1+2*H)*l+H)>2048,'actual_K3_complete_derivative_debit')
    vL,vR=2+1/u,2+1/l
    Rmax=vR/(1+H*vR)
    pmax=vR*vR/vL
    qmax=u*u/l
    rmax=(u-1)/(l-1)**2
    finite_debit=rmax*(2*qmax*(pmax+1)+2)
    sharp_bound=ab(Amin)*(lam0-delta-8*C*ab(Rmax)**2)-ab(finite_debit)-1-1/(2*arb(B)**2*ab(Amin)**2)
    ck(ab(l-1).log()+1-cc-ab(l-1)>-1,'new_gsec_lower_minus_one')
    ck(8*C*ab(u-1)**2<1,'new_complete_remainder_below_one')
    ck(8192-ab(finite_debit)-ab(Amin)*(delta+8*C*ab(Rmax)**2)>0,'joint_secant_stronger_than_derivative_debit')
    for i in range(1,20):
        wl=l+(u-l)*Q(i,22)
        for j in range(i+1,22):
            wu=l+(u-l)*Q(j,22)
            v1,v2=2+1/wu,2+1/wl
            a,b=v1/(1+H*v1),v2/(1+H*v2)
            x,z=1/v2,1/v1
            r,s0=v1-2,v2-2
            j0,k=wl-1,wu-1
            p=z/x**2
            qret=s0/r**2
            rret=k/j0**2
            f1=p*b/a**2
            f2=qret*f1
            f3=rret*f2
            Vl,Vu=1/k,1/j0
            A2=lambda w:(1+2*H)*w+H
            A3=lambda v:(1+3*H)*v+(1+2*H)
            ratio=(k/j0)**2*(wu*(2*wl+1)/(wl*(2*wu+1)))**3*A2(wu)/A2(wl)
            ck(f3/A3(Vl)==ratio and ratio>1 and A3(Vl)>Amin,'sharp_joint_coefficient_factorization')
            physical=lambda V:Q(P3*V+P2,D3*V+D2)
            yy,zz=physical(Vl),physical(Vu)
            gap=zz-yy
            ck(gap>0 and B*B*gap==b-a,'same_original_positive_orientation_gap')
            ck(Vu-Vl==gap*(D3*Vl+D2)*(D3*Vu+D2),'complete_physical_denominators')
            ck(Vu-Vl==(b-a)/(a*b*x*z*r*s0*j0*k),'every_reciprocal_gap_factor')
            native=lambda V:(22*V+15)/(107*V+73)
            ck(physical(Vl)==Q(U0+U1*native(Vl),q+q0*native(Vl)),'exact_original_native_chart')
            n=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=n*gap<1,'literal_original_N')
            e0=a*b/(4*B*B*n*gap)
            e1=x*z*e0
            e2=r*s0*e1
            e3=j0*k*e2
            tail=1/(4*n*(Vu-Vl))
            ck(e3==tail and tail<=1/(2*B*B*Amin*Amin),'same_N_returned_tail')
            alpha=x*x/z
            beta=r*r/s0
            gamma=j0*j0/k
            ck(e0+alpha*beta*gamma*e3==e0*(1+x**3*r**3*j0**3),'exact_composed_correlated_tail')
            ck(e0+alpha*e1+alpha*beta*e2+alpha*beta*gamma*e3==e0*(1+x**3+x**3*r**3+x**3*r**3*j0**3),'conservative_staged_tail')
    # Sharp infimum approached by distinct endpoints tending to upper W bound.
    prior=Q(1000000)
    for k in (100,1000,10000):
        wl=u-(u-l)/k
        wu=u-(u-l)/(k+1)
        v1,v2=2+1/wu,2+1/wl
        f3=(wu-1)/(wl-1)**2*(wu*wu/wl)*v2**3*(1+H*v1)**2/(v1**3*(1+H*v2))
        err=f3-Amin
        ck(0<err<prior,'sharp_infimum_diagonal_sequence')
        prior=err
    # A genuine rational remains in this narrow V interval.
    chosen=None
    for den in range(1,2000):
        num=L.numerator*den//L.denominator+1
        if Q(num,den)<U:
            chosen=Q(num,den)
            break
    ck(chosen is not None,'unexcluded_interior_rational_parent')
    # After standalone derivation and2011 passing checks, compare the producer.
    prod=read('r635/eight_integral_return.json')
    ck(prod['program_sha256']==sha(ROOT/'r635/eight_integral_return.py'),'current_producer_program_binding')
    for name,value in prod['supplier_sha256'].items():
        ck(value==sha(ROOT/name),'producer_original_supplier_binding')
    ck(ab(l-1).log()+1-cc-ab(u-1)>0,'stronger_new_gsec_positive')
    stronger_debit=rmax*(2*qmax*(pmax+1)+1)
    ck(abs(arb(prod['finite_joint_debit'])-ab(stronger_debit))<arb('1e-100'),'producer_sharper_positive_g_debit')
    ck(abs(arb(prod['sharp_joint_lambda_coefficient'])-ab(Amin))<arb('1e-100'),'same_sharp_joint_coefficient')
    ck(abs(arb(prod['necessary_gap_log_lower'])-sharp_bound.lower())<arb('1e4020'),'same_leading_necessary_gap_bound')
    ctx.prec=60000
    parentV=Q(37,25)
    parent=Q(P3*parentV+P2,D3*parentV+D2)
    DD=37*D3+25*D2
    pp=37*P3+25*P2
    inv=34*D3+23*D2
    ck(pp*inv%DD==1 and DD==5784*q+1189*q0,'next_parent_full_denominator_and_inverse')
    for vv in (L,U):
        eps=vv-parentV
        physical=Q(P3*vv+P2,D3*vv+D2)
        scaled=DD*DD*(physical-parent)
        ck(scaled==625*eps/(1+Q(25*D3,DD)*eps),'next_parent_exact_physical_distance')
        ck(Q(inv,DD)+1/scaled==Q(23,25)+1/(625*eps),'next_parent_exact_reciprocal_phase')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    displacement=ab(parent-yc)
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    physicalY=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    transport=abs(displacement)*(arb(31)/2-abs(displacement).log())
    level=smooth-source+physicalY*displacement+arb(0,green)+arb(0,transport.upper())
    ck(level.contains(0),'same_T0_parent_level_unseparated')
    ck(abs(level.lower()-arb(prod['same_T0_parent_level_bounds'][0]))<arb('1e-390'),'same_complete_parent_lower_bound')
    ck(abs(level.upper()-arb(prod['same_T0_parent_level_bounds'][1]))<arb('1e-390'),'same_complete_parent_upper_bound')
    ck(len(str(DD))==prod['parent_physical_denominator_digits'] and len(str(((1000*parent+1)/(2001*parent+2)).denominator))==prod['parent_original_H_denominator_digits'],'full_original_physical_denominator_digits')
    out={'scope':'independent finite support for conditional full eight-integral return; no root exclusion or Lean acceptance',
         'program_sha256':sha(Path(__file__)), 'input_sha256':fixed,
         'source_sha256':sha(ROOT/'r634/refined_source.json'),'band_sha256':sha(ROOT/'r634/fixed_parent_level.json'),
         'safe_W_band':[str(l),str(u)],'new_V_band':[st(ab(L)),st(ab(U))],
         'sharp_joint_leading_coefficient':st(ab(Amin)),
         'finite_secant_debit':st(ab(finite_debit)),
         'complete_gap_log_lower':st(sharp_bound.lower()),
         'derivative_gap_log_lower':st(derivative_bound.lower()),
         'complete_new_tail_upper':st(1/(2*arb(B)**2*ab(Amin)**2)),
         'gain_over_r633':st(sharp_bound/arb('5.12048241688401604731e4088')),
         'next_interior_rational_V':str(chosen),
         'next_interior_native_w':str((22*chosen+15)/(107*chosen+73)),
         'derivative_error_budget':str(debit),'supplier_bound':8192,
         'literal_N_changed':False,'fixed_T0_changed':False,'all_fifteen_allowances_retained':True,
         'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'independent_fourth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('new_V_band','sharp_joint_leading_coefficient','complete_gap_log_lower','finite_secant_debit','next_interior_rational_V','next_interior_native_w','total_assertions')},indent=2))
if __name__=='__main__':main()
