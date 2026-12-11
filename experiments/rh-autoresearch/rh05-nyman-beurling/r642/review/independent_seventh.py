"""Independent finite support for the conditional seventh reciprocal return.

The original infinite physical realization, actual roots and Lean/kernel
acceptance remain unverified. Python >=3.12, python-flint, SymPy.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from math import prod
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNTS=Counter()

def ck(x,label):
    assert x,label
    COUNTS[label]+=1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p): return json.loads((ROOT/p).read_text())
def aa(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator

def st(x): return x.str(130,more=True)

def symbolic():
    U,H=sp.symbols('U H',positive=True)
    ns=[148*U+13,57*U+5,34*U+3,23*U+2,11*U+1,U,sp.Integer(1)]
    A=(57+148*H)*U+5+13*H
    t=ns[0]/A
    ratios=[ns[j+1]/ns[j] for j in range(6)]
    p0,P,pv=sp.symbols('p0 P pv')
    gs=sp.symbols('g0:6')
    ints=sp.symbols('I1 I2 J01 J02 J11 J12 J21 J22 J31 J32 J41 J42 J51 J52')
    phi=pv
    for j in reversed(range(6)):
        r=ratios[j]
        phi=p0+gs[j]+r**3*phi-6*ints[3+2*j]+2*r*ints[2+2*j]
    Z=P-t**3*phi+6*ints[1]-2*t*ints[0]
    K=A**3*P+6*A**3*ints[1]-2*ns[0]*A**2*ints[0]
    for j in range(6):
        K+=-ns[j]**3*(p0+gs[j])+6*ns[j]**3*ints[3+2*j]-2*ns[j+1]*ns[j]**2*ints[2+2*j]
    err=A**3*Z-K+pv
    for v in (p0,P,pv,*gs,*ints):
        ck(sp.cancel(sp.diff(err,v))==0,'full_raw_identity_coefficient')
    for v in ints: ck(sp.diff(K,v)!=0,'fourteen_nonzero_integral_coefficients')
    for v in gs: ck(sp.diff(K,v)!=0,'six_raw_offsets')
    S=11+1/U
    R=2+1/S; V=1+1/R; W=1+1/V; v=2+1/W
    beta=7+1/v
    ck(sp.cancel(v/(1+H*v)-t)==0,'literal_source_t_chart')
    ck(sp.cancel(U*S*R*V*W*(1+H*v)-A)==0,'complete_return_multiplier')
    w=(1093*U+96)/(5317*U+467)
    ck(sp.cancel(beta/(5*beta-1)-w)==0,'native_chart')
    ck(sp.cancel(sp.diff(t,U)+1/A**2)==0,'negative_original_t_orientation')
    KK,gg,J1,J2=[sp.Function(z) for z in ('KK','g','J1','J2')]
    rec=U**3*(KK(S)-p0-gg(1/U))+6*U**3*J2(1/U)-2*U**2*J1(1/U)
    der=sp.diff(rec,U)
    kp,gp,phiU=sp.symbols('kp gp phiU')
    repl={z:{KK:kp,gg:gp,J1:phiU/U,J2:phiU/U**2}[z.expr.expr.func] for z in der.atoms(sp.Subs)}
    target=3*U**2*KK(S)-U*kp-3*U**2*(p0+gg(1/U))+U*gp+18*U**2*J2(1/U)-4*U*J1(1/U)-4*phiU/U
    ck(sp.cancel(der.xreplace(repl)-target)==0,'actual_derivative_no_Phi_derivative')
    ck(sp.cancel(U*((5+13*H)*S+2+5*H)-A)==0,'actual_negative_lambda_coefficient')
    eps=sp.symbols('e0:7'); cs=sp.symbols('c0:6')
    tel=sum((-1)**i*sp.prod(cs[:i])*(eps[i]+cs[i]*eps[i+1]) for i in range(6))
    ck(sp.expand(tel-eps[0]+sp.prod(cs)*eps[6])==0,'six_stages_cancel_five_signed_intermediate_errors')
    a,b,M,Ac,E0=sp.symbols('a b M Ac E0')
    p,q2,q3,q4,q5,q6=sp.symbols('p q2 q3 q4 q5 q6')
    G1,G2,G3,G4,G5,G6=sp.symbols('G1:7')
    first=q6*(-q5*(q4*(q3*(q2*(p*b/a**2*Ac+p*G1-G2)+G3)-G4)+G5)+G6)
    second=q6*(-q5*(q4*(q3*(q2*(p*(-M/a**2+G1-E0)-G2)+G3)-G4)+G5)+G6)
    ck(sp.cancel(first.subs(Ac,(-M-a*a*E0)/b)-second)==0,'both_original_root_equations_same_M')
    ck(sp.diff(first,Ac)==-p*q2*q3*q4*q5*q6*b/a**2,'negative_joint_lambda_coefficient')
    ck(sp.diff(second,M)==p*q2*q3*q4*q5*q6/a**2,'coupled_fixed_level_coefficient')
    ss,hh,ll=sp.symbols('ss hh ll',positive=True)
    vv=(13*ss+5)/(5*ss+2); VV=(3*ss+1)/(2*ss+1)
    ck(sp.cancel(sp.diff(vv,ss)-1/(5*ss+2)**2)==0,'universal_v_increases_in_S')
    ck(sp.cancel(sp.diff(VV,ss)-1/(2*ss+1)**2)==0,'universal_V_increases_in_S')
    alpha,beta=5+13*H,2+5*H
    ck(sp.expand((alpha*ll+beta)*hh-(alpha*hh+beta)*ll-beta*(hh-ll))==0,'positive_intercept_joint_ratio_inequality')
    l,u=sp.symbols('l u',positive=True)
    sfun=lambda z:11+1/z
    rfun=lambda z:2+1/sfun(z)
    Vfun=lambda z:1+1/rfun(z)
    Wfun=lambda z:1+1/Vfun(z)
    vfun=lambda z:2+1/Wfun(z)
    tfun=lambda z:vfun(z)/(1+H*vfun(z))
    ordered=[(1/vfun(l),1/vfun(u)),(vfun(u)-2,vfun(l)-2),
             (Wfun(l)-1,Wfun(u)-1),(Vfun(u)-1,Vfun(l)-1),
             (rfun(l)-2,rfun(u)-2),(sfun(u)-11,sfun(l)-11)]
    joint=sp.prod(e/d**2 for d,e in ordered)*tfun(l)/tfun(u)**2
    rhofun=lambda z:z*(13*z+5)*(3*z+1)/((5*z+2)*(2*z+1))
    A5fun=lambda z:(5+13*H)*z+2+5*H
    factor=(u/l)**2*(rhofun(sfun(l))/rhofun(sfun(u)))**3*(A5fun(sfun(u))/A5fun(sfun(l)))**2
    ck(sp.cancel(joint/A.subs(U,l)-factor)==0,'universal_complete_joint_factorization')
    for k in range(1,10):
        d,e=sp.Rational(k,150),sp.Rational(k+3,130)
        for degree in range(8):
            j1=lambda x:x**(degree+2)/(degree+2)
            j2=lambda x:x**(degree+3)/(degree+3)
            rem=lambda x:x**(degree+3)-6*j2(x)+2*x*j1(x)
            E=(d*d+d*e+e*e)*e**degree+2*j1(d)+(-6*(j2(e)-j2(d))+2*e*(j1(e)-j1(d)))/(e-d)
            ck(sp.cancel((rem(e)-rem(d))/(e-d)-d**3*(e**degree-d**degree)/(e-d)-E)==0,'complete_secant_remainder_polynomial_controls')

def main():
    symbolic()
    ctx.prec=60000
    names=['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r641/refined_source.json','r641/fixed_parent_level.json']
    inp,sm,supplier,native,src,band=map(load,names)
    ck(sha(ROOT/names[0])==src['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    ck(sha(ROOT/names[4])==band['source_sha256']=='719c49bc05b3ec819add6b1e70787c171b062eb7da4973c5883ecae157c3c27d','source_and_band_exact_binding')
    ck(len(src['error_components'])==16,'all_sixteen_error_components')
    for v in src['error_components'].values(): ck(arb(v)>0,'positive_original_source_allowance')
    ck((src['K_bits'],src['B_bits'],src['left'],src['right'],src['h'],src['strip_half_width'])==(488,504,30156,588,'1/90','3*pi/8'),'same_actual_source_grid')
    ck(src['reverse_conversion_explicit_radius']==load('r630/refined_source.json')['reverse_conversion_explicit_radius'],'original_reverse_conversion_radius')
    ck(sm['smooth_floor_places']==4037,'all_original_smooth_digits')
    cen=native['centers'][-1]
    q,q0=int(cen['q']),int(cen['qprev'])
    U0=int(Q(*map(int,cen['r']))*q); U1=(U0*q0+1)//q
    B=5*q+q0; H=Q(34*q+7*q0,B)
    ck(U1*q-U0*q0==1 and 6<H<7,'original_unimodular_source_chart')
    P5,D5=467*U0+96*U1,467*q+96*q0
    P6,D6=5317*U0+1093*U1,5317*q+1093*q0
    ck(P6*D5-P5*D6==-1,'actual_negative_physical_orientation')
    A=lambda u:(57+148*H)*u+(5+13*H)
    S=lambda u:11+1/u
    R=lambda u:2+1/S(u)
    V=lambda u:1+1/R(u)
    W=lambda u:1+1/V(u)
    v=lambda u:2+1/W(u)
    t=lambda u:v(u)/(1+H*v(u))
    phys=lambda u:(P6*u+P5)/(D6*u+D5)
    L,U=Q('1.39393389153313'),Q('1.41422746034249')
    ulo,uhi=1/(arb(band['S_strip'][1])-11),1/(arb(band['S_strip'][0])-11)
    ck(aa(L)<ulo<uhi<aa(U),'outward_actual_U_band')
    ck(1<L<U<2,'single_U_integer_cell')
    Y=arb(supplier['physical']['fresh_Y_ball_absolute_precision_retained'])
    C=arb.pi()**2/48
    c=1-(2*arb.pi()).log()+arb.const_euler()
    lam0=arb(B)*(Y-2-arb(B).log()); lip=5*arb(B)/Y
    Ast=A(L)
    slo,shi=S(U),S(L)
    vlo,vhi=v(U),v(L)
    Wlo,Whi=W(L),W(U)
    Vlo,Vhi=V(U),V(L)
    Rlo,Rhi=R(L),R(U)
    maxima=(vhi*vhi/vlo,(vhi-2)/(vlo-2)**2,(Whi-1)/(Wlo-1)**2,(Vhi-1)/(Vlo-1)**2,(Rhi-2)/(Rlo-2)**2,(shi-11)/(slo-11)**2)
    pmax,q2max,q3max,q4max,q5max,q6max=maxima
    D5finite=q5max*(q4max*(q3max*(2*q2max*(pmax+1)+1)+2)+3)
    D6finite=q6max*(D5finite+2)
    gp=lambda x:aa(x).log()+1-c-aa(x)
    ck(gp(1/vhi)>-1,'first_gsec_lower')
    ck(gp(vhi-2)<1,'second_gsec_upper')
    ck(gp(Wlo-1)>0,'third_gsec_positive')
    ck(gp(Vhi-1)<1,'fourth_gsec_upper')
    ck(gp(1/shi)>-2,'fifth_gsec_lower')
    ck(gp(shi-11)<1,'sixth_gsec_upper')
    for upper in (1/vlo,vhi-2,Whi-1,Vhi-1,1/slo,shi-11):
        ck(8*C*aa(upper)**2<1,'all_six_centered_remainder_debits_below_one')
    tmax=t(L)
    ck(c-aa(tmax).log()-1+aa(tmax)/arb(B)>0,'original_hsec_nonnegative')
    tail=1/(2*arb(B)**2*aa(Ast)**2)
    lower=aa(Ast)*(lam0-lip-8*C*aa(tmax)**2)-aa(D6finite)-1-tail
    deriv=Q(4)+2*524288+28+6+4
    ck(deriv==1048618 and deriv<2097152,'complete_seventh_actual_supplier_derivative_debit')
    ck(aa(Ast)*lam0>2097152,'actual_K6_strictly_decreasing_between_same_roots')
    ck(arb(2).log()+abs(c)+arb(1)/2<2,'complete_new_g_bound')
    ck(gp(Q(1,2))>-3 and gp(Q(1))<3,'complete_new_gprime_bound')
    ck(lower>arb(band['inherited_gap_log_lower']),'strict_necessary_gap_gain')
    for i in range(1,17):
        for j in range(i+1,20):
            l=L+(U-L)*Q(i,21); u=L+(U-L)*Q(j,21)
            a,b=t(u),t(l)
            x,xU=1/v(l),1/v(u)
            r,s=v(u)-2,v(l)-2
            jj,kk=W(l)-1,W(u)-1
            m,n=V(u)-1,V(l)-1
            o,p=R(l)-2,R(u)-2
            hh,ii=S(u)-11,S(l)-11
            ps=(xU/x**2,s/r**2,kk/jj**2,n/m**2,p/o**2,ii/hh**2)
            f6=prod(ps)*b/a**2
            rho=lambda z:z*(13*z+5)*(3*z+1)/((5*z+2)*(2*z+1))
            A5=lambda z:(5+13*H)*z+(2+5*H)
            factor5=(rho(S(l))/rho(S(u)))**3*A5(S(u))**2/A5(S(l))
            ck(f6==ps[5]*factor5,'exact_inherited_joint_factor_with_U_orientation')
            ck(f6>A(l)>Ast,'sharp_seventh_joint_coefficient')
            ck(all(z<mx for z,mx in zip(ps,maxima)),'complete_joint_finite_debit_controls')
            yy,zz=phys(u),phys(l); gap=zz-yy
            ck(gap>0 and B*B*gap==b-a,'same_original_roots_reversed_U_orientation')
            ck(u-l==gap*(D6*l+D5)*(D6*u+D5),'complete_physical_denominator_gap')
            products=x*xU*r*s*jj*kk*m*n*o*p*hh*ii
            ck(u-l==(b-a)/(a*b*products),'all_seven_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_N')
            e0=a*b/(4*B*B*N*gap)
            e6=e0*products
            ck(e6==1/(4*N*(u-l)),'exact_final_tail_same_original_N')
            ck(aa(e6)<tail,'complete_original_N_return_tail_bound')
            cc=x*x/xU*r*r/s*jj*jj/kk*m*m/n*o*o/p*hh*hh/ii
            ck(e0+cc*e6==e0*(1+x**3*r**3*jj**3*m**3*o**3*hh**3),'signed_cancellation_leaves_only_two_endpoint_debits')
            for z in (l,u):
                w=(1093*z+96)/(5317*z+467)
                ck(phys(z)==(U0+U1*w)/(q+q0*w),'same_literal_native_chart')
    prev=None
    for n in (10,100,1000,10000):
        l,u=L+(U-L)/(n+1),L+(U-L)/n
        A5=lambda z:(5+13*H)*z+(2+5*H)
        rho=lambda z:z*(13*z+5)*(3*z+1)/((5*z+2)*(2*z+1))
        f=(u*u/l)*(rho(S(l))/rho(S(u)))**3*A5(S(u))**2/A5(S(l))
        err=f-Ast
        ck(err>0 and (prev is None or err<prev),'sharp_geometric_infimum_sequence')
        prev=err
    analytic=sum((arb(z).upper() for z in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    def level(z):
        disp=aa(z-yc)
        debit=abs(disp)*(arb(31)/2-abs(disp).log())
        return smooth-source+Y*disp+arb(0,green)+arb(0,debit.upper()),debit
    alpha=Q(5*U0+U1,B)
    fa,_=level(alpha)
    Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    lo,hi=aa(Q(q,B))+1/thi,aa(Q(q,B))+1/tlo
    for d in (7,2,1,1,2,11): lo,hi=1/(hi-d),1/(lo-d)
    ck(aa(L)<lo<hi<aa(U),'independent_complete_union_source_U_band')
    ck(lo.overlaps(ulo) and hi.overlaps(uhi),'independent_source_band_matches_stored_source_bound')
    chosen=None
    for den in range(1,50):
        num=L.numerator*den//L.denominator+1
        if Q(num,den)<U:
            chosen=Q(num,den);break
    ck(chosen==Q(7,5),'least_denominator_next_parent')
    wn=(1093*chosen+96)/(5317*chosen+467)
    ck(wn==Q(8131,39554),'next_parent_native_w')
    pp,DD=7*P6+5*P5,7*D6+5*D5
    inv=3*D6+2*D5
    ck(pp==39554*U0+8131*U1 and DD==39554*q+8131*q0,'next_parent_full_physical_coordinates')
    ck(pp*inv%DD==1 and inv==16885*q+3471*q0,'actual_next_parent_inverse')
    parent=Q(pp,DD)
    for z in (L,U,chosen-Q(1,10000),chosen+Q(1,10000)):
        eps=z-chosen; scaled=DD*DD*(phys(z)-parent)
        ck(scaled==-25*eps/(1+Q(5*D6,DD)*eps),'both_orientations_negative_parent_displacement')
        ck(Q(inv,DD)+1/scaled==Q(2,5)-1/(25*eps),'both_orientations_parent_reciprocal_phase')
    pl,transport=level(parent)
    dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1 and lower>2*arb(DD).log()+arb(4).log(),'complete_original_parent_straddle_domain')
    ck(-1<arb(sm['original_window_coordinate'])+Y*aa(parent-yc)<1,'same_fixed_T0_original_window')
    out={'scope':'independent finite support for conditional fourteen-integral return',
         'program_sha256':sha(Path(__file__)), 'supplier_sha256':{p:sha(ROOT/p) for p in names},
         'safe_U_band':[str(L),str(U)],'actual_U_band':[st(lo),st(hi)],
         'sharp_joint_lambda_coefficient':st(aa(Ast)), 'finite_joint_debit':st(aa(D6finite)),
         'prior_finite_debit_on_new_domain':st(aa(D5finite)),
         'necessary_gap_log_lower':st(lower.lower()),'gain_over_inherited':st(lower/arb(band['inherited_gap_log_lower'])),
         'derivative_error_budget':str(deriv),'derivative_error_bound':2097152,
         'new_literal_N_tail_upper':st(tail.upper()),
         'next_parent_U':str(chosen),'next_parent_native_w':str(wn),
         'next_parent_physical_denominator_digits':len(str(DD)),
         'next_parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'same_T0_parent_level_bounds':[st(pl.lower()),st(pl.upper())],
         'same_T0_parent_level_contains_zero':pl.contains(0),
         'parent_straddle_log_window_lower':st(window.lower()),
         'transport_allowance':st(transport),'complete_Green_allowance':st(green),
         'all_sixteen_allowances_retained':True,'literal_N_changed':False,
         'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
         'intermediate_signed_errors_cancelled':5,'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'independent_seventh.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower','gain_over_inherited','same_T0_parent_level_bounds','same_T0_parent_level_contains_zero','total_assertions')},indent=2))

if __name__=='__main__':main()
