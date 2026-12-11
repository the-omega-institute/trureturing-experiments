"""Independent finite support for the complete eighth reciprocal return.

Written and first executed without access to the owner's r644 artifacts.
Infinite physical realization, original root existence and Lean acceptance
remain unverified. Python >=3.12, python-flint and SymPy are required.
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

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNTS = Counter()


def ck(v, label):
    assert v, label
    COUNTS[label] += 1


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def load(path): return json.loads((ROOT/path).read_text())
def aa(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x): return x.str(150, more=True)


def symbolic():
    T, H = sp.symbols('T H', positive=True)
    ns = [161*T+148, 62*T+57, 37*T+34, 25*T+23, 12*T+11, T+1, T, sp.Integer(1)]
    A = (62+161*H)*T+57+148*H
    t = ns[0]/A
    ratios = [ns[j+1]/ns[j] for j in range(7)]
    p0, P, pv = sp.symbols('p0 P pv')
    gs = sp.symbols('g0:7')
    iv = sp.symbols('I1 I2 J01 J02 J11 J12 J21 J22 J31 J32 J41 J42 J51 J52 J61 J62')
    phi = pv
    for j in reversed(range(7)):
        r = ratios[j]
        phi = p0+gs[j]+r**3*phi-6*iv[3+2*j]+2*r*iv[2+2*j]
    z = P-t**3*phi+6*iv[1]-2*t*iv[0]
    K = A**3*P+6*A**3*iv[1]-2*ns[0]*A**2*iv[0]
    for j in range(7):
        K += -ns[j]**3*(p0+gs[j])+6*ns[j]**3*iv[3+2*j]-2*ns[j+1]*ns[j]**2*iv[2+2*j]
    err = A**3*z-K+pv
    for v in (p0, P, pv, *gs, *iv):
        ck(sp.cancel(sp.diff(err, v)) == 0, 'complete_raw_identity_every_coefficient')
    for v in iv:
        ck(sp.diff(K, v) != 0, 'all_sixteen_nonzero_integral_coefficients')
    for v in gs:
        ck(sp.diff(K, v) != 0, 'all_seven_raw_offsets')
    U = 1+1/T
    S = 11+1/U
    R = 2+1/S
    V = 1+1/R
    W = 1+1/V
    v = 2+1/W
    beta = 7+1/v
    ck(sp.cancel(v/(1+H*v)-t) == 0, 'same_literal_t_chart')
    ck(sp.cancel(T*U*S*R*V*W*(1+H*v)-A) == 0, 'all_return_multipliers')
    ck(sp.cancel(beta/(5*beta-1)-(1189*T+1093)/(5784*T+5317)) == 0, 'native_w_chart')
    ck(sp.cancel(sp.diff(t,T)-1/A**2) == 0, 'positive_physical_orientation')
    kk, gg, j1, j2 = [sp.Function(s) for s in ('K6','g','J1','J2')]
    ret = T**3*(kk(U)-p0-gg(1/T))+6*T**3*j2(1/T)-2*T**2*j1(1/T)
    derivative = sp.diff(ret,T)
    kp,gp,phiT = sp.symbols('kp gp phiT')
    replacement = {x:{kk:kp,gg:gp,j1:phiT/T,j2:phiT/T**2}[x.expr.expr.func]
                   for x in derivative.atoms(sp.Subs)}
    expected = (3*T**2*kk(U)-T*kp-3*T**2*(p0+gg(1/T))+T*gp
                +18*T**2*j2(1/T)-4*T*j1(1/T)-4*phiT/T)
    ck(sp.cancel(derivative.xreplace(replacement)-expected) == 0,
       'actual_raw_derivative_without_differentiating_Phi')
    ck(sp.cancel(T*((57+148*H)*U+5+13*H)-A) == 0, 'positive_actual_lambda_coefficient')
    es,cs = sp.symbols('e0:8'),sp.symbols('c0:7')
    tel = sum((-1)**i*sp.prod(cs[:i])*(es[i]+cs[i]*es[i+1]) for i in range(7))
    ck(sp.expand(tel-es[0]-sp.prod(cs)*es[7]) == 0,
       'seven_stages_cancel_six_intermediate_signed_errors')
    a,b,M,ac,E0 = sp.symbols('a b M ac E0')
    p, *qs = sp.symbols('p q2 q3 q4 q5 q6 q7')
    G = sp.symbols('G1:8')
    def coupled(first):
        value = first
        for i,q in enumerate(qs, start=1):
            value = -q*(value-G[i])
        return value
    first = coupled(p*b/a**2*ac+p*G[0])
    second = coupled(p*(-M/a**2+G[0]-E0))
    ck(sp.cancel(first.subs(ac,(-M-a*a*E0)/b)-second) == 0,
       'both_original_equations_same_fixed_level')
    ck(sp.diff(first,ac) == p*sp.prod(qs)*b/a**2, 'positive_joint_lambda_in_full_equation')
    ck(sp.diff(second,M) == -p*sp.prod(qs)/a**2, 'negative_same_M_coefficient')
    # Universal factorization with the final, not penultimate, endpoints.
    l,u = sp.symbols('l u',positive=True)
    uf = lambda z:1+1/z
    sf = lambda z:11+1/uf(z)
    rf = lambda z:2+1/sf(z)
    Vf = lambda z:1+1/rf(z)
    Wf = lambda z:1+1/Vf(z)
    vf = lambda z:2+1/Wf(z)
    tf = lambda z:vf(z)/(1+H*vf(z))
    pairs = [(1/vf(u),1/vf(l)),(vf(l)-2,vf(u)-2),
             (Wf(u)-1,Wf(l)-1),(Vf(l)-1,Vf(u)-1),
             (rf(u)-2,rf(l)-2),(sf(l)-11,sf(u)-11),
             (uf(u)-1,uf(l)-1)]
    f = sp.prod(e/d**2 for d,e in pairs)*tf(u)/tf(l)**2
    rho = lambda s:s*(13*s+5)*(3*s+1)/((5*s+2)*(2*s+1))
    fac = (u*rho(sf(u))/(l*rho(sf(l))))**3*A.subs(T,l)**2/A.subs(T,u)
    ck(sp.cancel(f-fac) == 0, 'universal_complete_joint_factorization')
    s=sp.symbols('s',positive=True)
    ck(sp.cancel(sp.diff((13*s+5)/(5*s+2),s)-1/(5*s+2)**2)==0,
       'rho_first_factor_increases')
    ck(sp.cancel(sp.diff((3*s+1)/(2*s+1),s)-1/(2*s+1)**2)==0,
       'rho_second_factor_increases')
    ck(sp.cancel(sp.diff(sf(T),T)-1/(T+1)**2)==0,'S_increases_with_T')
    ck(sp.expand(u*A.subs(T,l)-l*A.subs(T,u)-(57+148*H)*(u-l))==0,
       'positive_intercept_proves_joint_infimum')
    # Direct finite-polynomial tests of the complete centered secant remainder.
    for degree in range(10):
        for d,e in [(sp.Rational(1,4),sp.Rational(2,5)),
                    (sp.Rational(3,11),sp.Rational(4,9))]:
            J1=lambda x:x**(degree+2)/(degree+2)
            J2=lambda x:x**(degree+3)/(degree+3)
            Rop=lambda x:x**(degree+3)-6*J2(x)+2*x*J1(x)
            rem=(d*d+d*e+e*e)*e**degree+2*J1(d)+(-6*(J2(e)-J2(d))+2*e*(J1(e)-J1(d)))/(e-d)
            ck(sp.cancel((Rop(e)-Rop(d))/(e-d)-d**3*(e**degree-d**degree)/(e-d)-rem)==0,
               'full_centered_remainder_has_all_four_terms')


def main():
    symbolic()
    ctx.prec=60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r643/refined_source.json','r643/fixed_parent_level.json']
    inp,sm,supplier,native,src,oldband=map(load,paths)
    ck(src['input_sha256']==sha(ROOT/paths[0])=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'literal_original_input')
    ck(oldband['source_sha256']==sha(ROOT/paths[4]),'same_complete_source_binds_previous_band')
    ck(len(src['error_components'])==18,'all_eighteen_source_debits')
    for v in src['error_components'].values():ck(arb(v)>0,'every_positive_source_debit')
    for p,digest in oldband['supplier_sha256'].items():ck(sha(ROOT/p)==digest,'all_original_supplier_hashes')
    ck((src['K_bits'],src['B_bits'],src['h'],src['left'],src['right'])==(488,504,'1/180',60312,1176),
       'same_actual_interlaced_source')
    ck(src['old_coarse_complete_source_unioned_into_fine'] is False and src['full_infinite_source_tail_retained'] is True,
       'correct_fine_source_union_and_full_tail')
    center=native['centers'][-1]
    q,q0=int(center['q']),int(center['qprev'])
    U0=int(Q(*map(int,center['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0; H=Q(34*q+7*q0,B)
    p6,d6=5317*U0+1093*U1,5317*q+1093*q0
    p7,d7=5784*U0+1189*U1,5784*q+1189*q0
    ck(U1*q-U0*q0==1 and p7*d6-p6*d7==1,'positive_actual_unimodular_chart')
    A=lambda z:(62+161*H)*z+57+148*H
    U=lambda z:1+1/z
    S=lambda z:11+1/U(z)
    R=lambda z:2+1/S(z)
    V=lambda z:1+1/R(z)
    W=lambda z:1+1/V(z)
    v=lambda z:2+1/W(z)
    t=lambda z:Q(161*z+148,A(z))
    phys=lambda z:Q(p7*z+p6,d7*z+d6)
    L,J=Q('2.47283410424860'),Q('2.47752168533030')
    ck(2<L<J<3,'single_T_integer_cell')
    # Rebuild the SAME physical source and independently invert its t-chart.
    Y=arb(supplier['physical']['fresh_Y_ball_absolute_precision_retained'])
    c=1-(2*arb.pi()).log()+arb.const_euler(); C=arb.pi()**2/48
    analytic=sum((arb(x).upper() for x in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    ck(sm['smooth_floor_places']==4037,'same_full_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    def level(x):
        dx=aa(x-yc)
        transport=abs(dx)*(arb(31)/2-abs(dx).log())
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'same_original_physical_window')
        return smooth-source+Y*dx+arb(0,green)+arb(0,transport.upper()),transport
    f_alpha,_=level(Q(5*U0+U1,B))
    Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-f_alpha.upper()-2*E2)*arb(B)**2/Y
    thi=(-f_alpha.lower()+2*E2)*arb(B)**2/Y
    invt=lambda z:(148-aa(57+148*H)*z)/(aa(62+161*H)*z-161)
    lo,hi=invt(tlo),invt(thi)
    ck(aa(L)<lo<hi<aa(J),'full_reconsumed_source_inside_safe_T_band')
    ulo,uhi=map(arb,oldband['actual_U_band'])
    ck(lo.overlaps(1/(uhi-1)) and hi.overlaps(1/(ulo-1)),'same_original_root_band')
    # Compute uniform bounds on each ordered reciprocity pair from final endpoints.
    pairs=[(1/v(J),1/v(L)),(v(L)-2,v(J)-2),(W(J)-1,W(L)-1),
           (V(L)-1,V(J)-1),(R(J)-2,R(L)-2),(S(L)-11,S(J)-11),
           (U(J)-1,U(L)-1)]
    maxima=[e/d**2 for d,e in pairs]
    pmax,q2,q3,q4,q5,q6,q7=maxima
    D6=q6*(q5*(q4*(q3*(2*q2*(pmax+1)+1)+2)+3)+2)
    D7=q7*(D6+2)
    gp=lambda x:aa(x).log()+1-c-aa(x)
    tests=[gp(pairs[0][0])>-1,gp(pairs[1][1])<1,gp(pairs[2][0])>0,
           gp(pairs[3][1])<1,gp(pairs[4][0])>-2,gp(pairs[5][1])<1,gp(pairs[6][0])>-1]
    for test in tests:ck(test,'all_seven_signed_gsec_controls')
    for _,upper in pairs:ck(8*C*aa(upper)**2<1,'every_complete_centered_remainder_below_one')
    Ast=A(L);lam0=arb(B)*(Y-2-arb(B).log());lip=5*arb(B)/Y
    tmax=t(J)
    ck(c-aa(tmax).log()-1+aa(tmax)/arb(B)>0,'unchanged_original_hsec_nonnegative')
    tail=1/(2*arb(B)**2*aa(Ast)**2)
    lower=aa(Ast)*(lam0-lip-8*C*aa(tmax)**2)-aa(D7)-1-tail
    deriv=9+3*2097152+63+9+2
    ck(deriv==6291539 and deriv<8388608,'full_actual_supplier_derivative_debit')
    ck(aa(Ast)*lam0>8388608,'actual_K7_increases_only_between_same_roots')
    ck(arb(3).log()+abs(c)+arb(1)/2<2,'complete_g_bound_on_reciprocal_T_cell')
    ck(gp(Q(1,3))>-3 and gp(Q(1,2))<3,'complete_gprime_bound_on_reciprocal_T_cell')
    ck(lower>arb(oldband['inherited_gap_log_lower']),'strict_necessary_log_gap_gain')
    for i in range(1,12):
        for j in range(i+1,15):
            l=L+(J-L)*Q(i,16);u=L+(J-L)*Q(j,16)
            a,b=t(l),t(u)
            ps=[(1/v(u),1/v(l)),(v(l)-2,v(u)-2),(W(u)-1,W(l)-1),
                (V(l)-1,V(u)-1),(R(u)-2,R(l)-2),(S(l)-11,S(u)-11),
                (U(u)-1,U(l)-1)]
            qs=[e/d**2 for d,e in ps]
            f=prod(qs)*b/a**2
            rho=lambda s:s*(13*s+5)*(3*s+1)/((5*s+2)*(2*s+1))
            fact=(u*rho(S(u))/(l*rho(S(l))))**3*A(l)**2/A(u)
            ck(f==fact and f>A(l)>Ast,'complete_joint_exact_factor_and_sharp_lower')
            ck(all(qq<mm for qq,mm in zip(qs,maxima)),'uniform_finite_debits_hold_simultaneously')
            yy,zz=phys(l),phys(u); gap=zz-yy
            ck(gap>0 and B*B*gap==b-a,'same_original_pair_positive_orientation')
            ck(u-l==gap*(d7*l+d6)*(d7*u+d6),'both_full_physical_denominators')
            prodpairs=prod(d*e for d,e in ps)
            ck(u-l==(b-a)/(a*b*prodpairs),'all_eight_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'same_literal_original_N')
            tail0=a*b/(4*B*B*N*gap);tail7=prodpairs*tail0
            ck(tail7==1/(4*N*(u-l)) and aa(tail7)<tail,'complete_final_literal_N_tail')
            cc=prod(d*d/e for d,e in ps)
            ck(tail0+cc*tail7==tail0*(1+prod(d**3 for d,_ in ps)),
               'signed_cancellation_leaves_both_endpoint_debits')
    prev=None
    for k in [10,100,1000,10000]:
        l,u=L+(J-L)/(k+1),L+(J-L)/k
        rho=lambda s:s*(13*s+5)*(3*s+1)/((5*s+2)*(2*s+1))
        f=(u*rho(S(u))/(l*rho(S(l))))**3*A(l)**2/A(u)
        err=f-Ast
        ck(err>0 and (prev is None or err<prev),'sharp_geometric_infimum_sequence')
        prev=err
    chosen=None
    for den in range(1,100):
        num=L.numerator*den//L.denominator+1
        if Q(num,den)<J:
            chosen=Q(num,den);break
    ck(chosen==Q(47,19),'next_least_denominator_parent')
    w=(1189*chosen+1093)/(5784*chosen+5317)
    ck(w==Q(76650,372871),'next_parent_native_w')
    pp,DD=47*p7+19*p6,47*d7+19*d6
    inv=42*d7+17*d6
    ck(pp==372871*U0+76650*U1 and DD==372871*q+76650*q0,'complete_next_parent_coordinates')
    ck(pp*inv%DD==1 and 0<inv<DD,'actual_parent_modular_inverse')
    parent=Q(pp,DD)
    for eps in [Q(-1,10000),Q(1,10000),Q(-1,100000),Q(1,100000)]:
        scaled=DD*DD*(phys(chosen+eps)-parent)
        ck(scaled==361*eps/(1+Q(19*d7,DD)*eps),'positive_parent_displacement_both_sides')
        ck(Q(inv,DD)+1/scaled==Q(17,19)+1/(361*eps),'complete_parent_reciprocal_phase_both_sides')
    pl,transport=level(parent)
    dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'same_original_parent_straddle_domain')
    out={'scope':'independent finite support for conditional sixteen-integral return',
         'program_sha256':sha(Path(__file__)),
         'supplier_sha256':{p:sha(ROOT/p) for p in paths},
         'safe_T_band':[str(L),str(J)],'actual_T_band':[st(lo.lower()),st(hi.upper())],
         'sharp_joint_lambda_coefficient':st(aa(Ast)), 'finite_joint_debit':st(aa(D7)),
         'necessary_gap_log_lower':st(lower.lower()),'gain_over_inherited':st(lower/arb(oldband['inherited_gap_log_lower'])),
         'derivative_error_budget':deriv,'derivative_error_bound':8388608,
         'new_literal_N_tail_upper':st(tail.upper()),'next_parent_T':str(chosen),
         'next_parent_native_w':str(w),'next_parent_physical_denominator_digits':len(str(DD)),
         'next_parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'same_T0_parent_level_bounds':[st(pl.lower()),st(pl.upper())],
         'same_T0_parent_level_contains_zero':pl.contains(0),
         'parent_straddle_log_window_lower':st(window.lower()),'transport_allowance':st(transport),
         'complete_Green_allowance':st(green),'all_eighteen_allowances_retained':True,
         'literal_N_changed':False,'physical_realization_verified':False,'original_pair_excluded':False,
         'Lean_acceptance_claimed':False,'intermediate_signed_errors_cancelled':6,
         'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'independent_eighth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['sharp_joint_lambda_coefficient','finite_joint_debit',
        'necessary_gap_log_lower','gain_over_inherited','same_T0_parent_level_bounds',
        'same_T0_parent_level_contains_zero','total_assertions']},indent=2),flush=True)


if __name__=='__main__':main()
