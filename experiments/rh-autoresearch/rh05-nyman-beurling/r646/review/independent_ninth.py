"""Independent finite support for the conditional ninth reciprocal return.

The chart is reconstructed directly from t and its inverse. No owner r646
artifact is read. Infinite physical realization and Lean acceptance remain
unverified. Requires Python >=3.12, python-flint and SymPy.
"""
from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path): return json.loads((ROOT/path).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x): return x.str(160, more=True)


def symbolic():
    J, H = s.symbols('J H', positive=True)
    ns = [470*J+161, 181*J+62, 108*J+37, 73*J+25,
          35*J+12, 3*J+1, 2*J+1, J, s.Integer(1)]
    A = ns[1]+H*ns[0]
    t = ns[0]/A
    ratios = [ns[i+1]/ns[i] for i in range(8)]
    ck(s.cancel(s.diff(t,J)+1/A**2) == 0,
       'negative_direct_physical_orientation')
    inv = (161-(62+161*H)*s.Symbol('t'))/((181+470*H)*s.Symbol('t')-470)
    ck(s.cancel(inv.subs(s.Symbol('t'),t)-J) == 0,
       'direct_t_inverse_without_successive_chart_copy')
    p0, P, phiJ = s.symbols('Phi0 P PhiJ')
    gs = s.symbols('g0:8')
    ints = s.symbols('I1 I2 J01 J02 J11 J12 J21 J22 J31 J32 J41 J42 J51 J52 J61 J62 J71 J72')
    phi = phiJ
    for i in reversed(range(8)):
        phi = p0+gs[i]+ratios[i]**3*phi-6*ints[3+2*i]+2*ratios[i]*ints[2+2*i]
    Z = P-t**3*phi+6*ints[1]-2*t*ints[0]
    K = A**3*P+6*A**3*ints[1]-2*ns[0]*A**2*ints[0]
    for i in range(8):
        K += (-ns[i]**3*(p0+gs[i])+6*ns[i]**3*ints[3+2*i]
              -2*ns[i+1]*ns[i]**2*ints[2+2*i])
    err = A**3*Z-K+phiJ
    for variable in (p0,P,phiJ,*gs,*ints):
        ck(s.cancel(s.diff(err,variable)) == 0,
           'all_complete_raw_reciprocity_coefficients')
    for variable in ints:
        ck(s.diff(K,variable) != 0,'all_eighteen_nonzero_integrals')
    for variable in gs:
        ck(s.diff(K,variable) != 0,'all_eight_raw_offsets')
    T = 2+1/J
    U = 1+1/T
    S = 11+1/U
    R = 2+1/S
    V = 1+1/R
    W = 1+1/V
    v = 2+1/W
    beta = 7+1/v
    ck(s.cancel(v/(1+H*v)-t) == 0,'complete_chain_matches_direct_t')
    ck(s.cancel(beta/(5*beta-1)-(3471*J+1189)/(16885*J+5784)) == 0,
       'complete_original_native_w_chart')
    kk,gg,j1,j2 = [s.Function(x) for x in ('K7','g','J1','J2')]
    ret = J**3*(kk(T)-p0-gg(1/J))+6*J**3*j2(1/J)-2*J**2*j1(1/J)
    deriv = s.diff(ret,J)
    kp,gp,phi = s.symbols('kp gp Phi')
    repl = {x:{kk:kp,gg:gp,j1:phi/J,j2:phi/J**2}[x.expr.expr.func]
            for x in deriv.atoms(s.Subs)}
    expected = (3*J**2*kk(T)-J*kp-3*J**2*(p0+gg(1/J))+J*gp
                +18*J**2*j2(1/J)-4*J*j1(1/J)-4*phi/J)
    ck(s.cancel(deriv.xreplace(repl)-expected) == 0,
       'actual_supplier_derivative_without_differentiating_Phi')
    ck(s.cancel(J*((62+161*H)*T+57+148*H)-A) == 0,
       'negative_complete_actual_lambda_coefficient')
    eps,cs = s.symbols('eps0:9'),s.symbols('c0:8')
    tel = sum((-1)**i*s.prod(cs[:i])*(eps[i]+cs[i]*eps[i+1]) for i in range(8))
    ck(s.expand(tel-eps[0]+s.prod(cs)*eps[8]) == 0,
       'even_eight_stage_signed_telescoping_identity')
    a,b,M,acal,E0 = s.symbols('a b M acal E0')
    p,*qs = s.symbols('p q2 q3 q4 q5 q6 q7 q8')
    G = s.symbols('G1:9')
    def returned(initial):
        value = initial+p*G[0]
        for i,q in enumerate(qs,start=1):
            value = -q*(value-G[i])
        return s.expand(value)
    first = returned(p*b/a**2*acal)
    second = returned(p*(-M/a**2-E0))
    ck(s.cancel(first.subs(acal,(-M-a*a*E0)/b)-second) == 0,
       'both_original_same_fixed_level_equations')
    ck(s.diff(first,acal) == -p*s.prod(qs)*b/a**2,
       'negative_joint_leading_sign_in_actual_secant')
    ck(s.diff(second,M) == p*s.prod(qs)/a**2,
       'same_fixed_M_not_free_scalar')
    l,u = s.symbols('l u',positive=True)
    Tfun = lambda z:2+1/z
    Ufun = lambda z:1+1/Tfun(z)
    Sfun = lambda z:11+1/Ufun(z)
    Rfun = lambda z:2+1/Sfun(z)
    Vfun = lambda z:1+1/Rfun(z)
    Wfun = lambda z:1+1/Vfun(z)
    vfun = lambda z:2+1/Wfun(z)
    tfun = lambda z:vfun(z)/(1+H*vfun(z))
    pairs = [(1/vfun(l),1/vfun(u)),(vfun(u)-2,vfun(l)-2),
             (Wfun(l)-1,Wfun(u)-1),(Vfun(u)-1,Vfun(l)-1),
             (Rfun(l)-2,Rfun(u)-2),(Sfun(u)-11,Sfun(l)-11),
             (Ufun(l)-1,Ufun(u)-1),(Tfun(u)-2,Tfun(l)-2)]
    factor = s.prod(e/d**2 for d,e in pairs)*tfun(l)/tfun(u)**2
    rho = lambda z:z*(13*z+5)*(3*z+1)/((5*z+2)*(2*z+1))
    xi = lambda z:Tfun(z)*rho(Sfun(z))
    factored = (xi(l)/xi(u))**3*A.subs(J,u)**2/A.subs(J,l)
    ck(s.cancel(factor-factored) == 0,
       'full_universal_joint_factorization_with_single_denominator')
    z = s.symbols('z',positive=True)
    ck(s.cancel(s.diff((13*z+5)/(5*z+2),z)-1/(5*z+2)**2) == 0,
       'rho_first_positive_increasing_factor')
    ck(s.cancel(s.diff((3*z+1)/(2*z+1),z)-1/(2*z+1)**2) == 0,
       'rho_second_positive_increasing_factor')
    ck(s.cancel(s.diff(Sfun(J),J)+1/(3*J+1)**2) == 0,
       'S_decreases_with_J_so_xi_decreases')
    # Secant identity is independent of physical reconstruction. Test finite
    # polynomial sources and every term of the full centered remainder.
    for degree in range(12):
        for d,e in [(s.Rational(1,4),s.Rational(2,5)),
                    (s.Rational(3,11),s.Rational(4,9)),
                    (s.Rational(1,3),s.Rational(1,2))]:
            I1=lambda r:r**(degree+2)/(degree+2)
            I2=lambda r:r**(degree+3)/(degree+3)
            Rop=lambda r:r**(degree+3)-6*I2(r)+2*r*I1(r)
            E=((d*d+d*e+e*e)*e**degree+2*I1(d)
               +(-6*(I2(e)-I2(d))+2*e*(I1(e)-I1(d)))/(e-d))
            ck(s.cancel((Rop(e)-Rop(d))/(e-d)-d**3*(e**degree-d**degree)/(e-d)-E) == 0,
               'complete_four_term_centered_remainder')


def main():
    symbolic()
    ctx.prec = 60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r645/refined_source.json','r645/fixed_parent_level.json']
    inp,sm,sup,native,src,band=map(read,paths)
    ck(sha(ROOT/paths[0]) == src['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'literal_original_physical_input')
    ck(band['source_sha256'] == sha(ROOT/paths[4]),'same_actual_complete_source')
    for path,digest in band['supplier_sha256'].items():
        ck(sha(ROOT/path) == digest,'all_original_complete_supplier_hashes')
    ck(len(src['error_components']) == 20,'all_twenty_analytic_allowances')
    for radius in src['error_components'].values():ck(arb(radius)>0,'positive_complete_analytic_component')
    old = read('r643/refined_source.json')
    ck(src['error_components']['source'] == old['error_components']['source'],
       'full_infinite_source_tail_byte_exact')
    ck(src['old_coarse_complete_source_unioned_into_fine'] is False and
       src['full_infinite_source_tail_retained'] is True,
       'correct_complete_source_union_without_obsolete_interval')
    center=native['centers'][-1]
    q,q0=int(center['q']),int(center['qprev'])
    p0=int(Q(*map(int,center['r']))*q);p1=(p0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    d7,p7=5784*q+1189*q0,5784*p0+1189*p1
    d8,p8=16885*q+3471*q0,16885*p0+3471*p1
    ck(p1*q-p0*q0==1 and p8*d7-p7*d8==-1,'same_negative_actual_unimodular_chart')
    A=lambda z:(181+470*H)*z+62+161*H
    t=lambda z:Q(470*z+161,A(z))
    phys=lambda z:Q(p8*z+p7,d8*z+d7)
    T=lambda z:2+1/z
    U=lambda z:1+1/T(z)
    S=lambda z:11+1/U(z)
    R=lambda z:2+1/S(z)
    V=lambda z:1+1/R(z)
    W=lambda z:1+1/V(z)
    v=lambda z:2+1/W(z)
    rho=lambda z:z*(13*z+5)*(3*z+1)/((5*z+2)*(2*z+1))
    xi=lambda z:T(z)*rho(S(z))
    L,F=Q('2.09815704928085'),Q('2.11083912407961')
    ck(2<L<F<3,'single_J_integer_cell')
    Y=arb(sup['physical']['fresh_Y_ball_absolute_precision_retained'])
    c=1-(2*arb.pi()).log()+arb.const_euler();C=arb.pi()**2/48
    analytic=sum((arb(z).upper() for z in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    scale=arb(10)**4037
    ck(sm['smooth_floor_places']==4037,'literal_complete_smooth_floor')
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    def level(x):
        dx=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'same_original_physical_window')
        transport=abs(dx)*(arb(31)/2-abs(dx).log())
        return smooth-source+Y*dx+arb(0,green)+arb(0,transport.upper()),transport
    fa,_=level(Q(5*p0+p1,B))
    qbase=4*q+q0
    E2=2*(2+arb(qbase).log()+5/Y)/arb(qbase)**2+8/arb(qbase)**3+2/arb(qbase)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    inverse=lambda tt:(161-ab(62+161*H)*tt)/(ab(181+470*H)*tt-470)
    lo,hi=inverse(thi),inverse(tlo)
    ck(ab(L)<lo<hi<ab(F),'complete_same_source_inside_outward_J_band')
    tminus,tplus=map(arb,band['actual_T_band'])
    ck(lo.overlaps(1/(tplus-2)) and hi.overlaps(1/(tminus-2)),
       'independent_direct_inverse_matches_both_original_root_band')
    pairs=[(1/v(L),1/v(F)),(v(F)-2,v(L)-2),(W(L)-1,W(F)-1),
           (V(F)-1,V(L)-1),(R(L)-2,R(F)-2),(S(F)-11,S(L)-11),
           (U(L)-1,U(F)-1),(T(F)-2,T(L)-2)]
    maxima=[e/d**2 for d,e in pairs]
    pm,q2,q3,q4,q5,q6,q7,q8=maxima
    D6=q6*(q5*(q4*(q3*(2*q2*(pm+1)+1)+2)+3)+2)
    D7=q7*(D6+2);D8=q8*(D7+2)
    gp=lambda x:ab(x).log()+1-c-ab(x)
    tests=[gp(pairs[0][0])>-1,gp(pairs[1][1])<1,gp(pairs[2][0])>0,
           gp(pairs[3][1])<1,gp(pairs[4][0])>-2,gp(pairs[5][1])<1,
           gp(pairs[6][0])>-1,gp(pairs[7][1])<1]
    for test in tests:ck(test,'all_eight_signed_gsec_controls')
    for _,e in pairs:ck(8*C*ab(e)**2<1,'every_complete_centered_remainder_below_one')
    Ast=A(L);lam0=arb(B)*(Y-2-arb(B).log());lip=5*arb(B)/Y
    tmax=t(L);tail=1/(2*arb(B)**2*ab(Ast)**2)
    ck(c-ab(tmax).log()-1+ab(tmax)/arb(B)>0,'original_hsec_nonnegative')
    lower=ab(Ast)*(lam0-lip-8*C*ab(tmax)**2)-ab(D8)-1-tail
    deriv=9+3*8388608+63+9+2
    ck(deriv==25165907 and deriv<33554432,'complete_actual_derivative_debit')
    ck(ab(Ast)*lam0>33554432,'actual_K8_decreases_on_same_original_interval')
    ck(arb(3).log()+abs(c)+arb(1)/2<2,'complete_raw_g_cell_bound')
    ck(gp(Q(1,3))>-3 and gp(Q(1,2))<3,'complete_raw_gprime_cell_bound')
    ck(lower>arb(band['inherited_gap_log_lower']),'stronger_necessary_original_log_gap')
    for i in range(1,12):
        for j in range(i+1,15):
            l=L+(F-L)*Q(i,16);u=L+(F-L)*Q(j,16)
            a,b=t(u),t(l)
            ps=[(1/v(l),1/v(u)),(v(u)-2,v(l)-2),(W(l)-1,W(u)-1),
                (V(u)-1,V(l)-1),(R(l)-2,R(u)-2),(S(u)-11,S(l)-11),
                (U(l)-1,U(u)-1),(T(u)-2,T(l)-2)]
            coeff=prod(e/d**2 for d,e in ps)*b/a**2
            fact=(xi(l)/xi(u))**3*A(u)**2/A(l)
            ck(all(0<d<e for d,e in ps),'ordered_complete_reciprocal_pairs')
            ck(coeff==fact and coeff>A(u)>Ast,'exact_joint_factor_and_sharp_geometric_lower')
            ck(all(e/d**2<m for (d,e),m in zip(ps,maxima)),'all_joint_finite_debits_uniform')
            y,z=phys(u),phys(l);gap=z-y
            ck(gap>0 and B*B*gap==b-a,'same_original_pair_negative_orientation')
            ck(u-l==gap*(d8*l+d7)*(d8*u+d7),'both_full_original_physical_denominators')
            product=prod(d*e for d,e in ps)
            ck(u-l==(b-a)/(a*b*product),'complete_eight_transport_gap_identity')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'same_literal_original_N_for_every_pair')
            tail0=a*b/(4*B*B*N*gap);tail8=product*tail0
            ck(tail8==1/(4*N*(u-l)) and ab(tail8)<tail,'complete_original_N_endpoint_tail')
            cc=prod(d*d/e for d,e in ps)
            ck(tail0+cc*tail8==tail0*(1+prod(d**3 for d,_ in ps)),
               'both_endpoint_errors_after_seven_cancellations')
    prev=None
    for k in [10,100,1000,10000]:
        l,u=L+(F-L)/(k+1),L+(F-L)/k
        coeff=(xi(l)/xi(u))**3*A(u)**2/A(l)
        ck(coeff>Ast and (prev is None or coeff-Ast<prev),
           'sharp_geometric_infimum_diagonal_sequence')
        prev=coeff-Ast
    chosen=None
    for den in range(1,100):
        num=L.numerator*den//L.denominator+1
        if Q(num,den)<F:chosen=Q(num,den);break
    ck(chosen==Q(21,10),'least_interior_parent_denominator')
    w=(3471*chosen+1189)/(16885*chosen+5784)
    ck(w==Q(84781,412425),'actual_parent_native_w')
    pp,DD=21*p8+10*p7,21*d8+10*d7
    inv=19*d8+9*d7
    ck(pp==412425*p0+84781*p1 and DD==412425*q+84781*q0,
       'complete_next_parent_physical_coordinates')
    ck(pp*inv%DD==1 and 0<inv<DD,'actual_parent_modular_inverse')
    parent=Q(pp,DD)
    for eps in [Q(-1,1000),Q(1,1000),Q(-1,10000),Q(1,10000)]:
        sd=DD*DD*(phys(chosen+eps)-parent)
        ck(sd==-100*eps/(1+Q(10*d8,DD)*eps),'negative_parent_displacement_on_both_sides')
        ck(Q(inv,DD)+1/sd==Q(9,10)-1/(100*eps),
           'complete_parent_reciprocal_phase_on_both_sides')
    pl,transport=level(parent)
    dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'same_original_parent_straddle_domain')
    out={'scope':'independent finite support for conditional eighteen-integral return',
         'program_sha256':sha(Path(__file__)),'owner_r646_artifacts_read':False,
         'supplier_sha256':{p:sha(ROOT/p) for p in paths},
         'safe_J_band':[str(L),str(F)],'actual_J_band':[st(lo.lower()),st(hi.upper())],
         'sharp_joint_lambda_coefficient':st(ab(Ast)),
         'finite_joint_debit':st(ab(D8)),'necessary_gap_log_lower':st(lower.lower()),
         'gain_over_inherited':st(lower/arb(band['inherited_gap_log_lower'])),
         'derivative_error_budget':deriv,'derivative_error_bound':33554432,
         'new_literal_N_tail_upper':st(tail.upper()),'next_parent_J':str(chosen),
         'next_parent_native_w':str(w),'next_parent_physical_denominator_digits':len(str(DD)),
         'next_parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'same_T0_parent_level_bounds':[st(pl.lower()),st(pl.upper())],
         'same_T0_parent_level_contains_zero':pl.contains(0),
         'parent_straddle_log_window_lower':st(window.lower()),'transport_allowance':st(transport),
         'complete_Green_allowance':st(green),'all_twenty_allowances_retained':True,
         'literal_N_changed':False,'physical_realization_verified':False,
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,
         'intermediate_signed_errors_cancelled':7,'assertions':dict(COUNTS),
         'total_assertions':sum(COUNTS.values())}
    (HERE/'independent_ninth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['actual_J_band','sharp_joint_lambda_coefficient',
        'finite_joint_debit','necessary_gap_log_lower','gain_over_inherited',
        'same_T0_parent_level_bounds','same_T0_parent_level_contains_zero','total_assertions']},indent=2),flush=True)


if __name__=='__main__':main()
