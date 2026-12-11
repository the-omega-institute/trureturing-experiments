"""Independent exact/directed support for the tenth reciprocal return.

No owner r649 artifact is used. These checks do not prove the infinite
physical source reconstruction, original-pair exclusion or Lean acceptance.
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
def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator
def st(x): return x.str(180, more=True)


def symbolic():
    z, H = s.symbols('z H', positive=True)
    J = 2+1/z
    T = 2+1/J
    U = 1+1/T
    S = 11+1/U
    R = 2+1/S
    V = 1+1/R
    W = 1+1/V
    v = 2+1/W
    ns = [1101*z+470, 424*z+181, 253*z+108, 171*z+73,
          82*z+35, 7*z+3, 5*z+2, 2*z+1, z, s.Integer(1)]
    A = ns[1]+H*ns[0]
    t = ns[0]/A
    ck(s.cancel(t-v/(1+H*v)) == 0, 'direct_complete_original_t')
    ck(s.cancel(s.diff(t,z)-1/A**2) == 0, 'positive_physical_orientation')
    beta = 7+1/v
    w = (8131*z+3471)/(39554*z+16885)
    ck(s.cancel(beta/(5*beta-1)-w) == 0, 'complete_native_unimodular_w')
    tt = s.Symbol('t')
    inverse = (470-(181+470*H)*tt)/((424+1101*H)*tt-1101)
    ck(s.cancel(inverse.subs(tt,t)-z) == 0, 'direct_original_t_inverse')
    P, Phi0, phi = s.symbols('P Phi0 phi')
    gs = s.symbols('g0:9')
    integral = s.symbols('I0:20')
    rhs = phi
    for i in reversed(range(9)):
        ratio = ns[i+1]/ns[i]
        rhs = Phi0+gs[i]+ratio**3*rhs-6*integral[3+2*i]+2*ratio*integral[2+2*i]
    original = P-t**3*rhs+6*integral[1]-2*t*integral[0]
    K = A**3*P+6*A**3*integral[1]-2*ns[0]*A**2*integral[0]
    for i in range(9):
        K += -ns[i]**3*(Phi0+gs[i])+6*ns[i]**3*integral[3+2*i]-2*ns[i+1]*ns[i]**2*integral[2+2*i]
    error = A**3*original-K+phi
    for atom in (P,Phi0,phi,*gs,*integral):
        ck(s.cancel(s.diff(error,atom)) == 0, 'every_complete_raw_coefficient')
    for atom in integral:
        ck(s.diff(K,atom) != 0, 'twenty_nonzero_integral_coefficients')
    for atom in gs:
        ck(s.diff(K,atom) != 0, 'nine_nonzero_reciprocity_offsets')
    ck(s.diff(K,Phi0) == -sum(n**3 for n in ns[:-1]), 'all_nine_raw_Phi0_offsets')

    kk, gg, j1, j2 = [s.Function(x) for x in ('K8','g','J1','J2')]
    ret = z**3*(kk(J)-Phi0-gg(1/z))+6*z**3*j2(1/z)-2*z**2*j1(1/z)
    deriv = s.diff(ret,z)
    kp,gp,pv = s.symbols('kp gp pv')
    substitutions = {x:{kk:kp,gg:gp,j1:pv/z,j2:pv/z**2}[x.expr.expr.func]
                     for x in deriv.atoms(s.Subs)}
    expected = (3*z**2*kk(J)-z*kp-3*z**2*(Phi0+gg(1/z))+z*gp
                +18*z**2*j2(1/z)-4*z*j1(1/z)-4*pv/z)
    ck(s.cancel(deriv.xreplace(substitutions)-expected) == 0,
       'actual_derivative_without_Phi_differentiation')
    ck(s.cancel(z*((181+470*H)*J+62+161*H)-A) == 0,
       'positive_actual_variable_lambda_coefficient')

    eps, cs = s.symbols('eps0:10'), s.symbols('c0:9')
    signed = sum((-1)**i*s.prod(cs[:i])*(eps[i]+cs[i]*eps[i+1]) for i in range(9))
    ck(s.expand(signed-eps[0]-s.prod(cs)*eps[9]) == 0,
       'eight_intermediate_signed_errors_cancel_positive_endpoint')
    a,b,M,acal,E0 = s.symbols('a b M acal E0')
    p,*qs = s.symbols('p q2 q3 q4 q5 q6 q7 q8 q9')
    G = s.symbols('G1:10')
    def returned(initial):
        value = initial+p*G[0]
        for i,q in enumerate(qs,start=1):
            value = -q*(value-G[i])
        return s.expand(value)
    first = returned(p*b/a**2*acal)
    second = returned(p*(-M/a**2-E0))
    ck(s.cancel(first.subs(acal,(-M-a*a*E0)/b)-second) == 0,
       'both_original_root_equations_same_fixed_level')
    ck(s.diff(first,acal) == p*s.prod(qs)*b/a**2, 'positive_returned_secant_leading_sign')
    ck(s.diff(second,M) == -p*s.prod(qs)/a**2, 'same_fixed_M_is_retained')

    l,u = s.symbols('l u',positive=True)
    Jf=lambda x:2+1/x
    Tf=lambda x:2+1/Jf(x)
    Uf=lambda x:1+1/Tf(x)
    Sf=lambda x:11+1/Uf(x)
    Rf=lambda x:2+1/Sf(x)
    Vf=lambda x:1+1/Rf(x)
    Wf=lambda x:1+1/Vf(x)
    vf=lambda x:2+1/Wf(x)
    tf=lambda x:vf(x)/(1+H*vf(x))
    Af=lambda x:(424+1101*H)*x+181+470*H
    pairs=[(1/vf(u),1/vf(l)),(vf(l)-2,vf(u)-2),(Wf(u)-1,Wf(l)-1),
           (Vf(l)-1,Vf(u)-1),(Rf(u)-2,Rf(l)-2),(Sf(l)-11,Sf(u)-11),
           (Uf(u)-1,Uf(l)-1),(Tf(l)-2,Tf(u)-2),(1/u,1/l)]
    factor=s.prod(e/d**2 for d,e in pairs)*tf(u)/tf(l)**2
    eta=lambda x:x*Tf(x)*Sf(x)*vf(x)*Vf(x)
    factored=(eta(u)/eta(l))**3*Af(l)**2/Af(u)
    ck(s.cancel(factor-factored) == 0, 'joint_factor_with_single_A_denominator')
    for fun in (Tf,Sf,vf,Vf):
        num,den=s.fraction(s.cancel(s.diff(fun(z),z)))
        ck(num == 1 and s.Poly(den,z).all_coeffs() ==
           [abs(v) for v in s.Poly(den,z).all_coeffs()], 'four_eta_factors_strictly_increase')
    ck(s.cancel(u*Af(l)-l*Af(u)-(181+470*H)*(u-l)) == 0,
       'u_over_l_strictly_dominates_A_ratio')
    ck(s.cancel(s.limit(factored.subs(u,l+s.Symbol('h',positive=True)),
                        s.Symbol('h',positive=True),0)-Af(l)) == 0,
       'sharp_geometric_diagonal_limit')


def main():
    symbolic()
    ctx.prec=60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r648/refined_source.json','r648/fixed_parent_level.json']
    inp,sm,sup,native,src,band=map(read,paths)
    ck(sha(ROOT/paths[0]) == src['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_literal_physical_input')
    ck(sha(ROOT/paths[4]) == band['source_sha256'], 'actual_source_bound_to_root_band')
    for path,digest in band['supplier_sha256'].items():
        ck(sha(ROOT/path) == digest, 'all_inherited_supplier_hashes')
    ck(len(src['error_components']) == 20, 'twenty_analytic_debits_retained')
    for radius in src['error_components'].values():
        ck(arb(radius)>0,'all_analytic_allowances_positive')
    old=read('r647/refined_source.json')
    for key,value in old['error_components'].items():
        if key not in ('left','odd_left'):
            ck(src['error_components'][key] == value, 'eighteen_inherited_debits_byte_exact')
    ck(src['full_infinite_source_tail_retained'] and
       not src['old_coarse_complete_source_unioned_into_fine'], 'complete_infinite_source_union')
    ck(src['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius'],
       'reverse_conversion_metadata_retained')
    ck(arb(src['finite_grid']).rad() >= arb(old['finite_grid']).rad(),
       'actual_serialized_finite_radius_retained')
    center=native['centers'][-1]
    q,q0=int(center['q']),int(center['qprev'])
    p0=int(Q(*map(int,center['r']))*q)
    p1=(p0*q0+1)//q
    B=5*q+q0
    H=Q(34*q+7*q0,B)
    d8,p8=16885*q+3471*q0,16885*p0+3471*p1
    d9,p9=39554*q+8131*q0,39554*p0+8131*p1
    ck(p1*q-p0*q0==1 and p9*d8-p8*d9==1,'same_positive_unimodular_physical_chart')
    A=lambda z:(424+1101*H)*z+181+470*H
    t=lambda z:(1101*z+470)/A(z)
    physical=lambda z:(p9*z+p8)/(d9*z+d8)
    J=lambda z:2+1/z
    T=lambda z:2+1/J(z)
    U=lambda z:1+1/T(z)
    S=lambda z:11+1/U(z)
    R=lambda z:2+1/S(z)
    V=lambda z:1+1/R(z)
    W=lambda z:1+1/V(z)
    v=lambda z:2+1/W(z)
    eta=lambda z:z*T(z)*S(z)*v(z)*V(z)
    L,F=Q('9.20651218397258'),Q('9.96428140438066')
    ck(9<L<F<10,'single_tenth_integer_cell')
    Y=arb(sup['physical']['fresh_Y_ball_absolute_precision_retained'])
    c=1-(2*arb.pi()).log()+arb.const_euler()
    C=arb.pi()**2/48
    analytic=sum((arb(x).upper() for x in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    scale=arb(10)**4037
    ck(sm['smooth_floor_places']==4037,'literal_smooth_floor')
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    def level(x):
        dx=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'same_original_physical_window')
        transport=abs(dx)*(arb(31)/2-abs(dx).log())
        return smooth-source+Y*dx+arb(0,green)+arb(0,transport.upper()),transport
    fa,_=level(Q(5*p0+p1,B))
    qb=4*q+q0
    E2=2*(2+arb(qb).log()+5/Y)/arb(qb)**2+8/arb(qb)**3+2/arb(qb)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    inverse=lambda tt:(470-ab(181+470*H)*tt)/(ab(424+1101*H)*tt-1101)
    lo,hi=inverse(tlo),inverse(thi)
    ck(ab(L)<lo<hi<ab(F),'both_same_original_roots_in_outward_Z_band')
    jl,ju=map(arb,band['actual_J_band'])
    ck(lo.overlaps(1/(ju-2)) and hi.overlaps(1/(jl-2)),
       'direct_t_inverse_matches_prior_same_two_root_band')
    pairs=lambda l,u:[(1/v(u),1/v(l)),(v(l)-2,v(u)-2),(W(u)-1,W(l)-1),
        (V(l)-1,V(u)-1),(R(u)-2,R(l)-2),(S(l)-11,S(u)-11),
        (U(u)-1,U(l)-1),(T(l)-2,T(u)-2),(1/u,1/l)]
    outer=pairs(L,F)
    maxima=[e/d**2 for d,e in outer]
    pm,q2,q3,q4,q5,q6,q7,q8,q9=maxima
    D6=q6*(q5*(q4*(q3*(2*q2*(pm+1)+1)+2)+3)+2)
    D7=q7*(D6+2)
    D8=q8*(D7+2)
    D9=q9*(D8+3)
    # g'(r)=log(r)+1-c-r. On (0,1), its derivative is positive.
    signs=[(-1,None),(None,1),(0,None),(None,1),(-2,None),
           (None,1),(-1,None),(None,1),(-2,None)]
    for (d,e),(gl,gu) in zip(outer,signs):
        ck(0<d<e<1,'ordered_complete_reciprocal_pairs')
        if gl is not None:ck(ab(d).log()+1-c-ab(e)>gl,'all_oriented_gsec_lower_bounds')
        if gu is not None:ck(ab(e).log()+1-c-ab(d)<gu,'all_oriented_gsec_upper_bounds')
        ck(8*C*ab(e)**2<1,'all_complete_centered_remainder_bounds')
    Ast=A(L)
    lam0=arb(B)*(Y-2-arb(B).log())
    lip=5*arb(B)/Y
    tmax=t(F)
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'original_hsec_nonnegative')
    tail=1/(2*arb(B)**2*ab(Ast)**2)
    lower=ab(Ast)*(lam0-lip-8*C*ab(tmax)**2)-ab(D9)-1-tail
    inherited=arb(band['inherited_gap_log_lower'])
    ck(lower>inherited,'strictly_stronger_original_gap_barrier')
    ck((arb(10).log()+abs(c)+arb(1)/18)/9<1,'complete_raw_g_bound_on_tenth_cell')
    ck(arb(10).log()+1+abs(c)+arb(1)/9<4,'raw_gprime_absolute_bound_four')
    # A sharper direct sign enclosure gives |g'|<3 on [1/10,1/9].
    for endpoint in [Q(1,10),Q(1,9)]:
        gp=ab(endpoint).log()+1-c-ab(endpoint)
        ck(-3<gp<3,'complete_raw_gprime_bound_three')
    deriv=100+10*33554432+400+30+1
    ck(deriv==335544851 and deriv<536870912,'complete_actual_K9_derivative_debit')
    ck(ab(Ast)*lam0>536870912,'actual_K9_strictly_increases_between_same_roots')
    ck(536870912-ab(D9)-ab(Ast)*(lip+8*C*ab(tmax)**2)>0,
       'joint_secant_beats_supplier_only_after_leading_cancellation')
    for i in range(1,12):
        for j in range(i+1,15):
            l,u=L+(F-L)*Q(i,16),L+(F-L)*Q(j,16)
            a,b=t(l),t(u)
            ps=pairs(l,u)
            factor=prod(e/d**2 for d,e in ps)*b/a**2
            exact=(eta(u)/eta(l))**3*A(l)**2/A(u)
            ck(factor==exact and factor>A(u)**2/A(l)>A(u)>Ast,
               'exact_joint_factor_sharp_geometric_lower')
            ck(all(e/d**2<m for (d,e),m in zip(ps,maxima)),'all_nine_uniform_finite_factor_bounds')
            gap=physical(u)-physical(l)
            ck(gap>0 and B*B*gap==b-a,'same_original_positive_physical_gap')
            ck(u-l==gap*(d9*l+d8)*(d9*u+d8),'both_full_physical_denominators')
            ck(B*A(l)==d9*l+d8,'actual_full_t_denominator')
            product=prod(d*e for d,e in ps)
            ck(u-l==(b-a)/(a*b*product),'all_nine_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_N')
            tail0=a*b/(4*B*B*N*gap)
            tail9=product*tail0
            ck(tail9==1/(4*N*(u-l)) and ab(tail9)<tail,'complete_original_N_endpoint_tail')
            cp=prod(d*d/e for d,e in ps)
            ck(tail0+cp*tail9==tail0*(1+prod(d**3 for d,_ in ps)),
               'complete_both_endpoint_debit_after_eight_cancellations')
    prior=None
    for n in [10,100,1000,10000]:
        l,u=L+(F-L)/(n+1),L+(F-L)/n
        f=(eta(u)/eta(l))**3*A(l)**2/A(u)
        ck(f>Ast and (prior is None or f-Ast<prior),'sharp_geometric_diagonal_sequence')
        prior=f-Ast
    parent=None
    for den in range(1,100):
        num=L.numerator*den//L.denominator+1
        if Q(num,den)<F:parent=Q(num,den);break
    ck(parent==Q(19,2),'least_interior_parent_denominator')
    num,den=parent.numerator,parent.denominator
    pp,DD=num*p9+den*p8,num*d9+den*d8
    w=(8131*parent+3471)/(39554*parent+16885)
    ck(w==Q(161431,785296),'next_parent_original_native_w')
    ck(DD==785296*q+161431*q0,'next_parent_full_physical_denominator')
    ck(pp==785296*p0+161431*p1,'next_parent_full_physical_numerator')
    parentx=Q(pp,DD)
    inv=9*d9+d8
    ck(pp*inv%DD==1 and 0<inv<DD and pow(pp,-1,DD)==inv,
       'next_parent_modular_inverse')
    for offset in [Q(-1,100),Q(1,100),Q(-1,1000),Q(1,1000)]:
        sd=DD*DD*(physical(parent+offset)-parentx)
        ck(sd==den*den*offset/(1+Q(den*d9,DD)*offset),'both_positive_parent_displacement_branches')
        ck(Q(inv,DD)+1/sd==Q(1,2)+1/(4*offset),
           'complete_next_parent_reciprocal_phase')
    pl,transport=level(parentx)
    dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'next_parent_original_straddle_domain')
    threshold=min(-pl.lower(),pl.upper())/2
    ordered=sorted(((arb(value).upper(),key) for key,value in src['error_components'].items()),
                   key=lambda item:float(item[0]),reverse=True)
    ck(pl.contains(0) and threshold>0,'unresolved_complete_parent_interval')
    for radius,key in ordered:
        ck(radius<threshold,'every_single_analytic_component_below_scalar_refinement_threshold')
    finite_radius=arb(src['finite_grid']).rad().upper()
    ck(finite_radius<ordered[2][0],'finite_radius_below_three_largest_analytic_components')
    top_three=sum((value for value,key in ordered[:3]),arb(0))
    ck(top_three<threshold,'any_three_independent_component_refinements_obstructed')
    out={'scope':'independent finite support for conditional twenty-integral return',
         'program_sha256':sha(Path(__file__)),'owner_r649_artifacts_read':False,
         'supplier_sha256':{p:sha(ROOT/p) for p in paths},
         'safe_Z_band':[str(L),str(F)],'actual_Z_band':[st(lo.lower()),st(hi.upper())],
         'sharp_joint_lambda_coefficient':st(ab(Ast)),
         'finite_joint_debit':st(ab(D9)),'necessary_gap_log_lower':st(lower.lower()),
         'gain_over_inherited':st(lower/inherited),'derivative_error_budget':deriv,
         'derivative_error_bound':536870912,'new_literal_N_tail_upper':st(tail.upper()),
         'next_parent_Z':str(parent),'next_parent_native_w':str(w),
         'next_parent_physical_denominator_digits':len(str(DD)),
         'next_parent_original_H_denominator_digits':len(str(((1000*parentx+1)/(2001*parentx+2)).denominator)),
         'next_parent_modular_inverse':str(inv),
         'same_T0_parent_level_bounds':[st(pl.lower()),st(pl.upper())],
         'same_T0_parent_level_contains_zero':pl.contains(0),
         'parent_straddle_log_window_lower':st(window.lower()),'transport_allowance':st(transport),
         'independent_radius_separation_threshold':st(threshold),
         'three_largest_analytic_component_sum':st(top_three),
         'three_component_obstruction_margin':st(threshold-top_three),
         'three_largest_analytic_components':[key for _,key in ordered[:3]],
         'actual_serialized_finite_radius':st(finite_radius),
         'at_most_three_component_refinement_obstructed_in_scalar_model':True,
         'complete_Green_allowance':st(green),'all_twenty_allowances_retained':True,
         'literal_N_changed':False,'physical_realization_verified':False,
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,
         'integral_terms':20,'raw_offsets':9,'intermediate_signed_errors_cancelled':8,
         'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'independent_tenth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['actual_Z_band','sharp_joint_lambda_coefficient',
          'finite_joint_debit','necessary_gap_log_lower','gain_over_inherited',
          'same_T0_parent_level_bounds','same_T0_parent_level_contains_zero','total_assertions']},indent=2),flush=True)


if __name__=='__main__': main()
