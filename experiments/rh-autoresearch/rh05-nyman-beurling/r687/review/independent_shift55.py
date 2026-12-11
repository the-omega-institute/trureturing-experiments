"""Independent finite support for the conditional original shift55 return.

Python >=3.12, python-flint 0.8.0, SymPy. All inputs are file-relative.
No infinite-source identity, supplier, original-pair exclusion or Lean proof
is certified by these exact and directed finite checks.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import hashlib, json, math, sys
import sympy as sp
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
C=Counter()
def test(x,k):
    assert x,k
    C[k]+=1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ball(x):
    x=F(x)
    return arb(x.numerator)/x.denominator
def fmt(x): return x.str(185,more=True)
DIGITS=[2,1,1,2,11,1,2,2,9,1,1,3,55]
L,U=F('.06331420769391'),F('11.84146502007263')
# Recover all raw numerators independently by backwards Euclidean recurrence.
NS=[None]*15
NS[13]=(1,0);NS[14]=(0,1)
for j in range(12,-1,-1):
    NS[j]=tuple(DIGITS[j]*NS[j+1][k]+NS[j+2][k] for k in range(2))
def ns(x): return [a*x+b for a,b in NS]
def rat(x):
    n=ns(x); return [n[i+1]/n[i] for i in range(14)]
def ordered(l,u):
    a,b=rat(l),rat(u)
    return [(min(x,y),max(x,y)) for x,y in zip(a,b)]
def product(x): return math.prod(x)

def symbols():
    v,H=sp.symbols('v H',positive=True)
    n=ns(v)
    A=(1640543+4259994*H)*v+29675+77057*H
    t=n[0]/A
    test(NS[0]==(4259994,77057) and NS[1]==(1640543,29675),'independent_backwards_raw_chain')
    test(sp.cancel(sp.diff(t,v)+1/A**2)==0,'negative_physical_orientation')
    s=55+1/v
    A13=(29675+77057*H)*s+8418+21859*H
    t13=(77057*s+21859)/A13
    test(sp.cancel(v*A13-A)==0 and sp.cancel(t-t13)==0,'same_original_V14_supplier_coordinate')
    prior=v/(1+v)
    A52=(1610868+4182937*H)*prior+29675+77057*H
    test(sp.cancel(t-(4182937*prior+77057)/A52)==0,'same_physical_t_under_shift53_transition')
    test(sp.cancel(A-(1+v)*A52)==0,'complete_positive_return_denominator')
    test(sp.cancel(7-H+1/t-7-n[1]/n[0])==0,'raw_phase_and_periodic_shift')
    for j,d in enumerate(DIGITS):
        test(sp.expand(n[j]-d*n[j+1]-n[j+2])==0,'all_thirteen_raw_shifts')
    for j in range(14):
        test(NS[j+1][0]*NS[j][1]-NS[j+1][1]*NS[j][0]==(-1)**j,'all_fourteen_ratio_orientations')
    # A formal linear recurrence checks every raw integral and offset coefficient.
    P,p0,T=sp.symbols('P p0 T')
    G=sp.symbols('G0:14')
    Is=sp.symbols('I1 I2')
    Js=[sp.symbols(f'J{j}a J{j}b') for j in range(14)]
    current=T
    for j in range(13,-1,-1):
        r=n[j+1]/n[j]
        current=p0+G[j]+r**3*current-6*Js[j][1]+2*r*Js[j][0]
    full=A**3*P+6*A**3*Is[1]-2*n[0]*A**2*Is[0]
    for j in range(14):
        full+=-n[j]**3*(p0+G[j])+6*n[j]**3*Js[j][1]-2*n[j+1]*n[j]**2*Js[j][0]
    delta=A**3*(P-t**3*current+6*Is[1]-2*t*Is[0])-full+T
    atoms=[P,p0,T,*G,*Is,*(x for pair in Js for x in pair)]
    for x in atoms: test(sp.cancel(sp.diff(delta,x))==0,'full_thirty_integral_fourteen_offset_identity')
    for x in [*Is,*(x for p in Js for x in p)]: test(sp.cancel(sp.diff(full,x))!=0,'every_retained_integral_coefficient_nonzero')
    test(sp.diff(full,p0)==-sum(x**3 for x in n[:-1]),'all_fourteen_offsets_retained')
    # Direct differentiation of the reciprocal return uses only AC K13.
    K=sp.Function('K13'); g=sp.Function('g'); J1=sp.Function('J1'); J2=sp.Function('J2')
    ret=v**3*(K(s)-p0-g(1/v))+6*v**3*J2(1/v)-2*v**2*J1(1/v)
    dk,dg,pv=sp.symbols('dk dg pv')
    rr=sp.diff(ret,v)
    for z in list(rr.atoms(sp.Subs)):
        rr=rr.xreplace({z:{K:dk,g:dg,J1:pv/v,J2:pv/v**2}[z.expr.expr.func]})
    expected=3*v*v*K(s)-v*dk-3*v*v*(p0+g(1/v))+v*dg+18*v*v*J2(1/v)-4*v*J1(1/v)-4*pv/v
    test(sp.cancel(rr-expected)==0,'AC_return_derivative_no_Phi_derivative')
    c=sp.symbols('c',real=True)
    gg=lambda r:r*(sp.log(r)-c)-r*r/2
    dg=lambda r:sp.log(r)+1-c-r
    test(sp.simplify(-3*v*v*gg(1/v)+v*dg(1/v)-(2*v*sp.log(v)+(2*c+1)*v+sp.Rational(1,2)))==0,'exact_combined_reciprocal_smooth_term')
    a,b,lam,M,ha,hb,ea,eb,Rb,Kab=sp.symbols('a b lam M ha hb ea eb Rb Kab')
    Ac=lam+(hb-ha)/(b-a)+(eb-ea)/(b-a)-Kab
    E0=(b*Kab-Rb-(a*hb-b*ha)/(b-a)-(a*eb-b*ea)/(b-a))/a**2
    test(sp.cancel((b*Ac+M+a*a*E0).subs(Rb,M+b*lam+hb+eb))==0,'explicit_same_M_original_endpoint_identity')
    test(F(192,343)+F(64,7)+F(4,7)+16==F(9012,343)<49,'complete_E0_bound')
    pp=sp.symbols('p1:15',positive=True); GG=sp.symbols('G1:15');lead=sp.symbols('lead')
    seq=lead+pp[0]*GG[0]
    for i in range(1,14): seq=pp[i]*(seq+(-1)**i*GG[i])
    test(sp.diff(seq,lead)==sp.prod(pp[1:]),'full_affine_recursion_leading_coefficient')
    for i in range(14):
        test(sp.diff(seq,GG[i])==(-1)**i*sp.prod(pp[i:]),'every_affine_secant_offset_retained')
    S0=sp.symbols('S0');S=S0
    for i in range(14):S=pp[i]*(GG[i]-S)
    test(sp.expand(seq.subs(lead,-pp[0]*S0)+S)==0,'full_affine_recursion_exact_even_reciprocal_secant')
    d,e,x=sp.symbols('d e x',positive=True)
    ker=-6*x*x+2*e*x
    val=sp.integrate(ker,(x,d,e/3))-sp.integrate(ker,(x,e/3,e))
    test(sp.expand(val-(29*e**3/sp.Integer(27)+2*d**3-e*d*d))==0,'split_centered_kernel_absolute_integral')
    test(sp.cancel(d*d+d*e+e*e+d*d+val/(e-d)-56*e**3/(27*(e-d)))==0,'both_endpoint_debits_in_wide_kernel')
    ee=sp.symbols('E0:15');cs=sp.symbols('c0:14')
    expr=sum((-1)**j*sp.prod(cs[:j])*(ee[j]+cs[j]*ee[j+1]) for j in range(14))
    test(sp.expand(expr-ee[0]+sp.prod(cs)*ee[14])==0,'both_error_endpoints_survive_thirteen_cancellations')

def main():
    symbols();ctx.prec=60000
    deps=['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r664/twenty_eight_integral_return.json','r686/refined_source.json','r686/fixed_parent_level.json']
    inp,sm,sup,nat,inh,source,saved=[read(p) for p in deps]
    test(sha(ROOT/deps[0])=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_original_input')
    test(sha(ROOT/deps[5])=='1ebb090709d4ecf9ca38f6e024655037e3f5ca42f78e72e83af0e2af44f168ea','fixed_current_source')
    test(saved['new_complete_source_sha256']==sha(ROOT/deps[5]),'saved_band_bound_to_current_source')
    test(len(source['error_components'])==20,'all_twenty_allowances_present')
    for z in source['error_components'].values(): test(arb(z)>0,'every_current_allowance_positive')
    test((source['K_bits'],source['B_bits'],source['h'],source['strip_half_width'])==(496,512,'1/360','3*pi/8'),'K496_B512_mesh_strip_retained')
    test(source['full_infinite_source_tail_retained'] and not source['fixed_T0_changed'] and not source['literal_N_changed'],'complete_original_source_flags')
    test(bool(source['reverse_conversion_explicit_radius']) and bool(source['reconstructed_R630_parts']),'reverse_conversion_and_all_finite_leaves_present')
    cc=nat['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(F(*map(int,cc['r']))*q)
    U1=(U0*q0+1)//q
    test(U1*q-U0*q0==1,'same_original_unimodular_chart')
    B=5*q+q0;H=F(34*q+7*q0,B)
    D13=2768313*q+569074*q0;P13=2768313*U0+569074*U1
    D53=153042511*q+31460501*q0;P53=153042511*U0+31460501*U1
    test(P53*D13-P13*D53==-1,'negative_full_physical_chart_determinant')
    test(6<H<7,'actual_H_domain')
    A=lambda x:(1640543+4259994*H)*x+29675+77057*H
    t=lambda x:(4259994*x+77057)/A(x)
    phys=lambda x:(P53*x+P13)/(D53*x+D13)
    test(B*A(L)==D53*L+D13 and B*A(U)==D53*U+D13,'both_full_physical_denominators')
    yc=F(int(inp['y_num']),int(inp['y_den']))
    test(F(int(inp['A']),int(inp['S']))==yc%1,'literal_original_phase')
    test(F(int(inp['a_num']),int(inp['a_den']))==-2*(1/(yc+F(1,1000))+1/(yc+F(2,2001))),'literal_original_moving_coefficient')
    Y=arb(sup['physical']['fresh_Y_ball_absolute_precision_retained'])
    prec=sm['smooth_floor_places'];test(prec==4037,'original_4037_place_smooth_enclosure')
    scale=arb(10)**prec
    smooth=(arb(int(sm['smooth_floor']))+arb(1)/2)/scale+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    analytical=sum((arb(z).upper() for z in source['error_components'].values()),arb(0))
    src=(arb(source['finite_grid'])+arb(0,analytical.upper())).union(arb(source['complete_source']))
    def level(x):
        d=ball(x-yc)
        test(-1<arb(sm['original_window_coordinate'])+Y*d<1,'complete_original_physical_window')
        tr=abs(d)*(arb(31)/2-abs(d).log())
        return smooth-src+Y*d+arb(0,green)+arb(0,tr.upper())
    alpha=F(5*U0+U1,B);fa=level(alpha)
    q2=4*q+q0
    E2=2*(2+arb(q2).log()+5/Y)/arb(q2)**2+8/arb(q2)**3+2/arb(q2)**4
    tl=(-fa.upper()-2*E2)*arb(B)**2/Y
    th=(-fa.lower()+2*E2)*arb(B)**2/Y
    inv=lambda tt:(77057-(29675+77057*ball(H))*tt)/((1640543+4259994*ball(H))*tt-4259994)
    for tt in (tl,th):test((1640543+4259994*ball(H))*tt-4259994>0,'positive_inverse_denominator_both_endpoints')
    vl,vu=inv(th),inv(tl)
    # Preserve the independently saved outward path through the licensed shift53 band.
    sl,su=map(arb,saved['actual_shift54_return_band'])
    test(0<sl<su<1,'both_original_shift54_roots_below_one')
    transformed=[sl/(1-sl),su/(1-su)]
    test(abs(vl-transformed[0])<arb('1e-170') and abs(vu-transformed[1])<arb('1e-170'),'saved_and_direct_inverse_paths_agree_to_outward_rounding')
    vl,vu=vl.union(transformed[0]),vu.union(transformed[1])
    test(ball(L)<vl<vu<ball(U),'safe_shift55_rectangle_contains_both_original_roots')
    test(ball(F(1,8))<tl<th<ball(F(1,7)),'original_endpoints_for_E0_bound')
    Cphi=arb.pi()**2/48;c=1-(2*arb.pi()).log()+arb.const_euler()
    lam0=arb(B)*(Y-2-arb(B).log());delta=5*arb(B)/Y
    test(Cphi<arb(1)/4 and delta<1 and B>1,'E0_complete_bound_premises')
    test(abs(c)<1 and abs(ball(L).log())<3 and abs(ball(U).log())<3,'broad_original_return_log_bounds')
    # Coarse derivative: v<12, reciprocal<16, abs(log v)<3, using the actual interval only.
    deriv=2*12**2+12*2**42+9*12+F(1,2)+4*16
    test(deriv<2**46,'complete_shift55_derivative_bound')
    test(ball(A(L))*lam0>2**46,'strict_decreasing_threshold_between_actual_roots')
    test(c-ball(t(L)).log()-1+ball(t(L))/B>0,'original_hsec_nonnegative')
    pb=ordered(L,U);factors=[e/d**2 for d,e in pb]
    absolute=[]
    for i,(d,e) in enumerate(pb):
        test(0<d<e,'fourteen_positive_ordered_ratio_pairs')
        if i<13: test(3*d>e,'first_thirteen_single_sign_centered_kernels')
        else:test(3*d<e,'last_rectangle_kernel_split_required')
        # g'(r)=log r+1-c-r; a deliberately conservative absolute bound.
        absolute.append(abs(ball(d).log()).upper()+abs(ball(e).log()).upper()+1+abs(c).upper()+ball(e))
    test(pb[-1]==(1/U,1/L),'terminal_inverse_range_uses_one_over_L')
    debit=ball(factors[0])*(absolute[0]+8*Cphi*ball(pb[0][1])**2)
    for i in range(1,14):debit=ball(factors[i])*(debit+absolute[i]+8*Cphi*ball(pb[i][1])**2)
    tail=1/(2*arb(B)**2*ball(A(L))**2)
    low=ball(A(L))*(lam0-delta-8*Cphi*ball(t(L))**2)-debit-1-tail
    inherited=arb(inh['necessary_gap_log_lower'])
    test(0<low<inherited,'stronger_inherited_barrier_retained')
    for ii in range(1,10):
        for jj in range(ii+1,12):
            l=L+(U-L)*F(ii,13);u=L+(U-L)*F(jj,13)
            a,b=t(u),t(l); pp=ordered(l,u)
            f=b/a**2*product(e/d**2 for d,e in pp)
            xi=lambda x:product(rat(x)[::2])
            exact=(xi(u)/xi(l))**3*A(u)**2/A(l)
            test(f==exact and f>A(u)>A(L),'same_endpoint_correlated_leading_factor')
            for (d,e),mx in zip(pp,factors):test(e/d**2<mx,'each_full_rectangle_factor_bounds_actual_pair')
            gap=phys(l)-phys(u)
            test(gap>0 and B*B*gap==b-a,'actual_negative_orientation_physical_gap')
            test(u-l==gap*(D53*l+D13)*(D53*u+D13),'physical_gap_both_full_denominators')
            prod=product(d*e for d,e in pp)
            test(u-l==(b-a)/(a*b*prod),'all_fourteen_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            test(F(1,2)<=N*gap<1,'literal_original_physical_N')
            t0=a*b/(4*B*B*N*gap);t14=t0*prod
            test(t14==1/(4*N*(u-l)) and ball(t14)<tail,'literal_N_complete_terminal_tail')
            cp=product(d*d/e for d,e in pp);dp=product(d**3 for d,e in pp)
            test(t0+cp*t14==a*b*(1+dp)/(4*B*B*N*gap),'both_weighted_endpoint_errors_retained')
    parent=phys(F(1));w=F(32029575,155810824)
    test(parent==(U0+U1*w)/(q+q0*w),'literal_next_parent_native_coordinate')
    DD=D53+D13;PP=P53+P13
    test(parent==F(PP,DD) and PP*D53%DD==1,'full_parent_modular_inverse')
    for v in (L,F(1),U):
        test(1000*phys(v)+1>0 and 2001*phys(v)+2>0,'both_original_F_prefactors_positive')
    value=level(parent)
    dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    test(dp<arb(1)/4 and Up+Kp>1,'original_parent_straddle_domain')
    out={'scope':'independent finite support; infinite realization, suppliers and original-pair exclusion unproved',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
         'numerator_chain':NS,'safe_shift55_band':[str(L),str(U)],'actual_shift55_band':[fmt(vl.lower()),fmt(vu.upper())],
         'physical_t_band':[fmt(tl.lower()),fmt(th.upper())],
         'sharp_joint_lambda_coefficient':fmt(ball(A(L))),
         'absolute_recursive_debit':fmt(debit),
         'independent_necessary_gap_lower':fmt(low.lower()),
         'ratio_to_inherited':fmt(low/inherited),
         'retained_necessary_gap_log_lower':inh['necessary_gap_log_lower'],
         'K55_derivative_error_bound':2**46,'complete_derivative_bound':str(deriv),
         'literal_N_tail_upper':fmt(tail.upper()),
         'explicit_common_M_endpoint_debit':'9012/343',
         'parent_native_w':str(w),'parent_level_bounds':[fmt(value.lower()),fmt(value.upper())],
         'parent_level_contains_zero':value.contains(0),
         'parent_straddle_log_window_lower':fmt(window.lower()),
         'parent_physical_denominator_digits':len(str(DD)),
         'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'complete_analytic_radius':fmt(analytical),'finite_radius':fmt(arb(source['finite_grid']).rad()),
         'all_twenty_allowances_retained':True,'error_components':source['error_components'],'integral_terms':30,'raw_offsets':14,
         'physical_orientation':-1,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
         'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'independent_shift55.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['program_sha256','actual_shift55_band','absolute_recursive_debit','independent_necessary_gap_lower','ratio_to_inherited','complete_derivative_bound','parent_level_bounds','parent_level_contains_zero','literal_N_tail_upper','total_assertions']},indent=2))
if __name__=='__main__':main()
