"""Independent conditional audit of the genuine shift47 reciprocal return.

Only previous rounds are inputs. Infinite Bernoulli realization, complete
reciprocity, mixed quadrature and actual same-root AC suppliers are premises.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
import sympy as sy
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNTS=Counter()
NS=[(3643538,77057),(1403143,29675),(837252,17707),(565891,11968),
    (271361,5739),(23169,490),(16502,349),(6667,141),(3168,67),(331,7),
    (189,4),(142,3),(47,1),(1,0),(0,1)]
L,U=Q('.02314609930825'),Q('6.38099187995303')

def ck(v,label):
    assert v,label
    COUNTS[label]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def ns(v):return [a*v+b for a,b in NS]
def ratios(v):
    n=ns(v)
    return [n[i+1]/n[i] for i in range(14)]
def xi(v):return sy.prod(ratios(v)[::2])
def pairs(l,u):
    a,b=ratios(l),ratios(u)
    return [(a[i],b[i]) if i%2==0 else (b[i],a[i]) for i in range(14)]

def algebra():
    v,H=sy.symbols('v H',positive=True)
    A=(1403143+3643538*H)*v+29675+77057*H
    n=ns(v);t=n[0]/A
    oldA=(29675+77057*H)*(47+1/v)+8418+21859*H
    ck(sy.cancel(v*oldA-A)==0,'actual_shift47_affine_supplier')
    ck(sy.cancel(sy.diff(t,v)+1/A**2)==0,'negative_original_physical_orientation')
    digits=[2,1,1,2,11,1,2,2,9,1,1,3,47]
    for i,digit in enumerate(digits):
        ck(sy.expand(n[i]-digit*n[i+1]-n[i+2])==0,'all_actual_periodic_shift_relations')
    ck(sy.cancel((7-H)+1/t-7-n[1]/n[0])==0,'actual_initial_periodic_phase')
    ck(sy.cancel(n[-2]/n[-1]-v)==0,'final_argument_is_actual_coordinate')
    for i in range(14):
        a,b=NS[i];c,d=NS[i+1]
        ck(c*b-d*a==(-1)**i,'all_fourteen_ratio_orientations')
    P,p0,pv=sy.symbols('P Phi0 Phi_v');gs=sy.symbols('g0:14')
    ints=[sy.symbols(f'J{i}_1 J{i}_2') for i in range(15)]
    nested=pv
    for i in reversed(range(14)):
        r=n[i+1]/n[i];j1,j2=ints[i+1]
        nested=p0+gs[i]+r**3*nested-6*j2+2*r*j1
    i1,i2=ints[0]
    raw=A**3*(P-t**3*nested+6*i2-2*t*i1)
    full=A**3*P+6*A**3*i2-2*n[0]*A**2*i1
    for i in range(14):
        j1,j2=ints[i+1]
        full+=-n[i]**3*(p0+gs[i])+6*n[i]**3*j2-2*n[i+1]*n[i]**2*j1
    for atom in [P,p0,pv,*gs,*(z for pair in ints for z in pair)]:
        ck(sy.cancel(sy.diff(raw-full+pv,atom))==0,'complete_return_coefficient')
    for atom in (z for pair in ints for z in pair):
        ck(sy.cancel(sy.diff(full,atom))!=0,'all_thirty_integral_coefficients_nonzero')
    ck(sy.diff(full,p0)==-sum(z**3 for z in n[:-1]),'fourteen_raw_offsets_retained')
    K,g,J1,J2=[sy.Function(z) for z in ('K13','g','J1','J2')]
    ret=v**3*(K(47+1/v)-p0-g(1/v))+6*v**3*J2(1/v)-2*v**2*J1(1/v)
    deriv=sy.diff(ret,v);kp,gp=sy.symbols('kp gp')
    repl={z:{K:kp,g:gp,J1:pv/v,J2:pv/v**2}[z.expr.expr.func] for z in deriv.atoms(sy.Subs)}
    expected=3*v*v*K(47+1/v)-v*kp-3*v*v*(p0+g(1/v))+v*gp+18*v*v*J2(1/v)-4*v*J1(1/v)-4*pv/v
    ck(sy.cancel(deriv.xreplace(repl)-expected)==0,'actual_derivative_without_differentiating_Phi')
    c,r=sy.symbols('c r',real=True);gf=r*(sy.log(r)-c)-r*r/2
    smooth=-3*v*v*gf.subs(r,1/v)+v*sy.diff(gf,r).subs(r,1/v)
    ck(sy.simplify(smooth-2*v*sy.log(v)-(2*c+1)*v-sy.Rational(1,2))==0,'exact_broad_smooth_cancellation')
    l,u=sy.symbols('l u',positive=True)
    af=lambda x:(1403143+3643538*H)*x+29675+77057*H
    tf=lambda x:ns(x)[0]/af(x)
    joint=tf(l)/tf(u)**2
    for d,e in pairs(l,u):joint*=e/d**2
    factor=(xi(u)/xi(l))**3*af(u)**2/af(l)
    ck(sy.factor(joint-factor)==0,'complete_correlated_lambda_factor')
    ck(sy.cancel(factor.subs(u,l)-af(l))==0,'sharp_diagonal_geometric_infimum')
    for ratio in ratios(v)[::2]:ck(sy.factor(sy.diff(ratio,v))>0,'seven_positive_increasing_xi_factors')
    errors=sy.symbols('epsilon0:15');cs=sy.symbols('c0:14')
    transported=sum((-1)**i*sy.prod(cs[:i])*(errors[i]+cs[i]*errors[i+1]) for i in range(14))
    ck(sy.expand(transported-errors[0]+sy.prod(cs)*errors[14])==0,'all_thirteen_internal_errors_cancel')
    p,f,Ac,M,a,b,E0=sy.symbols('p f Ac M a b E0')
    qs=sy.symbols('q2:15');gg=sy.symbols('g1:15');ee=sy.symbols('E1:15')
    def coupled(start):
        z=start+p*(gg[0]+ee[0])
        for i,qv in enumerate(qs,2):z=qv*(z+(-1)**(i+1)*(gg[i-1]+ee[i-1]))
        return z
    first,second=coupled(f*Ac),coupled(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,'both_fixed_T0_equations_same_M')
    ck(sy.diff(first,Ac)==f*sy.prod(qs),'minus_returned_secant_positive_leading_factor')
    # Exact centered kernel integral in the sign-changing branch d<=e/3.
    d,e=sy.symbols('d e',positive=True);rr=sy.symbols('rr',real=True)
    kernel=-6*rr**2+2*e*rr
    split=sy.integrate(kernel,(rr,d,e/3))-sy.integrate(kernel,(rr,e/3,e))
    ck(sy.expand(split-(sy.Rational(29,27)*e**3+2*d**3-e*d*d))==0,'complete_kernel_split_at_e_over_three')


def main():
    algebra();ctx.prec=60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json',
      'r611/native_child.json','r670/refined_source.json','r670/fixed_parent_level.json',
      'r664/twenty_eight_integral_return.json','r668/refined_source.json']
    inp,sm,supplier,native,src,previous,inherited,old=map(read,paths)
    hashes={p:sha(ROOT/p) for p in paths}
    ck(hashes[paths[0]]==src['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_original_input')
    ck(hashes[paths[4]]=='31f68579dc0ccfc14023505ad201c70ac80c20f4ded8c9a3ab0c3cd1578ea0db','fixed_complete_R670_source')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for k,v in src['error_components'].items():
        ck(arb(v)>0,'every_analytic_allowance_positive')
        if k!='omitted_r605_cutoff_increment':
            ck(v==old['error_components'][k],'other_nineteen_strings_unchanged_from_R668')
    for k in ('reconstructed_R630_parts','reverse_conversion_explicit_radius'):
        ck(src[k]==old[k],'all_original_finite_parts_retained')
    ck(arb(src['serialized_finite_radius'])>arb(old['serialized_finite_radius']),
       'new_outward_finite_radius_not_discarded')
    ck('baseline_reverse_conversion_allowance' in src['reconstructed_R630_parts'],'actual_reverse_conversion_leaf')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),'full_source_cutoffs')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],'all_source_tails_without_obsolete_enclosure')
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    D13,P13=2768313*q+569074*q0,2768313*U0+569074*U1
    Dnew,Pnew=130896007*q+26907909*q0,130896007*U0+26907909*U1
    ck(U1*q-U0*q0==1 and Pnew*D13-P13*Dnew==-1,'full_negative_original_chart')
    ck(6<H<7,'actual_H_range')
    A=lambda v:(1403143+3643538*H)*v+29675+77057*H
    t=lambda v:ns(v)[0]/A(v)
    physical=lambda v:(Pnew*v+P13)/(Dnew*v+D13)
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    aphys=Q(int(inp['a_num']),int(inp['a_den']))
    ck(aphys==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'both_original_moving_denominators')
    ck(Q(int(inp['A']),int(inp['S']))==yc%1,'actual_raw_phase')
    Y=arb(supplier['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'original_smooth_floor_precision')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(x).upper() for x in src['error_components'].values()),arb(0))
    material=arb(src['finite_grid'])+arb(0,analytic.upper())
    source=material.union(arb(src['complete_source']))
    ck(arb(src['complete_source']).contains(material),'entire_source_outward_containment')
    def level(x):
        dx=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'actual_original_transport_window')
        return smooth-source+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    alpha=Q(5*U0+U1,B);fa=level(alpha);Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    inv=lambda z:(77057-ab(29675+77057*H)*z)/(ab(1403143+3643538*H)*z-3643538)
    vl,vu=inv(thi),inv(tlo)
    ck(0<tlo<thi and ab(1403143+3643538*H)*tlo-3643538>0 and ab(1403143+3643538*H)*thi-3643538>0,'inverse_no_pole')
    ck(ab(L)<vl<vu<ab(U) and Q(1,44)<L<U<7,'outward_complete_same_root_rectangle')
    r670bands=previous['actual_shift46_return_band']
    for actual,oldend in zip((vl,vu),r670bands):
        vv=arb(oldend)
        ck(actual.overlaps(vv/(1-vv)),'actual_shift47_agrees_with_shift46_side_transport')
    ck(ab(47+1/U)>arb('35.92986030148792') and ab(47+1/L)<arb('221.046919550555'),
       'K13_only_used_on_actual_inherited_supplier_interval')
    ck(inherited['K13_derivative_error_bound']==2**42,'actual_inherited_K13_derivative_supplier')
    lam0=arb(B)*(Y-2-arb(B).log());delta=5*arb(B)/Y;C=arb.pi()**2/48
    c=1-(2*arb.pi()).log()+arb.const_euler()
    ck(-1<c<1 and ab(Q(1,44)).log()>-4 and arb(7).log()<4,'broad_smooth_domain')
    astar=A(L);tmax=t(L)
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'actual_hsec_nonnegative')
    ps=pairs(L,U);factors=[e/d**2 for d,e in ps]
    low=[-1,None,0,None,-2,None,-1,None,-2,None,0,None,-5,None]
    high=[None,1,None,1,None,1,None,1,None,1,None,0,None,5]
    costs=[];signchange=[];Ebounds=[]
    for i,((d,e),lo,hi) in enumerate(zip(ps,low,high),1):
        ck(0<d<e,'all_fourteen_ordered_pairs')
        if lo is not None:ck(ab(d).log()+1-c-ab(e)>lo,'oriented_g_lower')
        if hi is not None:ck(ab(e).log()+1-c-ab(d)<hi,'oriented_g_upper')
        if i<14:
            ck(8*C*ab(e)**2<1,'first_thirteen_full_E_below_one')
            ck(3*d>e,'first_thirteen_whole_kernels_one_sign')
        else:ck(3*d<e and 8*C*ab(e)**2<3100,'last_full_E_below3100_and_signchange')
        emax=1 if i<14 else 3100
        Ebounds.append(st(8*C*ab(e)**2));signchange.append(3*d<e)
        costs.append(emax-lo if i%2 else emax+hi)
    debit=ab(factors[0])*costs[0]
    for factor,cost in zip(factors[1:],costs[1:]):debit=ab(factor)*(debit+cost)
    tail=1/(2*arb(B)**2*ab(astar)**2)
    newbound=ab(astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    oldbound=arb(inherited['necessary_gap_log_lower'])
    ck(0<newbound<oldbound,'new_uniform_barrier_weaker_than_inherited')
    derivative=2*7**2+7*2**42+11*7+Q(1,2)+4*44
    ck(derivative<2**45 and ab(astar)*lam0>2**45,'actual_new_supplier_strictly_decreases')
    for i in range(1,10):
        for j in range(i+1,12):
            l=L+(U-L)*Q(i,13);u=L+(U-L)*Q(j,13)
            a,b=t(u),t(l);pp=pairs(l,u)
            coefficient=b/a**2
            for d,e in pp:coefficient*=e/d**2
            expected=(xi(u)/xi(l))**3*A(u)**2/A(l)
            ck(coefficient==expected and xi(u)>xi(l)>0,'complete_correlated_leading_coefficient')
            ck(coefficient>A(u)>A(l)>astar,'sharp_geometric_lower_bound')
            ck(all(e/d**2<mm for (d,e),mm in zip(pp,factors)),'all_rectangle_factor_bounds')
            gap=physical(l)-physical(u)
            ck(gap>0 and b-a==B*B*gap,'negative_chart_original_gap')
            ck(u-l==gap*(Dnew*l+D13)*(Dnew*u+D13),'both_full_physical_denominators')
            prod,cp,dp=Q(1),Q(1),Q(1)
            for d,e in pp:prod*=d*e;cp*=d*d/e;dp*=d**3
            ck(u-l==(b-a)/(a*b*prod),'all_fourteen_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_physical_cutoff_N')
            tail0=a*b/(4*B*B*N*gap);tail14=tail0*prod
            ck(tail14==1/(4*N*(u-l)) and ab(tail14)<tail,'complete_final_original_N_tail')
            ck(tail0+cp*tail14==a*b*(1+dp)/(4*B*B*N*gap),'complete_endpoint_debit_after_cancellation')
    for v in (L,Q(1),Q(2),U):
        w=(26907909*v+569074)/(130896007*v+2768313)
        ck(physical(v)==(U0+U1*w)/(q+q0*w),'native_and_physical_chart_not_conflated')
        ck(B*A(v)==Dnew*v+D13,'same_full_affine_denominator')
    parent=physical(Q(1));D=Dnew+D13;p=Pnew+P13
    ck(parent==Q(p,D) and p*Dnew%D==1,'next_parent_negative_chart_inverse')
    for v in (L,Q(1,2),Q(2),U):
        eps=v-1;scaled=D*D*(physical(v)-parent)
        ck(scaled==-eps/(1+Q(Dnew,D)*eps),'negative_parent_scaled_displacement')
        ck(Q(Dnew,D)+1/scaled==-1/eps,'negative_parent_phase')
    ck(all(sha(ROOT/p)==h for p,h in hashes.items()),'predecessor_inputs_unchanged')
    out={'scope':'independent conditional shift47 negative return; no original-pair exclusion',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':hashes,
      'owner_r671_outputs_read':False,'numerator_pairs':NS,
      'actual_root_v_band':[st(vl.lower()),st(vu.upper())],
      'safe_v_band':[str(L),str(U)],'sharp_joint_lambda_coefficient':st(ab(astar)),
      'complete_integer_debit':st(debit),'costs':costs,'complete_E_bounds':Ebounds,
      'whole_rectangle_signchange':signchange,
      'current_necessary_gap_log_lower':st(newbound.lower()),
      'inherited_necessary_gap_log_lower':st(oldbound),
      'current_to_inherited_ratio':st(newbound/oldbound),
      'inherited_barrier_remains_stronger':True,'literal_N_tail_upper':st(tail.upper()),
      'complete_derivative_debit':str(derivative),'derivative_error_bound':2**45,
      'next_parent_native_w':'27476983/133664320','next_parent_v':'1',
      'integral_terms':30,'raw_offsets':14,'physical_orientation':-1,
      'all_twenty_allowances_retained':True,'literal_N_changed':False,
      'fixed_T0_changed':False,'physical_realization_verified':False,
      'original_pair_excluded':False,'Lean_acceptance_claimed':False,
      'verified_metric_delta':0,'assertions':dict(COUNTS),
      'total_assertions':sum(COUNTS.values())}
    (HERE/'independent_shifted_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('program_sha256','actual_root_v_band',
      'sharp_joint_lambda_coefficient','complete_integer_debit',
      'current_necessary_gap_log_lower','current_to_inherited_ratio',
      'complete_derivative_debit','total_assertions')},indent=2))

if __name__=='__main__':main()
