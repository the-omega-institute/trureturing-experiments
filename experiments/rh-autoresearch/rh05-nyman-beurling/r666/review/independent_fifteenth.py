"""Independent finite audit of the complete conditional fifteenth return.

Literal infinite Bernoulli realization, reciprocity, quadrature and original
same-two-root AC suppliers are premises, not certified by these calculations.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
import sympy as sy
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()
NS = [(2795911,77057),(1076718,29675),(642475,17707),(434243,11968),
      (208232,5739),(17779,490),(12663,349),(5116,141),(2431,67),(254,7),
      (145,4),(109,3),(36,1),(1,0),(0,1)]
L, U = Q('0.00555287495485634'), Q('16.6145805733769')

def ck(value, key):
    assert value, key
    COUNT[key] += 1
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path): return json.loads((ROOT/path).read_text())
def ab(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator
def st(value): return value.str(180, more=True)
def ns(v): return [a*v+b for a,b in NS]
def ratios(v):
    n = ns(v)
    return [n[i+1]/n[i] for i in range(14)]
def xi(v): return sy.prod(ratios(v)[::2])
def pairs(l,u):
    a,b = ratios(l),ratios(u)
    return [(a[i],b[i]) if i%2==0 else (b[i],a[i]) for i in range(14)]

def algebra():
    v,H = sy.symbols('v H', positive=True)
    A = (1076718+2795911*H)*v+29675+77057*H
    n = ns(v); t = n[0]/A
    oldA = (29675+77057*H)*(36+1/v)+8418+21859*H
    ck(sy.cancel(v*oldA-A)==0, 'same_actual_negative_leading_supplier')
    ck(sy.cancel(sy.diff(t,v)+1/A**2)==0, 'negative_original_physical_orientation')
    for i in range(14):
        a,b=NS[i];c,d=NS[i+1]
        ck(c*b-d*a==(-1)**i, 'all_fourteen_ratio_orientations')
    P,p0,pv = sy.symbols('P Phi0 Phi_v')
    gs = sy.symbols('g0:14')
    integrals = [sy.symbols(f'J{i}_1 J{i}_2') for i in range(15)]
    nested = pv
    for i in reversed(range(14)):
        r=n[i+1]/n[i];j1,j2=integrals[i+1]
        nested = p0+gs[i]+r**3*nested-6*j2+2*r*j1
    i1,i2=integrals[0]
    raw = A**3*(P-t**3*nested+6*i2-2*t*i1)
    full = A**3*P+6*A**3*i2-2*n[0]*A**2*i1
    for i in range(14):
        j1,j2=integrals[i+1]
        full += -n[i]**3*(p0+gs[i])+6*n[i]**3*j2-2*n[i+1]*n[i]**2*j1
    atoms=[P,p0,pv,*gs,*(z for pair in integrals for z in pair)]
    for atom in atoms:
        ck(sy.cancel(sy.diff(raw-full+pv,atom))==0, 'complete_return_coefficient')
    for atom in [z for pair in integrals for z in pair]:
        ck(sy.cancel(sy.diff(full,atom))!=0, 'all_thirty_integral_coefficients_nonzero')
    ck(sy.diff(full,p0)==-sum(z**3 for z in n[:-1]), 'fourteen_raw_offsets')
    K,g,J1,J2=[sy.Function(z) for z in ('K13','g','J1','J2')]
    ret=v**3*(K(36+1/v)-p0-g(1/v))+6*v**3*J2(1/v)-2*v**2*J1(1/v)
    derivative=sy.diff(ret,v)
    kp,gp=sy.symbols('kp gp')
    repl={z:{K:kp,g:gp,J1:pv/v,J2:pv/v**2}[z.expr.expr.func] for z in derivative.atoms(sy.Subs)}
    expected=3*v*v*K(36+1/v)-v*kp-3*v*v*(p0+g(1/v))+v*gp+18*v*v*J2(1/v)-4*v*J1(1/v)-4*pv/v
    ck(sy.cancel(derivative.xreplace(repl)-expected)==0, 'actual_derivative_without_differentiating_Phi')
    c,r=sy.symbols('c r',real=True)
    gf=r*(sy.log(r)-c)-r*r/2
    smooth=-3*v*v*gf.subs(r,1/v)+v*sy.diff(gf,r).subs(r,1/v)
    ck(sy.simplify(smooth-(2*v*sy.log(v)+(2*c+1)*v+sy.Rational(1,2)))==0,
       'large_reciprocal_smooth_terms_cancel_exactly')
    l,u=sy.symbols('l u',positive=True)
    af=lambda x:(1076718+2795911*H)*x+29675+77057*H
    tf=lambda x:ns(x)[0]/af(x)
    joint=tf(l)/tf(u)**2
    for d,e in pairs(l,u):joint*=e/d**2
    factor=(xi(u)/xi(l))**3*af(u)**2/af(l)
    ck(sy.factor(joint-factor)==0,'sharp_even_normalized_joint_factor')
    ck(sy.cancel(factor.subs(u,l)-af(l))==0,'sharp_diagonal_geometric_infimum')
    for ratio in ratios(v)[::2]:
        ck(sy.factor(sy.diff(ratio,v))>0,'all_seven_xi_factors_increase')
    es=sy.symbols('eps0:15');cs=sy.symbols('c0:14')
    expression=sum((-1)**i*sy.prod(cs[:i])*(es[i]+cs[i]*es[i+1]) for i in range(14))
    ck(sy.expand(expression-es[0]+sy.prod(cs)*es[14])==0,'all_thirteen_internal_errors_cancel_even_parity')
    p,f,Ac,M,a,b,E0=sy.symbols('p f Ac M a b E0')
    qs=sy.symbols('q2:15');gs2=sy.symbols('g1:15');es2=sy.symbols('E1:15')
    def couple(start):
        z=start+p*(gs2[0]+es2[0])
        for i,qv in enumerate(qs,2):z=qv*(z+(-1)**(i+1)*(gs2[i-1]+es2[i-1]))
        return z
    first,second=couple(f*Ac),couple(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,
       'both_original_fixed_T0_equations_same_M')
    ck(sy.diff(first,Ac)==f*sy.prod(qs),'minus_final_secant_has_positive_leading_factor')

def main():
    algebra();ctx.prec=60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r665/refined_source.json',
           'r665/fixed_parent_level.json','r665/comparison_and_next.json',
           'r664/twenty_eight_integral_return.json']
    inp,sm,supplier,native,src,previous,nextinfo,inherited=map(read,paths)
    ck(sha(ROOT/paths[0])==src['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_literal_original_input')
    ck(sha(ROOT/paths[4])==previous['new_complete_source_sha256'],'fixed_complete_R665_source')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for value in src['error_components'].values():ck(arb(value)>0,'every_analytic_allowance_positive')
    ck(src['reconstructed_R630_parts']==read('r663/refined_source.json')['reconstructed_R630_parts'],
       'all_original_finite_parts_and_reverse_conversion_leaf')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),
       'entire_historical_grid_and_K496_B512_source')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],
       'all_source_tails_without_obsolete_enclosure')
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    D13,P13=2768313*q+569074*q0,2768313*U0+569074*U1
    D14,P14=100444564*q+20648095*q0,100444564*U0+20648095*U1
    ck(U1*q-U0*q0==1 and P14*D13-P13*D14==-1,'full_negative_original_chart')
    ck(6<H<7,'actual_H_range')
    A=lambda v:(1076718+2795911*H)*v+29675+77057*H
    t=lambda v:ns(v)[0]/A(v)
    physical=lambda v:(P14*v+P13)/(D14*v+D13)
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(supplier['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'original_4037_place_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(x).upper() for x in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'actual_original_transport_window')
        transport=abs(dx)*(arb(31)/2-abs(dx).log())
        return smooth-source+Y*dx+arb(0,green)+arb(0,transport.upper())
    alpha=Q(5*U0+U1,B);fa=level(alpha);Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    inv=lambda t:(77057-ab(29675+77057*H)*t)/(ab(1076718+2795911*H)*t-2795911)
    vl,vu=inv(thi),inv(tlo)
    oldlo,oldhi=map(arb,previous['actual_V14_band'])
    ck(vl.overlaps(1/(oldhi-36)) and vu.overlaps(1/(oldlo-36)),'same_original_root_band')
    ck(ab(L)<vl<vu<ab(U) and Q(1,181)<L<U<17,'outward_complete_same_root_rectangle')
    ck(inherited['K13_derivative_error_bound']==2**42,'actual_inherited_K13_derivative_supplier')
    lam0=arb(B)*(Y-2-arb(B).log());delta=5*arb(B)/Y;Cpi=arb.pi()**2/48
    c=1-(2*arb.pi()).log()+arb.const_euler()
    ck(-1<c<1 and ab(Q(1,181)).log()>-6 and arb(17).log()<6,'complete_broad_smooth_bounds')
    astar=A(L);tmax=t(L)
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'actual_hsec_nonnegative')
    ps=pairs(L,U);factors=[e/d**2 for d,e in ps]
    low=[-1,None,0,None,-2,None,-1,None,-2,None,0,None,-5,None]
    high=[None,1,None,1,None,1,None,1,None,1,None,0,None,7]
    costs=[]
    for i,((d,e),lo,hi) in enumerate(zip(ps,low,high),1):
        ck(0<d<e,'all_fourteen_ordered_pairs')
        if lo is not None:ck(ab(d).log()+1-c-ab(e)>lo,'oriented_g_lower')
        if hi is not None:ck(ab(e).log()+1-c-ab(d)<hi,'oriented_g_upper')
        if i<14:ck(8*Cpi*ab(e)**2<1,'first_thirteen_complete_E_below_one')
        else:ck(8*Cpi*ab(e)**2<53348 and 3*d<e,'last_complete_E_large_and_kernel_changes_sign')
        emax=1 if i<14 else 53348
        costs.append(emax-lo if i%2 else emax+hi)
    debit=ab(factors[0])*costs[0]
    for factor,cost in zip(factors[1:],costs[1:]):debit=ab(factor)*(debit+cost)
    tail=1/(2*arb(B)**2*ab(astar)**2)
    newbound=ab(astar)*(lam0-delta-8*Cpi*ab(tmax)**2)-debit-1-tail
    oldbound=arb(inherited['necessary_gap_log_lower'])
    ck(0<newbound<oldbound,'new_uniform_barrier_does_not_improve_inherited_one')
    derivative=2*17**2+17*2**42+15*17+Q(1,2)+4*181
    ck(derivative<2**47 and ab(astar)*lam0>2**47,'actual_K14_strictly_decreases_between_same_roots')
    for i in range(1,10):
        for j in range(i+1,12):
            l=L+(U-L)*Q(i,13);u=L+(U-L)*Q(j,13)
            a,b=t(u),t(l);pp=pairs(l,u)
            coefficient=b/a**2
            for d,e in pp:coefficient*=e/d**2
            expected=(xi(u)/xi(l))**3*A(u)**2/A(l)
            ck(coefficient==expected and xi(u)>xi(l)>0,'complete_correlated_lambda_coefficient')
            ck(coefficient>A(u)>A(l)>astar,'sharp_complete_geometric_lower_bound')
            ck(all(e/d**2<mm for (d,e),mm in zip(pp,factors)),'all_fourteen_rectangle_factor_bounds')
            gap=physical(l)-physical(u)
            ck(gap>0 and b-a==B*B*gap,'negative_chart_same_original_gap')
            ck(u-l==gap*(D14*l+D13)*(D14*u+D13),'both_full_denominators')
            prod,cp,dp=Q(1),Q(1),Q(1)
            for d,e in pp:prod*=d*e;cp*=d*d/e;dp*=d**3
            ck(u-l==(b-a)/(a*b*prod),'all_fourteen_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_physical_cutoff_N')
            tail0=a*b/(4*B*B*N*gap);tail14=tail0*prod
            ck(tail14==1/(4*N*(u-l)) and ab(tail14)<tail,'complete_final_original_N_tail')
            ck(tail0+cp*tail14==a*b*(1+dp)/(4*B*B*N*gap),'complete_endpoint_debit_after_thirteen_cancellations')
    parent=physical(Q(1));D=D14+D13;p=P14+P13
    ck(parent==Q(p,D) and p*D14%D==1,'full_next_parent_negative_chart_inverse')
    for v in (L,Q(1,2),Q(2),U):
        eps=v-1;scaled=D*D*(physical(v)-parent)
        ck(scaled==-eps/(1+Q(D14,D)*eps),'negative_parent_scaled_displacement')
        ck(Q(D14,D)+1/scaled==-1/eps,'negative_parent_phase')
    value=level(parent)
    out={
      'scope':'independent conditional complete fifteenth return; no original pair exclusion',
      'program_sha256':sha(Path(__file__)),
      'dependency_sha256':{p:sha(ROOT/p) for p in paths},
      'actual_V15_band':[st(vl.lower()),st(vu.upper())],
      'safe_V15_band':[str(L),str(U)],
      'sharp_joint_lambda_coefficient':st(ab(astar)),
      'finite_joint_debit':st(debit),'oriented_costs_1_through_14':costs,
      'current_necessary_gap_log_lower':st(newbound.lower()),
      'inherited_necessary_gap_log_lower':st(oldbound),
      'current_to_inherited_ratio':st(newbound/oldbound),
      'inherited_barrier_remains_stronger':True,
      'literal_N_tail_upper':st(tail.upper()),
      'complete_K14_derivative_debit':str(derivative),
      'K14_derivative_error_bound':2**47,
      'next_parent_V15':'1','next_parent_native_w':'21217169/103212877',
      'parent_level_bounds':[st(value.lower()),st(value.upper())],
      'parent_level_contains_zero':value.contains(0),
      'all_twenty_allowances_retained':True,
      'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
      'integral_terms':30,'raw_offsets':14,'physical_orientation':-1,
      'literal_N_changed':False,'fixed_T0_changed':False,
      'physical_realization_verified':False,'original_pair_excluded':False,
      'Lean_acceptance_claimed':False,'verified_metric_delta':0,
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'independent_fifteenth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['program_sha256','actual_V15_band',
      'sharp_joint_lambda_coefficient','finite_joint_debit','current_necessary_gap_log_lower',
      'current_to_inherited_ratio','complete_K14_derivative_debit','parent_level_bounds',
      'parent_level_contains_zero','total_assertions']},indent=2))

if __name__=='__main__':main()
