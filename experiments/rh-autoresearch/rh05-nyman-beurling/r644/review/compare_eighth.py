"""Compare independently executed eighth-return results and enclosure capacity.

The signed-refinement obstruction concerns the stated symmetric independent
radius model; it does not refute source-root existence or the original task.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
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


def ck(v,n):
    assert v,n
    COUNTS[n]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads((ROOT/p).read_text())
def aa(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator
def st(x):return x.str(140,more=True)


def main():
    ctx.prec=60000
    owner=load('r644/sixteen_integral_return.json')
    ind=load('r644/review/independent_eighth.json')
    src=load('r643/refined_source.json')
    ck(owner['program_sha256']==sha(ROOT/'r644/sixteen_integral_return.py'),'executed_owner_program')
    ck(ind['program_sha256']==sha(HERE/'independent_eighth.py'),'executed_independent_program')
    ck(owner['supplier_sha256']==ind['supplier_sha256'],'all_six_original_suppliers_exactly_agree')
    for p,d in ind['supplier_sha256'].items():ck(sha(ROOT/p)==d,'every_actual_supplier_bound')
    enc=json.dumps(src['error_components'],sort_keys=True).encode()
    ck(owner['error_components_sha256']==hashlib.sha256(enc).hexdigest(),'exact_eighteen_error_strings_digest')
    ck(len(src['error_components'])==18,'all_eighteen_debits_present')
    for name,value in src['error_components'].items():ck(arb(value)>0,'every_exact_debit_positive')
    ck(owner['safe_T_band']==ind['safe_T_band'],'same_exact_outward_T_band')
    for key in ['sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower',
                'gain_over_inherited','parent_straddle_log_window_lower']:
        ck(arb(owner[key]).overlaps(arb(ind[key])),'independent_directed_numerics_agree')
    ck(arb(owner['literal_N_tail_upper']).overlaps(arb(ind['new_literal_N_tail_upper'])),'same_literal_N_tail')
    for key in ['actual_T_band','same_T0_parent_level_bounds']:
        for x,y in zip(owner[key],ind[key]):ck(arb(x).overlaps(arb(y)),'all_same_original_endpoint_enclosures_agree')
    ck(owner['complete_K7_derivative_debit']==ind['derivative_error_budget']==6291539,'full_actual_derivative_debit')
    ck(owner['K7_derivative_error_bound']==ind['derivative_error_bound']==8388608,'same_actual_supplier_bound')
    ck(owner['next_actual_parent_T']==ind['next_parent_T']=='47/19','same_actual_next_parent')
    ck(owner['next_actual_parent_native_w']==ind['next_parent_native_w']=='76650/372871','correct_native_parent')
    ck(owner['parent_physical_denominator_digits']==ind['next_parent_physical_denominator_digits']==1461,
       'full_physical_denominator')
    ck(owner['parent_original_H_denominator_digits']==ind['next_parent_original_H_denominator_digits']==4096,
       'full_original_H_denominator')
    ck(owner['parent_level_contains_zero'] and ind['same_T0_parent_level_contains_zero'],'neither_parent_sign_established')
    for key in ['all_eighteen_allowances_retained']:
        ck(owner[key] is True and ind[key] is True,'complete_obligation_scope_agrees')
    for key in ['literal_N_changed','original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed']:
        ck(owner[key] is False and ind[key] is False,'no_excess_completion_claim')
    ck(owner['fixed_T0_changed'] is False and owner['verified_metric_delta']==0,'unchanged_level_and_no_verified_increment')
    ck(owner['integral_terms']==16 and owner['raw_offsets']==7,'entire_raw_return_scope')
    e=sp.symbols('e0:8');c=sp.symbols('c0:7')
    S=sum((-1)**i*sp.prod(c[:i])*(e[i]+c[i]*e[i+1]) for i in range(7))
    ck(sp.expand(S-e[0]-sp.prod(c)*e[7])==0,'odd_telescope_final_plus_endpoint')
    ck(sp.expand(e[0]-(S-sp.prod(c)*e[7]))==0,'solved_telescope_has_minus_final_endpoint')
    # Recompute full native chart, modular inverse and same-level symmetric model.
    inp=load('r519/input.json');sm=load('r519/smooth.json')
    phy=load('r558/joint_supplier.json');native=load('r611/native_child.json')
    cen=native['centers'][-1];q,q0=int(cen['q']),int(cen['qprev'])
    U0=int(Q(*map(int,cen['r']))*q);U1=(U0*q0+1)//q
    D7,P7=5784*q+1189*q0,5784*U0+1189*U1
    D6,P6=5317*q+1093*q0,5317*U0+1093*U1
    D,P=47*D7+19*D6,47*P7+19*P6
    inv=42*D7+17*D6
    ck(inv==int(owner['next_parent_modular_inverse_native']) and P*inv%D==1,'actual_exact_modular_inverse')
    ck(D==372871*q+76650*q0 and P==372871*U0+76650*U1,'full_unrounded_native_parent')
    L,J=map(Q,owner['safe_T_band']);H=Q(34*q+7*q0,5*q+q0)
    A=lambda t:(62+161*H)*t+57+148*H
    Sfun=lambda t:11+t/(t+1)
    rho=lambda s:s*(13*s+5)*(3*s+1)/((5*s+2)*(2*s+1))
    for i in range(1,20):
        l,u=L+(J-L)*Q(i,25),L+(J-L)*Q(i+1,25)
        ratio=u*rho(Sfun(u))/(l*rho(Sfun(l)))
        f=ratio**3*A(l)**2/A(u)
        ck(ratio>u/l and A(u)/A(l)<u/l and f>A(u)>A(L),
           'independent_stronger_joint_lower_exceeds_upper_endpoint')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    dx=aa(Q(P,D)-yc)
    transport=abs(dx)*(arb(31)/2-abs(dx).log())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
    finite=arb(src['finite_grid'])
    center=smooth-finite.mid()+Y*dx
    components={k:arb(v).upper() for k,v in src['error_components'].items()}
    components['finite_carrier_interval']=finite.rad()
    components['original_smooth_floor']=1/(2*scale)
    components['complete_Green']=green
    components['physical_transport']=transport.upper()
    R=sum(components.values(),arb(0))
    # This reconstructs the actual symmetric decomposition before serialization
    # union. Allow any genuinely acquired signed contribution to move the center
    # by the whole refinable radius, rather than merely deleting its radius.
    reconstructed=center+arb(0,R.upper())
    oldbounds=owner['same_T0_parent_level_bounds']
    ck(arb(oldbounds[0])<=reconstructed.lower() and arb(oldbounds[1])>=reconstructed.upper(),
       'current_serialized_union_contains_actual_symmetric_decomposition')
    ck(center<0 and R>abs(center),'symmetric_model_current_zero_overlap')
    margins={}
    for name,ref in components.items():
        margin=R-ref-abs(center)-ref
        ck(margin>0,'no_single_component_signed_refinement_can_separate')
        margins[name]=st(margin.lower())
    threshold=(R-abs(center))/2
    ck(components['odd_left']<threshold,'largest_analytic_component_below_necessary_acquisition_capacity')
    # Pure boundary/source refinement is only a fixed-center obstruction.
    historical=sum((v for k,v in components.items() if k.startswith('omitted_')),arb(0))
    frozen=historical+components['finite_carrier_interval']
    ck(frozen>abs(center),'historical_plus_finite_fixed_center_floor')
    all_boundary=R-frozen
    ck(frozen<abs(center)+all_boundary,'fixed_center_floor_does_not_rule_out_signed_boundary_acquisition')
    # Exact next interlacing bank: actual new values, not a radius-only promise.
    first,last=-120623,2351
    ck((last-first)//2+1==61488 and first%2==last%2==1,'next_complete_odd_bank_count')
    ck(first==-2*src['left']+1 and last==2*src['right']-1,'same_literal_even_range_doubled')
    out={'scope':'independent comparison and symmetric-radius acquisition obstruction',
         'program_sha256':sha(Path(__file__)),
         'owner_program_sha256':owner['program_sha256'],'independent_program_sha256':ind['program_sha256'],
         'owner_result_sha256':sha(ROOT/'r644/sixteen_integral_return.json'),
         'independent_result_sha256':sha(HERE/'independent_eighth.json'),
         'exact_error_components':src['error_components'],
         'symmetric_center':st(center),'symmetric_total_radius':st(R),
         'necessary_refinable_radius_for_possible_sign':st(threshold),
         'single_component_signed_obstruction_margins':margins,
         'historical_plus_finite_fixed_center_margin':st((frozen-abs(center)).lower()),
         'boundary_signed_acquisition_not_excluded':True,
         'next_interlaced_grid':'1/360','next_first_odd':first,'next_last_odd':last,'next_odd_nodes':61488,
         'next_interlace_must_keep_full_infinite_source_tail':True,
         'next_interlace_sign_guaranteed':False,'original_pair_excluded':False,
         'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'compare_eighth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['symmetric_center','symmetric_total_radius',
        'necessary_refinable_radius_for_possible_sign','historical_plus_finite_fixed_center_margin',
        'total_assertions']},indent=2),flush=True)


if __name__=='__main__':main()
