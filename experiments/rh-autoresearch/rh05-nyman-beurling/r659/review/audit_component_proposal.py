"""Audit the next component proposal after sealing independent acquisition."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent;C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=60000
    sealed,derived,proposal,raw=map(read,('r659/review/independent_joint.json','r659/review/finite_provenance.json','r659/next_component_proposal.json','r595/refined_source.json'))
    ck(not sealed['owner_r659_outputs_read'],'independent_acquisition_sealed_before_owner_read')
    for k in ('actual_integrand_K_bits','first_j','last_j','step_j','nodes','coordinate_spacing','current_weight'):
        ck(proposal[k]==derived[k],'exact_independent_100_node_definition_agrees')
    ck(proposal['replacement_component']==derived['dominant_component']=='R595_correction','same_literal_component')
    ck(proposal['retained_component_factor']=='1/4' and proposal['interlacing_halving_rounds']==[643,645],'actual_retained_factor')
    ck(proposal['all_twenty_analytic_strings_retained']==sealed['source']['error_components'],'all_twenty_independently_retained_strings')
    ck(len(proposal['all_twenty_analytic_strings_retained'])==20,'all_twenty_present')
    ck(proposal['overall_source_K_bits']==sealed['source']['K_bits']==496 and proposal['overall_source_B_bits']==sealed['source']['B_bits']==512,'independent_infinite_source_cutoffs')
    lo,hi=map(arb,sealed['consumer']['parent_level_bounds'])
    theta=min(-lo,hi)/2;e=arb(derived['dominant_current_radius'])
    ck(arb(proposal['single_radius_separation_threshold']).overlaps(theta),'threshold_from_independent_full_parent')
    ck(arb(proposal['current_component_radius']).overlaps(e),'actual_retained_component_radius')
    ck(arb(proposal['radius_above_threshold']).overlaps(e-theta),'positive_best_case_slack')
    ck(all(arb(v)<theta for v in sealed['source']['error_components'].values()),'all_twenty_individual_analytic_components_below_threshold')
    ck(proposal['precise_R596_retained'] and proposal['reverse_conversion_radius_retained'],'precise_R596_and_reverse_conversion_retained')
    ck(proposal['rebuild_in_retained_expression_required'] and not proposal['aggregate_radius_subtraction_authorized'],'same_source_substitution_required')
    ck(not proposal['parent_separation_predicted'] and not proposal['signed_reacquisition_done'],'no_sign_or_acquisition_inferred_from_radius')
    ck(proposal['both_original_equations_retained'] and not proposal['literal_N_changed'],'original_problem_contract')
    ck(not proposal['physical_realization_verified'] and not proposal['original_pair_excluded'] and not proposal['Lean_acceptance_claimed'],'honest_unverified_physical_boundary')
    # Exact finite controls of the necessary best-case scalar inequality.
    # |delta|+r<=e, d=e-r, d<=(R-|m|)/2 implies |m+delta|<=R-d.
    for R in range(1,10):
        for m in range(-R+1,R):
            thetaq=Q(R-abs(m),2)
            for frac in (Q(0),Q(1,3),Q(1)):
                d=frac*thetaq;r=Q(1,7);scalar_e=d+r
                for delta in (-d,Q(0),d):
                    ck(abs(delta)+r<=scalar_e and abs(m+delta)<=R-scalar_e+r,'exact_nested_scalar_necessary_condition')
    out={'scope':'independent proposal audit after sealed acquisition; no additional nodes acquired','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in ('r659/review/independent_joint.json','r659/review/finite_provenance.json','r659/next_component_proposal.py','r659/next_component_proposal.json','r595/refined_source.json')},'reads_owner_proposal_after_independent_seal':True,'threshold':st(theta),'actual_component_radius':st(e),'necessary_best_case_slack':st(e-theta),'proposal_is_not_separation_certificate':True,'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'audit_component_proposal.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
