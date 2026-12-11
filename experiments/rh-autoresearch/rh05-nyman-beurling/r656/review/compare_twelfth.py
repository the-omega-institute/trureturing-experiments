"""Compare sealed independent twelfth-return output with the owner's output."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ctx.prec=4096
    independent=json.loads((HERE/'independent_twelfth.json').read_text())
    owner=json.loads((HERE.parent/'twenty_four_integral_return.json').read_text())
    ck(independent['owner_r656_artifacts_read'] is False,'independent_derivation_preceded_owner_comparison')
    ck(sha(HERE/'independent_twelfth.py')==independent['program_sha256'],'independent_program_binding')
    ck(sha(HERE.parent/'twenty_four_integral_return.py')==owner['program_sha256'],'owner_program_binding')
    for p,h in independent['dependency_sha256'].items():
        ck(sha(ROOT/p)==h,'independent_input_identity')
        ck(owner['dependency_sha256'][p]==h,'same_owner_input_identity')
    mapping={'actual_s_band':'actual_V12_band','safe_s_band':'safe_V12_band',
             'parent_s':'next_parent_V12','parent_native_w':'next_parent_native_w',
             'complete_derivative_error_debit':'complete_K11_derivative_debit'}
    shared=['sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower',
            'literal_N_tail_upper','K11_derivative_error_bound','parent_modular_inverse',
            'parent_physical_denominator_digits','parent_original_H_denominator_digits',
            'parent_level_bounds','parent_level_contains_zero','parent_straddle_log_window_lower',
            'single_radius_separation_threshold','largest_analytic_components','error_components_sha256',
            'all_twenty_allowances_retained','actual_finite_radius','complete_analytic_radius',
            'integral_terms','raw_offsets','physical_orientation','original_pair_excluded',
            'physical_realization_verified','Lean_acceptance_claimed']
    for key in shared:ck(independent[key]==owner[key],'byte_exact_shared_result')
    for ik,ok in mapping.items():ck(independent[ik]==owner[ok],'byte_exact_differently_named_result')
    # Directed numerical inclusion and exact outward rectangle comparisons.
    L,U=map(Q,independent['safe_s_band'])
    for lo,hi in zip(independent['actual_s_band'],owner['actual_V12_band']):
        ck(arb(lo).overlaps(arb(hi)),'directed_same_root_band_agreement')
    ck(arb(L.numerator)/L.denominator<arb(independent['actual_s_band'][0]),'outward_lower_end')
    ck(arb(U.numerator)/U.denominator>arb(independent['actual_s_band'][1]),'outward_upper_end')
    ck(owner['fixed_T0_changed'] is False and owner['literal_N_changed'] is False,'literal_original_physical_problem')
    ck(owner['verified_metric_delta']==0 and owner['original_pair_excluded'] is False,'no_unearned_milestone')
    source=json.loads((ROOT/'r655/refined_source.json').read_text())
    proposed=json.loads((HERE/'source_increment_proposal.json').read_text())
    for k,v in source['error_components'].items():
        if k!='source':ck(proposed['unchanged_other_nineteen_error_strings'][k]==v,'all_other_nineteen_analytic_strings_unchanged')
    ck(proposed['acquisition_done'] is False and proposed['parent_separation_proved'] is False,'proposal_not_acquisition')
    paths=['r656/twenty_four_integral_return.json','r656/review/independent_twelfth.json',
           'r656/review/source_increment_proposal.json']
    out={'scope':'comparison after independent derivation and precise next-bank proposal',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},
         'all_compared_fields_byte_equal':True,'owner_complete_return_matches_independent':True,
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
