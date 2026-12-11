"""Post-result agreement checks for two independently derived seventh returns."""
from collections import Counter
from pathlib import Path
from fractions import Fraction
import hashlib
import json
from flint import arb,ctx

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNTS=Counter()
def ck(x,k):
    assert x,k
    COUNTS[k]+=1

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())

def main():
    ctx.prec=2048
    owner=load(HERE.parent/'fourteen_integral_return.json')
    independent=load(HERE/'independent_seventh.json')
    ck(owner['program_sha256']==sha(HERE.parent/'fourteen_integral_return.py'),'owner_executed_source_hash')
    ck(independent['program_sha256']==sha(HERE/'independent_seventh.py'),'independent_executed_source_hash')
    ck(owner['supplier_sha256']==independent['supplier_sha256'],'six_original_suppliers_identical')
    for p,h in owner['supplier_sha256'].items():ck(sha(ROOT/p)==h,'each_current_supplier_hash')
    ck(owner['safe_U_band']==independent['safe_U_band'],'exact_safe_U_endpoints')
    numbers=('sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower',
             'new_literal_N_tail_upper','parent_straddle_log_window_lower')
    for k in numbers:ck(arb(owner[k]).overlaps(arb(independent[k])),'directed_'+k)
    ck(arb(owner['gain_over_r641_inherited']).overlaps(arb(independent['gain_over_inherited'])),'directed_gain_agreement')
    for k in ('actual_U_band','same_T0_parent_level_bounds'):
        for a,b in zip(owner[k],independent[k]):ck(arb(a).overlaps(arb(b)),'directed_'+k)
    mappings={'K6_derivative_error_bound':'derivative_error_bound',
              'complete_K6_derivative_debit':'derivative_error_budget',
              'next_actual_parent_U':'next_parent_U',
              'next_actual_parent_native_w':'next_parent_native_w',
              'parent_physical_denominator_digits':'next_parent_physical_denominator_digits',
              'parent_original_H_denominator_digits':'next_parent_original_H_denominator_digits',
              'parent_level_contains_zero':'same_T0_parent_level_contains_zero'}
    for a,b in mappings.items():ck(owner[a]==independent[b],'exact_'+a)
    for k in ('all_sixteen_allowances_retained','literal_N_changed','original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed'):
        ck(owner[k]==independent[k],'evidence_boundary_'+k)
    ck(owner['all_sixteen_allowances_retained'] and not owner['fixed_T0_changed'] and owner['integral_terms']==14,'literal_full_source_scope')
    ck(independent['intermediate_signed_errors_cancelled']==5,'five_intermediate_signed_errors_cancelled')
    ck(owner['assertions']['complete_fourteen_integral_coefficient']==23 and independent['assertions']['full_raw_identity_coefficient']==23,'all_symbolic_identity_atoms_checked')
    ck(owner['assertions']['all_fourteen_integrals_nonzero']==14 and independent['assertions']['fourteen_nonzero_integral_coefficients']==14,'fourteen_integral_coefficients_retained')
    ck(independent['assertions']['six_raw_offsets']==6 and owner['assertions']['all_six_raw_offsets_retained']==1,'all_six_raw_offsets_retained')
    ck(independent['assertions']['universal_complete_joint_factorization']==1 and owner['assertions']['complete_original_joint_coefficient_factorization']==1,'both_universal_factorizations_checked')
    ck(independent['assertions']['both_original_root_equations_same_M']==1 and owner['assertions']['both_original_root_equations_same_fixed_M']==1,'actual_coupled_root_equations_sign_checked')
    ck(independent['assertions']['actual_derivative_no_Phi_derivative']==1 and owner['assertions']['raw_supplier_derivative_without_Phi_derivative']==1,'both_actual_raw_supplier_derivatives_checked')
    src=load(ROOT/'r641/refined_source.json')
    ck(len(src['error_components'])==16,'sixteen_source_obligations')
    for v in src['error_components'].values():ck(arb(v)>0,'each_source_obligation_positive')
    ck(owner['error_components_sha256']==hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),'all_sixteen_exact_error_strings_preserved')
    ck(arb(owner['same_T0_parent_level_bounds'][0])<0<arb(owner['same_T0_parent_level_bounds'][1]),'next_parent_remains_unresolved')
    ck(arb(owner['necessary_gap_log_lower'])>arb('2.80732954850886e4090'),'reported_lower_bound_outward')
    ck(arb(owner['new_literal_N_tail_upper'])<arb('1.331e-2918'),'reported_tail_upper_outward')
    low,high=map(arb,independent['same_T0_parent_level_bounds'])
    midpoint,radius=(low+high)/2,(high-low)/2
    disc=arb(src['error_components']['discretization']).lower()
    remainder=(radius-disc).upper()
    floor=disc-abs(midpoint)-remainder
    ck(remainder>0,'non_discretization_enclosure_radius_positive')
    ck(floor>arb('5.60962373778585e-289'),'independent_discretization_scalar_floor_positive')
    ck(floor.overlaps(arb(owner['coarse_discretization_scalar_floor_margin'])),'coarse_discretization_scalar_floor_agreement')
    out={'scope':'post-result comparison; conditional finite evidence only',
         'program_sha256':sha(Path(__file__)),
         'owner_result_sha256':sha(HERE.parent/'fourteen_integral_return.json'),
         'independent_result_sha256':sha(HERE/'independent_seventh.json'),
         'owner_program_sha256':owner['program_sha256'],'independent_program_sha256':independent['program_sha256'],
         'independent_coarse_discretization_scalar_floor_margin':floor.str(120,more=True),
         'all_sources_hash_bound':True,'all_fourteen_integrals_and_six_offsets_checked':True,
         'root_equations_sign_checked':True,'infinite_realization_verified':False,
         'Lean_acceptance_claimed':False,'original_pair_excluded':False,
         'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'compare_seventh.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
