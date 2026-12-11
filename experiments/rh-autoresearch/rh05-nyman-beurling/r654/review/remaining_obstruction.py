"""Complete best-case additive-radius criteria for the independently saved bank.

The finite-carrier diagnostic sets analytic errors to zero only as a
counterfactual precision test. It is not a physical source enclosure.
"""
from collections import Counter
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def st(v):return v.str(180,more=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    ctx.prec=60000
    independent=json.loads((HERE/'independent_mixed.json').read_text())
    source,level=independent['source'],independent['consumer']
    lo,hi=map(arb,level['level_bounds'])
    mid,radius=(lo+hi)/2,(hi-lo)/2
    tau=(radius-abs(mid))/2
    source_radius=arb(source['error_components']['source']).upper()
    non_source=sum((arb(v).upper() for k,v in source['error_components'].items() if k!='source'),arb(0))
    all_analytic=source_radius+non_source
    ck(tau>0 and lo<0<hi,'complete_parent_still_crosses_zero')
    ck(abs(tau-arb(level['separation_threshold']))<arb('1e-460'),'literal_complete_radius_threshold')
    ck(source_radius<tau,'global_source_tail_alone_cannot_separate_even_with_bestcase_shift')
    ck(non_source<tau,'all_non_source_analytic_refinements_cannot_separate_even_with_bestcase_shift')
    ck(all_analytic>tau,'joint_all_analytic_refinement_not_excluded_by_bestcase_criterion')
    ck(lo+all_analytic<0,'fixed_center_removal_of_all_analytic_uncertainty_still_crosses_zero')
    spec=spec_from_file_location('r654_precision_diagnostic',ROOT/'r653/review/independent_historical.py')
    consumer=module_from_spec(spec)
    spec.loader.exec_module(consumer)
    consumer.COUNT=Counter()
    diagnostic=dict(source)
    diagnostic['error_components']={k:'0' for k in source['error_components']}
    diagnostic['complete_source']=diagnostic['finite_grid']
    # This preserves the saved finite carrier and the original smooth/Green/transport
    # radii. It is a counterfactual width calculation, not a source-bound replacement.
    finite=consumer.consume(diagnostic)
    fl,fu=map(arb,finite['level_bounds'])
    ck(fl<0<fu,'inherited_finite_carrier_counterfactual_still_crosses_zero')
    ck(lo<fl<0<fu<hi,'finite_counterfactual_is_strictly_narrower_with_serialization_retained')
    effective=(arb(source['finite_grid'])+arb(0,all_analytic.upper())).union(arb(source['complete_source']))
    effective_removed=effective.rad()-arb(source['finite_grid']).rad()
    ck(effective_removed>all_analytic,'saved_complete_source_serialization_surplus_is_measured')
    owner=json.loads((HERE.parent/'refined_source.json').read_text())
    owner_level=json.loads((HERE.parent/'fixed_parent_level.json').read_text())
    owner_lo,owner_hi=map(arb,owner_level['level_bounds'])
    owner_mid,owner_radius=(owner_lo+owner_hi)/2,(owner_hi-owner_lo)/2
    owner_tau=(owner_radius-abs(owner_mid))/2
    owner_diagnostic=dict(owner)
    owner_diagnostic['error_components']={k:'0' for k in owner['error_components']}
    owner_diagnostic['complete_source']=owner['finite_grid']
    owner_finite=consumer.consume(owner_diagnostic)
    ofl,ofu=map(arb,owner_finite['level_bounds'])
    ck(ofl<0<ofu,'literal_owner_finite_carrier_counterfactual_still_crosses_zero')
    r596=json.loads((ROOT/'r596/refined_source.json').read_text())
    r630=json.loads((ROOT/'r630/refined_source.json').read_text())
    r643=json.loads((ROOT/'r643/refined_source.json').read_text())
    r645=json.loads((ROOT/'r645/refined_source.json').read_text())
    ck(r643['old_even_weight']==r645['old_even_weight']=='1/2','two_actual_interlaces_quarter_the_old_component')
    inherited=arb(r630['reconstructed_parts']['R596_correction'])
    ck(inherited.overlaps(arb(r596['correction'])),'actual_same_R596_component_in_reconstructed_carrier')
    bank={(x['stage'],x['j']) for x in r596['selected_nodes']}
    expected={('new_left',j) for j in range(-26800,-26400)}|{('signed_cutoff_difference',j) for j in range(-26400,-26200)}
    ck(len(bank)==len(r596['selected_nodes'])==600 and bank==expected,'same_literal_600_node_R596_functional')
    ck((r596['old_K_bits'],r596['K_bits'],r596['h'])==(424,432,'1/90'),'actual_R596_cutoffs_and_original_weight')
    old_component_radius=inherited.rad()/4
    out={'scope':'conditional additive-radius obstruction; finite-only endpoints are a counterfactual width diagnostic',
       'program_sha256':sha(Path(__file__)),
       'dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
         (HERE/'independent_mixed.json',ROOT/'r653/review/independent_historical.py',
          HERE.parent/'refined_source.json',HERE.parent/'fixed_parent_level.json',
          ROOT/'r596/refined_source.json',ROOT/'r630/refined_source.json',
          ROOT/'r643/refined_source.json',ROOT/'r645/refined_source.json')},
       'complete_level_bounds':level['level_bounds'],
       'bestcase_separation_threshold':st(tau),
       'source_tail_radius':st(source_radius),
       'source_tail_alone_obstruction_margin':st(tau-source_radius),
       'all_non_source_analytic_radius':st(non_source),
       'all_non_source_analytic_obstruction_margin':st(tau-non_source),
       'all_analytic_radius':st(all_analytic),
       'joint_all_analytic_bestcase_excess':st(all_analytic-tau),
       'saved_finite_radius':source['serialized_finite_radius'],
       'finite_carrier_only_counterfactual_level_bounds':finite['level_bounds'],
       'source_serialization_extra_radius':st(effective_removed-all_analytic),
       'literal_owner_bestcase_threshold':st(owner_tau),
       'literal_owner_source_only_obstruction_margin':st(owner_tau-source_radius),
       'literal_owner_non_source_obstruction_margin':st(owner_tau-non_source),
       'literal_owner_finite_carrier_counterfactual_bounds':owner_finite['level_bounds'],
       'R596_literal_component':{
           'original_component_radius':st(inherited.rad()),'current_component_weight':'1/4',
           'current_component_radius':st(old_component_radius),
           'original_coordinates':'j/90','original_weight':'1/90','current_weight':'1/360',
           'literal_nodes':600,'full_K432_nodes':400,'K424_to_K432_difference_nodes':200,
           'new_nodes_acquired':False,'new_center_shift_established':False,
           'actual_new_sign_established':False},
       'finite_only_is_a_physical_enclosure':False,
       'analytic_refinements_at_fixed_center_suffice':False,
       'all_analytic_refinements_with_actual_signed_shift_ruled_out':False,
       'conditional_actual_signed_separation_criterion':'abs(m-s)>R-d+r, with inherited finite radius and serialization overhead retained',
       'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),
       'diagnostic_consumer_checks':dict(consumer.COUNT),'diagnostic_consumer_checks_total':sum(consumer.COUNT.values()),
       'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False}
    (HERE/'remaining_obstruction.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('bestcase_separation_threshold','source_tail_alone_obstruction_margin',
        'all_non_source_analytic_obstruction_margin','joint_all_analytic_bestcase_excess',
        'finite_carrier_only_counterfactual_level_bounds','R596_literal_component',
        'total_assertions','diagnostic_consumer_checks_total')},indent=2))

if __name__=='__main__':main()
