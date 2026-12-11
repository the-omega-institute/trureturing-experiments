"""Independent complete even-bank and physical-consumer audit.

The independent first computation is required before owner artifacts are read.
All infinite realization and original-pair statements remain conditional;
finite directed checks do not establish Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
C=Counter()
ctx.prec=60000

def ck(v,tag):
    assert v,tag
    C[tag]+=1

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def st(x,n=180):return x.str(n,more=True)
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator

def main():
    ind=read('r648/review/independent_extension.json')
    src,phy=read('r648/refined_source.json'),read('r648/fixed_parent_level.json')
    old=read('r647/refined_source.json')
    previous=read('r646/eighteen_integral_return.json')
    ck(ind['program_sha256']==sha(HERE/'independent_extension.py'), 'completed_independent_first_program_bound')
    ck(ind['owner_r648_artifacts_read'] is False,'independent_first_computation_precedes_owner_access')
    ck(src['program_sha256']==sha(ROOT/'r648/even_left_extension.py'),'owner_acquisition_actual_program_bound')
    ck(phy['program_sha256']==sha(ROOT/'r647/odd_left_extension.py'),
       'consumer_provenance_is_actual_unchanged_reused_r647_program')
    ck(src['previous_source_sha256']==ind['old_source_sha256']==sha(ROOT/'r647/refined_source.json'),
       'same_exact_inherited_source')
    ck(phy['source_sha256']==sha(ROOT/'r648/refined_source.json'),'actual_owner_source_consumer_bound')
    ck(src['input_sha256']==ind['input_sha256']==sha(ROOT/'r519/input.json'),'original_input_bound')
    for p,h in src['dependency_sha256'].items():ck(sha(ROOT/p)==h,'every_actual_numeric_dependency_bound')
    for p,h in phy['supplier_sha256'].items():ck(sha(ROOT/p)==h,'every_actual_physical_supplier_bound')
    for p,h in previous['supplier_sha256'].items():ck(sha(ROOT/p)==h,'complete_ninth_return_suppliers_unchanged')
    for k in ('K_bits','B_bits','h','new_signed_nodes'):
        ck(src[k]==ind[k], 'same_literal_cutoffs_spacing_count')
    ck((src['first_added_even_j'],src['last_added_even_j'])==(ind['first_j'],ind['last_j'])==(-121344,-120626),
       'exact_360_even_node_bank')
    ck(src['coset_nodes']=={'base':180,'first_odd':180},'actual_180_plus_180_coset_counts')
    ck(src['first_retained_by_coset_mod4']=={'0':-121344,'2':-121342,'1':-121343,'3':-121341},
       'all_four_actual_retained_left_endpoints')
    ck(len(src['added_nodes'])==len(ind['node_values'])==360,'all360_nodes_audited')
    ownsum,indsum=arb(0),arb(0)
    subtotal={0:arb(0),2:arb(0)}
    for n,(a,b) in enumerate(zip(src['added_nodes'],ind['node_values'])):
        j=-121344+2*n
        ck(a['j']==b['j']==j,'every_node_exact_index_once')
        ck(a['coset_mod4']==j%4 and j%2==0,'every_node_actual_even_coset')
        x,y=arb(a['full_K_weighted_value']),arb(b['independent_full_K_weighted_value'])
        ck(x.overlaps(y),'every_paired_node_agrees_with_independent_seven_jet')
        ck(y.contains(x),'every_paired_node_enclosed_by_independent_jet')
        ck(arb(a['finite_n_tail_radius'])==0,'every_node_literal_full_K_without_finite_n_omission')
        ck(y.rad()<arb('1e-600'),'every_independent_node_radius_far_below_physical_scale')
        ownsum+=x;indsum+=y;subtotal[j%4]+=y
    ck(ownsum.overlaps(arb(src['signed_added_block'])),'owner_all_node_sum')
    ck(indsum.overlaps(arb(ind['signed_extension'])),'independent_all_node_sum')
    ck(arb(src['signed_added_block']).overlaps(arb(ind['signed_extension'])),'actual_signed_blocks_agree')
    for c in (0,2):
        ck(subtotal[c].overlaps(arb(src['signed_coset_subtotals'][str(c)])) and
           subtotal[c].overlaps(arb(ind['signed_coset_extensions'][str(c)])), 'actual_each_coset_sum_agrees')
    ck(not {v['j'] for v in src['added_nodes']}.intersection(v['j'] for v in old['added_nodes']),
       'even_extension_disjoint_from_acquired_odd_extension')
    ck(arb(src['finite_grid']).overlaps(arb(ind['finite_grid'])),'complete_finite_carriers_agree')
    ck(arb(src['finite_grid']).rad()>=arb(old['finite_grid']).rad(),
       'actual_inherited_serialized_finite_radius_retained')
    ck(arb(src['raw_finite_radius']).overlaps(arb(ind['raw_finite_radius'])),
       'independent_pre_serialization_finite_radius_agrees')
    ck(src['reverse_conversion_explicit_radius']==ind['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius'],
       'reverse_conversion_uncertainty_byte_exact')
    ck(set(src['error_components'])==set(ind['error_components'])==set(old['error_components']) and len(src['error_components'])==20,
       'all_twenty_complete_analytic_obligations')
    for k,v in src['error_components'].items():
        ck(arb(v)>0 and arb(v).overlaps(arb(ind['error_components'][k])), 'every_complete_analytic_debit_independently_agrees')
        if k not in ('left','odd_left'):
            ck(v==old['error_components'][k], 'other_eighteen_analytic_strings_byte_exact')
    ck(src['error_components']['source']==old['error_components']['source'], 'full_infinite_source_tail_byte_exact')
    ck(src['full_infinite_source_tail_retained'] is True and src['old_coarse_complete_source_unioned_into_fine'] is False,
       'entire_source_tail_and_new_complete_hull_only')
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    rebuilt=arb(src['finite_grid'])+arb(0,analytic.upper())
    source=rebuilt.union(arb(src['complete_source']))
    ianalytic=sum((arb(v).upper() for v in ind['error_components'].values()),arb(0))
    irebuilt=arb(ind['finite_grid'])+arb(0,ianalytic.upper())
    isource=irebuilt.union(arb(ind['complete_source']))
    ck(arb(src['analytic_radius']).contains(analytic),'owner_serialized_analytic_radius_complete')
    ck(arb(old['complete_source']).contains(source), 'complete_owner_carrier_nested_in_inherited_source')
    ck(isource.contains(source),'independent_more_conservative_serialized_source_encloses_owner')
    ck(arb(ind['complete_source']).rad()>arb(src['complete_source']).rad(),
       'independent_extra_finite_serialization_before_complete_serialization_enlarges_radius')
    ck(rebuilt.rad()>arb(src['complete_source']).rad(), 'owner_union_uses_recomputed_complete_carrier_radius')
    ck(arb(ind['complete_source']).rad()>irebuilt.rad(), 'independent_union_uses_reserialized_complete_carrier_radius')
    # Recompute physics FROM the owner source using the independent physical
    # implementation, without calling or importing the owner physical code.
    spec=spec_from_file_location('ind648_physical_audit',HERE/'independent_extension.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    physical=mod.physical(src)
    for tag,n in mod.COUNT.items():C['independent_owner_source_physics:'+tag]+=n
    for k in ('same_T0_parent_level_bounds','actual_J_band'):
        for a,b in zip(physical[k],phy[k]):ck(arb(a).overlaps(arb(b)), 'same_actual_owner_source_independent_physical_consumer_agrees')
    olo,ohi=map(arb,phy['same_T0_parent_level_bounds'])
    ilo,ihi=map(arb,ind['same_T0_parent_level_bounds'])
    ck(0<ilo<olo<ohi<ihi, 'both_complete_enclosures_positive_independent_one_wider')
    slack=isource.rad()-source.rad()
    ck((olo-ilo).overlaps(slack) and (ihi-ohi).overlaps(slack),
       'entire_physical_endpoint_difference_explained_by_complete_serialization_union_slack')
    ck(arb(physical['parent_straddle_log_window_lower']).overlaps(arb(phy['parent_straddle_log_window_lower'])),
       'complete_original_parent_straddle_log_window_agrees')
    ck(phy['parent_level_separated'] is True and phy['parent_straddle_excluded'] is True and
       phy['parent_endpoint_root_excluded'] is True and ind['parent_sign']==1,
       'strict_positive_parent_endpoint_and_straddle_exclusion')
    ck(phy['complete_integral_terms']==18 and phy['raw_offsets']==8,'all_eighteen_Volterra_terms_and_eight_offsets_retained')
    ck(phy['inherited_gap_log_lower']==ind['inherited_gap_log_lower']==previous['necessary_gap_log_lower'],
       'original_gap_log_barrier_unchanged')
    for k in ('original_pair_excluded','physical_realization_verified','Lean_acceptance_claimed','fixed_T0_changed','literal_N_changed'):
        ck(phy[k] is False, 'physical_and_formal_boundaries_not_overclaimed')
    jl,ju=map(arb,phy['actual_J_band'])
    ijl,iju=map(arb,ind['actual_J_band'])
    ck(ab(Q(21,10))<ijl<jl<ju<iju<ab(Q(19,9)), 'both_same_two_root_bands_strictly_inside_rational_next_J_cell')
    zlo,zhi=1/(ju-2),1/(jl-2)
    ck(arb(9)<zlo<zhi<arb(10), 'same_original_roots_have_reciprocal_Z_in_9_10')
    ck(1/(Q(21,10)-2)==10 and 1/(Q(19,9)-2)==9,'exact_reciprocal_Z_cell_endpoints_reversed')
    for k in range(1,100):
        j=Q(21,10)+Q(k,100000)
        z=1/(j-2)
        ck(Q(9)<z<Q(10) and 2+1/z==j,'literal_reciprocal_Z_chart_no_reselected_roots')
    out={'scope':'independent finite supporting audit; original physical realization remains conditional',
      'program_sha256':sha(Path(__file__)),
      'independent_program_sha256':sha(HERE/'independent_extension.py'),
      'independent_first_result_sha256':sha(HERE/'independent_extension.json'),
      'owner_program_sha256':sha(ROOT/'r648/even_left_extension.py'),
      'owner_reused_consumer_program_sha256':sha(ROOT/'r647/odd_left_extension.py'),
      'owner_source_sha256':sha(ROOT/'r648/refined_source.json'),
      'owner_consumer_sha256':sha(ROOT/'r648/fixed_parent_level.json'),
      'all360_full_K_even_nodes_checked':True,'all18_unchanged_debits_byte_exact':True,
      'independent_first_enclosure_more_conservative':True,
      'complete_source_serialization_union_radius_difference':st(slack),
      'owner_effective_complete_source_radius':st(source.rad()),
      'independent_effective_complete_source_radius':st(isource.rad()),
      'owner_source_independently_recomputed_physical_bounds':physical['same_T0_parent_level_bounds'],
      'both_original_roots_next_J_cell':['21/10','19/9'],
      'same_original_roots_Z_band':[st(zlo.lower()),st(zhi.upper())],
      'Z_definition':'1/(J-2)','Z_physical_orientation':'positive',
      'next_return_derived':False,'original_pair_excluded':False,'physical_realization_verified':False,
      'Lean_acceptance_claimed':False,'verified_metric_delta':0,
      'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'compare_extension.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('all360_full_K_even_nodes_checked',
       'complete_source_serialization_union_radius_difference','same_original_roots_Z_band','total_assertions')},indent=2))

if __name__=='__main__':main()
