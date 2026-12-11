"""Compare two independent complete signed banks and physical consumers.

Directed finite evidence remains conditional on infinite physical realization.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROUND = HERE.parent
ROOT = ROUND.parent
COUNT = Counter()

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text())
def ck(ok,label):
    assert ok,label
    COUNT[label]+=1
def st(x): return x.str(180,more=True)
def effective(src):
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    return (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))

def main():
    ctx.prec=60000
    own=read(ROUND/'refined_source.json')
    level=read(ROUND/'fixed_parent_level.json')
    ind=read(HERE/'independent_historical.json')
    old=read(ROOT/'r651/refined_source.json')
    ck(own['program_sha256']==sha(ROUND/'historical_bank.py'),'owner_producer_binding')
    ck(level['source_sha256']==sha(ROUND/'refined_source.json'),'owner_consumer_source_binding')
    ck(ind['program_sha256']==sha(HERE/'independent_historical.py'),'independent_program_binding')
    ck(ind['derived_and_written_before_reading_owner'] is True,'independent_derivation_precedes_comparison')
    for path,digest in own['dependency_sha256'].items():
        ck(sha(ROOT/path)==digest,'all_owner_dependency_bindings')
    for path,digest in level['supplier_sha256'].items():
        ck(sha(ROOT/path)==digest,'all_owner_physical_supplier_bindings')
    s=ind['source']
    ck(s['previous_source_sha256']==own['previous_source_sha256']==sha(ROOT/'r651/refined_source.json'),'same_literal_inherited_source')
    nown={(n['stage'],n['j']):n for n in own['added_nodes']}
    nind={(n['stage'],n['j']):n for n in s['selected_nodes']}
    ck(nown.keys()==nind.keys() and len(nown)==39,'same_complete_39_signed_nodes')
    for key,a in nown.items():
        b=nind[key]
        ck((a['old_bits'],a['new_bits'])==(b['old_bits'],b['new_bits']),'same_literal_finite_cutoff_difference')
        ck(a['coordinate']==str(Q(a['j'],90)) and a['weight']=='1/360','historical_coordinates_actual_quarter_weight')
        ck(arb(a['weighted_value']).overlaps(arb(b['weighted_value'])),'independent_nested_jet_and_paired_node_agree')
    for key in own['parts']:
        ck(arb(own['parts'][key]).overlaps(arb(s['parts'][key])),'all_two_signed_blocks_agree')
    ck(arb(own['signed_added_block']).overlaps(arb(s['correction'])),'complete_signed_correction_agrees')
    ck(own['error_components'].keys()==s['error_components'].keys()==old['error_components'].keys() and len(own['error_components'])==20,'same_twenty_analytic_obligations')
    for key,val in own['error_components'].items():
        ck(arb(val).overlaps(arb(s['error_components'][key])) and arb(val)>0,'all_twenty_positive_debits_independently_agree')
        if key not in own['parts']:
            ck(val==s['error_components'][key]==old['error_components'][key],'other_eighteen_debit_strings_byte_exact')
    ck(own['error_components']['source']==old['error_components']['source'],'complete_infinite_source_tail_unchanged')
    ck(own['finite_grid']==s['finite_grid'],'same_saved_finite_carrier_including_actual_radius')
    ck(arb(own['finite_grid']).rad()>=arb(old['finite_grid']).rad(),'inherited_serialized_finite_uncertainty_preserved')
    ck(own['reverse_conversion_explicit_radius']==s['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius'],'inherited_reverse_conversion_metadata_kept')
    eown,eind=effective(own),effective(s)
    ck(eind.contains(eown),'independent_conservative_effective_source_contains_owner')
    ck(abs(eind.mid()-eown.mid())<arb('1e-650'),'effective_source_centers_agree_to_saved_precision')
    radial_gap=eind.rad()-eown.rad()
    ck(radial_gap>0,'independent_complete_source_serialization_adds_radius')
    own_l,own_u=map(arb,level['level_bounds'])
    ind_l,ind_u=map(arb,ind['consumer']['level_bounds'])
    lower_gap,upper_gap=own_l-ind_l,ind_u-own_u
    ck(lower_gap.overlaps(upper_gap) and lower_gap.overlaps(radial_gap),'both_parent_endpoint_deltas_equal_extra_source_radius')
    spec=spec_from_file_location('ind653_exact_source_consumer',HERE/'independent_historical.py')
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    recomputed=mod.consume(own)
    for new,saved in zip(recomputed['level_bounds'],level['level_bounds']):
        ck(arb(new).overlaps(arb(saved)) and abs(arb(new)-arb(saved))<arb('1e-460'),'independent_physical_consumer_matches_owner_exact_source')
    for new,saved in zip(recomputed['actual_V11_band'],level['actual_V11_band']):
        ck(arb(new).overlaps(arb(saved)),'independent_same_two_root_band_matches_owner_source')
    ck(recomputed['sign']==level['sign']==ind['consumer']['sign']=='unresolved','both_complete_consumers_unresolved')
    ck(not recomputed['parent_endpoint_and_straddle_conditionally_excluded'] and not level['parent_endpoint_roots_conditionally_excluded'] and not level['parent_strict_straddles_conditionally_excluded'],'no_parent_endpoint_or_straddle_exclusion')
    ck(arb(recomputed['actual_V11_band'][0])<arb(5)/3<arb(recomputed['actual_V11_band'][1]),'same_two_root_band_still_spans_parent')
    threshold=arb(recomputed['separation_threshold'])
    es=own['error_components']
    ranked=sorted(((arb(v).upper(),k) for k,v in es.items()),reverse=True)
    top3=sum((v for v,k in ranked[:3]),arb(0))
    top4=sum((v for v,k in ranked[:4]),arb(0))
    historical=sum((arb(v).upper() for k,v in es.items() if k.startswith('omitted')),arb(0))
    ck(top3<threshold<top4 and level['minimum_analytic_components_to_cross_best_case_threshold']==4,'three_components_cannot_reach_best_case_four_can')
    ck(historical<threshold,'all_historical_refinements_insufficient_with_fixed_other_radii')
    ck(recomputed['inherited_gap_log_lower']==level['inherited_gap_log_lower'],'original_pair_gap_barrier_unchanged')
    ck(recomputed['original_pair_excluded'] is False and level['original_pair_excluded'] is False and recomputed['physical_realization_verified'] is False and recomputed['Lean_acceptance_claimed'] is False,'no_original_pair_or_infinite_realization_or_Lean_claim')
    out={'program_sha256':sha(Path(__file__)),
         'source_sha256':{str(p.relative_to(ROUND)):sha(p) for p in (ROUND/'historical_bank.py',ROUND/'refined_source.json',ROUND/'fixed_parent_level.json',HERE/'independent_historical.py',HERE/'independent_historical.json')},
         'extra_independent_effective_source_radius':st(radial_gap),'lower_endpoint_delta':st(lower_gap),'upper_endpoint_delta':st(upper_gap),
         'owner_source_recomputed_consumer':recomputed,
         'all_historical_radius_sum':st(historical),'all_historical_obstruction_margin':st(threshold-historical),
         'top_three_analytic_obstruction_margin':st(threshold-top3),'top_four_analytic_threshold_excess':st(top4-threshold),
         'comparison_assertions':dict(COUNT),'comparison_assertion_total':sum(COUNT.values()),
         'independent_consumer_assertions':dict(mod.COUNT),'independent_consumer_assertion_total':sum(mod.COUNT.values()),
         'total_assertions':sum(COUNT.values())+sum(mod.COUNT.values()),
         'scope':'finite directed comparison; infinite physical realization and Lean acceptance unproved'}
    (HERE/'compare_historical.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('extra_independent_effective_source_radius','comparison_assertion_total','independent_consumer_assertion_total','total_assertions')},indent=2),flush=True)

if __name__=='__main__':main()
