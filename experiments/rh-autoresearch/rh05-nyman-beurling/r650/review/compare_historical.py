"""Compare independent acquired source with the owner on its exact consumer.

This is a comparison of finite directed evidence, not Lean acceptance.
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
COUNT = Counter()


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(ok, label):
    assert ok, label
    COUNT[label] += 1
def st(x): return x.str(180, more=True)
def effective(src):
    analytic = sum((arb(v).upper() for v in src['error_components'].values()), arb(0))
    return (arb(src['finite_grid'])+arb(0, analytic.upper())).union(arb(src['complete_source']))


def main():
    ctx.prec = 60000
    own = json.loads((ROUND/'refined_source.json').read_text())
    level = json.loads((ROUND/'fixed_parent_level.json').read_text())
    ind = json.loads((HERE/'independent_historical.json').read_text())
    ck(own['program_sha256'] == sha(ROUND/'historical_bank.py'), 'owner_source_producer_bound')
    ck(level['source_sha256'] == sha(ROUND/'refined_source.json'), 'owner_physical_consumer_source_bound')
    ck(ind['program_sha256'] == sha(HERE/'independent_historical.py'), 'independent_program_bound')
    ck(ind['derived_and_written_before_reading_owner'] is True, 'independent_initial_derivation_precedes_comparison')
    s = ind['source']
    nown = {(n['stage'], n['j']): n for n in own['added_nodes']}
    nind = {(n['stage'], n['j']): n for n in s['selected_nodes']}
    ck(nown.keys() == nind.keys() and len(nown) == 26, 'same_complete_26_node_bank')
    for key in nown:
        a, b = nown[key], nind[key]
        ck((a['old_bits'], a['new_bits']) == (b['old_bits'], b['new_bits']), 'same_literal_cutoff_difference')
        ck(arb(a['weighted_value']).overlaps(arb(b['weighted_value'])), 'independent_nested_jet_and_paired_native_node_agree')
    for key in own['parts']:
        ck(arb(own['parts'][key]).overlaps(arb(s['parts'][key])), 'all_four_signed_stage_blocks_agree')
    ck(arb(own['signed_added_block']).overlaps(arb(s['correction'])), 'complete_signed_bank_agrees')
    for key, val in own['error_components'].items():
        ck(arb(val).overlaps(arb(s['error_components'][key])), 'all_twenty_complete_debits_agree')
    ck(own['finite_grid'] == s['finite_grid'], 'same_saved_finite_carrier_including_radius')
    eown, eind = effective(own), effective(s)
    ck(eind.contains(eown), 'independent_conservative_effective_source_contains_owner')
    ck(abs(eind.mid()-eown.mid()) < arb('1e-650'), 'effective_source_centers_agree_to_saved_precision')
    radial_gap = eind.rad()-eown.rad()
    ck(radial_gap > 0, 'complete_source_serialization_order_adds_independent_radius')
    own_l, own_u = map(arb, level['level_bounds'])
    ind_l, ind_u = map(arb, ind['consumer']['level_bounds'])
    lower_gap, upper_gap = own_l-ind_l, ind_u-own_u
    ck(lower_gap.overlaps(upper_gap) and lower_gap.overlaps(radial_gap), 'both_endpoint_deltas_equal_extra_effective_source_radius')
    spec = spec_from_file_location('ind650_comparison_consumer', HERE/'independent_historical.py')
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    recomputed = mod.consume(own)
    for new, saved in zip(recomputed['level_bounds'], level['level_bounds']):
        ck(arb(new).overlaps(arb(saved)) and abs(arb(new)-arb(saved)) < arb('1e-460'), 'independent_physical_consumer_matches_owner_exact_source_endpoints')
    for new, saved in zip(recomputed['actual_Z_band'], level['actual_Z_band']):
        ck(arb(new).overlaps(arb(saved)), 'independent_same_two_root_band_matches_owner_source')
    ck(recomputed['sign'] == level['sign'] == 'unresolved', 'both_consumers_preserve_unresolved_parent')
    ck(recomputed['parent_endpoint_and_straddle_conditionally_excluded'] is False, 'no_parent_exclusion_claimed')
    ck(recomputed['two_component_uniform_obstruction_proved'] is True, 'owner_source_two_component_obstruction_independently_recomputed')
    # Independently rebuild the next proposed complete tails, without acquiring nodes.
    proposed = json.loads((ROUND/'refinement_obstruction.json').read_text())
    specp = spec_from_file_location('ind650_next_prefix', ROUND.parent/'r632/review/independent_source.py')
    prefix = module_from_spec(specp)
    specp.loader.exec_module(prefix)
    inp = json.loads((ROUND.parent/'r519/input.json').read_text())
    phase = Q(int(inp['A']), int(inp['S']))
    aa = mod.ab(Q(int(inp['a_num']), int(inp['a_den'])))
    new_residual, old_sum, next_nodes = arb(0), arb(0), 0
    for row in proposed['next_five_historical_banks']:
        key, ob, nb = row['debit'], row['old_bits'], row['new_bits']
        c2, c3 = map(mod.ab, prefix.budget(phase, 2**nb))
        n0 = arb(2**ob+1)
        mean = arb(2**nb-2**ob)/(12*arb(phase.denominator)**2)
        coeff = c2+mean+abs(aa)*c3/(3*n0)
        def tail(j):
            t = (arb(j)/90).exp()
            ck(n0*t > 3, 'next_proposed_tail_monotonicity_domain')
            return coeff*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)/4
        ck(tail(row['old_last_j']).overlaps(arb(own['error_components'][key])), 'next_tail_matches_actual_current_omission')
        endpoint = row['last_j']
        ck(row['first_j'] == row['old_last_j']+1 and row['nodes'] == endpoint-row['old_last_j'], 'next_bank_exact_adjacent_indices')
        ck(row['coordinate_spacing'] == '1/90' and row['actual_weight'] == '1/360', 'next_bank_retains_historical_coordinate_and_weight')
        ck(tail(endpoint) < arb('1e-294') < tail(endpoint-1), 'next_complete_tail_minimal_threshold_endpoint')
        ck(tail(endpoint).overlaps(arb(row['complete_residual_upper'])), 'independent_next_residual_matches_saved_proposal')
        new_residual += tail(endpoint).upper()
        old_sum += arb(own['error_components'][key]).upper()
        next_nodes += row['nodes']
    ck(next_nodes == 51 == proposed['proposed_nodes'], 'complete_next_proposal_51_unacquired_nodes')
    ck(new_residual.overlaps(arb(proposed['five_complete_residuals_sum'])), 'independent_next_five_residual_sum')
    prospective = arb(recomputed['level_bounds'][1])-old_sum+new_residual
    ck(prospective < 0 and prospective.overlaps(arb(proposed['zero_shift_prospective_upper'])), 'conditional_zero_shift_budget_matches_without_asserting_actual_sign')
    out = {'program_sha256': sha(Path(__file__)),
           'source_sha256': {str(p.relative_to(ROUND)): sha(p) for p in (ROUND/'historical_bank.py',
               ROUND/'refined_source.json', ROUND/'fixed_parent_level.json', HERE/'independent_historical.py',
               HERE/'independent_historical.json')},
           'extra_independent_effective_source_radius': st(radial_gap),
           'lower_endpoint_delta': st(lower_gap), 'upper_endpoint_delta': st(upper_gap),
           'owner_source_recomputed_consumer': recomputed,
           'next_proposal_nodes_independently_checked': next_nodes,
           'next_proposal_five_residual_sum': st(new_residual),
           'next_proposal_zero_shift_upper': st(prospective),
           'next_signed_values_acquired': False,
           'comparison_assertions': dict(COUNT), 'comparison_assertion_total': sum(COUNT.values()),
           'independent_consumer_assertions': dict(mod.COUNT),
           'independent_consumer_assertion_total': sum(mod.COUNT.values()),
           'total_assertions': sum(COUNT.values())+sum(mod.COUNT.values()),
           'scope': 'finite directed comparison; infinite physical reconstruction and Lean acceptance unproved'}
    (HERE/'compare_historical.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'extra_independent_effective_source_radius': st(radial_gap),
        'owner_source_two_component_margin': recomputed['two_component_obstruction_margin'],
        'owner_source_including_finite_margin': recomputed['two_component_including_finite_obstruction_margin'],
        'comparison_assertions': sum(COUNT.values()), 'independent_consumer_assertions': sum(mod.COUNT.values()),
        'total_assertions': out['total_assertions']}, indent=2), flush=True)


if __name__ == '__main__':
    main()
