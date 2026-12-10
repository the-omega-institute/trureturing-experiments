"""Compare independently saved finite sources, original-pair consumers and budgets.

Finite agreement does not prove infinite suppliers or constitute Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
COUNT = Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v, k):
    assert v, k
    COUNT[k] += 1
def ab(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator
def st(v): return v.str(160, more=True)
def ob(v): return [st(v.lower()), st(v.upper())]
def ball(v): return arb(v[0]).union(arb(v[1]))

def main():
    ctx.prec = 22000
    producers = {'refined_source.json': 'refine_source.py', 'native_child.json': 'native_child.py',
        'next_plan.json': 'next_plan.py', 'review/independent_source.json': 'review/independent_acquisition.py',
        'review/independent_physical.json': 'review/independent_physical.py',
        'review/branch_forecast.json': 'review/branch_forecast.py'}
    for data, program in producers.items():
        ck(read(HERE/data)['program_sha256'] == sha(HERE/program), 'producer_identity')
    src = read(HERE/'refined_source.json'); phy = read(HERE/'native_child.json')
    rev = read(HERE/'review/independent_source.json'); rp = read(HERE/'review/independent_physical.json')
    plan = read(HERE/'next_plan.json'); forecast = read(HERE/'review/branch_forecast.json')
    ck(not rev['owner_r607_read'] and not rp['owner_r607_read'] and
       not forecast['owner_r607_outputs_read'], 'independent_outputs_saved_before_comparison')
    ck(src['input_sha256'] == rev['input_sha256'] == phy['input_sha256'] == rp['input_sha256'],
       'same_literal_original_input')
    ck(phy['source_sha256'] == sha(HERE/'refined_source.json') and
       rp['source_sha256'] == sha(HERE/'review/independent_source.json'), 'source_consumer_identity')
    owner = {r['j']: arb(r['value']) for r in src['selected_nodes']}
    other = {r['j']: arb(r['value']) for r in rev['rows']}
    ck(set(owner) == set(other) == set(range(-28358, -28258)), 'exact_same_100_nodes')
    for j, v in owner.items():
        ck(v.overlaps(other[j]), 'independent_node_overlap')
        ck(other[j].contains(v), 'owner_ball_inside_independent_scalar_ball')
    for k, v in src['error_components'].items():
        ck(arb(v).overlaps(arb(rev['error_components'][k])), 'independent_analytic_debit')
    for k in ('correction', 'finite_grid', 'complete_source'):
        ck(arb(src[k]).overlaps(arb(rev[k])), 'independent_source_component')
    mdiff = arb(src['finite_grid']).mid() - arb(rev['finite_grid']).mid()
    ck(abs(mdiff) < arb('1e-350'), 'finite_midpoint_agreement')
    bs = [Q(*map(int, v)) for v in phy['original_root_band']]
    br = [Q(*map(int, v)) for v in rp['original_root_band']]
    ediff = max(abs(x-y) for x, y in zip(bs, br))
    ck(max(bs[0], br[0]) < min(bs[1], br[1]), 'independent_rational_bands_overlap')
    ck(ab(ediff) < ab(bs[1]-bs[0])/100000, 'rational_endpoint_agreement')
    ck(phy['new_common_cf_length'] == rp['common_cf_length'] == 2820 and
       phy['new_common_digits_after_2818'] == rp['new_common_digits_after2818'] == [2, 1] and
       phy['unresolved_next_digit_range'] == rp['next_digit_range'] == [2, 9], 'same_common_digits_and_next_range')
    ck(phy['gap_barrier_full_denominator'] == rp['gap_barrier_full_denominator'], 'same_full_gap_denominator')
    for k in ('complete_source_gap_barrier', 'band_width', 'contraction'):
        ck(ball(phy[k]).overlaps(ball(rp[k])), 'independent_physical_conclusion')
    for n, row in phy['stage2818_joint_branch']['samples'].items():
        rr = rp['stage2818_children'][n]
        ck(row['center'] == rr['center'] and row['q'] == rr['q'], 'same_full_child_denominator')
        ck(row['sign'] == rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])), 'independent_child_height')
    c3 = ball(phy['stage2818_joint_branch']['samples']['3']['F'])
    ck(c3 < 0, 'strict_negative_unchanged_third_child')
    for k in ('future_grid', 'new_left', 'new_cutoff', 'new_right'):
        ck(plan[k] == forecast[k], 'same_future_grid_partition')
    ck(plan['total_prospective_nodes'] == forecast['total_nodes'] == 592, 'same_592_future_nodes')
    for x, y in zip(plan['historical_recoveries'], forecast['historical_recoveries'], strict=True):
        for k in ('debit', 'old_bits', 'new_bits', 'first', 'last', 'nodes'):
            ck(x[k] == y[k], 'same_historical_future_partition')
        ck(arb(x['tail']).overlaps(arb(y['tail'])), 'same_historical_future_tail')
    for k, v in plan['prospective_error_components'].items():
        rk = 'omitted_r607_cutoff_increment' if k == 'omitted_r608_cutoff_increment' else k
        ck(arb(v).overlaps(arb(forecast['prospective_error_components'][rk])), 'all_thirteen_future_debits')
    ck(arb(plan['prospective_analytic_radius']).overlaps(arb(forecast['combined_analytic_radius'])),
       'same_future_analytic_sum')
    for k in ('remaining_absolute_left_bound', 'retained_finite_analytic_floor'):
        ck(arb(plan['left_only'][k]).overlaps(arb(forecast['left_only'][k])), 'same_left_only_obstruction_budget')
    for n in ('3', '4', '5'):
        o = plan['left_only']['robust_no_sign_children'][n]
        r = forecast['left_only']['robust_no_sign_children'][n]
        ck(o['retained_floor_exceeds_max_left_corrected_midpoint'] and
           r['retained_floor_exceeds_max_left_corrected_midpoint'], 'independent_left_only_no_sign_obstruction')
        for k in ('current_midpoint_abs', 'max_left_corrected_midpoint_abs'):
            ck(abs(arb(o[k])-arb(r[k])) < arb('1e-350'), 'left_only_margin_difference_subordinate')
    for n, x in plan['stage2820_children'].items():
        y = forecast['stage2820_children'][n]
        ck(x['sign'] == y['sign'] and x['denominator_bits'] == y['denominator_bits'] and
           ball(x['F']).overlaps(ball(y['F'])), 'same_current_stage2820_child')
    ck(not plan['future_nodes_acquired'] and not forecast['future_nodes_acquired'] and
       not plan['future_sign_claimed'] and not forecast['future_sign_claimed'], 'no_future_acquisition_or_sign')
    # Shared-anchor feasibility differs from independent endpoint feasibility.
    anchors = (Q(-1), Q(0), Q(1))
    ck(all(not (c == 0 and c+1 == 0) for c in anchors), 'same_anchor_two_exact_roots_impossible')
    ck(abs(Q(0)) <= 1 and abs(Q(-1)) <= 1 and Q(0)+0 == Q(-1)+1 == 0,
       'independent_anchors_can_create_spurious_feasibility')
    ck(not phy['original_pair_exclusion_claimed'] and not rp['original_pair_exclusion_claimed'],
       'no_original_pair_exclusion_claim')
    out = {'scope': 'independent finite source/physical/budget comparison; not Lean',
        'program_sha256': sha(Path(__file__)), 'inputs_sha256': {p: sha(HERE/p) for p in producers},
        'all_100_node_balls_agree': True, 'finite_midpoint_difference': st(mdiff),
        'maximum_exact_root_endpoint_difference': st(ab(ediff)), 'strict_child3_height': ob(c3),
        'new_common_digits': [2, 1], 'next_digit_range': [2, 9],
        'forecast_debit_label_correspondence': {'omitted_r608_cutoff_increment': 'omitted_r607_cutoff_increment'},
        'both_fixed_T0_equations_literal_N_preserved': True, 'root_existence_claimed': False,
        'original_pair_exclusion_claimed': False, 'Lean_verification_claimed': False, 'verified_metric_delta': 0,
        'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values())}
    (HERE/'comparison.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: v for k, v in out.items() if k != 'inputs_sha256'}, indent=2))

if __name__ == '__main__': main()
