"""Compare sealed R593 refinements and certify the next same-root domain.

Finite directed evidence only; no infinite physical or Lean acceptance claim.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()
def read(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x, n=180): return x.str(n, more=True)
def ck(v, label):
    assert v, label
    C[label] += 1
def load(name, p):
    s = spec_from_file_location(name, ROOT/p)
    m = module_from_spec(s)
    s.loader.exec_module(m)
    return m

def main():
    ctx.prec = 60000
    paths = ('r661/precise_R593.json', 'r661/refined_source.json',
             'r661/fixed_parent_level.json', 'r661/review/independent_reacquisition.json',
             'r661/review/independent_source.json', 'r593/refined_source.json',
             'r660/refined_source.json')
    own, src, level, ind, rev, original, prior = map(read, paths)
    ck(ind['owner_r661_outputs_read'] is False and rev['owner_r661_outputs_read'] is False,
       'independent_outputs_sealed')
    for data, script in ((own, 'r661/replace_component.py'),
                         (ind, 'r661/review/independent_reacquire.py'),
                         (rev, 'r661/review/reconstruct_source.py')):
        ck(data['program_sha256'] == sha(ROOT/script), 'bound_actual_program')
    expected = [('new_left', j) for j in range(-26300, -25900)] + \
               [('signed_cutoff_difference', j) for j in range(-25900, -25658)]
    key = lambda r: (r['stage'], r['j'])
    arows, brows, oldrows = ({key(r): r for r in rows} for rows in
                            (own['nodes'], ind['nodes'], original['selected_nodes']))
    ck(set(arows) == set(brows) == set(oldrows) == set(expected) and
       len(own['nodes']) == len(ind['nodes']) == 642, 'same_all_642_original_nodes')
    worst = arb(0)
    for k, o in arows.items():
        i = brows[k]
        a, b = arb(o['unweighted_value']), arb(i['unweighted_value'])
        ck(o['coordinate'] == i['coordinate'] == str(Q(k[1], 90)) and
           o['current_weight'] == i['current_weight'] == '1/360',
           'same_literal_coordinates_and_weights')
        ck(a.contains(b), 'paired_owner_contains_scalar_independent_node')
        ck(arb(oldrows[k]['value']).contains(a), 'original_contains_serialized_owner_node')
        ck(arb(oldrows[k]['value']).contains(b), 'original_contains_serialized_independent_node')
        ck(abs(a-b) < arb('1e-650'), 'all_independent_nodes_agree')
        worst = max(worst, abs(a-b).upper())
    ck(arb(own['correction']).contains(arb(ind['original_correction'])),
       'complete_original_functional_contains_independent_total')
    ck(own['inherited_factor'] == src['replacement_current_weight'] == '1/4',
       'same_quarter_component_factor')
    ck(src['new_indices_added'] == src['new_signed_nodes'] == 0 and
       src['signed_added_block'] == '0' and not src['source_center_shift_is_a_physical_perturbation'],
       'same_finite_functional_without_new_perturbation')
    saved = prior['reconstructed_R630_parts']
    ck(len(saved) == 28, 'all_twenty_eight_source_leaves')
    for k, v in saved.items():
        if k != 'R593_correction':
            ck(src['reconstructed_R630_parts'][k] ==
               rev['all_other_saved_components_byte_exact'][k] == v,
               'all_other_twenty_seven_leaf_strings_byte_exact')
    for k in ('R595_correction', 'R596_correction'):
        ck(arb(src['reconstructed_R630_parts'][k]).rad()/4 < arb('1e-790'),
           'precise_R595_R596_preserved')
    for k, v in prior['error_components'].items():
        ck(src['error_components'][k] == rev['source']['error_components'][k] == v,
           'all_twenty_analytic_strings_byte_exact')
    ck(src['reverse_conversion_explicit_radius'] == rev['source']['reverse_conversion_explicit_radius'] ==
       prior['reverse_conversion_explicit_radius'], 'reverse_conversion_uncertainty_retained')
    a, b = arb(src['finite_grid']), arb(rev['source']['finite_grid'])
    ck(a.overlaps(b) and abs(a.mid()-b.mid()) < arb('1e-650'),
       'independent_complete_finite_centers_agree')
    ck(abs(a.rad()-b.rad()) < arb('1e-305'), 'independent_serialized_finite_radii_agree')
    ck(arb(prior['complete_source']).contains(arb(src['complete_source'])),
       'complete_serialized_source_nested_in_R660')
    reviewer = load('literal_owner661', 'r661/review/reconstruct_source.py')
    exact = reviewer.consume(src)
    for independent in (exact, rev['consumer']):
        for x, y in zip(independent['parent_level_bounds'], level['parent_level_bounds']):
            ck(abs(arb(x)-arb(y)) < arb('1e-460'), 'physical_bounds_from_both_consumers_agree')
        ck(independent['parent_sign'] == 1 and not independent['parent_contains_zero'] and
           independent['parent_straddle_excluded'], 'conditional_parent_positive_and_straddle_excluded')
    ck(level['parent_sign'] == 1 and not level['parent_level_contains_zero'],
       'owner_parent_positive')
    lo, hi = map(arb, level['parent_level_bounds'])
    ck(arb('8.57313241729535e-295') < lo and hi < arb('3.06573135738307e-293'),
       'strict_rounded_parent_bounds')
    ck(arb(level['parent_straddle_log_magnitude_upper']) < 678 and
       arb(level['parent_straddle_log_window_lower']) > arb('9.86421401763826e4092'),
       'complete_logarithmic_parent_straddle_test')
    L, U = map(arb, exact['actual_V12_band'])
    ck(arb('1.32988807671879') < L < U < arb('1.33323684439311') < arb(4)/3,
       'complete_same_original_root_V12_band_below_parent')
    Vlo, Vhi = 1/(U-1), 1/(L-1)
    ck(arb('3.00086865190793') < Vlo < Vhi < arb('3.03133114099305') < 4,
       'prospective_same_root_V13_domain')
    # The actual physical chart from the complete original denominators.
    native = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(native['q']), int(native['qprev'])
    u0 = int(Q(*map(int, native['r']))*q)
    u1 = (u0*q0+1)//q
    d10, p10 = 372871*q+76650*q0, 372871*u0+76650*u1
    d11, p11 = 412425*q+84781*q0, 412425*u0+84781*u1
    ck(u1*q-u0*q0 == p11*d10-p10*d11 == 1, 'original_positive_chart_determinants')
    p13, d13 = p11+p10, d11+d10
    ck(p13*d11-p11*d13 == -1, 'next_return_actual_negative_physical_orientation')
    for v in (Q(3), Q(37, 12), Q(4)):
        s = 1+1/v
        x = (p13*v+p11)/(d13*v+d11)
        w = (161431*v+84781)/(785296*v+412425)
        ck(x == (p11*s+p10)/(d11*s+d10) == (u0+u1*w)/(q+q0*w),
           'literal_original_coordinate_substitution')
    ck(level['parent_physical_denominator_digits'] == 1462 and
       level['parent_original_H_denominator_digits'] == 4097, 'full_original_denominators')
    ck(arb(level['necessary_gap_log_lower']) > arb('3.23940354524466e4092'),
       'same_original_gap_barrier_retained')
    ck(not level['original_pair_excluded'] and not level['physical_realization_verified'] and
       not level['Lean_acceptance_claimed'], 'honest_original_pair_and_Lean_ceiling')
    out = {'scope': 'finite R593 comparison and prospective same-root reciprocal domain',
           'program_sha256': sha(Path(__file__)),
           'dependency_sha256': {p: sha(ROOT/p) for p in paths},
           'all_642_node_pairs_checked': True, 'max_absolute_node_difference_bound': st(worst),
           'conditional_parent_level_bounds': level['parent_level_bounds'],
           'conditional_parent_straddle_excluded': True, 'conditional_V12_band': exact['actual_V12_band'],
           'raw_finite_radius': src['raw_finite_radius'],
           'serialized_finite_radius': src['serialized_finite_radius'],
           'analytic_radius': src['analytic_radius'],
           'source_center_precision_shift': src['source_center_reconstruction_shift'],
           'next_V13_band': [st(Vlo.lower()), st(Vhi.upper())],
           'next_V13_definition': '1/(V12-1)', 'next_physical_orientation': -1,
           'next_native_chart_coefficients': [161431, 84781, 785296, 412425],
           'next_complete_return_derived': False, 'next_required_Volterra_integrals': 26,
           'next_required_raw_offsets': 12,
           'owner_cumulative_consumer_assertions': level['total_assertions'],
           'independent_acquisition_assertions': ind['total_assertions'],
           'independent_reconstruction_consumer_assertions': rev['total_assertions'],
           'fresh_literal_owner_consumer_assertions': dict(reviewer.COUNT),
           'fresh_literal_owner_consumer_total': sum(reviewer.COUNT.values()),
           'assertions': dict(C), 'total_comparison_assertions': sum(C.values()),
           'physical_realization_verified': False, 'original_pair_excluded': False,
           'Lean_acceptance_claimed': False, 'verified_metric_delta': 0}
    (HERE/'comparison_and_next.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('max_absolute_node_difference_bound',
          'serialized_finite_radius', 'conditional_V12_band', 'next_V13_band',
          'total_comparison_assertions', 'fresh_literal_owner_consumer_total')}, indent=2), flush=True)

if __name__ == '__main__':
    main()
