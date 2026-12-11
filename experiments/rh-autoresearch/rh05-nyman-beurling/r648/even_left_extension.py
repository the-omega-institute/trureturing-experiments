"""Complete full-K even-bank acquisition and unchanged physical consumer.

Only the two actual even coset omissions are replaced. Infinite physical
realization, original-pair exclusion and Lean acceptance remain unverified.
Requires Python>=3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
SOURCE = '607497b45757fa58d2ef86c01bbff93675c4da92add161589c460d60b3145a7d'
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path): return json.loads((ROOT/path).read_text())
def ab(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator
def st(value, digits=650): return value.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def acquire():
    ctx.prec = 3072
    start = time.perf_counter()
    inp, old = read('r519/input.json'), read('r647/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'literal_original_physical_input')
    ck(sha(ROOT/'r647/refined_source.json') == SOURCE, 'exact_inherited_source')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
       (488, 504, '1/360', '3*pi/8'), 'unchanged_cutoffs_spacing_strip')
    A, S = int(inp['A']), int(inp['S'])
    aa = ab(Q(int(inp['a_num']), int(inp['a_den'])))
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    ck(yc % 1 == Q(A, S) and aa.contains(ab(-2*(1/(yc+Q(1, 1000))
            +1/(yc+Q(2, 2001))))), 'actual_phase_and_full_moving_coefficient')
    evaluator = load('paired_r648', 'r630/recover_carrier.py').Paired(A, S, 2**488+1, aa)
    first, last = -121344, -120626
    nodes, total = [], arb(0)
    subtotals = {0: arb(0), 2: arb(0)}
    for j in range(first, last+1, 2):
        t = (arb(j)/360).exp()
        old_first = -120624 if j % 4 == 0 else -120622
        ck(j % 2 == 0 and j < old_first, 'actual_previously_omitted_even_coset_node')
        ck(0 < 2**488*t < 1024, 'literal_full_K_required_not_adaptively_truncated')
        value = evaluator.value(t)*t**3/720
        ck(value.is_finite() and value.rad() < arb('1e-600'), 'directed_finite_full_K_node')
        text = st(value)
        ck(arb(text).contains(value), 'each_serialized_node_retains_actual_radius')
        nodes.append({'j': j, 'coset_mod4': j % 4, 'full_K_weighted_value': text,
                      'finite_n_tail_radius': '0'})
        total += value
        subtotals[j % 4] += value
    ck(len(nodes) == 360 and last+2 == -120624, 'complete_360_node_extension')
    for c, first_old in ((0, -120624), (2, -120622)):
        js = [n['j'] for n in nodes if n['coset_mod4'] == c]
        ck(len(js) == 180 and js[-1]+4 == first_old and js[0] == first+c,
           'each_180_node_coset_adjacent_to_original_retained_bank')
    ck(total.overlaps(subtotals[0]+subtotals[2]), 'sum_of_actual_two_coset_subtotals')
    budget = load('discrepancy_r648', 'r563/denominator_discrepancy.py').budget(Q(A, S), 2**488)
    C2, C3 = ab(budget['C2']), ab(budget['C3'])
    mu = arb(1)/(6*arb(S)**2)
    Ltail = lambda t: mu*t/2+C2*t*t/(2*arb(1).exp())+abs(aa)*C3*t**3/18
    errors = dict(old['error_components'])
    for key, c, first_old in (('left', 0, -120624), ('odd_left', 2, -120622)):
        first_new = first+c
        oldtail, newtail = (Ltail((arb(j)/360).exp())/4 for j in (first_old, first_new))
        ck(arb(old['error_components'][key]).contains(oldtail), 'original_complete_coset_tail_recomputed')
        ck(newtail < (-arb(2)).exp()*oldtail, 'complete_coset_tail_reduced_by_two_log_units')
        errors[key] = st(newtail, 180)
        for k in range(1, 101):
            j = first_new-4*k
            ck(j % 4 == c and j+4 <= first_new and Q(j+4,360)-Q(j,360) == Q(1,90),
               'omitted_coset_strict_endpoint_and_disjoint_following_intervals')
    ck(len(errors) == 20, 'all_twenty_obligations_retained')
    for key, val in errors.items():
        ck(arb(val) > 0, 'every_analytic_debit_positive')
        if key not in ('left', 'odd_left'):
            ck(val == old['error_components'][key], 'other_eighteen_debits_byte_exact')
    ck(errors['source'] == old['error_components']['source'], 'full_infinite_source_tail_unchanged')
    finite = arb(old['finite_grid'])+total
    ck(finite.rad() >= arb(old['finite_grid']).rad(), 'actual_serialized_old_finite_radius_preserved')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'refined_source_nested_in_previous_complete_source')
    out = {'scope': 'conditional full-K two-coset acquisition; infinite physical realization unverified',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'previous_source_sha256': SOURCE,
           'dependency_sha256': {p: sha(ROOT/p) for p in ('r630/recover_carrier.py',
               'r501/review/scalar_flatten.py', 'r563/denominator_discrepancy.py',
               'r647/odd_left_extension.py')},
           'K_bits': 488, 'B_bits': 504, 'bits': 3072, 'h': '1/360', 'strip_half_width': '3*pi/8',
           'first_added_even_j': first, 'last_added_even_j': last, 'new_signed_nodes': len(nodes),
           'coset_nodes': {'base': 180, 'first_odd': 180},
           'first_retained_by_coset_mod4': {'0': first, '2': first+2, '1': -121343, '3': -121341},
           'added_nodes': nodes, 'signed_added_block': st(total),
           'signed_coset_subtotals': {str(k): st(v) for k,v in subtotals.items()},
           'finite_grid': st(finite), 'raw_finite_radius': st(finite.rad(), 160),
           'error_components': errors, 'analytic_radius': st(analytic, 180), 'complete_source': st(complete),
           'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
           'old_coarse_complete_source_unioned_into_fine': False,
           'full_infinite_source_tail_retained': True,
           'fixed_T0_changed': False, 'literal_N_changed': False,
           'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
           'seconds': time.perf_counter()-start}
    for key, value in (('finite_grid', finite), ('complete_source', complete), ('signed_added_block', total)):
        ck(arb(out[key]).contains(value), 'new_serialization_encloses_actual_carrier')
    out['assertions'], out['total_assertions'] = dict(COUNTS), sum(COUNTS.values())
    (HERE/'refined_source.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('new_signed_nodes','signed_added_block','analytic_radius',
                                        'raw_finite_radius','total_assertions','seconds')}, indent=2), flush=True)
    return out


def consume(src):
    # Reuse the unchanged physical consumer, not a reconstructed rounded hull.
    prior = load('physical_consumer_r648', 'r647/odd_left_extension.py')
    prior.HERE, prior.COUNTS = HERE, COUNTS
    return prior.consume(src)


if __name__ == '__main__':
    consume(acquire())
