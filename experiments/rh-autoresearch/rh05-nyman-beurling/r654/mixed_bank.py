"""Actual mixed Bernoulli bank with complete tails and inherited uncertainty.

Finite directed arithmetic supports conditional physical reconstruction only.
No infinite realization, original-pair exclusion or Lean acceptance is claimed.
Requires Python >=3.12 and python-flint 0.8.0.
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
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
PREVIOUS = 'cf89ae5f8b32e31f042b88e489658cc69451e79dcaf0c1996c948c69df7ff48e'
HISTORICAL = [
    ('omitted_r608_cutoff_increment', 456, 464, -28093, -28081),
    ('omitted_r632_cutoff_increment', 472, 480, -29146, -29125),
    ('omitted_r593_cutoff_increment', 416, 424, -25530, -25524),
    ('omitted_r602_cutoff_increment', 432, 440, -26549, -26542),
]
LEFT = [('left', -121344, -121712, 4),
        ('second_odd_left', -121343, -121835, 2)]


def ck(v, label):
    assert v, label
    COUNT[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v, digits=650): return v.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def acquire():
    start = time.perf_counter()
    ctx.prec = 3072
    inp, old = read('r519/input.json'), read('r653/refined_source.json')
    proposal = read('r653/review/refinement_obstruction.json')
    ck(sha(ROOT/'r519/input.json') == FIXED == old['input_sha256'],
       'literal_original_physical_input')
    ck(sha(ROOT/'r653/refined_source.json') == PREVIOUS == proposal['source_sha256'],
       'exact_inherited_source_and_acquisition_proposal')
    ck(proposal['program_sha256'] == sha(ROOT/'r653/review/refinement_obstruction.py'),
       'fixed_proposed_mixed_bank_program')
    for p, digest in proposal['dependency_sha256'].items():
        ck(sha(ROOT/p) == digest, 'fixed_proposal_source_dependencies')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
       (488, 504, '1/360', '3*pi/8'), 'unchanged_cutoffs_grid_and_strip')
    A, S = int(inp['A']), int(inp['S'])
    yc, aq = Q(int(inp['y_num']), int(inp['y_den'])), Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S), 'actual_unchanged_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))),
       'both_full_moving_physical_denominators')
    aa, mu = ab(aq), arb(1)/(6*arb(S)**2)
    disc = load('disc654', 'r563/denominator_discrepancy.py')
    pair = load('pair654', 'r630/recover_carrier.py')
    flat = load('flat654', 'r501/flattened_laplace.py')
    bits = sorted({488} | {b for _, ob, nb, _, _ in HISTORICAL for b in (ob, nb)})
    evaluators = {b: pair.Paired(A, S, 2**b+1, aa) for b in bits}
    jets = {b: flat.Evaluator(2**b+1, A, S) for b in bits}
    errors, nodes, parts, stages = dict(old['error_components']), [], {}, {}
    expected = {p['debit']: p for p in proposal['historical_banks']+proposal['fullK_left_cosets']}
    for key, ob, nb, last, end in HISTORICAL:
        p = expected[key]
        ck((p['old_bits'], p['new_bits'], p['first_j'], p['last_j'], p['weight']) ==
           (ob, nb, last+1, end, '1/360'), 'prescribed_historical_bank_exact')
        budget = disc.budget(Q(A, S), 2**nb)
        C2, C3, n0 = ab(budget['C2']), ab(budget['C3']), arb(2**ob+1)
        mean = mu*(2**nb-2**ob)/2
        def tail(j):
            T = (arb(j)/90).exp()
            ck(n0*T > 3, 'complete_historical_tail_monotonicity')
            return (C2+mean+abs(aa)*C3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
        ck(arb(errors[key]).contains(tail(last)), 'old_historical_debit_recomputed')
        ck(tail(end) < arb('1e-295') < tail(end-1), 'minimal_complete_historical_endpoint')
        ck(mean > 0, 'positive_rational_mean_retained')
        subtotal = arb(0)
        for j in range(last+1, end+1):
            t = (arb(j)/90).exp()
            val = (evaluators[nb].value(t)-evaluators[ob].value(t))*t**3/720
            other = (flat.extract(jets[nb].flattened(t), aa)
                     -flat.extract(jets[ob].flattened(t), aa))*t**3/720
            ck(val.is_finite() and val.rad() < arb('1e-500'), 'signed_finite_historical_node')
            ck(val.overlaps(other) and abs(val-other) < arb('1e-450'),
               'all_historical_nodes_seven_jet_crosscheck')
            text = st(val)
            ck(arb(text).contains(val), 'actual_node_radius_serialized_outward')
            ck(Q(4*j, 360) == Q(j, 90) and Q(1, 360) == Q(1, 90)/4,
               'actual_historical_coordinates_and_weight')
            nodes.append({'stage': key, 'old_bits': ob, 'new_bits': nb, 'j': j,
                          'coordinate': str(Q(j, 90)), 'weight': '1/360', 'weighted_value': text})
            subtotal += val
        residual = tail(end)
        ck(abs(subtotal)+residual < arb(old['error_components'][key]),
           'actual_historical_bank_and_complete_tail_fit_old_omission')
        parts[key], errors[key] = st(subtotal), st(residual, 180)
        stages[key] = {'old_bits': ob, 'new_bits': nb, 'old_last_j': last,
                      'first_j': last+1, 'last_j': end, 'nodes': end-last,
                      'remaining_indices': f'j>{end}', 'C2': str(budget['C2']),
                      'C3': str(budget['C3']), 'rational_mean_coefficient': st(mean, 180),
                      'complete_residual': errors[key]}
        print(json.dumps({'stage': key, 'nodes': end-last,
                          'signed_sum': st(subtotal, 30), 'tail': st(residual, 30)}), flush=True)
    budget = disc.budget(Q(A, S), 2**488)
    C2, C3 = ab(budget['C2']), ab(budget['C3'])
    def left_tail(j, divisor):
        t = (arb(j)/360).exp()
        return (mu*t/2+C2*t*t/(2*arb(1).exp())+abs(aa)*C3*t**3/18)/divisor
    for key, first_old, first_new, step in LEFT:
        p = expected[key]
        ck((p['first_j'], p['last_j'], p['j_step'], p['weight']) ==
           (first_new, first_old-step, step, '1/360'), 'prescribed_complete_fullK_bank_exact')
        ck(arb(errors[key]).contains(left_tail(first_old, step)),
           'old_fullK_coset_debit_recomputed_with_actual_density')
        ck(left_tail(first_new, step) < arb('6e-294') < left_tail(first_new+step, step),
           'minimal_fullK_complete_left_endpoint')
        subtotal = arb(0)
        for j in range(first_new, first_old, step):
            t = (arb(j)/360).exp()
            val = evaluators[488].value(t)*t**3/720
            other = flat.extract(jets[488].flattened(t), aa)*t**3/720
            ck(j % step == first_old % step and j < first_old,
               'fullK_new_node_previously_omitted_in_actual_coset')
            ck(val.is_finite() and val.rad() < arb('1e-500'), 'directed_fullK_signed_node')
            ck(val.overlaps(other) and abs(val-other) < arb('1e-450'),
               'all_fullK_nodes_seven_jet_crosscheck')
            text = st(val)
            ck(arb(text).contains(val), 'actual_node_radius_serialized_outward')
            nodes.append({'stage': key, 'K_bits': 488, 'j': j,
                          'coordinate': str(Q(j, 360)), 'weight': '1/360', 'weighted_value': text})
            subtotal += val
        residual = left_tail(first_new, step)
        ck(abs(subtotal)+residual < arb(old['error_components'][key]),
           'actual_fullK_bank_and_complete_left_tail_fit_old_omission')
        for k in range(1, 51):
            j = first_new-step*k
            ck(j+step <= first_new and Q(j+step, 360)-Q(j, 360) == Q(step, 360),
               'strict_unacquired_left_endpoints_and_following_intervals')
        parts[key], errors[key] = st(subtotal), st(residual, 180)
        stages[key] = {'K_bits': 488, 'first_j': first_new, 'last_j': first_old-step,
                      'old_first_j': first_old, 'j_step': step, 'nodes': (first_old-first_new)//step,
                      'tail_density_divisor': step, 'complete_residual': errors[key]}
        print(json.dumps({'stage': key, 'nodes': stages[key]['nodes'],
                          'signed_sum': st(subtotal, 30), 'tail': st(residual, 30)}), flush=True)
    ck(len(nodes) == 384 == len({(n['stage'], n['j']) for n in nodes}),
       'exact_384_distinct_actual_new_nodes')
    for key, val in old['error_components'].items():
        ck(arb(errors[key]) > 0, 'every_analytic_allowance_positive')
        if key not in parts:
            ck(errors[key] == val, 'other_fourteen_allowances_byte_exact')
    ck(len(errors) == 20 and errors['source'] == old['error_components']['source'],
       'all_twenty_debits_and_complete_infinite_source_tail_retained')
    correction = sum((arb(v) for v in parts.values()), arb(0))
    finite = arb(old['finite_grid'])+correction
    ck(finite.rad() >= arb(old['finite_grid']).rad(), 'inherited_serialized_finite_uncertainty_kept')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'new_complete_source_nested_in_previous')
    dependencies = ('r563/denominator_discrepancy.py', 'r630/recover_carrier.py',
                    'r501/flattened_laplace.py', 'r501/review/scalar_flatten.py',
                    'r653/review/refinement_obstruction.json', 'r653/historical_bank.py',
                    'r652/twenty_two_integral_return.json')
    out = {'scope': 'conditional mixed signed acquisition; infinite physical realization unverified',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'previous_source_sha256': PREVIOUS,
           'dependency_sha256': {p: sha(ROOT/p) for p in dependencies},
           'bits': 3072, 'K_bits': 488, 'B_bits': 504, 'h': '1/360',
           'historical_coordinate_spacing': '1/90', 'strip_half_width': '3*pi/8',
           'new_signed_nodes': len(nodes), 'added_nodes': nodes, 'parts': parts, 'stages': stages,
           'signed_added_block': st(correction), 'finite_grid': st(finite),
           'raw_finite_radius': st(finite.rad(), 180), 'error_components': errors,
           'analytic_radius': st(analytic, 180), 'complete_source': st(complete),
           'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
           'old_coarse_complete_source_unioned_into_fine': False,
           'full_infinite_source_tail_retained': True, 'fixed_T0_changed': False,
           'literal_N_changed': False, 'physical_realization_verified': False,
           'Lean_acceptance_claimed': False, 'seconds': time.perf_counter()-start}
    for key, val in (('finite_grid', finite), ('complete_source', complete), ('signed_added_block', correction)):
        ck(arb(out[key]).contains(val), 'outward_carrier_serialization')
    out['assertions'], out['total_assertions'] = dict(COUNT), sum(COUNT.values())
    (HERE/'refined_source.json').write_text(json.dumps(out, indent=2)+'\n')
    return out


def consume(src):
    # The unchanged eleven-return physical consumer retains all 22 integrals,
    # ten raw offsets, full denominators and the original physical-gap N.
    prior = load('physical_consumer654', 'r653/historical_bank.py')
    prior.HERE, prior.COUNT = HERE, COUNT
    original_read = prior.read
    prior.read = lambda p: original_read('r653/refined_source.json' if p == 'r651/refined_source.json' else p)
    prior.consume(src)
    result = json.loads((HERE/'fixed_parent_level.json').read_text())
    # Bind the reused consumer to both its actual source and its original suppliers.
    result['program_sha256'] = sha(Path(__file__))
    result['physical_consumer_sha256'] = sha(ROOT/'r653/historical_bank.py')
    result['previous_source_sha256'] = PREVIOUS
    result['supplier_sha256']['r653/refined_source.json'] = PREVIOUS
    (HERE/'fixed_parent_level.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    consume(acquire())
