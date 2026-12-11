"""Reacquire the literal R596 functional and rebuild its current source.

Requires Python >=3.12 and python-flint 0.8.0. Directed finite arithmetic
is conditional on the inherited infinite physical and smooth suppliers.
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
PREVIOUS = '9854b6aa88dda93f246607261ddb18b31a7b8bbea2480f8d5ead924afa844f38'


def ck(v, label):
    assert v, label
    COUNT[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def st(v, digits=900): return v.str(digits, more=True)
def ab(v):
    v = Q(v)
    return arb(v.numerator)/v.denominator
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def acquire():
    ctx.prec = 3072
    start = time.perf_counter()
    inp, old = read('r519/input.json'), read('r596/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == FIXED == old['input_sha256'],
       'same_original_physical_input')
    ck((old['old_K_bits'], old['K_bits'], old['h']) == (424, 432, '1/90'),
       'same_original_R596_functional')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S), 'literal_unchanged_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))),
       'both_full_moving_physical_denominators')
    pair = load('r655_paired', 'r630/recover_carrier.py')
    ev = {b: pair.Paired(A, S, 2**b+1, ab(aq)) for b in (424, 432)}
    prior = {(r['stage'], r['j']): r for r in old['selected_nodes']}
    expected = {('new_left', j) for j in range(-26800, -26400)}
    expected |= {('signed_cutoff_difference', j) for j in range(-26400, -26200)}
    ck(len(prior) == len(old['selected_nodes']) == 600 and set(prior) == expected,
       'all_and_only_original_600_stage_index_pairs')
    rows, parts = [], {}
    for stage, first, last in (('new_left', -26800, -26401),
                               ('signed_cutoff_difference', -26400, -26201)):
        subtotal = arb(0)
        for j in range(first, last+1):
            t = (arb(j)/90).exp()
            value = ev[432].value(t)
            if stage == 'signed_cutoff_difference': value -= ev[424].value(t)
            value *= t**3/2
            ck(value.is_finite() and value.rad() < arb('1e-550'),
               'fresh_directed_original_signed_node')
            ck(arb(prior[stage, j]['value']).contains(value),
               'old_literal_node_contains_fresh_same_node')
            encoded = st(value)
            ck(arb(encoded).contains(value), 'outward_node_serialization')
            ck(Q(j, 90) == Q(4*j, 360) and Q(1, 360) == Q(1, 90)/4,
               'same_coordinate_and_current_quarter_weight')
            rows.append({'stage': stage, 'j': j, 'coordinate': str(Q(j, 90)),
                         'unweighted_value': encoded, 'current_weight': '1/360'})
            subtotal += value
        parts[stage] = st(subtotal)
        print(json.dumps({'stage': stage, 'nodes': last-first+1,
                          'subtotal': st(subtotal, 30),
                          'seconds': time.perf_counter()-start}), flush=True)
    correction = sum((arb(v) for v in parts.values()), arb(0))/90
    ck(arb(old['correction']).contains(correction), 'old_correction_contains_same_fresh_functional')
    ck(correction.rad() < arb('1e-550'), 'fresh_complete_functional_precision')
    out = {'scope': 'same finite R596 functional, not an added source perturbation',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'old_R596_source_sha256': sha(ROOT/'r596/refined_source.json'),
           'paired_evaluator_sha256': sha(ROOT/'r630/recover_carrier.py'),
           'scalar_recurrence_sha256': sha(ROOT/'r501/review/scalar_flatten.py'),
           'bits': 3072, 'nodes': rows, 'node_counts': {'new_left': 400, 'signed_cutoff_difference': 200},
           'parts': parts, 'correction': st(correction),
           'original_weight': '1/90', 'current_weight': '1/360', 'inherited_factor': '1/4',
           'new_indices_added': 0, 'seconds': time.perf_counter()-start,
           'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values())}
    ck(arb(out['correction']).contains(correction), 'outward_complete_functional_serialization')
    out['assertions'], out['total_assertions'] = dict(COUNT), sum(COUNT.values())
    (HERE/'precise_R596.json').write_text(json.dumps(out, indent=2)+'\n')
    return out


def assemble(acquired):
    ctx.prec = 4096
    old, baseline = read('r654/refined_source.json'), read('r630/refined_source.json')
    ck(sha(ROOT/'r654/refined_source.json') == PREVIOUS, 'literal_previous_complete_source')
    ck(old['input_sha256'] == acquired['input_sha256'] == FIXED, 'fixed_original_input')
    parts = {k: arb(v) for k, v in baseline['reconstructed_parts'].items()}
    inherited = parts['R596_correction']
    fresh = arb(acquired['correction'])
    ck(inherited.contains(fresh), 'retained_R596_component_contains_replacement')
    ck(len(parts) > 20, 'other_actual_finite_components_explicitly_retained')
    parts['R596_correction'] = fresh
    finite = sum(parts.values(), arb(0))
    ck(arb(baseline['reconstructed_previous_finite_grid']).contains(finite),
       'same_reconstructed_previous_finite_source')
    finite += arb(baseline['correction'])
    ck(arb(baseline['finite_grid']).contains(finite), 'same_R630_source_with_precise_component')
    dependencies = ['r519/input.json', 'r596/refined_source.json', 'r630/refined_source.json',
                    'r653/historical_bank.py', 'r652/twenty_two_integral_return.json']
    stages = []
    for n in (632, 634, 636, 638, 640, 641, 643, 645, 647, 648, 650, 651, 653, 654):
        path = f'r{n}/refined_source.json'
        d = read(path)
        dependencies.append(path)
        if n in (643, 645):
            ck(d['old_even_weight'] == '1/2', 'actual_interlace_halves_old_finite_source')
            finite = finite/2+arb(d['odd_grid'])
        else:
            key = 'correction' if n < 643 else 'signed_added_block'
            finite += arb(d[key])
        ck(arb(d['finite_grid']).contains(finite), 'each_actual_retained_finite_stage_contains_rebuild')
        stages.append({'round': n, 'finite_radius': st(finite.rad(), 180)})
    errors = dict(old['error_components'])
    ck(len(errors) == 20, 'twenty_analytic_allowances_retained')
    for k, v in errors.items():
        ck(v == old['error_components'][k] and arb(v) > 0,
           'each_analytic_debit_positive_and_byte_unchanged')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'complete_source_nested_after_same_component_repair')
    ck(finite.rad() < arb(old['finite_grid']).rad()/10, 'finite_radius_reduced_by_more_than_tenfold')
    out = {'scope': 'conditional same-source finite precision repair; infinite physical realization unverified',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'previous_source_sha256': PREVIOUS,
           'acquisition_sha256': sha(HERE/'precise_R596.json'),
           'dependency_sha256': {p: sha(ROOT/p) for p in dependencies},
           'bits': 3072, 'K_bits': 488, 'B_bits': 504, 'h': '1/360',
           'historical_coordinate_spacing': '1/90', 'strip_half_width': '3*pi/8',
           'replacement_component': 'R596_correction', 'replacement_current_weight': '1/4',
           'old_component_radius': st(inherited.rad(), 180),
           'new_component_radius': st(fresh.rad(), 180),
           'reconstructed_R630_parts': {k: st(v) for k, v in parts.items()},
           'reconstruction_stages': stages,
           'new_indices_added': 0, 'new_signed_nodes': 0, 'signed_added_block': '0',
           'source_center_reconstruction_shift': st(finite.mid()-arb(old['finite_grid']).mid()),
           'source_center_shift_is_a_physical_perturbation': False,
           'finite_grid': st(finite), 'raw_finite_radius': st(finite.rad(), 180),
           'error_components': errors, 'analytic_radius': st(analytic, 180),
           'complete_source': st(complete),
           'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
           'old_coarse_complete_source_unioned_into_fine': False,
           'full_infinite_source_tail_retained': True, 'fixed_T0_changed': False, 'literal_N_changed': False,
           'physical_realization_verified': False, 'original_pair_excluded': False,
           'Lean_acceptance_claimed': False, 'verified_metric_delta': 0}
    for key, val in (('finite_grid', finite), ('complete_source', complete)):
        ck(arb(out[key]).contains(val), 'outward_rebuilt_carrier_serialization')
    out['assertions'], out['total_assertions'] = dict(COUNT), sum(COUNT.values())
    (HERE/'refined_source.json').write_text(json.dumps(out, indent=2)+'\n')
    return out


def consume(src):
    physical = load('physical_r655', 'r653/historical_bank.py')
    physical.HERE, physical.COUNT = HERE, COUNT
    original = physical.read
    physical.read = lambda p: original('r654/refined_source.json' if p == 'r651/refined_source.json' else p)
    physical.consume(src)
    p = HERE/'fixed_parent_level.json'
    result = json.loads(p.read_text())
    result['program_sha256'] = sha(Path(__file__))
    result['physical_consumer_sha256'] = sha(ROOT/'r653/historical_bank.py')
    result['source_center_reconstruction_shift'] = src['source_center_reconstruction_shift']
    result['source_center_shift_is_a_physical_perturbation'] = False
    result['previous_source_sha256'] = PREVIOUS
    result['supplier_sha256']['r654/refined_source.json'] = PREVIOUS
    p.write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    consume(assemble(acquire()))
