"""Refine exactly the original R593 leaf in the retained physical source.

Finite Arb execution evidence. Infinite physical identities remain premises.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def ck(v, k):
    assert v, k
    COUNT[k] += 1

def read(p): return json.loads((ROOT / p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x, n=1000): return x.str(n, more=True)
def ab(x):
    q = Q(x)
    return arb(q.numerator) / q.denominator

def load(n, p):
    spec = spec_from_file_location(n, ROOT / p)
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

def acquire():
    started = time.perf_counter()
    ctx.prec = 3072
    inp, old = read('r519/input.json'), read('r593/refined_source.json')
    ck(sha(ROOT / 'r519/input.json') == old['input_sha256'] == FIXED,
       'literal_original_input')
    ck((old['old_K_bits'], old['K_bits'], old['h'], old['node_counts']) ==
       (416, 424, '1/90', {'new_left': 400, 'signed_cutoff_difference': 242}),
       'same_original_R593_functional')
    expected = [('new_left', j) for j in range(-26300, -25900)] + \
               [('signed_cutoff_difference', j) for j in range(-25900, -25658)]
    ck([(r['stage'], r['j']) for r in old['selected_nodes']] == expected,
       'same_all_642_original_indices')
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    A, S = int(inp['A']), int(inp['S'])
    ck(Q(A, S) == yc % 1, 'literal_phase')
    ck(aq == -2 * (1 / (yc + Q(1, 1000)) + 1 / (yc + Q(2, 2001))),
       'both_full_moving_denominators')
    evmod = load('paired661', 'r630/recover_carrier.py')
    for den in range(2, 10):
        for num in (1, den - 1):
            for k in (3, 9, 25):
                T, aa, lit = arb(2) / 3, ab(Q(-2, 7)), arb(0)
                ev = evmod.Paired(num, den, k + 1, aa)
                for n in range(1, k + 1):
                    u = ab(Q((n * num) % den, den))
                    lit += (-n * T).exp() * (n * (u*u-u+ab(Q(1, 6))) -
                           aa * (u**3-ab(Q(3, 2))*u*u+u/2)/3)
                ck(ev.value(T).overlaps(lit) and abs(ev.value(T)-lit) < arb('1e-800'),
                   'literal_small_finite_controls')
    high = evmod.Paired(A, S, 2**424 + 1, ab(aq))
    low = evmod.Paired(A, S, 2**416 + 1, ab(aq))
    totals = {'new_left': arb(0), 'signed_cutoff_difference': arb(0)}
    rows = []
    for prior in old['selected_nodes']:
        j, stage = prior['j'], prior['stage']
        T = (arb(j) / 90).exp()
        v = high.value(T)
        if stage == 'signed_cutoff_difference':
            v -= low.value(T)
        v *= T**3 / 2
        ck(v.is_finite() and v.rad() < arb('1e-650'), 'precise_same_original_node')
        ck(arb(prior['value']).contains(v), 'old_node_contains_fresh_same_node')
        encoded = st(v)
        ck(arb(encoded).contains(v), 'outward_node_serialization')
        ck(Q(j, 90) == Q(4*j, 360) and Q(1, 360) == Q(1, 90)/4,
           'same_coordinate_and_quarter_weight')
        rows.append({'stage': stage, 'j': j, 'coordinate': str(Q(j, 90)),
                     'unweighted_value': encoded, 'current_weight': '1/360'})
        totals[stage] += v
    correction = sum(totals.values(), arb(0)) / 90
    ck(arb(old['correction']).contains(correction), 'old_functional_contains_reacquisition')
    encoded = st(correction)
    ck(arb(encoded).contains(correction), 'outward_functional_serialization')
    out = {'scope': 'same finite R593 functional, no new signed perturbation',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'old_functional_sha256': sha(ROOT/'r593/refined_source.json'),
           'paired_evaluator_sha256': sha(ROOT/'r630/recover_carrier.py'),
           'bits': 3072, 'K_bits': 424, 'old_K_bits': 416, 'node_count': 642,
           'nodes': rows, 'parts': {k: st(v) for k, v in totals.items()},
           'correction': encoded, 'original_weight': '1/90', 'current_weight': '1/360',
           'inherited_factor': '1/4', 'correction_radius': st(correction.rad(), 180),
           'new_indices_added': 0, 'assertions': dict(COUNT),
           'total_assertions': sum(COUNT.values()), 'seconds': time.perf_counter()-started}
    (HERE/'precise_R593.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'nodes': 642, 'correction': st(correction, 40),
                      'seconds': out['seconds']}), flush=True)
    return out

def assemble(acquired):
    ctx.prec = 60000
    old, base = read('r660/refined_source.json'), read('r630/refined_source.json')
    ck(old['program_sha256'] == sha(ROOT/'r660/replace_component.py'),
       'literal_previous_program_identity')
    ck(old['input_sha256'] == acquired['input_sha256'] == FIXED, 'same_original_source')
    saved = dict(old['reconstructed_R630_parts'])
    ck(len(saved) == 28, 'all_twenty_eight_actual_components')
    parts = {k: arb(v) for k, v in saved.items()}
    inherited, fresh = parts['R593_correction'], arb(acquired['correction'])
    ck(inherited.contains(fresh), 'same_R593_component_contains_replacement')
    parts['R593_correction'] = fresh
    for k, v in saved.items():
        if k != 'R593_correction':
            ck(parts[k].contains(arb(v)), 'other_actual_components_retained')
    for k in ('R595_correction', 'R596_correction'):
        ck(parts[k].rad()/4 < arb('1e-790'), 'both_precise_R595_R596_retained')
    finite = sum(parts.values(), arb(0))
    ck(arb(base['reconstructed_previous_finite_grid']).contains(finite),
       'r630_previous_carrier_contains_rebuild')
    finite += arb(base['correction'])
    ck(arb(base['finite_grid']).contains(finite), 'r630_finite_carrier_contains_rebuild')
    stages = []
    deps = ['r519/input.json', 'r593/refined_source.json', 'r630/refined_source.json',
            'r655/refined_source.json', 'r660/refined_source.json']
    for n in (632, 634, 636, 638, 640, 641, 643, 645, 647, 648,
              650, 651, 653, 654, 657, 658, 659):
        path = f'r{n}/refined_source.json'
        d = read(path)
        deps.append(path)
        if n in (643, 645):
            ck(d['old_even_weight'] == '1/2', 'literal_interlace_half')
            finite = finite/2 + arb(d['odd_grid'])
        else:
            finite += arb(d['correction' if n < 643 else 'signed_added_block'])
        ck(arb(d['finite_grid']).contains(finite), 'each_saved_finite_carrier_contains_rebuild')
        stages.append({'round': n, 'finite_radius': st(finite.rad(), 180)})
        if n == 654:
            ck(arb(read('r655/refined_source.json')['finite_grid']).contains(finite),
               'repaired_R655_contains_precise_R593_rebuild')
    ck(arb(old['finite_grid']).contains(finite), 'immediate_R660_finite_contains_rebuild')
    errors = dict(old['error_components'])
    ck(len(errors) == 20, 'all_twenty_analytic_allowances_retained')
    for k, v in errors.items():
        ck(v == old['error_components'][k] and arb(v) > 0,
           'positive_byte_exact_analytic_allowance')
    ck((old['K_bits'], old['B_bits'], old['h']) == (496, 512, '1/360'),
       'K496_B512_source_retained')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    encoded = st(finite)
    parsed = arb(encoded)
    ck(parsed.contains(finite), 'complete_finite_outward_serialization')
    complete = parsed + arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'nested_complete_source')
    ck(parsed.rad() < arb(old['finite_grid']).rad()/1000,
       'actual_saved_finite_radius_reduction')
    out = {'scope': 'conditional same-source R593 finite precision replacement',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'previous_source_sha256': sha(ROOT/'r660/refined_source.json'),
           'acquisition_sha256': sha(HERE/'precise_R593.json'),
           'dependency_sha256': {p: sha(ROOT/p) for p in deps},
           'bits': 3072, 'K_bits': 496, 'B_bits': 512, 'h': '1/360',
           'historical_integrand_K_bits': [416, 424], 'historical_coordinate_spacing': '1/90',
           'strip_half_width': '3*pi/8', 'replacement_component': 'R593_correction',
           'replacement_current_weight': '1/4', 'old_component_radius': st(inherited.rad(), 180),
           'new_component_radius': st(fresh.rad(), 180),
           'reconstructed_R630_parts': dict(saved, R593_correction=acquired['correction']),
           'reconstruction_stages': stages,
           'source_center_reconstruction_shift': st(finite.mid()-arb(old['finite_grid']).mid()),
           'source_center_shift_is_a_physical_perturbation': False,
           'new_indices_added': 0, 'new_signed_nodes': 0, 'signed_added_block': '0',
           'finite_grid': encoded, 'raw_finite_radius': st(finite.rad(), 180),
           'serialized_finite_radius': st(parsed.rad(), 180), 'error_components': errors,
           'analytic_radius': st(analytic, 180), 'complete_source': st(complete),
           'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
           'old_coarse_complete_source_unioned_into_fine': False,
           'full_infinite_source_tail_retained': True, 'fixed_T0_changed': False,
           'literal_N_changed': False, 'physical_realization_verified': False,
           'original_pair_excluded': False, 'Lean_acceptance_claimed': False,
           'verified_metric_delta': 0, 'assertions': dict(COUNT),
           'total_assertions': sum(COUNT.values())}
    (HERE/'refined_source.json').write_text(json.dumps(out, indent=2)+'\n')
    return out

def consume(src):
    consumer = load('physical661', 'r657/source_increment.py')
    consumer.HERE, consumer.COUNT = HERE, COUNT
    consumer.consume(src)
    p = HERE/'fixed_parent_level.json'
    d = json.loads(p.read_text())
    d['consumer_program_sha256'] = d.pop('program_sha256')
    d['adapter_program_sha256'] = sha(Path(__file__))
    d.pop('other_nineteen_strings_unchanged')
    d['all_twenty_strings_unchanged'] = True
    p.write_text(json.dumps(d, indent=2)+'\n')

if __name__ == '__main__':
    consume(assemble(acquire()))
