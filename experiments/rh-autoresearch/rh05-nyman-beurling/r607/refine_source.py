"""Acquire 100 prescribed left nodes of the unchanged Bernoulli source.

Python >=3.12, python-flint 0.8.0. Infinite-source and physical suppliers
remain conditional; directed finite arithmetic is not Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(ok, key):
    assert ok, key
    COUNT[key] += 1
def ab(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator
def st(v, n=650): return v.str(n, more=True)
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m

def main():
    ctx.prec = 2048
    start = time.perf_counter()
    inp = read(ROOT / 'r519/input.json')
    old = read(ROOT / 'r606/refined_source.json')
    plan = read(ROOT / 'r606/next_plan.json')
    ck(sha(ROOT / 'r519/input.json') == old['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'literal_original_input')
    ck(old['program_sha256'] == sha(ROOT / 'r606/refine_source.py'), 'old_producer_identity')
    ck(plan['program_sha256'] == sha(ROOT / 'r606/next_plan.py') and
       plan['source_sha256'] == sha(ROOT / 'r606/refined_source.json'), 'prescribed_forecast_identity')
    ck((old['K_bits'], old['B_bits'], old['left'], old['right'], old['h']) ==
       (456, 472, 28258, 582, '1/90'), 'unchanged_parameters')
    ck(plan['left_only_100']['new_left'] == 28358 and plan['left_only_100']['nodes'] == 100,
       'exact_prescribed_extension')
    A, S = int(inp['A']), int(inp['S'])
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    ck(aq == -2 * (1 / (yc + Q(1, 1000)) + 1 / (yc + Q(2, 2001))) and abs(aq) <= 1,
       'literal_moving_coefficient')
    a, h = ab(aq), arb(1) / 90
    flat = load('r607_flat', ROOT / 'r501/flattened_laplace.py')
    disc = load('r607_disc', ROOT / 'r563/denominator_discrepancy.py')
    ev = flat.Evaluator(2**456 + 1, A, S)
    total = arb(0)
    rows = []
    for j in range(-28358, -28258):
        t = (arb(j) * h).exp()
        v = t**3 / 2 * flat.extract(ev.flattened(t), a)
        ck(v.is_finite() and v.rad() < arb('1e-300'), 'finite_node_radius')
        row = {'stage': 'new_left', 'j': j, 'value': st(v)}
        ck(arb(row['value']).contains(v), 'outward_node_serialization')
        total += v
        rows.append(row)
    ck(len(rows) == 100 and [v['j'] for v in rows] == list(range(-28358, -28258)),
       'exact_100_node_partition')
    correction = h * total
    ck(correction.rad() < arb('1e-300'), 'weighted_component_radius')
    finite = arb(old['finite_grid']) + correction
    errors = dict(old['error_components'])
    bk = disc.budget(Q(A, S), 2**456)
    mu = arb(1) / (6 * arb(S)**2)
    def left(M):
        t = (-arb(M) * h).exp()
        return mu*t/2 + ab(bk['C2'])*t*t/(2*arb(1).exp()) + abs(a)*ab(bk['C3'])*t**3/18
    ck(left(28258).overlaps(arb(errors['left'])), 'old_left_debit_reproduced')
    errors['left'] = st(left(28358), 180)
    ck(arb(errors['left']).overlaps(arb(plan['left_only_100']['tail'])), 'prescribed_left_debit')
    for key, val in old['error_components'].items():
        if key != 'left':
            ck(errors[key] == val, 'every_other_debit_preserved_verbatim')
    ck(len(errors) == 12, 'all_twelve_analytic_debits')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite + arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'complete_source_nested')
    forecast = arb(plan['left_only_100']['prospective_radius_before_new_arithmetic_and_serialization'])
    ck(abs(complete.rad() - forecast) < arb('1e-281'), 'complete_forecast_with_retained_serialization')
    out = {
        'scope': 'conditional 100-node left extension; not Lean',
        'program_sha256': sha(Path(__file__)), 'input_sha256': sha(ROOT / 'r519/input.json'),
        'old_source_sha256': sha(ROOT / 'r606/refined_source.json'),
        'prescribed_plan_sha256': sha(ROOT / 'r606/next_plan.json'),
        'evaluator_sha256': sha(ROOT / 'r501/flattened_laplace.py'),
        'discrepancy_sha256': sha(ROOT / 'r563/denominator_discrepancy.py'),
        'bits': 2048, 'K_bits': 456, 'B_bits': 472, 'left': 28358, 'right': 582,
        'h': '1/90', 'strip_half_width': old['strip_half_width'],
        'selected_nodes': rows, 'node_counts': {'new_left': 100}, 'parts': {'new_left': st(total)},
        'correction': st(correction), 'new_correction_radius': st(correction.rad(), 180),
        'finite_grid': st(finite), 'raw_finite_radius': st(finite.rad(), 180),
        'error_components': errors, 'analytic_radius': st(analytic, 180),
        'complete_source': st(complete), 'raw_complete_radius': st(complete.rad(), 180),
        'targeted_debit_keys': ['left'],
        'retained_component_radii': {**old['retained_component_radii'],
            'R606_correction': old['new_correction_radius']},
        'reverse_conversion_debit_already_in_baseline': old['reverse_conversion_debit_already_in_baseline'],
        'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
        'mixed_new_right_K_bits': old['mixed_new_right_K_bits'],
        'all_missing_right_cutoff_differences_charged': True,
        'both_original_equations_and_literal_N_preserved': True,
        'original_pair_exclusion_claimed': False, 'root_existence_claimed': False,
        'Lean_verification_claimed': False, 'verified_metric_delta': 0,
    }
    ck(arb(out['finite_grid']).contains(finite), 'outward_finite_serialization')
    ck(arb(out['complete_source']).contains(complete), 'outward_complete_serialization')
    out['serialized_finite_radius'] = st(arb(out['finite_grid']).rad(), 180)
    out['serialized_complete_radius'] = st(arb(out['complete_source']).rad(), 180)
    out['assertions'] = dict(COUNT)
    out['total_assertions'] = sum(COUNT.values())
    out['seconds'] = time.perf_counter() - start
    (HERE / 'refined_source.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({k: out[k] for k in ('correction', 'new_correction_radius', 'analytic_radius',
          'raw_complete_radius', 'serialized_complete_radius', 'total_assertions', 'seconds')}, indent=2))

if __name__ == '__main__': main()
