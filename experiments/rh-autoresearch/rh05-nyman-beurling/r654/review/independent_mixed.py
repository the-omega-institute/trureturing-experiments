"""Independent literal mixed-bank acquisition with complete physical uncertainty.

Finite directed arithmetic does not establish infinite source reconstruction,
same-root smooth realization, original-pair exclusion or Lean acceptance.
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
ROOT = HERE.parent.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
OLD = 'cf89ae5f8b32e31f042b88e489658cc69451e79dcaf0c1996c948c69df7ff48e'
HISTORICAL = [
    ('omitted_r608_cutoff_increment', 456, 464, -28093, -28081),
    ('omitted_r632_cutoff_increment', 472, 480, -29146, -29125),
    ('omitted_r593_cutoff_increment', 416, 424, -25530, -25524),
    ('omitted_r602_cutoff_increment', 432, 440, -26549, -26542),
]
LEFT = [
    ('left', -121712, -121344, 4, 4),
    ('second_odd_left', -121835, -121343, 2, 2),
]


def ck(v, label):
    assert v, label
    COUNT[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator
def st(x, digits=650): return x.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def acquire():
    ctx.prec = 4096
    inp, old = read('r519/input.json'), read('r653/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == FIXED == old['input_sha256'], 'literal_original_input')
    ck(sha(ROOT/'r653/refined_source.json') == OLD, 'literal_inherited_source')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
       (488, 504, '1/360', '3*pi/8'), 'unchanged_cutoffs_grid_strip')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S), 'actual_physical_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'both_full_moving_coefficient_denominators')
    phase, a = Q(A, S), ab(aq)
    prefix = load('ind654_prefix', 'r632/review/independent_source.py')
    reference = load('ind654_prefix_reference', 'r563/denominator_discrepancy.py')
    jet = load('ind654_nested_jet', 'r501/flattened_laplace.py')
    cutoffs = {488} | {b for _, ob, nb, _, _ in HISTORICAL for b in (ob, nb)}
    ev = {b: jet.Evaluator(2**b+1, A, S) for b in cutoffs}
    mu = arb(1)/(6*arb(S)**2)
    rows, parts, stages = [], {}, {}
    errors = dict(old['error_components'])
    start = time.perf_counter()
    for key, ob, nb, last, end in HISTORICAL:
        c2, c3 = prefix.budget(phase, 2**nb)
        other = reference.budget(phase, 2**nb)
        ck((c2, c3) == (other['C2'], other['C3']), 'independent_prefix_budget_agrees')
        C2, C3, n0 = ab(c2), ab(c3), arb(2**ob+1)
        coefficient = C2+mu*(2**nb-2**ob)/2+abs(a)*C3/(3*n0)
        def tail(j):
            t = (arb(j)/90).exp()
            ck(n0*t > 3, 'complete_shifted_historical_Abel_monotonicity')
            return coefficient*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)/4
        ck(tail(last).overlaps(arb(errors[key])), 'literal_old_historical_debit')
        ck(tail(end) < arb('1e-295') < tail(end-1), 'minimal_complete_historical_endpoint')
        block = arb(0)
        for j in range(last+1, end+1):
            t = (arb(j)/90).exp()
            value = (jet.extract(ev[nb].nested(t), a)-jet.extract(ev[ob].nested(t), a))*t**3/720
            ck(value.is_finite() and value.rad() < arb('1e-600'), 'actual_independent_signed_historical_node')
            ck(Q(j,90) == Q(4*j,360) and Q(1,360) == Q(1,90)/4, 'historical_coordinates_and_refined_weight')
            encoded = st(value)
            ck(arb(encoded).contains(value), 'historical_node_serialization_outward')
            rows.append({'stage': key, 'j': j, 'coordinate': str(Q(j,90)), 'weight':'1/360',
                         'old_bits': ob, 'new_bits': nb, 'weighted_value': encoded})
            block += value
        ck(abs(block)+tail(end) < arb(errors[key]), 'actual_historical_bank_and_complete_tail_fit_old_omission')
        parts[key], errors[key] = st(block), st(tail(end),180)
        stages[key] = {'nodes': end-last, 'first_j': last+1, 'last_j': end,
                       'residual': errors[key], 'old_bits':ob, 'new_bits':nb}
        print(json.dumps({'stage':key, 'nodes':end-last, 'elapsed':time.perf_counter()-start}), flush=True)
    c2, c3 = prefix.budget(phase, 2**488)
    other = reference.budget(phase, 2**488)
    ck((c2,c3) == (other['C2'],other['C3']), 'independent_full_K_prefix_budget_agrees')
    C2, C3 = ab(c2), ab(c3)
    def primitive(j):
        t = (arb(j)/360).exp()
        return mu*t/2+C2*t*t/(2*arb(1).exp())+abs(a)*C3*t**3/18
    for key, first, old_first, step, divisor in LEFT:
        old_tail, residual = primitive(old_first)/divisor, primitive(first)/divisor
        ck(old_tail.overlaps(arb(errors[key])), 'literal_complete_old_full_K_left_debit')
        ck(residual < arb('6e-294') < primitive(first+step)/divisor, 'minimal_complete_full_K_left_endpoint')
        block = arb(0)
        js = list(range(first, old_first, step))
        for j in js:
            ck(j % step == old_first % step and j+step <= old_first, 'actual_omitted_coset_and_endpoint_adjacency')
            t = (arb(j)/360).exp()
            ck(0 < arb(2**488)*t < 1024, 'literal_full_K_not_an_adaptive_truncation')
            value = jet.extract(ev[488].nested(t), a)*t**3/720
            ck(value.is_finite() and value.rad() < arb('1e-600'), 'actual_independent_signed_full_K_node')
            encoded = st(value)
            ck(arb(encoded).contains(value), 'full_K_node_serialization_outward')
            rows.append({'stage': key, 'j': j, 'coordinate': str(Q(j,360)),
                         'weight':'1/360', 'K_bits':488, 'weighted_value':encoded})
            block += value
        ck(abs(block)+residual < arb(errors[key]), 'actual_full_K_bank_and_complete_tail_fit_old_omission')
        ck(Q(1,360)/Q(step,360) == Q(1,divisor), 'complete_coset_tail_weight_divisor')
        for k in range(1,31):
            j = first-step*k
            ck(j+step <= first and j % step == old_first % step, 'complete_omitted_following_intervals')
        parts[key], errors[key] = st(block), st(residual,180)
        stages[key] = {'nodes':len(js), 'first_j':first, 'last_j':js[-1],
                       'old_first_j':old_first, 'step':step, 'tail_divisor':divisor, 'residual':errors[key]}
        print(json.dumps({'stage':key, 'nodes':len(js), 'elapsed':time.perf_counter()-start}), flush=True)
    ck(len(rows) == 384 == len({(row['stage'],row['j']) for row in rows}), 'all_384_distinct_prescribed_nodes')
    ck(stages['left']['nodes'] == 92 and stages['second_odd_left']['nodes'] == 246, 'two_literal_full_K_bank_counts')
    for key, value in old['error_components'].items():
        ck(arb(errors[key]) > 0, 'twenty_positive_analytic_debits')
        if key not in parts:
            ck(errors[key] == value, 'other_fourteen_analytic_strings_byte_exact')
    ck(len(errors) == 20 and errors['source'] == old['error_components']['source'], 'complete_infinite_source_tail_retained')
    correction = sum((arb(v) for v in parts.values()),arb(0))
    finite_raw = arb(old['finite_grid'])+correction
    finite_encoded = st(finite_raw)
    finite = arb(finite_encoded)
    ck(finite.contains(finite_raw) and finite.rad() >= arb(old['finite_grid']).rad(), 'inherited_finite_serialized_radius_kept')
    analytic = sum((arb(v).upper() for v in errors.values()),arb(0))
    complete = finite+arb(0,analytic.upper())
    encoded_complete = st(complete)
    effective_source = (finite+arb(0,analytic.upper())).union(arb(encoded_complete))
    ck(arb(old['complete_source']).contains(effective_source), 'complete_serialized_source_nested_in_previous_source')
    return {'input_sha256':FIXED, 'previous_source_sha256':OLD, 'K_bits':488, 'B_bits':504,
            'h':'1/360', 'strip_half_width':'3*pi/8', 'selected_nodes':rows, 'new_signed_nodes':384,
            'parts':parts, 'stages':stages, 'correction':st(correction),
            'finite_grid':finite_encoded, 'raw_finite_radius':st(finite_raw.rad(),180),
            'serialized_finite_radius':st(finite.rad(),180), 'error_components':errors,
            'analytic_radius':st(analytic,180), 'complete_source':encoded_complete,
            'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
            'full_infinite_source_tail_retained':True, 'physical_realization_verified':False,
            'original_pair_excluded':False, 'Lean_acceptance_claimed':False,
            'owner_r654_artifacts_read':False, 'seconds':time.perf_counter()-start}


def main():
    source = acquire()
    consumer = load('ind654_physical_consumer', 'r653/review/independent_historical.py')
    consumer.COUNT = COUNT
    level = consumer.consume(source)
    dependencies = ('r519/input.json','r653/refined_source.json','r632/review/independent_source.py',
        'r563/denominator_discrepancy.py','r501/flattened_laplace.py',
        'r653/review/independent_historical.py','r519/smooth.json','r558/joint_supplier.json',
        'r611/native_child.json','r652/twenty_two_integral_return.json')
    out = {'scope':'conditional independent finite mixed acquisition; infinite physical realization unproved',
        'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(ROOT/p) for p in dependencies},
        'source':source, 'consumer':level, 'assertions':dict(COUNT), 'total_assertions':sum(COUNT.values()),
        'derived_and_written_before_reading_owner':True}
    (HERE/'independent_mixed.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'correction':source['correction'], 'consumer':level,
                      'total_assertions':sum(COUNT.values())},indent=2),flush=True)


if __name__ == '__main__':
    main()
