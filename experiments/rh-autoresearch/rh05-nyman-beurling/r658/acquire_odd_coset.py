"""Acquire the historical K488 first-odd left coset, retaining all other errors.

Directed finite evidence only: infinite physical realization and AC suppliers
remain unverified. This program does not certify a Lean result.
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
CHECKS = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def ck(v, label):
    assert v, label
    CHECKS[label] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT / p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator
def st(x, digits=900): return x.str(digits, more=True)
def load(name, p):
    spec = spec_from_file_location(name, ROOT / p)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def main():
    started = time.perf_counter()
    ctx.prec = 3072
    inp, old, proposal = map(read, ('r519/input.json', 'r657/refined_source.json', 'r657/next_coset_proposal.json'))
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED, 'fixed_original_input')
    ck(proposal['source_sha256'] == sha(ROOT/'r657/refined_source.json'), 'fixed_complete_predecessor')
    ck((proposal['first_j'], proposal['last_j'], proposal['j_step'], proposal['nodes']) == (-122862, -121346, 4, 380), 'exact_proposed_bank')
    A, S = int(inp['A']), int(inp['S'])
    phase, yc = Q(A, S), Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(phase == yc % 1, 'literal_original_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'both_full_moving_denominators')
    paired = load('coset658_paired', 'r630/recover_carrier.py')
    for den in range(2, 10):
        for num in (1, den-1):
            for cutoff in (3, 9, 25):
                a = ab(Q(-2,7)); T = arb(2)/3
                ev = paired.Paired(num, den, cutoff+1, a)
                literal = arb(0)
                for n in range(1, cutoff+1):
                    u = ab(Q((n*num) % den, den))
                    literal += (-n*T).exp()*(n*(u*u-u+ab(Q(1,6)))-a*(u**3-ab(Q(3,2))*u*u+u/2)/3)
                ck(ev.value(T).overlaps(literal) and abs(ev.value(T)-literal) < arb('1e-800'), 'literal_small_finite_B2_B3_controls')
    ev = paired.Paired(A, S, 2**488+1, ab(aq))
    rows, added = [], arb(0)
    for j in range(-122862, -121345, 4):
        T = (arb(j)/360).exp()
        value = ev.value(T)*T**3/720
        ck(value.is_finite() and value.rad() < arb('1e-650'), 'actual_directed_weighted_K488_node')
        encoded = st(value)
        ck(arb(encoded).contains(value), 'outward_node_serialization')
        rows.append({'j':j, 'coordinate':str(Q(j,360)), 'weight':'1/360', 'weighted_value':encoded})
        added += value
    ck(len(rows) == 380 and [x['j'] for x in rows] == list(range(-122862,-121345,4)), 'complete_requested_coset_no_duplicates')
    ck(all(x['j'] % 4 == 2 for x in rows), 'historical_first_odd_coset')
    ck(added.rad() < arb('1e-650'), 'signed_sum_precision')
    prefix = load('coset658_prefix', 'r563/denominator_discrepancy.py')
    budget = prefix.budget(phase, 2**488)
    c2, c3 = ab(budget['C2']), ab(budget['C3'])
    mu = 1/(6*arb(S)**2)
    def tail(j):
        T = (arb(j)/360).exp()
        return (mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(aq))*c3*T**3/18)/4
    remainder = tail(-122862)
    ck(arb(old['error_components']['odd_left']).contains(tail(-121342)), 'old_actual_K488_tail_boundary')
    ck(remainder < arb('1e-296'), 'strictly_omitted_complete_same_coset_tail')
    ck(abs(added)+remainder < arb(old['error_components']['odd_left']), 'signed_added_nodes_plus_tail_within_previous_debit')
    errors = dict(old['error_components'])
    errors['odd_left'] = st(remainder, 180)
    ck(len(errors) == 20, 'all_twenty_allowances_present')
    for k, v in old['error_components'].items():
        ck(arb(errors[k]) > 0, 'all_allowances_positive')
        if k != 'odd_left': ck(errors[k] == v, 'other_nineteen_strings_byte_unchanged')
    ck(errors['source'] == old['error_components']['source'] and old['K_bits'] == 496 and old['B_bits'] == 512, 'new_K496_B512_source_allowance_retained')
    # Keep the predecessor's outward serialized finite carrier in the expression.
    ctx.prec = 60000
    added = arb(st(added))
    finite = arb(old['finite_grid'])+added
    finite_encoded = st(finite)
    finite_saved = arb(finite_encoded)
    ck(finite_saved.contains(finite) and finite_saved.rad() >= arb(old['finite_grid']).rad(), 'entire_inherited_finite_radius_preserved')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite_saved + arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'complete_refined_source_nested')
    dependencies = ('r519/input.json','r657/refined_source.json','r657/next_coset_proposal.json','r630/recover_carrier.py','r501/review/scalar_flatten.py','r563/denominator_discrepancy.py')
    out = {'scope':'conditional historical full-K488 first-odd coset acquisition',
           'program_sha256':sha(Path(__file__)), 'input_sha256':FIXED,
           'previous_source_sha256':sha(ROOT/'r657/refined_source.json'),
           'dependency_sha256':{p:sha(ROOT/p) for p in dependencies},
           'bits':3072, 'actual_integrand_K_bits':488, 'K_bits':496, 'B_bits':512,
           'first_j':-122862, 'last_j':-121346, 'j_step':4, 'new_signed_nodes':380,
           'coordinate_spacing':'1/360', 'weight':'1/360', 'nodes':rows,
           'signed_added_block':st(added), 'increment_arithmetic_radius':st(added.rad(),180),
           'old_odd_left_debit':old['error_components']['odd_left'], 'complete_remaining_coset_tail':st(remainder,180),
           'finite_grid':finite_encoded, 'raw_finite_radius':st(finite.rad(),180),
           'serialized_finite_radius':st(finite_saved.rad(),180),
           'error_components':errors, 'analytic_radius':st(analytic,180), 'complete_source':st(complete),
           'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
           'old_coarse_complete_source_unioned_into_fine':False,
           'full_infinite_source_tail_retained':True, 'fixed_T0_changed':False, 'literal_N_changed':False,
           'physical_realization_verified':False, 'original_pair_excluded':False,
           'Lean_acceptance_claimed':False, 'verified_metric_delta':0,
           'assertions':dict(CHECKS), 'total_assertions':sum(CHECKS.values()), 'seconds':time.perf_counter()-started}
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    # Reuse the existing literal physical consumer, changing its output directory only.
    consumer = load('coset658_physical_consumer', 'r657/source_increment.py')
    consumer.HERE = HERE
    consumer.COUNT = CHECKS
    consumer.consume(out)
    parent = read('r658/fixed_parent_level.json')
    parent['consumer_program_sha256'] = parent.pop('program_sha256')
    parent['adapter_program_sha256'] = sha(Path(__file__))
    (HERE/'fixed_parent_level.json').write_text(json.dumps(parent,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('new_signed_nodes','signed_added_block','complete_remaining_coset_tail','serialized_finite_radius','analytic_radius','total_assertions','seconds')},indent=2),flush=True)

if __name__ == '__main__': main()
