"""Acquire two historical K488 cosets with complete inherited uncertainty.

Arb finite execution evidence; infinite source and physical realization are
unverified. No original-pair exclusion or Lean acceptance is certified.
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
PREVIOUS = '29ca9881b508b4299eaa99ba833bbe47822cf19997e2b93536dd83c289e7bde5'

def ck(v, label):
    assert v, label
    CHECKS[label] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, digits=1000): return x.str(digits, more=True)
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def main():
    started = time.perf_counter()
    ctx.prec = 3072
    inp, old, proposal = map(read, ('r519/input.json', 'r658/refined_source.json',
                                   'r658/next_joint_proposal.json'))
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED, 'fixed_original_input')
    ck(sha(ROOT/'r658/refined_source.json') == proposal['source_sha256'] == PREVIOUS,
       'fixed_complete_predecessor')
    banks = [('second_odd_left', -122985, -121837, 2, 575),
             ('odd_right', 2354, 2354, 4, 1)]
    ck([(b['replace_only'], b['first_j'], b['last_j'], b['step'], b['nodes'])
        for b in proposal['banks']] == banks, 'exact_joint_proposed_banks')
    A, S = int(inp['A']), int(inp['S'])
    phase, yc = Q(A, S), Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(phase == yc % 1, 'literal_original_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'both_full_moving_denominators')
    ck(abs(aq) < Q(3,2), 'actual_right_envelope_coefficient_domain')
    paired = load('joint659_paired', 'r630/recover_carrier.py')
    for den in range(2, 10):
        for num in (1, den-1):
            for cutoff in (3, 9, 25):
                a = ab(Q(-2,7)); T = arb(2)/3
                ev = paired.Paired(num, den, cutoff+1, a)
                literal = arb(0)
                for n in range(1, cutoff+1):
                    u = ab(Q((n*num) % den, den))
                    literal += (-n*T).exp()*(n*(u*u-u+ab(Q(1,6)))
                        -a*(u**3-ab(Q(3,2))*u*u+u/2)/3)
                ck(ev.value(T).overlaps(literal) and abs(ev.value(T)-literal) < arb('1e-800'),
                   'literal_small_finite_B2_B3_controls')
    ev = paired.Paired(A, S, 2**488+1, ab(aq))
    rows, added, increments = [], arb(0), {}
    for key, first, last, step, count in banks:
        acc = arb(0)
        for j in range(first, last+1, step):
            T = (arb(j)/360).exp()
            value = ev.value(T)*T**3/720
            ck(value.is_finite() and value.rad() < arb('1e-650'), 'directed_weighted_full_K488_node')
            encoded = st(value)
            ck(arb(encoded).contains(value), 'outward_node_serialization')
            rows.append({'bank':key, 'j':j, 'coordinate':str(Q(j,360)),
                         'weight':'1/360', 'weighted_value':encoded})
            acc += value
            if len(rows) % 100 == 0:
                print(json.dumps({'acquired':len(rows),'seconds':time.perf_counter()-started}),flush=True)
        ck(len([r for r in rows if r['bank'] == key]) == count, 'complete_requested_bank')
        increments[key] = st(acc)
        added += acc
    ck(len(rows) == 576 == len({r['j'] for r in rows}), 'all_576_actual_nodes_unique')
    ck(all(r['j'] % 2 == 1 if r['bank'] == 'second_odd_left' else r['j'] % 4 == 2
           for r in rows), 'historical_cosets_preserved')
    ck(added.rad() < arb('1e-650'), 'signed_sum_precision')
    prefix = load('joint659_prefix', 'r563/denominator_discrepancy.py')
    budget = prefix.budget(phase, 2**488)
    c2, c3 = ab(budget['C2']), ab(budget['C3'])
    mu = 1/(6*arb(S)**2)
    def left(j):
        T = (arb(j)/360).exp()
        return (mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(aq))*c3*T**3/18)/2
    def right(j):
        T = (arb(j)/360).exp()
        ck(T > 3, 'complete_decreasing_right_envelope_domain')
        return 5*(-T).exp()*(T*T+2*T+2)/(192*(1-(-T).exp())**2)
    tails = {'second_odd_left':left(-122985), 'odd_right':right(2354)}
    ck(arb(old['error_components']['second_odd_left']).contains(left(-121835)), 'old_second_odd_left_boundary')
    ck(arb(old['error_components']['odd_right']).contains(right(2350)), 'old_first_odd_right_boundary')
    for key, tail in tails.items():
        ck(tail < arb('1e-296'), 'complete_strictly_omitted_tail_below_target')
        ck(arb(proposal['banks'][0 if key == 'second_odd_left' else 1]['complete_tail']).overlaps(tail),
           'previous_proposed_complete_tail_agrees')
        ck(abs(arb(increments[key]))+tail < arb(old['error_components'][key]),
           'signed_bank_plus_complete_tail_nested_in_previous_debit')
    errors = dict(old['error_components'])
    errors.update({k:st(v,180) for k,v in tails.items()})
    ck(len(errors) == 20, 'all_twenty_allowances_present')
    for k,v in old['error_components'].items():
        ck(arb(errors[k]) > 0, 'all_allowances_positive')
        if k not in tails: ck(errors[k] == v, 'other_eighteen_strings_byte_unchanged')
    ck(errors['source'] == old['error_components']['source'] and
       old['K_bits'] == 496 and old['B_bits'] == 512, 'K496_B512_source_allowance_retained')
    ctx.prec = 60000
    added = arb(st(added))
    finite = arb(old['finite_grid'])+added
    finite_encoded = st(finite)
    finite_saved = arb(finite_encoded)
    ck(finite_saved.contains(finite) and finite_saved.rad() >= arb(old['finite_grid']).rad(),
       'entire_inherited_finite_radius_preserved')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite_saved+arb(0,analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'complete_refined_source_nested')
    dependencies = ('r519/input.json','r658/refined_source.json','r658/next_joint_proposal.json',
        'r630/recover_carrier.py','r501/review/scalar_flatten.py','r563/denominator_discrepancy.py')
    out = {'scope':'conditional historical full-K488 two-coset acquisition',
        'program_sha256':sha(Path(__file__)), 'input_sha256':FIXED,
        'previous_source_sha256':PREVIOUS, 'dependency_sha256':{p:sha(ROOT/p) for p in dependencies},
        'bits':3072, 'actual_integrand_K_bits':488, 'K_bits':496, 'B_bits':512,
        'banks':[{'replace_only':k,'first_j':f,'last_j':l,'j_step':s,'nodes':n} for k,f,l,s,n in banks],
        'new_signed_nodes':576, 'coordinate_spacing':'1/360', 'weight':'1/360', 'nodes':rows,
        'signed_added_blocks':increments, 'signed_added_block':st(added),
        'increment_arithmetic_radius':st(added.rad(),180),
        'complete_remaining_tails':{k:st(v,180) for k,v in tails.items()},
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
    consumer = load('joint659_physical_consumer', 'r657/source_increment.py')
    consumer.HERE = HERE
    consumer.COUNT = CHECKS
    consumer.consume(out)
    parent = read('r659/fixed_parent_level.json')
    parent['consumer_program_sha256'] = parent.pop('program_sha256')
    parent['adapter_program_sha256'] = sha(Path(__file__))
    parent.pop('other_nineteen_strings_unchanged')
    parent['other_eighteen_strings_unchanged'] = True
    (HERE/'fixed_parent_level.json').write_text(json.dumps(parent,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('new_signed_nodes','signed_added_blocks',
        'complete_remaining_tails','serialized_finite_radius','analytic_radius','total_assertions','seconds')},indent=2),flush=True)

if __name__ == '__main__': main()
