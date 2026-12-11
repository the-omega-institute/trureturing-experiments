"""Independent literal K488 two-coset acquisition.

Directed finite evidence; infinite source and physical AC realization remain
unverified. The owner round659 outputs are not read.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, math, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()

def ck(v, k):
    assert v, k
    COUNT[k] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, n=1000): return x.str(n, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def bern(u, k):
    return u*u-u+Q(1, 6) if k == 2 else u**3-Q(3, 2)*u*u+u/2

def main():
    start = time.perf_counter()
    ctx.prec = 4096
    inp, old = read('r519/input.json'), read('r658/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'fixed_original_input')
    ck(sha(ROOT/'r658/refined_source.json') == '29ca9881b508b4299eaa99ba833bbe47822cf19997e2b93536dd83c289e7bde5', 'fixed_complete_predecessor')
    A, S = int(inp['A']), int(inp['S'])
    phase = Q(A, S)
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    aa = ab(aq)
    ck(phase == yc % 1, 'actual_original_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))),
       'both_actual_moving_denominators')
    scalar = load('ind659_scalar', 'r501/review/scalar_flatten.py')
    jet = load('ind659_jet', 'r501/flattened_laplace.py')
    prefix = load('ind659_prefix', 'r632/review/independent_source.py')
    reference = load('ind659_reference', 'r563/denominator_discrepancy.py')
    for den in range(2, 15):
        for num in (1, den-1):
            for cutoff in (1, 6, 19, 37):
                for a in (Q(-1), Q(-1, 7)):
                    want = sum(((n*bern(Q((n*num)%den, den), 2)
                                 -a*bern(Q((n*num)%den, den), 3)/3)*Q(2, 3)**n
                                for n in range(1, cutoff+1)), Q(0))
                    got = scalar.scalar(num, den, cutoff+1, a,
                                        lambda c: Q(2, 3)**c, Q)
                    ck(got == want, 'exact_literal_scalar_controls')
    K = 2**488
    bb = prefix.budget(phase, K)
    rr = reference.budget(phase, K)
    ck(bb == (rr['C2'], rr['C3']), 'independent_prefix_budget_agreement')
    c2, c3 = map(ab, bb)
    mu = 1/(6*arb(S)**2)
    def left_tail(j):
        T = (arb(j)/360).exp()
        return (mu*T/2+c2*T*T/(2*arb(1).exp())+abs(aa)*c3*T**3/18)/2
    def right_tail(j):
        T = (arb(j)/360).exp()
        z = (-T).exp()
        return 5*z*(T*T+2*T+2)/(192*(1-z)**2)
    ck(abs(aa) < arb(3)/2, 'full_right_envelope_coefficient_domain')
    ck(arb(old['error_components']['second_odd_left']).contains(left_tail(-121835)),
       'old_actual_K488_second_odd_left_boundary')
    ck(arb(old['error_components']['odd_right']).contains(right_tail(2350)),
       'old_actual_K488_first_odd_right_boundary')
    banks = [('second_odd_left', list(range(-122985, -121836, 2)), left_tail(-122985)),
             ('odd_right', [2354], right_tail(2354))]
    rows, acc, parts = [], arb(0), {}
    ev = jet.Evaluator(K+1, A, S)
    for bank, indices, remaining in banks:
        part = arb(0)
        for index, j in enumerate(indices):
            T = (arb(j)/360).exp()
            got = scalar.scalar(A, S, K+1, aa,
                                lambda c: (-c*T).exp(), arb,
                                lambda c: (-c*T).expm1())
            value = got*T**3/720
            ck(value.is_finite() and value.rad() < arb('1e-950'),
               'actual_directed_full_K488_node')
            encoded = st(value)
            ck(arb(encoded).contains(value), 'outward_node_serialization')
            if index % 40 == 0 or j == indices[-1]:
                alternative = jet.extract(ev.nested(T), aa)*T**3/720
                ck(alternative.overlaps(value) and abs(alternative-value) < arb('1e-900'),
                   'separate_seven_jet_comparison')
            rows.append({'bank':bank, 'j': j, 'coordinate': str(Q(j, 360)),
                         'weight': '1/360', 'weighted_value': encoded})
            part += value
            if len(rows) % 100 == 0:
                print(json.dumps({'nodes': len(rows), 'seconds': time.perf_counter()-start}), flush=True)
        ck(abs(part)+remaining < arb(old['error_components'][bank]),
           'signed_bank_plus_complete_tail_nested_in_old_debit')
        parts[bank] = st(part)
        acc += part
    ck(len(rows) == 576 == len({(row['bank'],row['j']) for row in rows}), 'complete_requested_576_bank')
    ck(len(banks[0][1]) == 575 and banks[0][1][-1]+2 == -121835,
       'left_bank_complements_previous_boundary')
    ck(all(j % 2 == 1 for j in banks[0][1]), 'same_second_odd_coset')
    ck(banks[1][1] == [2354] and 2354-4 == 2350 and 2354%4 == 2,
       'right_bank_complements_previous_first_odd_boundary')
    ck(acc.rad() < arb('1e-950'), 'whole_bank_arithmetic_precision')
    ck(left_tail(-122985) < arb('1e-296') < left_tail(-122983), 'minimal_complete_left_tail_endpoint')
    ck(right_tail(2354) < arb('1e-296') < right_tail(2350), 'minimal_complete_right_tail_endpoint')
    # Second-odd grid mesh is twice its weight; integrate the whole
    # increasing envelope over following intervals, with density one half.
    for den in range(4, 16):
        for num in (1, den-1):
            ph = Q(num, den)
            for cutoff in (1, den-1):
                d2, d3 = map(ab, prefix.budget(ph, cutoff))
                mm = ab(Q(1, 6*den*den))
                a = ab(Q(-1, 7))
                j0 = -30
                t0 = (arb(j0)/12).exp()
                bound = (mm*t0/2+d2*t0*t0/(2*arb(1).exp())+abs(a)*d3*t0**3/18)/2
                partial = arb(0)
                for j in range(j0-240, j0, 2):
                    tt = (arb(j)/12).exp()
                    term = sum(((-n*tt).exp()*(n*ab(bern(Q((n*num)%den, den), 2))
                               -a*ab(bern(Q((n*num)%den, den), 3))/3)
                                for n in range(1, cutoff+1)), arb(0))
                    partial += tt**3*term/24
                ck(abs(partial) < bound, 'literal_strictly_omitted_coset_tail_controls')
    ctx.prec = 60000
    correction = arb(st(acc))
    errors = dict(old['error_components'])
    for bank, _, remaining in banks:
        errors[bank] = st(remaining, 180)
    ck(len(errors) == 20, 'all_twenty_allowances')
    for key, value in old['error_components'].items():
        ck(arb(errors[key]) > 0, 'all_twenty_positive')
        if key not in ('second_odd_left','odd_right'):
            ck(errors[key] == value, 'eighteen_other_strings_exact')
    ck(errors['source'] == old['error_components']['source'] and old['K_bits'] == 496 and old['B_bits'] == 512, 'new_K496_B512_source_unchanged')
    finite_raw = arb(old['finite_grid'])+correction
    encoded = st(finite_raw)
    finite = arb(encoded)
    ck(finite.contains(finite_raw), 'finite_carrier_outward')
    ck(finite.rad() >= arb(old['finite_grid']).rad(), 'inherited_full_finite_radius')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'new_complete_source_nested')
    src = {'input_sha256': old['input_sha256'],
           'previous_source_sha256': sha(ROOT/'r658/refined_source.json'),
           'K_bits': 496, 'B_bits': 512, 'actual_acquired_integrand_K_bits': 488,
           'finite_grid': encoded, 'error_components': errors,
           'analytic_radius': st(analytic, 180), 'complete_source': st(complete),
           'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
           'physical_realization_verified': False, 'original_pair_excluded': False,
           'Lean_acceptance_claimed': False}
    sm, phy, native = [read(p) for p in
                      ('r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json')]
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    u0 = int(Q(*map(int, cc['r']))*q)
    u1 = (u0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    d9, p9 = 39554*q+8131*q0, 39554*u0+8131*u1
    d10, p10 = 372871*q+76650*q0, 372871*u0+76650*u1
    d11, p11 = d10+d9, p10+p9
    ck(u1*q-u0*q0 == 1 and p11*d10-p10*d11 == 1,
       'actual_positive_physical_unimodular_chart')
    phys = lambda s: (p11*s+p10)/(d11*s+d10)
    parent = phys(Q(4, 3))
    w = Q(569074, 2768313)
    D, p, inv = 4*d11+3*d10, 4*p11+3*p10, d11+d10
    ck(parent == Q(p, D) == (u0+u1*w)/(q+q0*w), 'unchanged_original_parent')
    ck(p*inv % D == 1 and D == 2768313*q+569074*q0, 'full_physical_denominator_and_inverse')
    ck(len(str(D)) == 1462 and
       len(str(((1000*parent+1)/(2001*parent+2)).denominator)) == 4097,
       'full_original_H_denominator_sizes')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**4037
    ck(sm['smooth_floor_places'] == 4037, 'actual_smooth_floor')
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    physical_source = (finite+arb(0, analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx = ab(x-yc)
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1,
           'actual_original_fixed_T0_transport_window')
        return smooth-physical_source+Y*dx+arb(0, green)+\
               arb(0, (abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    value = level(parent)
    delta = 5*arb(D)/Y
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp = -2*arb(D).log()+c+arb(2).log()+delta+1
    window = up+(2*arb(D)).log()-(up+kp).log()
    ck(delta < arb(1)/4 and up+kp > 1, 'full_straddle_window_domain')
    excluded = bool((value > 0 or value < 0) and -(abs(value)/2).log() < window)
    fa = level(Q(5*u0+u1, B))
    qs = 4*q+q0
    E2 = 2*(2+arb(qs).log()+5/Y)/arb(qs)**2+8/arb(qs)**3+2/arb(qs)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse = lambda t: (10379-ab(3997+10379*H)*t)/(ab(4421+11480*H)*t-11480)
    sl, su = inverse(tlo), inverse(thi)
    ck(arb('1.30021645567910') < sl < su < arb('1.36383406229735'),
       'both_original_root_band_retained')
    if value > 0:
        ck(su < arb(4)/3, 'conditional_positive_parent_same_root_side')
    if value < 0:
        ck(sl > arb(4)/3, 'conditional_negative_parent_same_root_side')
    out = {'scope': 'independent finite coset acquisition; infinite physical source conditional',
           'program_sha256': sha(Path(__file__)),
           'dependency_sha256': {path: sha(ROOT/path) for path in
               ('r519/input.json', 'r658/refined_source.json', 'r501/review/scalar_flatten.py',
                'r501/flattened_laplace.py', 'r632/review/independent_source.py',
                'r563/denominator_discrepancy.py', 'r519/smooth.json',
                'r558/joint_supplier.json', 'r611/native_child.json',
                'r656/review/independent_twelfth.json')},
           'owner_r659_outputs_read': False, 'bits': 4096,
           'banks': [{'bank': b, 'first_j':js[0], 'last_j':js[-1], 'step_j':2 if b=='second_odd_left' else 4, 'nodes':len(js), 'signed_added_block':parts[b], 'remaining_tail':st(r,180)} for b,js,r in banks],
           'node_count': len(rows), 'nodes': rows, 'signed_added_block': st(acc),
           'new_complete_coset_tails': {b:st(r,180) for b,_,r in banks},
           'raw_finite_radius': st(finite_raw.rad(), 180),
           'serialized_finite_radius': st(finite.rad(), 180), 'source': src,
           'consumer': {'parent_native_w': str(w), 'parent_V12': '4/3',
               'parent_level_bounds': [st(value.lower(), 180), st(value.upper(), 180)],
               'parent_contains_zero': value.contains(0),
               'parent_sign': 1 if value > 0 else -1 if value < 0 else 0,
               'parent_straddle_excluded': excluded,
               'parent_straddle_log_window_lower': st(window.lower(), 180),
               'parent_straddle_log_magnitude_upper': st((-(abs(value)/2).log()).upper(), 180)
                   if value > 0 or value < 0 else None,
               'actual_V12_band': [st(sl.lower(), 180), st(su.upper(), 180)],
               'necessary_gap_log_lower': read('r656/review/independent_twelfth.json')['necessary_gap_log_lower'],
               'both_original_equations_retained': True, 'literal_N_changed': False,
               'fixed_T0_changed': False, 'all_original_denominators_retained': True,
               'physical_realization_verified': False, 'original_pair_excluded': False,
               'Lean_acceptance_claimed': False},
           'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values()),
           'seconds': time.perf_counter()-start}
    (HERE/'independent_joint.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({key: out[key] for key in ('node_count', 'signed_added_block',
          'new_complete_coset_tails', 'consumer', 'total_assertions', 'seconds')}, indent=2), flush=True)

if __name__ == '__main__':
    main()
