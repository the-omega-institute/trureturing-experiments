"""Independent K480-to-K488 acquisition and complete physical consumer.

Finite directed checks preserve the original inputs and all error obligations.
Infinite reconstruction and Lean/kernel acceptance remain unverified.
Requires Python >=3.12 and python-flint 0.8.0.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import hashlib
import json
import math
import sys
import time

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
OLD = 'b23d762dc311ebd18ffe86b487190e805b5020c4b1513c2e32b040cc6b2d3536'


def ck(x, label):
    assert x, label
    COUNT[label] += 1


def read(p):
    return json.loads((ROOT/p).read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator


def st(x, n=650):
    return x.str(n, more=True)


def load(name, p):
    s = spec_from_file_location(name, ROOT/p)
    m = module_from_spec(s)
    s.loader.exec_module(m)
    return m


def ceil_dyadic(q):
    scale = 2**160
    return Q((q.numerator*scale+q.denominator-1)//q.denominator, scale)


@cache
def budget(x, length):
    """Exact independently coded finite original-prefix allowance."""
    assert 1 <= length < x.denominator
    digits, denoms = [], [1]
    a, s, previous, current = x.numerator, x.denominator, 0, 1
    while a:
        digit, rem = divmod(s, a)
        digits.append(digit)
        previous, current = current, digit*current+previous
        denoms.append(current)
        a, s = rem, a
    stop = next(i for i, q in enumerate(denoms) if q > length)
    c2 = ceil_dyadic(Q(length, 6*x.denominator**2))
    c3 = Q(0)
    for i in range(stop):
        q, following = denoms[i:i+2]
        copies = min(digits[i]-(i == 0), length//q)
        deviation = Q(q*q//4, q*following)
        c2 += copies*ceil_dyadic(Q(1, 6*q)+deviation)
        c3 += copies*ceil_dyadic(Q(1, 8*q*q)+deviation/2)
    return c2, c3


def small():
    ctx.prec = 1024
    jets = load('r641_ind_small_jet', 'r501/flattened_laplace.py')
    def bern(x, k):
        x -= math.floor(x)
        return x*x-x+Q(1, 6) if k == 2 else x**3-Q(3, 2)*x*x+x/2
    for den in range(4, 19):
        for num in sorted({1, den//2, den-1}):
            if math.gcd(num, den) != 1:
                continue
            phase = Q(num, den)
            old, new = max(1, den//4), den-1
            C2, C3 = map(ab, budget(phase, new))
            mu, n0 = arb(1)/(6*den**2), arb(old+1)
            ev = {k: jets.Evaluator(k+1, num, den) for k in (old, new)}
            for aq in (Q(-1), Q(-1, 7)):
                a, h = ab(aq), arb(1)/3
                coeff = C2+mu*(new-old)/2+abs(a)*C3/(3*n0)
                J, M = 6, 7
                T = (J*h).exp()
                tail = coeff*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
                ck(n0*T > 3, 'small_complete_monotone_domain')
                total = arb(0)
                for j in range(J+1, J+13):
                    t = (j*h).exp()
                    direct = t**3/2*sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))-a*ab(bern(n*phase, 3))/3)
                                for n in range(old+1, new+1)), arb(0))
                    found = t**3/2*(jets.extract(ev[new].flattened(t), a)-jets.extract(ev[old].flattened(t), a))
                    ck(found.overlaps(direct), 'literal_finite_difference_sevenjet')
                    ck(abs(direct) < coeff*n0*t**3*(-n0*t).exp(), 'complete_pointwise_majorant')
                    total += h*abs(direct)
                ck(total < tail, 'complete_right_tail_with_terminal_Abel_and_mean')
                T = (-M*h).exp()
                left = mu*T/2+C2*T*T/(2*arb(1).exp())+abs(a)*C3*T**3/18
                total = arb(0)
                for j in range(-M-35, -M):
                    t = (j*h).exp()
                    direct = t**3/2*sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))-a*ab(bern(n*phase, 3))/3)
                                    for n in range(1, new+1)), arb(0))
                    total += h*abs(direct)
                ck(total < left, 'complete_left_discrete_grid_bound')


def acquire():
    ctx.prec = 3072
    started = time.perf_counter()
    inp, old = read('r519/input.json'), read('r640/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED, 'original_input_binding')
    ck(sha(ROOT/'r640/refined_source.json') == OLD, 'actual_complete_old_source_binding')
    ck((old['K_bits'], old['B_bits'], old['left'], old['right'], old['h']) == (480, 496, 29845, 588, '1/90'), 'unchanged_old_grid')
    A, S = int(inp['A']), int(inp['S'])
    phase = Q(A, S)
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == phase and aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))) and abs(aq) < 1, 'unchanged_physical_phase_and_moving_coefficient')
    Kold, K, B, M0 = 2**480, 2**488, 2**504, 29845
    c2, c3 = map(ab, budget(phase, K))
    bc2, bc3 = map(ab, budget(phase, B))
    gc2, gc3 = map(ab, budget(phase, S-1))
    a, h, mu = ab(aq), arb(1)/90, arb(1)/(6*arb(S)**2)
    n0 = arb(Kold+1)
    def left(M):
        T = (-M*h).exp()
        return mu*T/2+c2*T*T/(2*arb(1).exp())+abs(a)*c3*T**3/18
    def tail(j):
        T = (j*h).exp()
        return (c2+mu*(K-Kold)/2+abs(a)*c3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
    M = M0
    while not left(M) < arb('1e-290'):
        M += 1
    J = -M0
    while not n0*(J*h).exp() > 3 or not tail(J) < arb('1e-291'):
        J += 1
    ck(left(M) < arb('1e-290') < left(M-1), 'minimal_complete_new_left')
    ck(n0*(J*h).exp() > 3 and tail(J) < arb('1e-291') < tail(J-1), 'minimal_complete_increment_tail')
    print(json.dumps({'independent_plan': {'left': M, 'last_j': J, 'left_nodes': M-M0, 'difference_nodes': J+M0+1}}), flush=True)
    jet = load('r641_ind_native_jet', 'r501/flattened_laplace.py')
    ev = {bits: jet.Evaluator(2**bits+1, A, S) for bits in (480, 488)}
    rows, totals = [], {}
    for kind, js in (('left', range(-M, -M0)), ('increment', range(-M0, J+1))):
        subtotal = arb(0)
        for j in js:
            t = (j*h).exp()
            value = jet.extract(ev[488].flattened(t), a)
            if kind == 'increment':
                value -= jet.extract(ev[480].flattened(t), a)
            value *= t**3/2
            ck(value.is_finite() and value.rad() < arb('1e-500'), 'actual_signed_sevenjet_node')
            encoded = st(value)
            ck(arb(encoded).contains(value), 'outward_native_node_encoding')
            rows.append({'kind': kind, 'j': j, 'value': encoded})
            subtotal += value
        totals[kind] = st(h*subtotal)
        print(json.dumps({'part': kind, 'nodes': len(js), 'seconds': time.perf_counter()-started}), flush=True)
    ck(len(rows) == len({(r['kind'], r['j']) for r in rows}), 'disjoint_original_grid_partition')
    source_tail = mu/K+2*bc2/(K+1)**2+2*gc2/(B+1)**2+abs(a)/3*(2*bc3/(K+1)**3+2*gc3/(B+1)**3)
    errors = dict(old['error_components'])
    ck(len(errors) == 15 and all(arb(v) > 0 for v in errors.values()), 'all_fifteen_original_positive_debits')
    errors['left'] = st(left(M), 180)
    errors['source'] = st(source_tail, 180)
    errors['omitted_r641_cutoff_increment'] = st(tail(J), 180)
    for key, val in old['error_components'].items():
        if key not in ('left', 'source'):
            ck(errors[key] == val, 'all_thirteen_untargeted_debits_byte_exact')
    ck(len(errors) == 16 and all(arb(v) > 0 for v in errors.values()), 'all_sixteen_complete_positive_debits')
    correction = sum((arb(v) for v in totals.values()), arb(0))
    finite = arb(old['finite_grid'])+correction
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'new_complete_source_nested')
    ck(finite.rad() >= arb(old['raw_finite_radius']), 'inherited_finite_radius_kept')
    return {'input_sha256': FIXED, 'old_source_sha256': OLD,
        'K_bits': 488, 'B_bits': 504, 'left': M, 'old_left': M0,
        'last_j': J, 'selected_nodes': rows, 'parts': totals,
        'correction': st(correction), 'finite_grid': st(finite),
        'raw_finite_radius': st(finite.rad(), 180),
        'error_components': errors, 'analytic_radius': st(analytic, 180),
        'complete_source': st(complete),
        'source_prefix_budget_bits': 504, 'source_interval_prefix_factor': 2,
        'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
        'left_previous_node_bound': st(left(M-1), 180),
        'increment_previous_node_bound': st(tail(J-1), 180),
        'positive_mean_coefficient': st(mu*(K-Kold)/2, 180),
        'seconds': time.perf_counter()-started}


def consume(src):
    ctx.prec = 60000
    inp, sm, phy, native = [read(p) for p in ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json')]
    c = native['centers'][-1]
    q, q0 = int(c['q']), int(c['qprev'])
    u0 = int(Q(*map(int, c['r']))*q)
    u1 = (u0*q0+1)//q
    B, P = 5*q+q0, 5*u0+u1
    D4, P4 = 180*q+37*q0, 180*u0+37*u1
    D5, P5 = 467*q+96*q0, 467*u0+96*u1
    p, D = 16885*u0+3471*u1, 16885*q+3471*q0
    inv, parent = 11101*q+2282*q0, Q(p, D)
    ck(u1*q-u0*q0 == 1 and P5*D4-P4*D5 == 1, 'exact_positive_physical_chart')
    ck(p == 35*P5+3*P4 and D == 35*D5+3*D4 and p*inv % D == 1, 'actual_parent_and_inverse')
    ck(parent == (u0+u1*Q(3471, 16885))/(q+q0*Q(3471, 16885)), 'same_literal_parent')
    ck(len(str(D)) == 1460 and len(str(((1000*parent+1)/(2001*parent+2)).denominator)) == 4095, 'full_physical_denominators')
    phys = lambda s: Q(P5*s+P4, D5*s+D4)
    for i in range(1, 19):
        for sign in (-1, 1):
            eps = sign*Q(i, 100000)
            point = phys(Q(35, 3)+eps)
            d = D*D*(point-parent)
            ck(d == 9*eps/(1+Q(3*D5, D)*eps), 'exact_parent_displacement_both_sides')
            ck(Q(inv, D)+1/d == Q(2, 3)+1/(9*eps), 'exact_parent_reciprocal_phase')
    lo, hi = Q('11.52736364738718'), Q('11.90294261658792')
    for i in range(1, 18):
        for j in range(i+1, 20):
            r, s = lo+(hi-lo)*Q(i, 21), lo+(hi-lo)*Q(j, 21)
            gap = phys(s)-phys(r)
            ck(gap > 0 and s-r == gap*(D5*r+D4)*(D5*s+D4), 'full_physical_gap_identity')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1, 2) <= N*gap < 1, 'literal_original_N')
            ck(Q(1, 4*N*(s-r)) == Q(1, 4*N*gap*(D5*r+D4)*(D5*s+D4)), 'same_N_complete_returned_tail')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'same_original_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(), sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()), arb(0))
    source = (arb(src['finite_grid'])+arb(0, analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        d = ab(x-yc)
        ck(-1 < arb(sm['original_window_coordinate'])+Y*d < 1, 'unchanged_original_fixed_level_window')
        transport = abs(d)*(arb(31)/2-abs(d).log())
        return smooth-source+Y*d+arb(0, green)+arb(0, transport.upper()), transport
    value, transport = level(parent)
    c0 = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c0-1
    Kp = -2*arb(D).log()+c0+arb(2).log()+delta+1
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(delta < arb(1)/4 and Up+Kp > 1, 'complete_parent_window_domain')
    negative_log = -(-value).log() if value < 0 else None
    excluded = bool(value > 0 or (negative_log is not None and negative_log < window))
    fa, _ = level(Q(P, B))
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tl = (-fa.upper()-2*E2)*arb(B)**2/Y
    th = (-fa.lower()+2*E2)*arb(B)**2/Y
    bl, bh = ab(Q(q, B))+1/th, ab(Q(q, B))+1/tl
    vl, vh = 1/(bh-7), 1/(bl-7)
    wl, wh = 1/(vh-2), 1/(vl-2)
    Vl, Vh = 1/(wh-1), 1/(wl-1)
    Rl, Rh = 1/(Vh-1), 1/(Vl-1)
    Sl, Sh = 1/(Rh-2), 1/(Rl-2)
    oldband = read('r640/fixed_parent_level.json')['S_strip']
    ck(0 < tl < th and 7 < bl < bh < 8 and 2 < vl < vh < 3 and 1 < wl < wh < 2, 'all_original_cells_preserved')
    ck(Sl > arb(oldband[0]) and Sh < arb(oldband[1]), 'strictly_nested_same_S_band')
    if value > 0:
        ck(Sh < arb(35)/3, 'positive_level_lower_S_branch')
    if value < 0:
        ck(Sl > arb(35)/3, 'negative_level_upper_S_branch')
    return {'parent_native_w': '3471/16885', 'parent_S': '35/3',
        'level_bounds': [st(value.lower(), 180), st(value.upper(), 180)],
        'sign': 'positive' if value > 0 else 'negative' if value < 0 else 'unresolved',
        'S_band': [st(Sl.lower(), 180), st(Sh.upper(), 180)],
        'parent_straddle_log_window_lower': st(window.lower(), 180),
        'negative_log_inverse_upper': st(negative_log.upper(), 180) if negative_log is not None else None,
        'parent_endpoint_and_straddle_conditionally_excluded': excluded,
        'transport_allowance': st(transport, 180), 'Green_allowance': st(green, 180),
        'physical_denominator_digits': 1460, 'original_H_denominator_digits': 4095,
        'inherited_gap_log_lower': read('r639/twelve_integral_return.json')['necessary_gap_log_lower'],
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False, 'original_pair_excluded': False}


def main():
    small()
    source = acquire()
    consumer = consume(source)
    output = {'program_sha256': sha(Path(__file__)),
        'dependency_sha256': {p: sha(ROOT/p) for p in ('r501/flattened_laplace.py', 'r519/input.json', 'r640/refined_source.json', 'r640/fixed_parent_level.json', 'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json', 'r639/twelve_integral_return.json')},
        'source': source, 'consumer': consumer, 'assertions': dict(COUNT),
        'total_assertions': sum(COUNT.values()),
        'review_derived_and_executed_before_owner_read': True}
    (HERE/'independent_increment.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'consumer': consumer, 'total_assertions': output['total_assertions']}, indent=2), flush=True)


if __name__ == '__main__':
    main()
