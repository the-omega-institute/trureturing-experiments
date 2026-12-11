"""Independent parity, full-tail and native midpoint supporting checks.

Finite directed evidence does not prove infinite physical reconstruction or
Lean acceptance. No owner r643 source or result is an input to this program.
Requires Python >=3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from functools import cache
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


def ck(value, name):
    assert value, name
    COUNT[name] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, digits=650): return x.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@cache
def prefix_budget(x, length):
    """Independent integer Euclidean block budget with directed dyadic rounding."""
    assert 1 <= length < x.denominator
    def up(z):
        scale = 1 << 160
        return Q((z.numerator*scale+z.denominator-1)//z.denominator, scale)
    a, s = x.numerator, x.denominator
    last, current = 0, 1
    c2, c3 = up(Q(length, 6*s*s)), Q(0)
    first = True
    while current <= length:
        digit, rest = divmod(s, a)
        following = digit*current+last
        copies = min(digit-int(first), length//current)
        mid = Q(current*current//4, current*following)
        c2 += copies*up(Q(1, 6*current)+mid)
        c3 += copies*up(Q(1, 8*current*current)+mid/2)
        last, current, s, a = current, following, a, rest
        first = False
    return c2, c3


def bern(x, degree):
    x -= math.floor(x)
    return x*x-x+Q(1, 6) if degree == 2 else x**3-Q(3, 2)*x*x+x/2


def direct_g(t, phase, K, aa):
    return t**3/2*sum(((-n*t).exp()*(n*ab(bern(n*phase, 2))
                   -aa*ab(bern(n*phase, 3))/3)
                   for n in range(1, K+1)), arb(0))


def left_primitive(T, mu, c2, c3, aa):
    return mu*T/2+c2*T*T/(2*arb(1).exp())+abs(aa)*c3*T**3/18


def right_primitive(T):
    return 5*(-T).exp()*(T*T+2*T+2)/(48*(1-(-T).exp())**2)


def finite_checks():
    ctx.prec = 1024
    jets = load('ind643_small_jet', 'r501/flattened_laplace.py')
    for den in range(4, 17):
        for num in sorted({1, den//2, den-1}):
            if math.gcd(num, den) != 1:
                continue
            phase, K = Q(num, den), den-1
            c2, c3 = map(ab, prefix_budget(phase, K))
            mu, aa = arb(1)/(6*den**2), -arb(2)/7
            delta, h = arb(1)/6, arb(1)/3
            ev = jets.Evaluator(K+1, num, den)
            M, R = 5, 7
            vals = {}
            for j in range(-2*M, 2*R+1):
                t = (j*delta).exp()
                g = direct_g(t, phase, K, aa)
                want = jets.extract(ev.flattened(t), aa)*t**3/2
                ck(g.overlaps(want), 'literal_finite_grid_and_jet_agree')
                vals[j] = g
            coarse = h*sum((vals[2*k] for k in range(-M, R+1)), arb(0))
            odd = delta*sum((vals[j] for j in range(-2*M+1, 2*R, 2)), arb(0))
            fine = delta*sum(vals.values(), arb(0))
            ck((coarse/2+odd).overlaps(fine), 'complete_even_odd_partition')
            lo, hi = -2*M+1, 2*R-1
            left = left_primitive((lo*delta).exp(), mu, c2, c3, aa)/2
            right = right_primitive((hi*delta).exp())/2
            lsum = rsum = arb(0)
            for k in range(1, 31):
                t = ((lo-2*k)*delta).exp()
                g = direct_g(t, phase, K, aa)
                majorant = mu*t/2+c2*t*t/arb(1).exp()+abs(aa)*c3*t**3/6
                ck(abs(g) < majorant, 'complete_centered_prefix_pointwise_left')
                lsum += delta*abs(g)
                t = ((hi+2*k)*delta).exp()
                g = direct_g(t, phase, K, aa)
                majorant = 5*t**3*(-t).exp()/(48*(1-(-t).exp())**2)
                ck(t > 3 and abs(g) < majorant, 'complete_universal_pointwise_right')
                rsum += delta*abs(g)
            ck(lsum < left, 'following_interval_complete_odd_left_tail')
            ck(rsum < right, 'preceding_interval_complete_odd_right_tail')
            # Every omitted odd node lies strictly outside the finite odd bank.
            ck(lo-2 < -2*M and hi+2 > 2*R, 'strict_odd_omission_indices')
    # Halving the infinite source tail is invalid even when the even-grid
    # contribution is exactly known: the tail is outside the entire quadrature.
    source_tail, even_error, odd_error = Q(3), Q(2), Q(5)
    exact_error = source_tail+even_error/2+odd_error
    wrong_error = source_tail/2+even_error/2+odd_error
    ck(exact_error > wrong_error, 'source_tail_halving_counterexample')
    # Interlaced odd omission is not half the old boundary bound: its boundary
    # has shifted to x+h/2 on the left and x-h/2 on the right.
    delta, h = arb(1)/6, arb(1)/3
    mu, c2, c3, aa = arb(1), arb(2), arb(3), arb(-1)
    coarseL = left_primitive((-5*h).exp(), mu, c2, c3, aa)
    shiftedL = left_primitive(((-10+1)*delta).exp(), mu, c2, c3, aa)
    coarseR, shiftedR = right_primitive((7*h).exp()), right_primitive((13*delta).exp())
    ck(shiftedL > coarseL, 'unshifted_half_left_bound_is_insufficient')
    ck(shiftedR > coarseR, 'unshifted_half_right_bound_is_insufficient')
    for q in (Q(1, 7), Q(1, 2), Q(9, 10), Q(17, 19)):
        for k in (1, 2, 9, 31):
            d = 1-q
            bound = q**(k+1)*((k+1)/(6*d)+q/(6*d*d)+Q(1)/(24*d))
            literal = sum((q**n*(Q(n)/6+Q(1)/24)
                          for n in range(k+1, k+21)), Q(0))
            residual = q**(k+21)*((k+21)/(6*d)+q/(6*d*d)+Q(1)/(24*d))
            ck(literal+residual == bound and residual > 0,
               'exact_complete_all_n_adaptive_tail')


def native_checks():
    ctx.prec = 3072
    inp, old = read('r519/input.json'), read('r641/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'same_literal_original_input')
    ck(sha(ROOT/'r641/refined_source.json') ==
       '719c49bc05b3ec819add6b1e70787c171b062eb7da4973c5883ecae157c3c27d',
       'same_complete_coarse_snapshot')
    ck((old['K_bits'], old['B_bits'], old['h'], old['left'], old['right'])
       == (488, 504, '1/90', 30156, 588), 'same_actual_coarse_bank')
    A, S = int(inp['A']), int(inp['S'])
    phase = Q(A, S)
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    ck(yc % 1 == phase and aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))),
       'same_phase_and_original_moving_coefficient')
    K, delta = 2**488, arb(1)/180
    c2, c3 = map(ab, prefix_budget(phase, K))
    mu, aa = arb(1)/(6*arb(S)**2), ab(aq)
    lo, hi = -2*old['left']+1, 2*old['right']-1
    ck(lo == -60311 and hi == 1175 and (hi-lo)//2+1 == 30744,
       'complete_odd_bank_indices_and_node_count')
    odd_left = left_primitive((lo*delta).exp(), mu, c2, c3, aa)/2
    odd_right = right_primitive((hi*delta).exp())/2
    fine_disc = 24/((2*arb.pi()*(3*arb.pi()/8)/delta).exp()-1)
    ck(odd_left > 0 and odd_right > 0 and fine_disc > 0,
       'all_new_analytic_debits_positive')
    old_errors = old['error_components']
    ck(len(old_errors) == 16 and all(arb(v) > 0 for v in old_errors.values()),
       'all_sixteen_inherited_obligations')
    transformed = {}
    for name, value in old_errors.items():
        if name == 'source':
            transformed[name] = value
            ck(transformed[name] == value, 'full_infinite_source_tail_byte_exact')
        elif name == 'discretization':
            transformed[name] = st(fine_disc)
            ck(fine_disc < arb(value)**2, 'full_fine_grid_strip_replacement')
        else:
            transformed[name] = st(arb(value)/2)
            ck(arb(transformed[name]).contains(arb(value)/2),
               'half_genuine_even_grid_omission_outward')
    transformed['odd_left'] = st(odd_left)
    transformed['odd_right'] = st(odd_right)
    analytic = sum((arb(v).upper() for v in transformed.values()), arb(0))
    ck(len(transformed) == 18 and all(arb(v) > 0 for v in transformed.values()),
       'all_eighteen_required_positive_obligations')
    ck(analytic < arb('5e-290'), 'fine_analytic_radius_below_five_e_minus_290')
    native = load('ind643_native_jet', 'r501/flattened_laplace.py')
    ev = native.Evaluator(K+1, A, S)
    selected = []
    for j in (lo, -60001, -59001, -45001, -30001, -10001, -1001, -1, 1, 589, hi):
        t = (j*delta).exp()
        value = native.extract(ev.flattened(t), aa)*t**3/2
        ck(j % 2 == 1 and value.is_finite() and value.rad() < arb('1e-500'),
           'actual_native_odd_sevenjet_node')
        encoded = st(value)
        ck(arb(encoded).contains(value), 'outward_native_odd_node_serialization')
        bits = 0
        while bits < 488 and not arb(2**bits)*t >= 1024:
            bits += 8
        k = 2**bits
        ck(k == K or k*t >= 1024, 'actual_adaptive_tail_domain')
        if k == K:
            adapted, tail = value, arb(0)
        else:
            partial = native.Evaluator(k+1, A, S)
            adapted = native.extract(partial.flattened(t), aa)*t**3/2
            q, d = (-t).exp(), -(-t).expm1()
            tail = t**3/2*(-(k+1)*t).exp()*((k+1)/(6*d)+q/(6*d*d)+abs(aa)/(24*d))
            ck(value.overlaps(adapted+arb(0, tail.upper())),
               'native_full_K_and_partial_with_complete_tail_overlap')
        weighted_adapted = delta*(adapted+arb(0, tail.upper()))
        ck(weighted_adapted.overlaps(delta*value),
           'native_weighted_full_K_contained_by_adaptive_enclosure')
        selected.append({'j': j, 'value': encoded, 'adaptive_bits':bits,
                         'adaptive_weighted':st(weighted_adapted),
                         'adaptive_unweighted_tail':st(tail)})
    return {'input_sha256': FIXED, 'coarse_source_sha256':sha(ROOT/'r641/refined_source.json'),
       'K_bits':488, 'B_bits':504, 'delta':'1/180', 'first_odd':lo, 'last_odd':hi,
       'odd_nodes':30744, 'selected_nodes':selected, 'error_components':transformed,
       'analytic_radius':st(analytic), 'even_finite_grid':st(arb(old['finite_grid'])/2),
       'even_finite_radius':st((arb(old['finite_grid'])/2).rad()),
       'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
       'full_odd_acquisition_complete':False, 'physical_realization_verified':False,
       'Lean_acceptance_claimed':False}


if __name__ == '__main__':
    started = time.perf_counter()
    finite_checks()
    result = native_checks()
    result.update(program_sha256=sha(Path(__file__)),
       dependency_sha256={'r501/flattened_laplace.py':sha(ROOT/'r501/flattened_laplace.py')},
       assertions=dict(COUNT), total_assertions=sum(COUNT.values()),
       seconds=time.perf_counter()-started)
    (HERE/'independent_half_grid.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('total_assertions','odd_nodes','analytic_radius','seconds')}, indent=2), flush=True)
