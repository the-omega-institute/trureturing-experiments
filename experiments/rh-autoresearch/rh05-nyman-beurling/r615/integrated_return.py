"""Finite moving-cutoff controls for an integrated continued-fraction return.

Exact arithmetic and directed physical geometry support the written deduction.
They do not prove the primary integral reciprocity or certify Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()


def ck(value, label):
    assert value, label
    COUNT[label] += 1


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def harmonic(n):
    return sum((F(1, j) for j in range(1, n+1)), F(0))


def frac(x):
    return x-floor(x)


def bernoulli(x):
    x = frac(x)
    return x*x-x+F(1, 6)


def rotation(x, n):
    return sum(((2*frac(j*x)-1)/j for j in range(1, n+1)), F(0))


def primitive(w, q, qp, n, j):
    d = q+qp*w
    return -2/(qp*qp*d)+F(q, qp*qp)/d**2+F(2*j+1, 2*n*qp)/d**2


def one_integral(a, b, q, qp, n):
    cuts = sorted({a, b} | {F(j, n) for j in range(floor(n*a)+1, ceil(n*b))})
    answer = F(0)
    for left, right in zip(cuts, cuts[1:]):
        j = floor(n*(left+right)/2)
        ck(j <= n*(left+right)/2 < j+1, 'actual_floor_cell')
        answer += primitive(right, q, qp, n, j)-primitive(left, q, qp, n, j)
    return answer


def exact_controls():
    w, q, qp, n, j = sp.symbols('w q qp n j', positive=True)
    d = q+qp*w
    primitive_s = -2/(qp**2*d)+q/(qp**2*d**2)+(2*j+1)/(2*n*qp*d**2)
    ck(sp.cancel(sp.diff(primitive_s, w)-(2*w-(2*j+1)/n)/d**3) == 0,
       'signed_rational_cell_antiderivative')
    a, b = sp.symbols('a b', positive=True)
    da, db = q+qp*a, q+qp*b
    delta = (b-a)/(da*db)
    integral_weight = (da**-2-db**-2)/(2*qp)
    ck(sp.cancel(integral_weight/delta-(1/da+1/db)/2) == 0,
       'exact_mean_physical_beta')
    ck(sp.expand((w*w-w+sp.Rational(1, 6)-sp.Rational(1, 24))
                 -(w-sp.Rational(1, 2))**2+sp.Rational(1, 8)) == 0,
       'centered_B2_radius_one_eighth')
    cases = 0
    for qi, qpi in [(2, 1), (3, 2), (7, 3), (13, 8)]:
        for aa, bb in [(F(1, 7), F(2, 7)), (F(1, 5), F(1, 4)),
                       (F(1, 4), F(2, 5)), (F(3, 8), F(5, 8))]:
            dai, dbi = qi+qpi*aa, qi+qpi*bb
            gap = (bb-aa)/(dai*dbi)
            ni = ceil(1/(2*gap))
            ck(F(1, 2) <= ni*gap < 1, 'literal_original_N')
            M = floor(ni/dai)
            answer, active, endpoints = F(0), 0, []
            for m in range(1, M+1):
                cutoff = F(ni-m*qi, m*qpi)
                right = min(bb, cutoff)
                ck(m*dai <= ni, 'finite_terminal_bank_support')
                if right <= aa:
                    ck(right == aa, 'empty_moving_cutoff_endpoint')
                    continue
                active += 1
                term = one_integral(aa, right, qi, qpi, m)
                ck(abs(term) <= F(1, 4*m*m)/dai**3,
                   'centered_primitive_high_frequency_bound')
                totalweight = (dai**-2-(qi+qpi*right)**-2)/(2*qpi)
                ck(abs(term) <= totalweight/m, 'low_frequency_integral_bound')
                # Inclusion at any interior cell has the original height cutoff.
                for x in [aa, (aa+right)/2, right, bb]:
                    ck((m*(qi+qpi*x) <= ni) == (x <= cutoff),
                       'same_original_cutoff_not_child_reset')
                for v in range(ceil(m*aa), floor(m*bb)+1):
                    x = F(v, m)
                    if aa < x <= bb:
                        ck((qi*m+qpi*v <= ni) == (x <= cutoff),
                           'crossing_ray_and_terminal_cutoff_same_height')
                        endpoints.append(qi*m+qpi*v == ni)
                answer += term/gap
            meanbeta = (1/dai+1/dbi)/2
            for split in [1, 2, 3, 5, 11, ceil(1/(4*(bb-aa)))]:
                bound = meanbeta*harmonic(split)+dbi/(4*(bb-aa)*dai*dai*split)
                ck(abs(answer) <= bound, 'complete_split_bound')
            K = ceil(1/(4*(bb-aa)))
            ck(1/(4*(bb-aa)*K) <= 1, 'split_is_estimation_only')
            ck(abs(answer) <= meanbeta*harmonic(K)+dbi/dai**2,
               'complete_centered_tail_consumer')
            # beta J(tail)=J(physical), including both rational endpoints.
            for x in [aa, bb, (aa+bb)/2]:
                aa0, bb0 = x.numerator, x.denominator
                physicalQ = qi*bb0+qpi*aa0
                beta = 1/(qi+qpi*x)
                terminal = floor(ni*beta)
                Jtail = harmonic(terminal//bb0)/bb0
                Jphysical = harmonic(ni//physicalQ)/physicalQ
                ck(beta*Jtail == Jphysical, 'even_prefix_rational_J_cancellation')
            # Fundamental theorem for the original finite source, exact at endpoints.
            yy, zz = aa, bb
            integ = F(0)
            for m in range(1, ni+1):
                cuts = sorted({yy, zz} | {F(v, m) for v in range(floor(m*yy)+1, ceil(m*zz))})
                for left, right in zip(cuts, cuts[1:]):
                    k = floor(m*(left+right)/2)
                    integ += (right*right-left*left)-(2*k+1)*(right-left)/m
            direct = sum(((bernoulli(m*zz)-bernoulli(m*yy))/m**2
                          for m in range(1, ni+1)), F(0))
            ck(integ == direct, 'finite_chord_equals_same_interval_integral')
            cases += 1
    return {'cases': cases, 'signed_integrals_evaluated_exactly': True}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def physical_geometry():
    ctx.prec = 4096
    ab = lambda x: arb(x.numerator)/x.denominator
    inp_path, band_path = ROOT/'r519/input.json', ROOT/'r611/native_child.json'
    inp, band = json.loads(inp_path.read_text()), json.loads(band_path.read_text())
    ck(sha(inp_path) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_fixed_T0_input')
    center = band['centers'][-1]
    q, qp = int(center['q']), int(center['qprev'])
    r = F(*map(int, center['r']))
    lo, hi = [F(*map(int, row)) for row in band['original_root_band']]
    tail = lambda x: (1/(q*(x-r))-qp)/q
    u, v = tail(hi), tail(lo)
    a, b = 1/v, 1/u
    dmin, dmax = q+qp*a, q+qp*b
    ck(hi-lo == (b-a)/(dmin*dmax), 'unchanged_full_physical_denominators')
    ck(0 < a < b < 1 and b-a < F(1, 7), 'actual_tail_window')
    ck(dmax/dmin < F(9, 8) and dmin > 5, 'uniform_physical_weight_ratio')
    fraclo, frachi = lo-int(inp['chart_integer']), hi-int(inp['chart_integer'])
    digits = []
    while fraclo > 0:
        left, right = 1/frachi, 1/fraclo
        if floor(left) != floor(right):
            break
        digit = floor(left)
        digits.append(digit)
        fraclo, frachi = left-digit, right-digit
    budget = sum(digits)+len(digits)
    prefix = 4*len(digits)+sum(digits)
    ck(len(digits) == 2828 and sum(digits) == 32011 and prefix == 43323,
       'coarse_prefix_source_bound_recomputed')
    error = F(5, 2)*budget*(hi-lo)
    ck(error < 1, 'uniform_prefix_error_below_one')
    # Y>chart_integer: x=Y-alpha+O(1/Y), 0<alpha<1, Y>4,
    # and alpha>1/1000+1/2001>1/Y for this physical parent.
    # This bound is consumed conditionally on the inherited physical window.
    Ylower = int(inp['chart_integer'])
    new_lower = ab(dmin)*(arb(Ylower)-43326)
    prior = arb(band['complete_source_gap_barrier'][0])
    ck(new_lower > prior, 'conditional_gap_barrier_strictly_strengthens_saved_value')
    source = json.loads((ROOT/'r611/refined_source.json').read_text())
    ck(len(source['error_components']) == 14, 'all_fourteen_allowances_retained')
    ck(band['both_original_equations_and_literal_N_preserved']
       and not band['original_pair_exclusion_claimed'], 'original_pair_scope_unchanged')
    show = lambda x: x.str(75, more=True)
    return {'fixed_input_sha256': sha(inp_path), 'band_sha256': sha(band_path),
            'source_sha256': sha(ROOT/'r611/refined_source.json'),
            'stage': len(digits), 'coarse_prefix_bound': prefix,
            'common_prefix_inverse_budget': budget,
            'tail_width': show(ab(b-a)), 'dmin_over_q': show(ab(dmin/q)),
            'physical_weight_ratio': show(ab(dmax/dmin)),
            'conditional_log_inverse_gap_lower': show(new_lower),
            'prior_conditional_log_inverse_gap_lower': show(prior),
            'new_to_prior_ratio': show(new_lower/prior),
            'uniform_prefix_error': show(ab(error)),
            'root_existence_proved': False, 'original_pair_excluded': False,
            'actual_pair_or_N_acquired': False,
            'allowance_keys': list(source['error_components'])}


if __name__ == '__main__':
    finite = exact_controls()
    physical = physical_geometry()
    output = {'scope': 'finite exact and directed controls; written primary identities remain uncompiled',
              'program_sha256': sha(Path(__file__)), 'finite': finite, 'physical': physical,
              'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values()),
              'Lean_verification_claimed': False, 'verified_metric_delta': 0}
    (HERE/'integrated_return.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'total_assertions': output['total_assertions'], 'physical': physical}, indent=2))
