"""Independent fixed-parent level controls with nested Euclidean evaluation.

Python >= 3.12 and python-flint. The source evaluator and discrepancy
budgets are inherited shared dependencies; this independently implements
the acquisition, summation, error transport and fixed-parent checks.
No infinite identity, physical supplier or Lean acceptance is proved here.
"""
from collections import Counter
from fractions import Fraction as Rat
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
COUNTS = Counter()


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(value):
    value = Rat(value)
    return arb(value.numerator)/value.denominator


def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def pair(value):
    return [str(value.numerator), str(value.denominator)]


def text(value, places=200):
    return value.str(places, more=True)


def geometry_controls():
    # The sign argument only needs rho >= 2, with no upper ratio bound.
    ctx.prec = 256
    M = arb.pi()**2/48
    check(M < ball(Rat(5, 24)), 'centered_source_constant')
    cap = Rat(1, 34)+Rat(1, 8)+Rat(125, 867)
    check(cap < Rat(1, 3), 'uniform_sign_error_budget')
    for rho in [Rat(k, 8) for k in range(16, 401)]+[Rat(100), Rat(10**6)]:
        r = ball(rho)
        log_r = r.log()
        smooth = (1-1/r)/log_r
        reciprocal = (4-2/r**2)/log_r
        check(0 < smooth < 1, 'all_large_ratio_smooth_bound')
        check(0 < reciprocal < 8, 'all_large_ratio_reciprocal_bound')
        for Q in (5, 8, 19):
            d1 = Rat(5, 17*Q*Q)
            d2 = d1/rho
            gap = d1-d2
            mu = ball(d1*d2/gap)*log_r/Q
            rhs = ball(d1*d2)/2 + ball(d2)/(8*Q)
            rhs += 4*M*Q**3*ball(d1*d2*(d1+d2))
            rhs += 2*M*Q**3*ball(d1*d2**3/gap)
            formula = (ball(Q*d1/2)*(1-1/r)/log_r
                       +smooth/8+M*ball((Q*Q*d1)**2)*reciprocal)
            check((rhs/mu).overlaps(formula), 'relative_level_error_identity')
            check(rhs < mu/3, 'sign_for_arbitrarily_large_distance_ratio')

    # Full-window control matters: this model has |u'| < 3delta on the
    # root-to-root interval but an earlier steep ramp can force m > 0.
    # For d2=delta,d1=2delta,tau=4delta, both logarithmic terms equal
    # 2delta*log(2)/Q; u(d)=-m-2delta*log(2)/Q-d^2/2 there. Extend u
    # linearly to u(0)=0 on [0,delta]; that earlier slope is uncontrolled.
    for Q in (5, 17):
        delta = arb(1)/(100*Q*Q)
        m = arb(1)
        tau = 4*delta
        for d in (delta, 2*delta):
            u = -m-2*delta*arb(2).log()/Q-d*d/2
            value = m+d*(tau/d).log()/Q+d*d/2+u
            check(value.contains(0), 'dropping_parent_to_root_slope_allows_positive_level')
            check(d < 3*delta, 'partial_window_smooth_slope_is_small')
        check(3*Q*delta < arb(1)/16, 'partial_window_error_budget')
        check(2*Q*Q*delta < arb(5)/17, 'countermodel_comparable_radius')
        check(m > 0, 'countermodel_positive_parent_level')


def acquire():
    started = time.perf_counter()
    ctx.prec = 2816
    inp = read(ROOT/'r519/input.json')
    old = read(ROOT/'r611/refined_source.json')
    plan = read(ROOT/'r611/next_plan.json')
    fixed_sha = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    check(digest(ROOT/'r519/input.json') == fixed_sha == old['input_sha256'],
          'same_fixed_T0_input')
    check(plan['source_sha256'] == digest(ROOT/'r611/refined_source.json'),
          'prescribed_source_identity')
    check(plan['new_left'] == {'first': -29154, 'last': -29055, 'nodes': 100},
          'same_prescribed_hundred_nodes')
    check((old['K_bits'], old['B_bits'], old['left'], old['right'], old['h'])
          == (472, 488, 29054, 584, '1/90'), 'fixed_source_grid')
    A, S = int(inp['A']), int(inp['S'])
    yc = Rat(int(inp['y_num']), int(inp['y_den']))
    check(yc % 1 == Rat(A, S), 'exact_original_phase')
    coeff = Rat(int(inp['a_num']), int(inp['a_den']))
    check(coeff == -2*(1/(yc+Rat(1, 1000))+1/(yc+Rat(2, 2001))),
          'original_moving_coefficient')
    flat = load('review_r619_source', ROOT/'r501/flattened_laplace.py')
    disc = load('review_r619_budget', ROOT/'r563/denominator_discrepancy.py')
    evaluator = flat.Evaluator(2**472+1, A, S)
    rows = []
    weighted_terms = []
    for index in range(-29055, -29155, -1):
        t = (arb(index)/90).exp()
        value = flat.extract(evaluator.nested(t), ball(coeff))*t**3/180
        check(value.is_finite() and value.rad() < arb('1e-300'),
              'nested_source_node_arithmetic_radius')
        rows.append({'j': index, 'weighted_value': text(value, 700)})
        weighted_terms.append(value)
    check(len(rows) == 100 and len({row['j'] for row in rows}) == 100,
          'every_prescribed_node_exactly_once')
    # Pairwise summation differs from the owner's sequential flattened form.
    while len(weighted_terms) > 1:
        weighted_terms = [sum(weighted_terms[i:i+2], arb(0))
                          for i in range(0, len(weighted_terms), 2)]
    correction = weighted_terms[0]
    finite = arb(old['finite_grid'])+correction
    budget = disc.budget(Rat(A, S), 2**472)
    def left(M):
        t = (-arb(M)/90).exp()
        return (t/(12*arb(S)**2)
                +ball(budget['C2'])*t*t/(2*arb(1).exp())
                +abs(ball(coeff))*ball(budget['C3'])*t**3/18)
    check(left(29054).overlaps(arb(old['error_components']['left'])),
          'old_left_floor_reproduced')
    errors = dict(old['error_components'])
    errors['left'] = text(left(29154), 250)
    check(len(errors) == 14, 'all_fourteen_error_components')
    for key, value in errors.items():
        if key != 'left':
            check(value == old['error_components'][key],
                  'every_untargeted_allowance_verbatim')
        check(arb(value).overlaps(arb(plan['prospective_error_components'][key])),
              'prescribed_error_component')
    radius = sum((arb(value).upper() for value in errors.values()), arb(0))
    source = finite+arb(0, radius.upper())
    check(source.rad() < arb('1.271e-280'), 'forecast_complete_radius')
    check(arb(old['complete_source']).contains(source), 'nested_complete_source')
    return inp, old, yc, source, {
        'node_method': 'nested Euclidean descent, reverse index order, pairwise weighted summation',
        'bits': 2816, 'input_sha256': fixed_sha,
        'evaluator_sha256': digest(ROOT/'r501/flattened_laplace.py'),
        'budget_sha256': digest(ROOT/'r563/denominator_discrepancy.py'),
        'prior_source_sha256': digest(ROOT/'r611/refined_source.json'),
        'source_correction': text(correction), 'analytic_radius': text(radius),
        'finite_grid': text(finite, 700), 'complete_source': text(source, 700),
        'complete_source_radius': text(source.rad()), 'nodes': rows,
        'all_error_components': errors, 'seconds': time.perf_counter()-started,
        'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius']}


def parent_value(inp, old, yc, source):
    ctx.prec = 60000
    sm = read(ROOT/'r519/smooth.json')
    phys = read(ROOT/'r558/joint_supplier.json')['physical']
    band = read(ROOT/'r611/native_child.json')
    c = band['centers'][-1]
    check(c['stage'] == 2828 and c['epsilon'] == 1, 'same_even_chart')
    q, q0 = int(c['q']), int(c['qprev'])
    base = Rat(*map(int, c['r']))
    Q = 4*q+q0
    xi = base+Rat(1, q*Q)
    check(xi.denominator == Q, 'original_parent_primitive_denominator')
    check((xi.numerator*q) % Q == 1, 'same_modular_inverse_numerator')
    w = Rat(1000*xi.numerator+Q, 2001*xi.numerator+2*Q)
    check(w.denominator == 2001*xi.numerator+2*Q,
          'original_autocorrelation_argument_denominator')
    Y = arb(phys['fresh_Y_ball_absolute_precision_retained'])
    coordinate = arb(sm['original_window_coordinate'])
    low, high = [Rat(*map(int, row)) for row in band['original_root_band']]
    check(low < xi < high, 'fixed_parent_inside_old_containing_band')
    for x in (base, low, high, xi):
        check(abs(coordinate+Y*ball(x-yc)) < 1,
              'whole_original_transfer_interval_in_Wphys')
    check(Y > 80*Q, 'actual_smooth_error_budget')
    scale = 10**sm['smooth_floor_places']
    mid = arb(2*int(sm['smooth_floor'])+1)/(2*scale)
    smooth = mid+arb(0,(arb(1)/(2*scale)).upper())
    check(sm['input_sha256'] == old['input_sha256'], 'same_smooth_floor_input')
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    gap = abs(ball(xi-yc))
    transport = gap*(arb(31)/2-gap.log())
    value = smooth-source+arb(0, green)+Y*ball(xi-yc)+arb(0,transport.upper())
    check(value.lower() > 0, 'fixed_parent_signed_separation')
    check(value > arb('1e-280'), 'explicit_positive_level_margin')
    for k in (4, 5, 17, 100, 10**6):
        s = 4*k+1
        a = Rat(k, s)-Rat(1, 16*s*s)
        b = Rat(k, s)+Rat(1, 8*s)
        d1 = (Rat(1, 4)-a)/((q+q0*Rat(1, 4))*(q+q0*a))
        d2 = (Rat(1, 4)-b)/((q+q0*Rat(1, 4))*(q+q0*b))
        check(2 < d1/d2 < Rat(5, 2), 'actual_external_family_distance_ratio')
        check(Q*Q*d1 < Rat(5, s) <= Rat(5, 17),
              'actual_external_family_fixed_radius')
        check(base < xi-d1 < xi-d2 < xi,
              'entire_family_transfer_interval_covered')
        U = 4*Q*s*s-q0*(4*s+1)
        V = 2*Q*s-q0
        gap = d1-d2
        check(gap == Rat(8*s*(2*s+1), U*V), 'literal_original_gap_formula')
        reciprocal_gap = 1/(2*gap)
        literal_N = (reciprocal_gap.numerator+reciprocal_gap.denominator-1)//reciprocal_gap.denominator
        formula_N = (U*V+16*s*(2*s+1)-1)//(16*s*(2*s+1))
        check(literal_N == formula_N and Rat(1, 2) <= literal_N*gap < 1,
              'same_literal_original_N_and_endpoint_bounds')
    return {'xi': pair(xi), 'Q': str(Q), 'original_argument': pair(w),
            'mismatch': text(value), 'mismatch_lower': text(value.lower()),
            'mismatch_upper': text(value.upper()),
            'physical_transport_radius': text(transport), 'retained_green_radius': text(green),
            'positive_margin': True,
            'conditional_exclusion': 'same fixed parent; both roots left; distance ratio>=2; Q^2*d1<=5/17; whole window slope and inherited physical source suppliers',
            'all_original_pairs_excluded': False, 'Lean_acceptance': False}


if __name__ == '__main__':
    geometry_controls()
    inp, old, yc, source, acquired = acquire()
    actual = parent_value(inp, old, yc, source)
    out = {'scope': 'independent finite supporting checks, conditional physical consumer; not Lean',
           'program_sha256': digest(Path(__file__)), 'counts': dict(COUNTS),
           'total_assertions': sum(COUNTS.values()), 'acquisition': acquired, 'actual': actual,
           'shared_dependencies': ['r501/flattened_laplace.py', 'r563/denominator_discrepancy.py'],
           'owner_files_read_before_independent_verdict': False,
           'oracle_response_read': False,
           'verified_metric_delta': 0}
    (HERE/'independent_level_separation.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'assertions': out['total_assertions'], 'seconds': acquired['seconds'],
                      'source_correction': acquired['source_correction'],
                      'mismatch': actual['mismatch'], 'mismatch_lower': actual['mismatch_lower'],
                      'mismatch_upper': actual['mismatch_upper']}))
