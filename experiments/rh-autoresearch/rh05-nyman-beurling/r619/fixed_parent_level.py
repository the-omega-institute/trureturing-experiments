"""Prescribed finite source acquisition and conditional fixed-parent separation.

Python >=3.12, python-flint and SymPy. The infinite-source realization remains
an explicit inherited supplier. No original roots or Lean acceptance are claimed.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
import time

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()
FIXED_SHA = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def ab(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def st(value, digits=180):
    return value.str(digits, more=True)


def ratio_sign_controls():
    """The sign-only inference needs rho>=2, with no upper ratio restriction."""
    d, rho, Q, log_rho, M, eps, omega = sp.symbols(
        'd rho Q log_rho M eps omega', positive=True)
    d2 = d/rho
    gap = d-d2
    mu = d*d2*log_rho/(Q*gap)
    remainder = d*d2/gap*(4*M*Q**3*gap*(d+d2)+Q**3*d2**2*omega)
    exact_relative = (4*Q**4*M*(d*d-d2*d2)+Q**4*d2*d2*omega)/log_rho
    ck(sp.cancel(remainder/mu-exact_relative) == 0,
       'joint_divided_remainder_relative_error')
    ck(sp.cancel(2*eps*d2/mu-2*Q*eps*(1-1/rho)/log_rho) == 0,
       'correlated_smooth_relative_error')
    ck(sp.cancel(d*d2/(2*mu)-Q*d*(1-1/rho)/(2*log_rho)) == 0,
       'positive_quadratic_relative_error')
    ck(sp.cancel(exact_relative.subs(omega, 2*M)
                 -M*(Q**2*d)**2*(4-2/rho**2)/log_rho) == 0,
       'bounded_source_relative_error_all_ratios')
    ck(F(1, 34)+F(1, 8)+F(125, 867) < F(1, 3),
       'strict_sign_budget')
    ctx.prec = 384
    ck(arb.pi()**2/48 < ab(F(5, 24)), 'centered_source_bound')
    for rr in [F(2), F(2001, 1000), F(5, 2), F(3), F(10),
               F(10**6), F(10**100)]:
        r = ab(rr)
        ck((1-1/r)/r.log() < 1, 'smooth_entropy_bound_no_upper_ratio')
        ck((4-2/r**2)/r.log() < 8, 'source_entropy_bound_no_upper_ratio')
    # Matching levels are essential: a single root and a positive parent are
    # compatible with the model when its fixed mismatch is chosen accordingly.
    Q, d = arb(5), arb(1)/100
    tau = d/arb(1).exp()
    mismatch = d/Q-d*d/2
    ck(mismatch > 0 and (mismatch+d/Q*(tau/d).log()+d*d/2).contains(0)
       and Q*Q*d < ab(F(5, 17)),
       'single_root_does_not_force_negative_parent')


def acquire():
    ctx.prec = 2048
    start = time.perf_counter()
    inp = read(ROOT/'r519/input.json')
    old = read(ROOT/'r611/refined_source.json')
    plan = read(ROOT/'r611/next_plan.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED_SHA,
       'unchanged_literal_input')
    ck(old['program_sha256'] == sha(ROOT/'r611/refine_source.py'),
       'prior_source_producer')
    ck(plan['source_sha256'] == sha(ROOT/'r611/refined_source.json') and
       plan['program_sha256'] == sha(ROOT/'r611/next_plan.py'),
       'prescribed_forecast_identity')
    ck(plan['new_left'] == {'first': -29154, 'last': -29055, 'nodes': 100}
       and plan['total_prospective_nodes'] == 100,
       'prescribed_one_hundred_nodes_only')
    ck(plan['future_grid'] == {'K_bits': 472, 'B_bits': 488, 'left': 29154,
                              'right': 584, 'h': '1/90',
                              'strip_half_width': '3*pi/8'},
       'all_grid_parameters_retained')
    ck((old['K_bits'], old['B_bits'], old['left'], old['right']) ==
       (472, 488, 29054, 584), 'prior_grid')
    A, S = int(inp['A']), int(inp['S'])
    yc = F(int(inp['y_num']), int(inp['y_den']))
    aq = F(int(inp['a_num']), int(inp['a_den']))
    ck(F(yc.numerator % yc.denominator, yc.denominator) == F(A, S),
       'finite_source_has_exact_original_phase')
    ck(aq == -2*(1/(yc+F(1, 1000))+1/(yc+F(2, 2001))),
       'literal_original_moving_coefficient')
    flat = load('r619_flat', ROOT/'r501/flattened_laplace.py')
    disc = load('r619_discrepancy', ROOT/'r563/denominator_discrepancy.py')
    evaluator = flat.Evaluator(2**472+1, A, S)
    h, a = arb(1)/90, ab(aq)
    rows, total = [], arb(0)
    for j in range(-29154, -29054):
        t = (j*h).exp()
        value = flat.extract(evaluator.flattened(t), a)*t**3/2
        ck(value.is_finite() and value.rad() < arb('1e-300'),
           'new_node_valid_radius')
        value_string = st(value, 650)
        ck(arb(value_string).contains(value), 'outward_node_serialization')
        rows.append({'j': j, 'value': value_string})
        total += value
    correction = h*total
    ck(correction.rad() < arb('1e-300'), 'weighted_acquisition_radius')
    finite = arb(old['finite_grid'])+correction
    data = disc.budget(F(A, S), 2**472)
    t = (-29154*h).exp()
    mu = arb(1)/(6*arb(S)**2)
    left = (mu*t/2+ab(data['C2'])*t*t/(2*arb(1).exp())
            +abs(a)*ab(data['C3'])*t**3/18)
    errors = dict(old['error_components'])
    errors['left'] = st(left)
    ck(len(errors) == 14, 'all_fourteen_debits_retained')
    for key, value in old['error_components'].items():
        if key != 'left':
            ck(errors[key] == value, 'untargeted_debit_retained_verbatim')
        ck(arb(errors[key]).overlaps(arb(plan['prospective_error_components'][key])),
           'prescribed_debit_reproduced')
    analytic = sum((arb(value).upper() for value in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(complete.rad() < arb('1.271e-280'), 'preregistered_complete_radius')
    ck(arb(old['complete_source']).contains(complete), 'source_strictly_nested')
    out = {'scope': 'directed finite source; physical realization conditional',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED_SHA,
           'old_source_sha256': sha(ROOT/'r611/refined_source.json'),
           'plan_sha256': sha(ROOT/'r611/next_plan.json'),
           'evaluator_sha256': sha(ROOT/'r501/flattened_laplace.py'),
           'discrepancy_sha256': sha(ROOT/'r563/denominator_discrepancy.py'),
           'bits': 2048, **plan['future_grid'], 'selected_nodes': rows,
           'new_node_count': 100, 'correction': st(correction, 650),
           'finite_grid': st(finite, 650), 'error_components': errors,
           'analytic_radius': st(analytic), 'complete_source': st(complete, 650),
           'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
           'raw_finite_radius': st(finite.rad()), 'complete_radius': st(complete.rad()),
           'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
           'seconds': time.perf_counter()-start}
    (HERE/'refined_source.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'nodes': 100, 'seconds': out['seconds'],
                      'correction': st(correction, 40),
                      'complete_radius': st(complete.rad(), 40)}), flush=True)
    return out


def separate(source):
    ctx.prec = 60000
    inp = read(ROOT/'r519/input.json')
    sm = read(ROOT/'r519/smooth.json')
    band = read(ROOT/'r611/native_child.json')
    phys = read(ROOT/'r558/joint_supplier.json')['physical']
    c = band['centers'][-1]
    ck(c['stage'] == 2828 and c['epsilon'] == 1, 'unchanged_even_parent_chart')
    q, qprev = int(c['q']), int(c['qprev'])
    r = F(*map(int, c['r']))
    Q = 4*q+qprev
    xi = r+F(1, q*Q)
    ck(xi.denominator == Q, 'same_primitive_physical_denominator')
    ck(q*xi.numerator % Q == 1, 'same_inverse_numerator')
    yc = F(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phys['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**sm['smooth_floor_places']
    smooth = (arb(2*int(sm['smooth_floor'])+1)/(2*scale)
              +arb(0, (1/(2*scale)).upper()))
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(v).upper() for v in source['error_components'].values()), arb(0))
    full_source = (arb(source['finite_grid'])+arb(0, analytic.upper())).union(
        arb(source['complete_source']))
    displacement = ab(xi-yc)
    h = abs(displacement)
    transport = h*(14-h.log()+arb(3)/2)
    mismatch = smooth-full_source+arb(0, green)+Y*displacement+arb(0, transport.upper())
    lo, hi = [F(*map(int, pair)) for pair in band['original_root_band']]
    prior = load('r619_green', ROOT/'r612/green_bridge.py')
    D, _, Ar, _, _, _, lam = prior.parent(1000)
    fresh_Y = lam.exp()
    center = fresh_Y-(arb(1)/1000+arb(3)/(2*D)-Ar/4000)
    radius = F(5, 17*Q*Q)
    for x in (lo, hi, xi, xi-radius):
        ck(abs(fresh_Y*(ab(x)-center)) < 1, 'entire_local_comparison_in_Wphys')
    ck(lo < xi < hi, 'same_xi_in_original_containing_band')
    ck(Y > 80*Q and fresh_Y > 80*Q, 'local_smooth_error_budget')
    ck(Q >= 5, 'physical_denominator_domain')
    # Success is a signed separation, never a future-sign forecast.
    ck(mismatch > arb('1e-280'), 'fixed_parent_positive_with_all_allowances')
    ck(mismatch < arb('5e-280'), 'fixed_parent_finite_upper_bound')
    w = (1000*xi+1)/(2001*xi+2)
    ck(w.denominator == 2001*xi.numerator+2*Q,
       'original_argument_denominator_preserved')
    out = {'scope': 'conditional signed level separation, not all-pair exclusion',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED_SHA,
           'source_sha256': sha(HERE/'refined_source.json'),
           'band_sha256': sha(ROOT/'r611/native_child.json'),
           'smooth_sha256': sha(ROOT/'r519/smooth.json'),
           'xi': [str(xi.numerator), str(Q)], 'Q_digits': len(str(Q)),
           'original_argument_denominator_digits': len(str(w.denominator)),
           'stage': 2828, 'new_common_digits_claimed': False,
           'fixed_parent_level': st(mismatch),
           'fixed_parent_level_bounds': [st(mismatch.lower()), st(mismatch.upper())],
           'transport_error': st(transport), 'green_error': st(green),
           'Y': st(Y, 60), 'Q_times_Y': st(Y*Q, 60),
           'local_radius': [str(radius.numerator), str(radius.denominator)],
           'whole_local_radius_in_Wphys': True,
           'excluded_conditionally': 'two roots xi-d1,xi-d2 with 0<2*d2<=d1<=5/(17*Q^2)',
           'external_parent_family_all_k_ge_four_excluded_conditionally': True,
           'general_original_pair_exclusion_claimed': False,
           'physical_realization_verified': False, 'new_original_roots_acquired': False,
           'literal_N_and_both_original_equations_preserved': True,
           'allowance_count': 14, 'Lean_acceptance_claimed': False,
           'verified_metric_delta': 0}
    return out


if __name__ == '__main__':
    ratio_sign_controls()
    source = acquire()
    result = separate(source)
    result.update(assertions=dict(COUNTS), total_assertions=sum(COUNTS.values()))
    (HERE/'fixed_parent_level.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'assertions': result['total_assertions'],
                      'level_bounds': result['fixed_parent_level_bounds'],
                      'conditional_family_exclusion': True,
                      'general_pair_exclusion': False}), flush=True)
