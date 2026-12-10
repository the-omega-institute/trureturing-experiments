"""Directed fixed-level collar and exact reciprocal-cusp controls.

Python >=3.12, python-flint and SymPy. These finite computations retain
the original source allowances; infinite physical realization and Lean
acceptance are not supplied by this program.
"""
from collections import Counter
from fractions import Fraction as Rat
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()
FIXED_SHA = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def check(value, label):
    assert value, label
    COUNTS[label] += 1


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ab(value):
    value = Rat(value)
    return arb(value.numerator)/value.denominator


def text(value):
    return value.str(110, more=True)


def exact_controls():
    d, Q, L, kap, V, m, u, rem, sigma = sp.symbols(
        'd Q L kap V m u rem sigma', positive=True)
    log_tau = -2*sp.log(Q)+1-kap-sigma*sp.pi*V+sigma*Q*L
    increment = m+d/Q*(log_tau-sp.log(d))+d*d/2+u-rem
    split = m+sigma*L*d+d/Q*(1-kap-sigma*sp.pi*V
                            -2*sp.log(Q)-sp.log(d))+d*d/2+u-rem
    check(sp.expand(increment-split) == 0, 'both_oriented_fixed_level_splits')
    x = sp.symbols('x', nonnegative=True)
    mass = sp.integrate(2*x*(1-3*x), (x, 0, sp.Rational(1,3)))
    mass -= sp.integrate(2*x*(1-3*x), (x, sp.Rational(1,3), 1))
    check(mass == sp.Rational(29,27), 'complete_kernel_absolute_mass')
    check((1+mass)/48 == sp.Rational(7,162), 'centered_complete_green_constant')
    ctx.prec = 512
    check(7*arb.pi()**2/162 < ab(Rat(1,2)), 'green_constant_below_half')
    check((2*arb.pi()).log()-arb.const_euler() < 2, 'kappa_upper_bound')
    check((arb(17)/5).log() > 1, 'entropy_nonnegative_on_entire_collar')
    # A proposed oracle secondary-rational formula must retain its dual denominator.
    P, Q, inv, r, s = 2, 5, 3, -1, 2
    k = s*inv-r*Q
    d = Rat(s, Q*k)
    physical = Rat(P,Q)-d
    check(Rat(inv,Q)-1/(Q*Q*d) == Rat(r,s), 'exact_dual_rational_phase')
    check(physical == Rat(4,11), 'reduced_secondary_physical_rational')
    check(Rat(P,Q)-Rat(1,Q*k) != physical,
          'dropping_dual_denominator_is_false')


def actual_result():
    ctx.prec = 60000
    inp = read(ROOT/'r519/input.json')
    smooth = read(ROOT/'r519/smooth.json')
    band = read(ROOT/'r611/native_child.json')
    source = read(ROOT/'r619/refined_source.json')
    prior = read(ROOT/'r619/fixed_parent_level.json')
    physical = read(ROOT/'r558/joint_supplier.json')['physical']
    for field, path in [('source_sha256',ROOT/'r619/refined_source.json'),
                        ('band_sha256',ROOT/'r611/native_child.json'),
                        ('smooth_sha256',ROOT/'r519/smooth.json')]:
        check(prior[field] == digest(path), 'unchanged_parent_supplier_hash')
    check(digest(ROOT/'r519/input.json') == source['input_sha256'] == FIXED_SHA,
          'same_fixed_T0_input')
    c0 = band['centers'][-1]
    q, qp = int(c0['q']), int(c0['qprev'])
    Q = 4*q+qp
    base = Rat(*map(int,c0['r']))
    P0 = int(base*q)
    P1 = (P0*qp+1)//q
    check(P1*q-P0*qp == 1, 'physical_chart_unimodular')
    def chart(w):
        return (P0+P1*w)/(q+qp*w)
    xi = chart(Rat(1,4))
    check(xi.denominator == Q and q*xi.numerator % Q == 1,
          'original_reduced_parent_and_modular_inverse')
    check([str(xi.numerator),str(Q)] == prior['xi'], 'unchanged_parent')
    yc = Rat(int(inp['y_num']),int(inp['y_den']))
    Y = arb(physical['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**smooth['smooth_floor_places']
    sm = arb(2*int(smooth['smooth_floor'])+1)/(2*scale)
    sm += arb(0,(1/(2*scale)).upper())
    check(len(source['error_components']) == 14, 'all_fourteen_source_allowances')
    for value in source['error_components'].values():
        check(arb(value) >= 0, 'retained_nonnegative_source_allowance')
    analytic = sum((arb(v).upper() for v in source['error_components'].values()),arb(0))
    full_source = (arb(source['finite_grid'])+arb(0,analytic.upper())).union(
        arb(source['complete_source']))
    green = max(arb(smooth['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in smooth['Green_error_components']),arb(0)).upper())
    displacement = ab(xi-yc)
    transport = abs(displacement)*(arb(31)/2-abs(displacement).log())
    mismatch = sm-full_source+arb(0,green)+Y*displacement+arb(0,transport.upper())
    check(mismatch > arb('1.94e-280'), 'rebuilt_positive_fixed_level_with_all_allowances')
    check(mismatch < arb('4.51e-280'), 'rebuilt_fixed_level_upper_bound')
    check(mismatch.overlaps(arb(prior['fixed_parent_level'])), 'prior_level_ball_consistency')
    cap = Rat(5,17)
    radius = cap/(Q*Q)
    coordinate = arb(smooth['original_window_coordinate'])
    for point in (xi-radius, xi, xi+radius):
        check(abs(coordinate+Y*ab(point-yc)) < 1, 'whole_symmetric_collar_in_window')
    eps = 5/Y
    main_loss = ab(cap)*Y/(Q*Q)
    cot_loss = ab(cap)/Q
    other_smooth = ab(cap)*(1+eps)/(Q*Q)
    remainder_loss = ab(cap**3)/(2*Q**3)
    lower = arb('1.94e-280')-main_loss-cot_loss-other_smooth-remainder_loss
    right_lower = arb('1.94e-280')-cot_loss-ab(cap)*eps/(Q*Q)-remainder_loss
    check(Y > 80*Q, 'whole_window_smooth_error_budget')
    check(lower > arb('6.21e-281'), 'uniform_left_collar_lower_bound')
    check(right_lower > arb('1.93e-280'), 'uniform_right_collar_lower_bound')
    wc = Rat(17*Q-5*q,68*Q+5*qp)
    check(xi-chart(wc) == radius, 'exact_terminal_collar_boundary')
    check(Rat(1,5) < wc < Rat(4,17) < Rat(1,4), 'terminal_boundary_order')
    theta = Rat(q,Q)
    for B in (4,17,32012,64023):
        a = 1/(Q*Q*(B+theta))
        check(xi-a == chart(Rat(B,4*B+1)), 'true_integer_cusp_physical_point')
        check(a < radius, 'remote_parent_cusps_inside_excluded_collar')
        for j in (1,8,128):
            v = Rat(1,2**j)
            b = 1/(Q*Q*(B+theta-v))
            gap = b-a
            check(theta-1/(Q*Q*a) == -B and theta-1/(Q*Q*b) == -B+v,
                  'exact_common_dual_source_phases')
            check(1 < b/a < 2 and b < radius, 'close_distance_ratio_in_same_collar')
            check(gap/(Q*Q*a*b) == v, 'exact_correlated_reciprocal_gap')
            native = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            check(Rat(1,2) <= native*gap < 1, 'unchanged_literal_N_at_synthetic_pair')
    return {'scope':'conditional original fixed-level collar; infinite realization uncompiled',
            'input_sha256':FIXED_SHA,
            'supplier_sha256':{str(path.relative_to(ROOT)):digest(path) for path in
                (ROOT/'r619/refined_source.json',ROOT/'r519/smooth.json',
                 ROOT/'r611/native_child.json',ROOT/'r558/joint_supplier.json')},
            'Q_digits':len(str(Q)), 'Y':text(Y), 'rebuilt_fixed_level':text(mismatch),
            'conservative_m_lower':'1.94e-280', 'main_slope_loss':text(main_loss),
            'cotangent_loss':text(cot_loss), 'remaining_smooth_loss':text(other_smooth),
            'complete_remainder_loss':text(remainder_loss),
            'uniform_left_lower':text(lower), 'uniform_right_lower':text(right_lower),
            'terminal_boundary':[str(wc.numerator),str(wc.denominator)],
            'all_fourteen_allowances_retained':True,
            'new_source_nodes':0, 'new_original_roots':False,
            'all_original_pairs_excluded':False, 'Lean_acceptance_claimed':False,
            'verified_metric_delta':0}


if __name__ == '__main__':
    exact_controls()
    out = actual_result()
    out['program_sha256'] = digest(Path(__file__))
    out['assertions'] = dict(COUNTS)
    out['total_assertions'] = sum(COUNTS.values())
    (HERE/'fixed_level_collar.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({key:out[key] for key in
        ('total_assertions','uniform_left_lower','uniform_right_lower','rebuilt_fixed_level')}))
