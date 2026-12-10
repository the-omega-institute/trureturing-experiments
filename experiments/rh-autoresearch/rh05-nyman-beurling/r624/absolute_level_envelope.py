"""Fixed-source absolute-level localization for the original physical function.

Python >=3.12 with python-flint and SymPy. Arithmetic certificates are
conditional on the inherited infinite-source and smooth realizations.
No Lean acceptance, uniqueness, or original-pair exclusion is asserted.
"""
from collections import Counter
from fractions import Fraction as Rat
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
DATA = HERE.parent
COUNT = Counter()
FIXED_SHA = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def check(value, name):
    assert value, name
    COUNT[name] += 1


def read(name):
    return json.loads((DATA/name).read_text())


def digest(name):
    return hashlib.sha256((DATA/name).read_bytes()).hexdigest()


def ab(value):
    value = Rat(value)
    return arb(value.numerator)/value.denominator


def display(value):
    return value.str(100, more=True)


def algebra():
    t = sp.symbols('t', real=True)
    mass = sp.integrate(2*t*(1-3*t), (t, 0, sp.Rational(1, 3)))
    mass -= sp.integrate(2*t*(1-3*t), (t, sp.Rational(1, 3), 1))
    check(mass == sp.Rational(29, 27), 'complete_kernel_absolute_mass')
    check(1-6*sp.Rational(1, 3)+2*sp.Rational(1, 2) == 0,
          'complete_operator_annihilates_constants')
    q, q0, s, w = sp.symbols('q q0 s w', positive=True)
    Q = 4*q+q0
    inv = (Q-s*q)/(4*Q+s*q0)
    check(sp.factor(Q*(1-4*inv)/(q+q0*inv)-s) == 0,
          'scaled_distance_inverse_chart')
    check(sp.factor(sp.diff(inv, s)+Q**2/(4*Q+s*q0)**2) == 0,
          'inverse_chart_strictly_decreases')
    ctx.prec = 512
    kap = (2*arb.pi()).log()-arb.const_euler()
    check(1 < kap < 2, 'entropy_parameter_range')
    check(1+1/arb(1).exp() < 2, 'small_radius_entropy_mass')
    check(2+2*arb(2).log() < 4, 'whole_native_entropy_mass')
    check(7*arb.pi()**2/162 < ab(Rat(1, 2)), 'complete_green_constant_below_half')


def actual_data():
    ctx.prec = 60000
    inp = read('r519/input.json')
    smooth = read('r519/smooth.json')
    source = read('r619/refined_source.json')
    prior = read('r619/fixed_parent_level.json')
    native = read('r611/native_child.json')
    phys = read('r558/joint_supplier.json')['physical']
    check(digest('r519/input.json') == source['input_sha256'] == FIXED_SHA,
          'unchanged_original_fixed_T0_input')
    for key, path in [('source_sha256', 'r619/refined_source.json'),
                      ('smooth_sha256', 'r519/smooth.json'),
                      ('band_sha256', 'r611/native_child.json')]:
        check(prior[key] == digest(path), 'unchanged_parent_supplier_hash')
    c = native['centers'][-1]
    q, q0 = int(c['q']), int(c['qprev'])
    u0 = int(Rat(*map(int, c['r']))*q)
    u1 = (u0*q0+1)//q
    check(u1*q-u0*q0 == 1, 'same_physical_unimodular_chart')
    check(0 < q0 < q, 'actual_chart_denominator_order')
    Q = 4*q+q0

    def chart(w):
        return Rat(u0+u1*w, q+q0*w)

    def scaled(w):
        return Q*(1-4*w)/(q+q0*w)

    xi = chart(Rat(1, 4))
    P = xi.numerator
    check(xi.denominator == Q and P*q % Q == 1, 'actual_inverse_numerator')
    check([str(P), str(Q)] == prior['xi'], 'unchanged_reduced_parent')
    original_arg = Rat(1000*P+Q, 2001*P+2*Q)
    check(len(str(original_arg.denominator)) == 4091,
          'original_autocorrelation_denominator_retained')
    yc = Rat(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phys['fresh_Y_ball_absolute_precision_retained'])
    eps = 5/Y
    S0 = Y/(Q*Q)
    check(len(source['error_components']) == 14, 'all_fourteen_source_allowances')
    for value in source['error_components'].values():
        check(arb(value) >= 0, 'nonnegative_source_allowance')
    radius = sum((arb(v).upper() for v in source['error_components'].values()), arb(0))
    complete = (arb(source['finite_grid'])+arb(0, radius.upper())).union(
        arb(source['complete_source']))
    scale = arb(10)**smooth['smooth_floor_places']
    sm = arb(2*int(smooth['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(smooth['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in smooth['Green_error_components']), arb(0)).upper())
    displacement = ab(xi-yc)
    transport = abs(displacement)*(arb(31)/2-abs(displacement).log())
    mismatch = sm-complete+Y*displacement+arb(0, green)+arb(0, transport.upper())
    mlo, mhi = arb('1.94e-280'), arb('4.51e-280')
    check(mismatch > mlo and mismatch < mhi, 'complete_original_parent_level')
    H = 1+arb(Q).log()
    envelope_terms = {
        'cotangent_and_smooth': 2*(H+1+eps)/(Q*Q),
        'complete_entropy_and_green': arb(8)/Q**3,
        'positive_quadratic_absolute_budget': arb(2)/Q**4,
    }
    for value in envelope_terms.values():
        check(value > 0, 'retained_nonzero_envelope_component')
    E2 = sum(envelope_terms.values(), arb(0))
    check(E2 < arb('6.564e-2908'), 'directed_complete_signed_envelope_budget')
    original_band = [Rat(*map(int, v)) for v in native['original_root_band']]
    native_s = [(xi-x)*Q*Q for x in original_band]
    for x, s in zip(original_band, native_s):
        check(-2 < s < 2, 'whole_native_scaled_range')
        coordinate = arb(smooth['original_window_coordinate'])+Y*ab(x-yc)
        check(abs(coordinate) < 1, 'whole_native_window_endpoint')
    check(original_band[0] < xi < original_band[1], 'parent_inside_native_band')
    check(original_band[0] < chart(Rat(1, 5)) < chart(Rat(1, 4)) < original_band[1],
          'residual_band_inside_native_window')
    slo, shi = (mlo-E2)/S0, (mhi+E2)/S0

    def terminal(s):
        return (arb(Q)-s*q)/(4*Q+s*q0)

    wlo, whi = terminal(shi), terminal(slo)
    check(arb('0.43286243270045573145') < slo < arb('0.43286243270045573146'),
          'directed_root_scaled_lower')
    check(arb('1.00629359354590481899') < shi < arb('1.00629359354590481900'),
          'directed_root_scaled_upper')
    check(arb('0.18937410647478633071') < wlo < arb('0.18937410647478633072'),
          'directed_root_terminal_lower')
    check(arb('0.22337445355466012382') < whi < arb('0.22337445355466012383'),
          'directed_root_terminal_upper')
    check(ab(Rat(1, 6)) < wlo < ab(Rat(1, 5)) < whi < ab(Rat(1, 4)),
          'only_next_digits_four_or_five')
    smax = scaled(Rat(1, 5))
    wc = Rat(17*Q-5*q, 68*Q+5*q0)
    check(slo > ab(Rat(5, 17)), 'strict_improvement_on_prior_collar')
    check(whi < ab(wc), 'new_terminal_strip_left_of_previous_collar')
    parents = {}
    for w in (Rat(1, 5), Rat(2, 9), Rat(19, 85), Rat(3, 13), Rat(4, 17)):
        s = scaled(w)
        check((xi-chart(w))*Q*Q == s, 'exact_actual_parent_chart_transport')
        lower, upper = mlo-S0*ab(s)-E2, mhi-S0*ab(s)+E2
        if w >= Rat(19, 85):
            check(lower > 0, 'excluded_positive_rational_parent')
        else:
            check(lower < 0 < upper, 'retained_level_uncertainty_at_parent')
        parents[str(w)] = {'scaled_distance': display(ab(s)),
                           'lower': display(lower), 'upper': display(upper)}
    wneg = Rat(2*Q-3*q, 8*Q+3*q0)
    xneg = chart(wneg)
    check(scaled(wneg) == Rat(3, 2), 'exact_negative_bracket_point')
    check(original_band[0] < xneg < xi < original_band[1], 'entire_sign_bracket_in_native_band')
    negative_upper = mhi-S0*ab(Rat(3, 2))+E2
    check(negative_upper < arb('-2.21e-280'), 'conditional_negative_bracket_upper')
    check(mlo > 0, 'conditional_positive_bracket_lower')
    original_width = ab(original_band[1]-original_band[0])
    root_width = (shi-slo)/(Q*Q)
    contraction = original_width/root_width
    check(contraction > arb('3.88'), 'native_band_contraction')
    # This finite enumeration tests whether any entire-band sign could follow
    # from the retained scalar supplier. Both choices obey its strict interval.
    opposite = []
    for level in (arb('2.00e-280'), arb('4.40e-280')):
        check(mlo < level < mhi, 'admissible_scalar_level')
        value = level-S0*ab(smax)
        opposite.append(value)
    check(opposite[0] < -E2 and opposite[1] > E2, 'retained_scalar_information_cannot_fix_left_sign')
    return {
        'scope': 'conditional same-fixed-T0 absolute-level localization; infinite realization uncompiled',
        'input_sha256': FIXED_SHA,
        'supplier_sha256': {v: digest(v) for v in ('r519/smooth.json', 'r558/joint_supplier.json',
                                                    'r611/native_child.json', 'r619/refined_source.json')},
        'Q_digits': len(str(Q)), 'original_argument_denominator_digits': len(str(original_arg.denominator)),
        'Y_over_Q2': display(S0), 'parent_level': display(mismatch),
        'signed_uniform_error_E2': display(E2),
        'envelope_components': {k: display(v) for k, v in envelope_terms.items()},
        'native_scaled_endpoints': [display(ab(v)) for v in native_s],
        'necessary_scaled_zero_interval': [display(slo), display(shi)],
        'necessary_terminal_zero_interval': [display(wlo), display(whi)],
        'next_digit_choices': [4, 5],
        'rational_parents': parents, 'negative_bracket_upper': display(negative_upper),
        'native_band_contraction': display(contraction),
        'source_nodes_acquired': 0, 'all_fourteen_allowances_retained': True,
        'literal_N_changed': False, 'original_T0_changed': False,
        'scalar_sign_ambiguity_is_original_counterexample': False,
        'new_one_root_existence_milestone': False,
        'prior_one_root_existence': 'r558', 'original_pair_excluded': False,
        'root_uniqueness_proved': False, 'Lean_acceptance': False, 'verified_metric_delta': 0,
    }


if __name__ == '__main__':
    algebra()
    result = actual_data()
    result['program_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result['assertions'] = dict(COUNT)
    result['total_assertions'] = sum(COUNT.values())
    (HERE/'absolute_level_envelope.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('total_assertions', 'signed_uniform_error_E2',
                      'necessary_terminal_zero_interval', 'native_band_contraction')}))
