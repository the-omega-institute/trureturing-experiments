"""Independent finite checks for a conditional BBLS absolute-level envelope.

This program uses the retained fixed-T0 source suppliers. It does not
verify their infinite physical realization or establish root uniqueness.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 60000
HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
COUNTS = Counter()


def check(value, key):
    assert value, key
    COUNTS[key] += 1


def read(name):
    return json.loads((DATA / name).read_text())


def sha(name):
    return hashlib.sha256((DATA / name).read_bytes()).hexdigest()


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def show(value):
    return value.str(90, more=True)


inp = read('r519/input.json')
smooth = read('r519/smooth.json')
source = read('r619/refined_source.json')
parent = read('r619/fixed_parent_level.json')
native = read('r611/native_child.json')
physical = read('r558/joint_supplier.json')['physical']
check(sha('r519/input.json') == source['input_sha256'] == parent['input_sha256']
      == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
      'unchanged_original_input')
for field, name in [('source_sha256', 'r619/refined_source.json'),
                    ('band_sha256', 'r611/native_child.json'),
                    ('smooth_sha256', 'r519/smooth.json')]:
    check(parent[field] == sha(name), 'unchanged_supplier')
check(len(source['error_components']) == 14, 'all_fourteen_allowances')
radii = []
for v in source['error_components'].values():
    a = arb(v)
    check(a >= 0, 'nonnegative_retained_allowance')
    radii.append(a.upper())
source_radius = sum(radii, arb(0))
finite = arb(source['finite_grid'])
serialized = arb(source['complete_source'])
source_low = min((finite-source_radius).lower(), serialized.lower())
source_high = max((finite+source_radius).upper(), serialized.upper())

c = native['centers'][-1]
q, q0 = int(c['q']), int(c['qprev'])
base = Fraction(*map(int, c['r']))
U0 = int(base*q)
U1 = (U0*q0+1)//q
check(U1*q-U0*q0 == 1, 'same_unimodular_chart')
Q = 4*q+q0


def X(w):
    return Fraction(U0+U1*w, q+q0*w)


xi = X(Fraction(1, 4))
P = xi.numerator
check(xi.denominator == Q and P*q % Q == 1, 'physical_inverse_numerator')
check([str(P), str(Q)] == parent['xi'], 'same_reduced_parent')
original_arg = Fraction(1000*P+Q, 2001*P+2*Q)
check(len(str(original_arg.denominator)) == 4091, 'original_argument_denominator')
Y = arb(physical['fresh_Y_ball_absolute_precision_retained'])
yc = Fraction(int(inp['y_num']), int(inp['y_den']))
offset = ball(xi-yc)
scale = arb(10)**smooth['smooth_floor_places']
smooth_low = arb(int(smooth['smooth_floor']))/scale
smooth_high = arb(int(smooth['smooth_floor'])+1)/scale
green = max(arb(smooth['complete_Green_error']).upper(),
            sum((arb(v).upper() for v in smooth['Green_error_components']), arb(0)).upper())
transport = abs(offset)*(arb(31)/2-abs(offset).log())
m_low = smooth_low-source_high+Y*offset-green-transport
m_high = smooth_high-source_low+Y*offset+green+transport
check(m_low > arb('1.94e-280'), 'complete_rebuilt_lower_level')
check(m_high < arb('4.51e-280'), 'complete_rebuilt_upper_level')

lo, hi = arb('1.94e-280'), arb('4.51e-280')
epsilon = 5/Y
S_exact = Fraction(Q, 5*q+q0)
S = ball(S_exact)
check(0 < S_exact < 1, 'full_band_scaled_distance')
check((xi-X(Fraction(1, 5)))*Q**2 == S_exact, 'exact_band_endpoint_distance')
for w in (Fraction(1, 5), Fraction(1, 4)):
    window = arb(smooth['original_window_coordinate'])+Y*ball(X(w)-yc)
    check(abs(window) < 1, 'whole_band_window_endpoint')

kappa = (2*arb.pi()).log()-arb.const_euler()
check(1 < kappa < 2, 'entropy_parameter_bounds')
check(S+1/arb(1).exp() < 2, 'uniform_absolute_entropy_budget')
C = 7*arb.pi()**2/162
check(C < arb('0.5'), 'complete_centered_green_bound')
H = 1+arb(Q).log()
E_components = {
    'smooth_and_cotangent':(H+1+epsilon)*S/(Q*Q),
    'entropy':arb(2)/Q**3,
    'quadratic':S*S/(2*Q**4),
    'complete_green':C*S**3/Q**3,
}
for v in E_components.values():
    check(v > 0, 'every_subband_error_component_positive_nonzero')
E = sum(E_components.values(), arb(0))
A = Y/(Q*Q)
s_min = (lo-E)/A
s_max = (hi+E)/A
w_min = (arb(Q)-s_min*q)/(4*Q+s_min*q0)
check(s_min > arb('0.4328624327004557'), 'necessary_scaled_zero_lower')
check(s_min < arb('0.4328624327004558'), 'necessary_scaled_zero_lower_upper')
check(s_max > S, 'upper_level_does_not_cut_left_band')
check(E < arb('1e-2907'), 'complete_envelope_error')
check(arb('0.2233744535546601') < w_min < arb('0.2233744535546602'),
      'necessary_terminal_zero_strip')
wc = Fraction(17*Q-5*q, 68*Q+5*q0)
check(ball(wc) > w_min, 'prior_collar_inside_new_positive_side')

parents = {}
for w in (Fraction(1, 5), Fraction(2, 9), Fraction(3, 13),
          Fraction(4, 17), Fraction(19, 85), Fraction(1, 4)):
    s = Fraction(Q)*(1-4*w)/(q+q0*w)
    check((xi-X(w))*Q*Q == s, 'rational_parent_exact_distance')
    l, u = lo-A*ball(s)-E, hi-A*ball(s)+E
    if w in (Fraction(3, 13), Fraction(4, 17), Fraction(19, 85), Fraction(1, 4)):
        check(l > 0, 'excluded_positive_parent')
    else:
        check(l < 0 < u, 'uncertainty_contains_zero_at_parent')
    parents[str(w)] = {'s':show(ball(s)), 'lower':show(l), 'upper':show(u)}

# Exact chart identity and native cutoff controls on many finite rational pairs.
for d in range(20, 75):
    for n in range(d//5+1, (d-1)//4+1):
        w = Fraction(n, d)
        if not Fraction(1, 5) <= w <= Fraction(1, 4):
            continue
        s = Fraction(Q)*(1-4*w)/(q+q0*w)
        check((xi-X(w))*Q**2 == s, 'chart_grid_identity')
        if w < Fraction(1, 4):
            gap = X(Fraction(1, 4))-X(w)
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            check(Fraction(1, 2) <= N*gap < 1, 'literal_original_cutoff')

# The same signed envelope consumes the entire previously retained native band.
native_points = [Fraction(*map(int, v)) for v in native['original_root_band']]
check(native_points[0] < native_points[1], 'native_band_order')
native_s = [(xi-x)*Q*Q for x in native_points]
for x, s in zip(native_points, native_s):
    check(-2 < s < 2, 'native_signed_scaled_distance_below_two')
    coordinate = arb(smooth['original_window_coordinate'])+Y*ball(x-yc)
    check(abs(coordinate) < 1, 'whole_native_band_window_endpoint')
check(abs(arb(smooth['original_window_coordinate'])+Y*ball(xi-yc)) < 1,
      'parent_in_same_interval_window')
check(2+2*arb(2).log() < 4, 'two_sided_entropy_mass_below_four')
E2_components = {
    'smooth_and_cotangent':2*(H+1+epsilon)/(Q*Q),
    'entropy_and_complete_green':arb(8)/Q**3,
    'quadratic':arb(2)/Q**4,
}
for v in E2_components.values():
    check(v > 0, 'every_native_error_component_positive_nonzero')
E2 = sum(E2_components.values(), arb(0))
sn_min, sn_max = (lo-E2)/A, (hi+E2)/A
wn_max = (arb(Q)-sn_min*q)/(4*Q+sn_min*q0)
wn_min = (arb(Q)-sn_max*q)/(4*Q+sn_max*q0)
check(0 < sn_min < sn_max < 2, 'all_native_roots_strictly_left_of_parent')
check(ball(Fraction(1, 6)) < wn_min < ball(Fraction(1, 5)) < wn_max
      < ball(Fraction(1, 4)), 'only_terminal_digits_four_or_five')
check(sn_min > ball(Fraction(5, 17)), 'new_native_strip_improves_previous_collar')
check(E2 < arb('1e-2907'), 'native_complete_envelope_error')
w_negative = Fraction(2*Q-3*q, 8*Q+3*q0)
x_negative = X(w_negative)
check((xi-x_negative)*Q*Q == Fraction(3, 2), 'exact_ivs_negative_endpoint')
check(native_points[0] < x_negative < xi < native_points[1],
      'ivs_bracket_inside_native_band')
negative_upper = hi-A*ball(Fraction(3, 2))+E2
check(negative_upper < arb('-2.21e-280'), 'strict_negative_ivs_endpoint')
check(lo > 0, 'strict_positive_parent_ivs_endpoint')

result = {
    'scope':'independent conditional finite checks; infinite source and Lean unverified',
    'original_input_sha256':sha('r519/input.json'),
    'source_sha256':sha('r619/refined_source.json'),
    'fourteen_allowances_retained':True,
    'rebuilt_m_lower':show(m_low), 'rebuilt_m_upper':show(m_high),
    'S':show(S), 'A_Y_over_Q2':show(A), 'uniform_error_E':show(E),
    'uniform_error_E_components':{k:show(v) for k, v in E_components.items()},
    's_min':show(s_min), 's_max':show(s_max), 'terminal_w_max':show(w_min),
    'native_signed_s_endpoints':[show(ball(v)) for v in native_s],
    'native_uniform_error_E2':show(E2),
    'native_uniform_error_E2_components':{k:show(v) for k, v in E2_components.items()},
    'native_zero_s_interval':[show(sn_min), show(sn_max)],
    'native_zero_terminal_interval':[show(wn_min), show(wn_max)],
    'native_next_digit_choices':[4, 5],
    'conditional_ivs_negative_s':'3/2',
    'conditional_ivs_negative_upper':show(negative_upper),
    'conditional_one_root_bracket':True,
    'prior_r558_already_established_one_root_existence':True,
    'rational_parents':parents,
    'new_roots':False, 'uniqueness_or_pair_exclusion':False,
    'Lean_acceptance':False, 'assertions':dict(COUNTS),
    'total_assertions':sum(COUNTS.values())
}
result['program_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
(HERE/'independent_level_envelope.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({k:result[k] for k in ('total_assertions', 'uniform_error_E', 'terminal_w_max')}))
