"""Full-error comparison of two original-height Bernoulli acquisitions.

Supporting directed arithmetic for written conditional mathematics only.
The original Green and actual-graph realizations are not Lean verified.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 24000
HERE = Path(__file__).resolve().parent
COUNT = 0


def check(condition):
    global COUNT
    assert condition
    COUNT += 1


def read(name):
    return json.loads((HERE/name).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def complete(data, key, error_key):
    check(len(data[error_key]) == 4)
    radius = max(arb(data['analytic_radius']).upper(),
                 sum((arb(v).upper() for v in data[error_key].values()), arb(0)).upper())
    finite = arb(data[key])
    check(finite.rad() >= arb(data['arithmetic_radius']).upper())
    return finite+arb(0, radius), radius


owner, review = read('input.json'), read('review/input.json')
keys = ('A', 'S', 'a_num', 'a_den', 'y_num', 'y_den', 'chart_P',
        'chart_Pprev', 'chart_q', 'chart_r', 'chart_integer', 's_num', 's_den')
for key in keys:
    check(int(owner[key]) == int(review[key]))

smooth, parent = read('smooth.json'), read('review/parent.json')
check(smooth['smooth_floor_places'] == parent['smooth_floor_places'] == 4037)
check(smooth['smooth_floor'] == parent['smooth_floor'])
check(arb(smooth['Csm']).overlaps(arb(parent['Csm'])))
check(len(smooth['Green_error_components']) == len(parent['smooth_error_parts']) == 3)
for first, second in zip(smooth['Green_error_components'], parent['smooth_error_parts'], strict=True):
    check(arb(first).overlaps(arb(second)))

first, second = read('source576.json'), read('review/source640.json')
for source, path in ((first, HERE/'input.json'), (second, HERE/'review/input.json')):
    check(source['input_sha256'] == sha(path))
    check(source['bits'] == 2048)
check(first['p'] == 576 and second['p'] == 640)
check(first['K_bits'] == 303 and second['cut_bits'] == 336)
check(first['nodes'] == 15916 and second['nodes'] == 19464)
check(first['levels'] == 162 and second['levels'] == 185)
J1, debit1 = complete(first, 'approximation', 'error_components')
J2, debit2 = complete(second, 'finite_approx', 'debits')
check(J1.overlaps(J2))

places, index = smooth['smooth_floor_places'], int(smooth['smooth_floor'])
scale = 10**places
C = ball(F(2*index+1, 2*scale))+arb(0, ball(F(1, 2*scale)).upper())
physical = max(arb(smooth['complete_Green_error']).upper(),
               sum((arb(v).upper() for v in smooth['Green_error_components']), arb(0)).upper())
F1, F2 = [C-J+arb(0, physical) for J in (J1, J2)]
check(F1.overlaps(F2))
check((F1 > 0 and F2 > 0) or (F1 < 0 and F2 < 0))
anchor = F(int(owner['s_num']), int(owner['s_den']))
qc, rc = int(owner['chart_q']), int(owner['chart_r'])
check(int(owner['chart_Pprev'])*qc-int(owner['chart_P'])*rc == 1)
check(0 <= rc < qc)
Qc = qc+rc*anchor
check(Qc > 0)
check(F(int(owner['S'])) == anchor.denominator*Qc)
w = arb.pi()**2/(24*arb(int(owner['S']))**3)
W = arb.pi()**2/24
for residual in (F1, F2):
    check(residual > 0 or residual < -w)
    check(abs(ball(Qc)**3*residual) > W)
    check(abs(residual) > 100*physical)

signed, reviewed = read('signed.json'), read('review/signed.json')
check(signed['source_sha256'] == sha(HERE/'source576.json'))
check(arb(signed['F']).contains(F1))
check(arb(reviewed['conditional_F']).contains(F2))
for data in (signed, reviewed):
    check(not data['uniqueness_claimed'])
    check(not data['same_side_pairs_excluded'])
    check(not data['Lean_verification_claimed'])

# Reuse the global original-window transport, including moving a and all
# physical debits. This is one pointwise Green error at an actual zero.
transport = read('../r512/transport_cell.json')
debit = sum((arb(transport[k]).upper() for k in
             ('source_transport_debit', 'smooth_linearization_debit', 'green_majorant')), arb(0)).upper()
check(0 < debit < arb('2.653e-2628'))
old_source = read('../r511/review/source448.json')
old_J, _ = complete(old_source, 'finite_approx', 'debits')
transported_old_J = old_J+arb(0, arb(transport['source_transport_debit']).upper())
for source_interval in (J1, J2):
    check(transported_old_J.contains(source_interval))
displacements = [J-C+arb(0, debit) for J in (J1, J2)]
direction = 'left' if F1 > 0 else 'right'
for displacement in displacements:
    check(displacement < 0 if direction == 'left' else displacement > 0)
check(abs(arb(smooth['original_window_coordinate'])) < 1)

# Exact common outward endpoints at 185 decimal places, with strict padding.
decimal_scale = arb(10)**185
lower = int((min(F1.lower(), F2.lower())*decimal_scale).floor().unique_fmpz())-1
upper = int((max(F1.upper(), F2.upper())*decimal_scale).ceil().unique_fmpz())+1
for residual in (F1, F2):
    check(arb(lower)/decimal_scale < residual < arb(upper)/decimal_scale)

result = {
    'scope': 'conditional written mathematics; supporting directed arithmetic only',
    'assertions': COUNT,
    'all_13_exact_inputs_agree': True,
    '4037_place_smooth_floor_sha256': hashlib.sha256(smooth['smooth_floor'].encode()).hexdigest(),
    'complete_source_intervals_overlap': True,
    'complete_residual_intervals_overlap': True,
    'both_sources_contained_in_prior_original_window_transport': True,
    'source_analytic_debits': [v.str(70) for v in (debit1, debit2)],
    'common_F_integer_numerators': [str(lower), str(upper)],
    'common_F_decimal_denominator_power': 185,
    'common_outward_F': [(arb(v)/decimal_scale).str(160) for v in (lower, upper)],
    'residuals': [v.str(155) for v in (F1, F2)],
    'scaled_graph_errors': [(ball(Qc)**3*v).str(100) for v in (F1, F2)],
    'root_segment_strip_excludes_straddling': True,
    'full_original_transport_debit': debit.str(70),
    'all_return_scaled_physical_displacements': [v.str(155) for v in displacements],
    'all_remaining_returns_direction_from_anchor': direction,
    'condition': 'unchanged original all-return window, complete source transport, Green and actual-graph suppliers',
    'same_side_pairs_excluded': False,
    'uniqueness_claimed': False,
    'Lean_verification_claimed': False,
}
(HERE/'cross_check.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result), flush=True)
