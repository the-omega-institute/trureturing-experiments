from fractions import Fraction as Q
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
PIN = '33b070763fe518b562f133e8d4abe9b2ea54f734'


def read(relative_path):
    return json.loads((ROOT / relative_path).read_text())


def log_interval(value):
    """Outward log via the positive atanh series for value >= 1."""
    assert value >= 1
    z = (value - 1) / (value + 1)
    terms = 24
    lower = 2 * sum((z ** (2 * j + 1) / (2 * j + 1) for j in range(terms)), Q(0))
    tail = 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z * z))
    return lower, lower + tail


def finite_probe(defect):
    h_lower, h_upper = log_interval(Q(4, 3))
    ell_lower, ell_upper = log_interval((1 - defect / 2) / (1 - defect))
    delta_lower, delta_upper = log_interval(1 + defect**2 / (4 * (1 - defect)))
    ratio_lower, ratio_upper = h_lower / ell_upper, h_upper / ell_lower
    cell = ratio_lower.numerator // ratio_lower.denominator
    assert ratio_upper < cell + 1
    theta_lower, theta_upper = ratio_lower - cell, ratio_upper - cell
    slack = 5602 * defect
    assert slack < theta_lower and theta_upper + slack < 1
    centers_lower = (theta_lower - slack) * ell_lower / delta_upper
    length_lower = (
        defect * (h_lower - 2801 * defect**2) / ell_upper
        + defect * (3 - delta_upper / ell_lower) * centers_lower
    )
    assert delta_lower > 0 and 3 - delta_upper / ell_lower > 0
    grid = 10**6
    return {
        'eta': str(defect),
        'Q': cell,
        'theta_lower_micro': (grid * theta_lower.numerator) // theta_lower.denominator,
        'theta_upper_micro': -((-grid * theta_upper.numerator) // theta_upper.denominator),
        'centers_lower_integer_for_n_eta_at_most_7': -((-centers_lower.numerator) // centers_lower.denominator),
        'n_eta_lower_micro': (grid * length_lower.numerator) // length_lower.denominator,
        'n_minimum_integer': -((-(length_lower / defect).numerator) // (length_lower / defect).denominator),
    }


def alternating_gap(common_sides, first_sign):
    b, q, t = Q(0), Q(0), Q(first_sign, 2)
    for index in range(common_sides):
        sign = first_sign * (-1)**index
        b, q, t = (b / 4 + q / 16 - sign * t / 32,
                   q / 2 + sign * t / 4, sign * q / 2 + t / 2)
    return b / 4 + q / 32 + sign * t / 64


lower38 = read('replays/c38-lower/jets/stdout')
lower39 = read('replays/c39-lower/jets/stdout')
upper38 = read('replays/c38-upper/exact-run/stdout')
upper39 = read('replays/c39-upper/exact/stdout')
assert all(record['model_commit'] == PIN for record in (lower38, lower39, upper38, upper39))
p38 = list(map(Q, lower38['P38_low_to_high']))
p39 = list(map(Q, lower39['P39_low_to_high']))
assert p38 == list(map(Q, upper38['evidence']['P38_low_to_high']))
assert p39 == list(map(Q, upper39['evidence']['P39_low_to_high']))
assert len(p38) == 39 and len(p39) == 40 and p39[:-1] == p38
assert p38[38] == Q(47874110822378326792163292602962895571851, 2**111)
assert p39[39] == Q(158984891195930975439251103025669447645305, 2**111)
assert p39[35] == Q(4462765251027327067331075867749057229, 2**101)
assert p39[36] == Q(198251716983575095594098536209643050991, 2**106)
assert lower38['phase']['Y19_low_to_high'] == lower39['phase']['Y19_low_to_high']
for record, degree, same_side in ((lower38, 38, Q(262141, 2**72)), (lower39, 39, Q(327677, 2**74))):
    classes = record[f'degree{degree}_classes']
    prepend = Q(3, 4**degree)
    assert [Q(row['gap']) for row in classes] == [0, prepend, same_side, same_side + prepend]
    assert [len(row['endings']) for row in classes] == [4, 2, 4, 2]
    assert all(alternating_gap(degree - 5, sign) == same_side for sign in (-1, 1))
assert all(alternating_gap(35, sign) == Q(524285, 2**76) for sign in (-1, 1))

# The all-word bounds use only a fixed row invariant and the exact phase factors.
assert (Q(1, 3) + Q(20, 19) * 7 + Q(1, 400)) / 2 < 4
assert Q(11, 4)**4 < 64 and Q(99, 100) / 65 > Q(1, 128)
assert Q(384) / (2 - Q(1, 20)) < 200 and 200 * Q(1, 20)**3 < Q(1, 2)
assert 7 * 400 + 1 == 2801 and 2 * 2801 == 5602
assert log_interval(Q(4, 3))[1] < Q(1, 3)

# Independently recover the exact two-beat probabilities in the #7381 memory example.
p1, p2 = Q(19, 200), Q(611, 5776)
assert p1**2 * p2 == Q(611, 640000)
assert p1**2 * p2 / 4 == Q(611, 2560000)
assert 4 / (p1 * p2) == Q(243200, 611)
assert 4 / p1 * (2 / p2 - 1) == Q(8752800, 11609)

probes = [finite_probe(Q(1, 2**power)) for power in (20, 22, 26, 30, 36)]
assert any(row['n_eta_lower_micro'] > 6_000_000 for row in probes)
print(json.dumps({
    'model_commit': PIN,
    'coefficients_compared': [39, 40],
    'latest_public_coefficients_checked': [35, 36],
    'independent_alternating_transport_common_depths': [33, 34, 35],
    'two_beat_probabilities_and_retry_cost_verified': True,
    'finite_word_length_probes': probes,
}, indent=2, allow_nan=False))
