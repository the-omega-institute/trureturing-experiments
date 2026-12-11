"""Check the R127 root, record the exact endpoints, and audit catalogue labels."""
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path
from sys import argv

assert __debug__ and len(argv) == 5
catalogue, support, enumeration, baseline = map(Path, argv[1:])
old = json.loads(baseline.read_text())
N = (
    (0, 0, 0, 640, 640, 0, 0, 360, 360),
    (0, 0, 0, 320, 320, 320, 320, 360, 360),
    (0, 320, 320, 320, 320, 0, 0, 360, 360),
    (0, 320, 320, 0, 0, 320, 320, 360, 360),
    (160, 160, 320, 320, 320, 0, 0, 360, 360),
    (160, 160, 320, 0, 0, 320, 320, 360, 360),
)
S = (
    (140, 60, 200, 120, 120, 320, 320, 360, 360),
    (240, 80, 320, 120, 120, 200, 200, 360, 360),
    (240, 80, 320, 0, 0, 320, 320, 360, 360),
    (200, 0, 200, 120, 120, 320, 320, 360, 360),
    (320, 0, 320, 120, 120, 200, 200, 360, 360),
    (320, 0, 320, 0, 0, 320, 320, 360, 360),
)
assert all(len(row) == 9 and min(row) >= 0 and sum(row) == 2000
           for row in N + S)
assert all(row[j] == row[j+1] for row in N + S for j in (3, 5, 7))
rows = [tuple(map(int, line.split())) for line in catalogue.read_text().splitlines()]
assert len(rows) == 21505
assert all(len(row) == 13 and row[0] == i for i, row in enumerate(rows))
assert all(0 <= row[1] <= 2**30 and 0 <= min(row[2:4]) <= max(row[2:4]) <= 10**12
           and 0 <= min(row[4:]) <= max(row[4:]) < len(rows) for row in rows)
assert all(a[1] < b[1] and a[3] >= b[3] for a, b in zip(rows, rows[1:]))

def duplicates(values):
    counts = Counter(values)
    return dict(distinct=len(counts), duplicate_groups=sum(v > 1 for v in counts.values()),
                labels_in_duplicate_groups=sum(v for v in counts.values() if v > 1),
                largest_group=max(counts.values()))

labels = dict(indices=duplicates(row[0] for row in rows),
              budget_labels=duplicates(row[1] for row in rows),
              risk_pairs=duplicates(row[2:4] for row in rows),
              archived_root_actions=duplicates(row[4:] for row in rows),
              risk_pairs_and_archived_root_actions=duplicates(row[2:] for row in rows))

Q = 10**12
D = 2000 * Q
eps = F(1289, Q)
a = F(809539, 13750809539)
target = F(1, 100)
g = F(1242714149, 125000000000)
w = F(1025047023, 10**9)

def charge(value):
    return a + (1-a)*value

assert charge(g) == target and D*g == 19883426384000 and D*eps == 2578000

def evaluate(indices):
    assert len(indices) == 9 and 0 <= min(indices) <= max(indices) < len(rows)
    null, signal = ([sum(coef * rows[i][column] for coef, i in zip(law, indices, strict=True))
                    for law in laws] for laws, column in ((N, 2), (S, 3)))
    assert signal[0] == max(signal) == max(signal[:3])
    A, B = F(max(null), D), F(max(signal), D)
    assert 0 < A-eps <= A <= g < B-eps <= B < 1
    return {
        'indices': list(indices), 'selected_rows': [rows[i][:4] for i in indices],
        'null_dots': null, 'signal_outer_dots': signal,
        'good_size': list(map(str, (A-eps, A))), 'good_miss': list(map(str, (B-eps, B))),
        'charged_size': list(map(str, (charge(A-eps), charge(A)))),
        'charged_miss': list(map(str, (charge(B-eps), charge(B)))),
        'charged_size_slack': str(target - charge(A)),
        'charged_miss_excess': list(map(str, (charge(B-eps)-target, charge(B)-target))),
    }

indices = (7961, 7634, 7825, 7817, 7817, 7821, 7821, 7821, 7820)
new = evaluate(indices)
previous = evaluate(old['new_indices'])
earlier = evaluate(old['old_indices'])
assert previous['null_dots'] == old['null_dot_numerators']
assert previous['signal_outer_dots'] == old['signal_dot_numerators']
assert earlier['null_dots'] == old['old_null_dot_numerators']
assert earlier['signal_outer_dots'] == old['old_signal_dot_numerators']
assert previous['charged_size'] == new['charged_size']
assert new['charged_size'][1] == '5500306021703/550032381560000'
assert new['charged_miss'] == ['1101844602753/110006476312000', '1101844744543/110006476312000']
assert new['null_dots'] == [19844299245480,19883361642920,19102113731240,
                           19141176128680,19844299281480,19883361678920]
assert new['signal_outer_dots'] == [19915789682600,19789998836560,19774877950240,
                                  19607053777040,19378350962480,19363230076160]
upper = F(new['charged_miss'][1])
gain = F(previous['charged_miss'][1]) - upper
actual_gain = F(previous['charged_miss'][0]) - upper
assert gain == F(28297973, 1100064763120000)
assert actual_gain == F(26880073, 1100064763120000)

# Check every price on every catalogue label using exact Python integers.
p, q, v = 3928426, 6385480, 10000000
costs = [[(p*N[1][j]+q*N[5][j])*row[2] + v*S[0][j]*row[3] for row in rows]
         for j in range(9)]
minima = list(map(min, costs))
m = sum(minima)
M = max(new['signal_outer_dots'])
assert m == 404231428612347289760
lines = enumeration.read_text().splitlines()
assert len(lines) == 14
checks = []
for offset, cap in enumerate((int(D*g), int(D*(g+eps)))):
    extra_limit = (p+q)*cap + v*M - m
    lines_for_cap = [line.split() for line in lines[7*offset:7*(offset+1)]]
    assert lines_for_cap[0] == ['cap', str(cap), 'sum_minimum', str(m),
                               'maximum_extra', str(extra_limit)]
    assert lines_for_cap[1] == ['minima', *map(str, minima)]
    assert lines_for_cap[2] == ['minimizers', *(str(c.index(low)) for c, low in zip(costs, minima))]
    qualified = [[i for i, x in enumerate(c) if x-low <= extra_limit]
                 for c, low in zip(costs, minima)]
    counts = list(map(len, qualified))
    distinct_pairs = [len({rows[i][2:4] for i in labels}) for labels in qualified]
    assert lines_for_cap[3] == ['candidate_counts', *map(str, counts)]
    assert lines_for_cap[6] == ['minimum', str(max(new['null_dots'])), str(M), *map(str, indices)]
    checks.append(dict(proxy_cap=cap, maximum_extra=extra_limit, counts=counts,
                       distinct_pairs=distinct_pairs, minimum_proxy_miss=M))
L = F(5658541131746, 2**48-1)
assert support.read_text().splitlines()[-1].split() == ['1293', str(L.numerator)]
lower = charge(L-w*g)
assert lower == F(old['optimum_charged_miss_interval'][0])
minimax_lower = charge(L/(1+w))
assert minimax_lower == F(old['minimax_charged_interval'][0])
assert lower < target < F(new['charged_miss'][0]) <= upper
accepted = [charge(F(9933257669, Q)), charge(F(9929320990, Q))]
assert list(map(str, accepted)) == old['PR3014_cap1294_charged_upper']
assert max(accepted) < target
assert F(5670757493346, 2**48-1) > (1+w)*g > L

# Exact expectation when the common pre-active failure probability is a.
cost = {str(n): {'good': n, 'forced_no_call': 0, 'expected_at_fixed_a': str(n*(1-a)),
                 'expected_if_common_failure_in_0_to_a': [str(n*(1-a)), str(n)]}
        for n in (1293, 1294)}
assert F(cost['1294']['expected_at_fixed_a'])-F(cost['1293']['expected_at_fixed_a']) == 1-a
dual_only = charge(F(m-(p+q)*int(D*(g+eps)), v*D)-eps)
assert target < dual_only <= F(new['charged_miss'][0])

print(json.dumps({
    'fixed_R127': new, 'fixed_R126': previous, 'fixed_R124': earlier,
    'catalogue_labels': labels,
    'root_position_multiplicity': dict(Counter(indices)),
    'root_selected_risk_pair_label_lists': [
        [row[0] for row in rows if row[2:4] == rows[i][2:4]] for i in sorted(set(indices))],
    'reduced_cost_minima': minima, 'reduced_cost_checks': checks,
    'charged_miss_upper_gain_vs_R126': str(gain),
    'charged_actual_miss_gain_at_least_vs_R126': str(actual_gain),
    'charged_miss_dual_only_catalogue_lower': str(dual_only),
    'charged_miss_catalogue_optimum_interval': new['charged_miss'],
    'charged_miss_all_nine_optimum_interval': list(map(str, (lower, upper))),
    'charged_max_of_two_risks_optimum_interval': list(map(str, (minimax_lower, upper))),
    'charged_cap1294_upper_size_and_miss': list(map(str, accepted)),
    'fixed_R3014_cap1293_charged_size_upper': str(charge(F(9933257537, Q))),
    'fixed_R3014_cap1293_charged_miss_interval': [
        str(charge(F(199558187, 20000000000))), str(charge(F(9977910643, Q)))],
    'paid_attempt_costs': cost,
}, indent=2, allow_nan=False))
