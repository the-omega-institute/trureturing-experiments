"""Recompute the 2311 versus L margins and certify native unequal-ratio comparisons."""
import ast
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

EVIDENCE = Path('/tmp/ch39-8453-evidence')
R545 = EVIDENCE / 'sshx-r545-critical-native-cuts.CEajcQjd/edited-tail-next-lift'
R544 = EVIDENCE / 'sshx-r544-sharpen-and-land.5F2jOqGw/portable-L-tail-proof-audit'
TRIALS = EVIDENCE / 'sshx-r542-reachable-122-and-tail-sign.pQpV5o4J/gap-comparator-variations/receipt.json'
INPUTS = R544 / 'certificate/inputs.json'
DFA = R544 / 'certificate/sources/ch39-folded-pell-native-language.py'
EXPECTED = R545 / 'signed-data.json'
PROPOSALS = R545 / 'inlet-proposals.json'
ARITHMETIC = R544 / 'independent.py'

arithmetic = run_path(str(ARITHMETIC))
I, D, UNIT = (arithmetic[key] for key in ('I', 'D', 'UNIT'))
path, matrix, tangent = (arithmetic[key] for key in ('path', 'matrix', 'tangent'))
paired, dot, score = (arithmetic[key] for key in ('paired', 'dot', 'score'))
T = Q(196, 25)


def read_json(file):
    return json.loads(file.read_text())


def cost(word):
    centers = word.count('3')
    return 5 * Q(5, 8)**(len(word)-centers) * Q(17, 40)**centers


def action(word, edges):
    outputs = []
    for start in range(len(edges)):
        tag = start
        for symbol in word:
            tag = edges[tag][int(symbol)-1]
        outputs.append(tag)
    return outputs


def matched_path(word, inlet, target, c):
    lo, hi = map(Q, inlet)
    assert 0 < lo < hi
    lower_terminal = path(word, I.point(lo), c)[-1][0]
    upper_terminal = path(word, I.point(hi), c)[-1][0]
    assert lower_terminal.high < target.low <= target.high < upper_terminal.low
    return path(word, I.bounds(lo, hi), c)


def matched_difference(shared, left, right, target, c):
    """Eliminate the ratio backwards, with a zero terminal ratio difference."""
    ratio_constraint = (0, 0, 0)
    terminal = (D.lift(target), *paired(left[-1], right[-1])[1:])
    score_constraint = score(terminal).row[1:]
    pivot_min = UNIT
    transitions = zip(shared, left[:-1], right[:-1], strict=True)
    for symbol, first, second in reversed(list(transitions)):
        row, *transverse = matrix(symbol, first, second, c)
        columns = list(zip(*transverse, strict=True))
        pivot = row[0] - dot(ratio_constraint, columns[0])
        assert pivot.low > 0
        pivot_min = min(pivot_min, pivot.low)
        ratio_constraint = tuple(
            (dot(ratio_constraint, col) - a)/pivot
            for col, a in zip(columns[1:], row[1:], strict=True)
        )
        score_on_ratio = dot(score_constraint, columns[0])
        score_constraint = tuple(
            dot(score_constraint, col) + score_on_ratio * constraint
            for col, constraint in zip(columns[1:], ratio_constraint, strict=True)
        )
    return dot(score_constraint, [y-x for x, y in zip(left[0][1:], right[0][1:], strict=True)]), pivot_min


def score_derivative(word, states, c):
    d = tangent(word, states, c)
    assert d[0].low > 0
    value = score(paired(states[-1], states[-1]))
    return value.a, dot(value.row, d)/d[0]


def absolute_upper(value):
    return Q(max(abs(value.low), abs(value.high)), UNIT)


def decimal_ceiling(value, digits):
    return (value * 10**digits).__ceil__()


def decimal_floor(value, digits):
    return (value * 10**digits).__floor__()


def compare_window(words, inlets, bounds, anchor, c, expected, sign):
    target = I.bounds(*bounds)
    paired_paths = [matched_path(w, inlet, target, c) for w, inlet in zip(words, inlets, strict=True)]
    shared_size = next(i for i, (l, f) in enumerate(zip(*map(reversed, words), strict=True)) if l != f)
    assert shared_size == expected['shared_rows'] == 74
    guide, minimum_pivot = matched_difference(
        words[0][-shared_size:], *(states[-shared_size-1:] for states in paired_paths), target, c
    )
    digits = -expected['gap_scale_power']
    costs = [cost(w) for w in words]
    transfer = sum(costs)
    common = guide + I.bounds(-transfer, transfer)
    # Each native word and each profile has a single cost relative to its guide.
    reverse_bounds = common.out(digits)
    archived_bounds = expected['profile_gap']
    assert archived_bounds == expected['matched_finite_gap']
    assert min(reverse_bounds[1], archived_bounds[1]) >= max(reverse_bounds[0], archived_bounds[0])
    assert decimal_ceiling(transfer, 175) == expected['combined_guide_transfer_upper_e175']
    assert all(sign*bound > 0 for bound in reverse_bounds)
    derivatives = [absolute_upper(score_derivative(w, states, c)[1])
                   for w, states in zip(words, paired_paths, strict=True)]
    # Round the derivative bound up to a power of ten for a readable certificate.
    derivative_power = next(p for p in range(-100, 5) if sum(derivatives) <= Q(10)**p)
    derivative_bound = Q(10)**derivative_power
    window_radius = min(anchor-bounds[0], bounds[1]-anchor)
    assert window_radius > 0
    signed_margin = Q(min(sign*x for x in reverse_bounds), 10**digits)
    radius_power = next(
        p for p in range(-2, -150, -1)
        if Q(10)**p <= window_radius and derivative_bound * Q(10)**p <= signed_margin/2
    )
    radius = Q(10)**radius_power
    native_own_ratios_margin = signed_margin - derivative_bound*radius
    score_bounds = [score((target, *states[-1][1:])) + I.bounds(-error, error)
                    for states, error in zip(paired_paths, costs, strict=True)]
    assert [value.out(15) for value in score_bounds] == expected['profile_scores_e15']
    assert all(value.low > 4*UNIT for value in score_bounds)
    if anchor != CENTER:
        assert all(value.high < T*UNIT for value in score_bounds)
    return {
        'ratio_closed': list(map(str, bounds)),
        'anchor': str(anchor),
        'guide_rows_L_F': list(map(len, words)),
        'shared_rows': shared_size,
        'backward_pivot_lower_e12': minimum_pivot*10**12//UNIT,
        'single_combined_transfer_upper_e175': decimal_ceiling(transfer, 175),
        'squared_score_bounds_L_F_e15': [value.out(15) for value in score_bounds],
        'gap_unit_power': -digits,
        'profile_and_native_matched_gap': reverse_bounds,
        'archived_profile_and_native_matched_gap': archived_bounds,
        'sum_guide_abs_ratio_derivatives_upper_power': derivative_power,
        'native_own_ratios_half_width_power': radius_power,
        'native_own_ratios_signed_margin_floor': decimal_floor(native_own_ratios_margin, digits),
    }


def optimized_excess(word, trial, j_bounds):
    c = I.point(1-Q(trial['eta']))
    states = path(word, I.point(Q(trial['pure_inlet'])), c)
    ratio = states[-1][0]
    assert j_bounds[0] < Q(ratio.low, UNIT) <= Q(ratio.high, UNIT) < j_bounds[1]
    value, derivative = score_derivative(word, states, c)
    slope = absolute_upper(ratio * derivative / value)
    assert slope < Q('1e-100')
    log_gain = 5*slope*slope/3
    assert log_gain < Q(1, 2)
    error = cost(word)
    optimized = I.bounds(Q(value.low, UNIT) - T - error,
                         Q(value.high, UNIT)*(1+2*log_gain) - T + error)
    assert optimized.out(115) == trial['optimized_squared_excess_e115']
    return optimized.out(115)


def center_slope_bound(word, inlet, j, c):
    guide = matched_path(word, inlet, j, c)
    lo, hi = map(Q, inlet)
    middle = I.point((lo+hi)/2)
    terminal_speed = tangent(word, guide, c)[0]
    inverse = middle + (I.point(CENTER)-path(word, middle, c)[-1][0])/terminal_speed
    assert inverse.low > 0
    value, derivative = score_derivative(word, path(word, inverse, c), c)
    assert value.low > 7*UNIT
    return absolute_upper(CENTER * derivative / value)


config = read_json(INPUTS)
CENTER = Q(config['R0'])


def main():
    weights = read_json(TRIALS)
    expected = read_json(EXPECTED)
    proposals = read_json(PROPOSALS)
    eta = tuple(map(Q, config['eta_closed']))
    assert eta == tuple(map(Q, expected['eta_closed']))
    c = I.bounds(1-eta[1], 1-eta[0])
    radius = sum(map(Q, config['r_summands']))
    j_bounds = CENTER/(1+2*radius), CENTER*(1+2*radius)
    assert j_bounds == tuple(map(Q, expected['J_exact_closed']))

    assignments = {target.id: ast.literal_eval(node.value)
                   for node in ast.parse(DFA.read_text()).body if isinstance(node, ast.Assign)
                   for target in node.targets if isinstance(target, ast.Name)
                   and target.id in {'TRANSITIONS', 'ACCEPTING'}}
    edges, accepting = assignments['TRANSITIONS'], assignments['ACCEPTING']
    assert accepting == {0, 2, 4, 10}
    assert action('31', edges)[0] == 0
    even = {0, 4, 5, 6, 7, 8, 14, 15}
    assert all((i in even) != (j in even) for i, row in enumerate(edges) for j in row)
    l_ending = config['L']['ending']
    assert l_ending[47:51] == '3331'
    endings = l_ending, l_ending[:47] + '2311' + l_ending[51:]
    assert all(len(w) == 124 and w.endswith('231') and action(w, edges)[0] == 4 for w in endings)
    assert endings[1] == expected['ending_124']
    words = tuple('31'*150 + w for w in endings)
    long_words = tuple('31'*220 + w for w in endings)
    actions = [action(w, edges) for w in (*words, *long_words)]
    assert all(a == [4 if tag in even else 9 for tag in range(len(edges))] for a in actions)
    assert all(action('1'+w, edges)[0] == 9 for w in words)

    # With an identical prefix through the edit cut, the extra two side
    # multipliers dominate every allowed phase correction in the remainder.
    l_sides, f_sides = (sum(symbol != '3' for symbol in w[47:]) for w in endings)
    assert f_sides-l_sides == 2
    c_min, c_max = Q(16257, 20000), Q(203233, 250000)
    assert c_min <= 1-eta[1] < 1-eta[0] <= c_max
    e_max = (1-c_min)/(1+c_min)
    phase = e_max * Q(137, 10000)
    q_min = (1+c_max)/(2*c_max**2)
    shared_prefix_ratio_lower = q_min**2 * (1-phase)**f_sides / (1+phase)**l_sides
    assert shared_prefix_ratio_lower > Q(3, 2)

    inlets = weights['matched_winner_minus_L_over_old_bracket_times_J']['pure_inlet_brackets']
    signs = {'J': compare_window(words, inlets, j_bounds, CENTER, c, expected['central_F_minus_L'], 1)}
    assert signs['J']['profile_and_native_matched_gap'] == signs['J']['archived_profile_and_native_matched_gap']
    for name, sign in (('0.85', -1), ('0.90', 1), ('7', 1), ('8', -1)):
        item = proposals[name]
        anchor, half_width = Q(name), Q(item['half_width'])
        case_words = {150: words, 220: long_words}[item['guide_periods']]
        bounds = anchor-half_width, anchor+half_width
        assert bounds[1] < j_bounds[0] or j_bounds[1] < bounds[0]
        signs[name] = compare_window(case_words, [item['inlets'][k] for k in ('3331', '2311')],
                                     bounds, anchor, c, expected['off_window_F_minus_L'][name],
                                     sign)
    assert all(path(w, I.point(Q(3, 4)), c)[-1][0].high < UNIT//10**6 for w in words)
    assert all(Q(right)/Q(left) < shared_prefix_ratio_lower
               for left, right in (entry['ratio_closed'] for entry in signs.values()))

    crossings = {}
    for label, word in zip(('L', 'family_winner'), words, strict=True):
        pair = weights['crossings'][label]
        strengths = [pair[k]['eta'] for k in ('lower', 'upper')]
        margins = [optimized_excess(word, pair[k], j_bounds) for k in ('lower', 'upper')]
        assert eta[0] < Q(strengths[0]) < Q(strengths[1]) < eta[1]
        assert margins[0][0] > 0 > margins[1][1]
        crossings[label] = {'strengths': strengths, 'optimized_excess_e115': margins}
        assert crossings[label] == expected['crossings'][label]
    separation = Q(crossings['family_winner']['strengths'][0]) - Q(crossings['L']['strengths'][1])
    assert separation == Q('1.865521564324178e-86')

    bound = [center_slope_bound(word, inlet, I.bounds(*j_bounds), c)
             for word, inlet in zip(words, inlets, strict=True)]
    assert max(bound) < 3*radius/40
    additive_loss = 21*radius**2/80
    assert additive_loss > Q('561e-60') > 2*max(map(cost, words))
    # The exact balance factor gap vanishes at 3/4 and 4/3.
    for ratio in (Q(3, 4), Q(4, 3)):
        assert 4*(1+ratio)**2/(1+ratio**2) == T

    delta = Q(signs['J']['profile_and_native_matched_gap'][0], 10**100)
    l_word, f_word = words
    short = l_word[-312:]
    assert cost(short) < delta <= cost(l_word[-311:])
    assert set(action(short, edges)) == {4, 9}
    assert set(action(short.translate(str.maketrans('12', '21')), edges)) == {10, 14}
    f_lower, f_upper = crossings['family_winner']['optimized_excess_e115']
    at_f_lower = Q(f_lower[0], 10**115) - cost(f_word)
    from_f_upper = Q(-f_upper[1], 10**115) - cost(f_word)
    assert at_f_lower > 0 and from_f_upper > 0
    l_after_f_lower = delta - Q(f_lower[1], 10**115) - cost(short)
    assert l_after_f_lower > 0
    strength_results = {
        'L_profile_deficit_at_tau_e100': decimal_floor(delta, 100),
        'L_312_transfer_upper_e100': decimal_ceiling(cost(short), 100),
        'L_312_deficit_at_tau_e100': decimal_floor(delta-cost(short), 100),
        'L_424_deficit_at_tau_e100': decimal_floor(delta-cost(l_word), 100),
        'L_312_deficit_at_and_above_F_lower_in_I_e100': decimal_floor(l_after_f_lower, 100),
        'F_424_strict_excess_near_trial_ratio_at_F_lower_e115': decimal_floor(at_f_lower, 115),
        'F_424_deficit_at_and_above_F_upper_in_I_e115': decimal_floor(from_f_upper, 115),
        'F_424_deficit_on_central_band_outside_int_J_at_tau_e60':
            decimal_floor(additive_loss-2*cost(f_word), 60),
    }
    assert strength_results['L_312_deficit_at_tau_e100'] == expected['short_L_cut_at_tau']['native_deficit_lower_e100']
    return {
        'book': 8453,
        'input_sha256': {str(p): sha256(p.read_bytes()).hexdigest()
                         for p in (INPUTS, DFA, ARITHMETIC, EXPECTED, PROPOSALS, TRIALS,
                                   R545/'certify.py', R545/'proof.md')},
        'eta_closed': config['eta_closed'],
        'endings_L_F': endings,
        'guide_tag_action_for_424_and_564': actions[0],
        'identical_prefix_through_edit_cut': {
            'trailing_side_counts_L_F': [l_sides, f_sides],
            'actual_ratio_F_over_L_lower_e12': decimal_floor(shared_prefix_ratio_lower, 12),
        },
        'windows': signs,
        'crossings': crossings,
        'F_lower_minus_L_upper': str(separation),
        'center_abs_guide_log_slopes_upper_L_F_e45': [decimal_ceiling(x, 45) for x in bound],
        'threshold_margins': strength_results,
    }


if __name__ == '__main__':
    print(json.dumps(main(), indent=2, sort_keys=True, allow_nan=False))
