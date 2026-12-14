"""Replay the arbitrary-depth signed bounds with read-only pinned inputs."""

import ast
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace


EVIDENCE = Path('/tmp/ch39-8453-evidence')
ROOT124 = EVIDENCE / '8453-depth124-closure-root.qOFUI7LW'
ROOT126 = EVIDENCE / '8453-depth126-root.xywacD5Z'
REPLAY = ROOT124 / 'relocated delivery/experiments/ch39-omega-research/replay'
PHASE = REPLAY / 'ch39-folded-pell-native-phase'
MIRROR = str.maketrans('12', '21')
SIGNED_GRID = 10**100
THRESHOLD = Q(196, 25)
PINS = {
    ROOT124 / 'landed-full.stdout': '0b2851dc69e98716fe14c88913b7680a67389e7d2fa77cc6469084223ac55768',
    ROOT126 / 'landed-depth-126.json': 'a048f69d2a043b7e5ee5a8c920031a6beb289c156048f86c8f77e54054fdcebc',
    PHASE / 'closure-124/original/tail.stdin': '1e8ec6f535ddd66a6793383ae81bd0ee91244836a1f05246cb02b16c109020da',
    PHASE / 'closure-124/original/tail.stdout': 'bd5e292edee49d3dbf072fe74d561770c33b7ec8c5b08b1d7f3fbdbc4e9a934a',
    PHASE / 'tie-124/receipt.json': 'c5a9425080f1a49f986c4874da5c7f8f42431ed524b6f86b86e06c84698b2420',
    PHASE / 'tie-124/endpoint-window.json': '846a0e08bc000a1d2d8760453a492cf18a5fc2313fc289f3b98b801fe625f3a0',
    PHASE / 'tie-124/matched.py': 'b4779a22a5ca6df81534a7297a3e8f5cc9fb31cd08bbbb23cfb5fc4af3bb6d95',
    PHASE / 'inputs.json': 'a996853af7e7af1d3f606ac59eb8aac704b81db01d796332ea209f690807e0e4',
    PHASE / 'asymptotic.md': 'a72ec34b324245daac4532cdc8a215be3130cf16e53d6977fcfdebe0926fcc0a',
    REPLAY / 'ch39-folded-pell-native-language.py': 'f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08',
    REPLAY / 'ch39-folded-pell-fixed-retention.md': '1ebbf135641fb9c3997b987149e751860983aace924f0e9f1414af257ad48682',
    REPLAY / 'ch39-folded-pell-all-tags-closure.md': '9b6d0ae2c7922ffbcd6d11ad79db09f928051178a274b6e91174905541d00d02',
    REPLAY / 'ch39-folded-pell-profile-curvature.md': '9e1a86bb5768b839af198e513b15b83345f72b58438b25f8e1b4cbbb28999898',
}


def source_bytes():
    inputs = {path: path.read_bytes() for path in PINS}
    for path, data in inputs.items():
        assert hashlib.sha256(data).hexdigest() == PINS[path], path
    return inputs


def quotient(source):
    names = {'TRANSITIONS', 'ACCEPTING'}
    parsed = ast.parse(source)
    return {
        target.id: ast.literal_eval(statement.value)
        for statement in parsed.body if isinstance(statement, ast.Assign)
        for target in statement.targets if isinstance(target, ast.Name) and target.id in names
    }


def orient_suffixes(edges, accepting, canonical, guide):
    def follow(word, tag=0):
        for row in word:
            tag = edges[tag][int(row) - 1]
        return tag

    even = {0, 4, 5, 6, 7, 8, 14, 15}
    odd = set(range(16)) - even
    assert {target for tag in even for target in edges[tag]} == odd
    assert {target for tag in odd for target in edges[tag]} == even
    assert accepting == {0, 2, 4, 10}
    assert follow(guide['period']) == 0 and follow(guide['ending']) == 4
    assert follow('2') == 2 and follow(guide['period'].translate(MIRROR), 2) == 2
    assert follow(guide['ending'].translate(MIRROR), 2) == 10
    assert len(canonical) == 58 and {len(word) for word in canonical} == {74}
    exchanged = {word.translate(MIRROR) for word in canonical}
    assert canonical.isdisjoint(exchanged)
    for word in canonical:
        mirror = word.translate(MIRROR)
        assert {follow(word, tag) for tag in even} == {14}
        assert {follow(word, tag) for tag in odd} == {10}
        assert {follow(mirror, tag) for tag in even} == {4}
        assert {follow(mirror, tag) for tag in odd} == {9}
        assert follow('2' + word) == 10
    return {'even': sorted(even), 'odd': sorted(odd), 'even_exchanged_tag': 4,
            'odd_canonical_tag': 10, 'even_canonical_tag': 14, 'odd_exchanged_tag': 9}


def contrast_bound(a, eta, window, guide_word, guide_path, error, suffix):
    enc = a.Enclosure(eta, window, window)
    cut = enc.window
    for row in reversed(suffix):
        cut /= enc.c if row == '3' else enc.side_gain
    cut = Q(cut.lo, a.GRID), Q(cut.hi, a.GRID)
    enc = a.Enclosure(eta, window, cut)
    candidate = enc.candidate_trace('', suffix)
    shared = a.trailing_word(suffix, guide_word)
    length = len(shared) + 1
    contrast, divisor = a.backward_contrast(shared, guide_path[-length:], candidate[-length:], enc)
    return {
        'candidate_initial_ratio_e166': [enc.cut.lo, enc.cut.hi],
        'shared_rows': len(shared),
        'divisor_lower_e12': divisor * 10**12 // a.GRID,
        'score_minus_tail_e100': (contrast + a.Interval(-error, error)).grid_pair(SIGNED_GRID),
    }


def guide_derivative(a, word, inlet, enc):
    state = (a.Interval(inlet), a.Interval(0), a.Interval(0), a.Interval(0))
    slopes = (a.Interval(0),) * 3
    for row in word:
        jacobian = a.matrix(row, state, state, enc.c, enc.e)
        speed = a.Interval(1)
        if row != '3':
            signed_e = enc.e if row == '1' else -enc.e
            speed += signed_e * slopes[2] / (1 + signed_e * state[3])
        slopes = tuple((m * state[0] + a.dot(rest, slopes)) / speed
                       for m, *rest in jacobian[1:])
        state = enc.step(state, row)
    ratio, ss, t, _ = state
    derivative = 2 * ratio / (1 + ratio) - 2 * ratio * ratio / (1 + ratio * ratio)
    derivative -= slopes[0] / (1 - ss) + 2 * slopes[1] / (1 + t)
    return state, derivative


def optimizer(a, guide_word, guide_inlets, enc, error):
    lo, hi = guide_inlets
    for _ in range(65):
        inlet = (lo + hi) / 2
        _, derivative = guide_derivative(a, guide_word, inlet, enc)
        if derivative.lo > 0:
            lo = inlet
        elif derivative.hi < 0:
            hi = inlet
        else:
            break
    lower_state, lower_derivative = guide_derivative(a, guide_word, lo, enc)
    upper_state, upper_derivative = guide_derivative(a, guide_word, hi, enc)
    assert lower_derivative.lo > 0 > upper_derivative.hi
    # Score transfer and curvature bound the separation between the two optimizers.
    delta = Q('1e-57')
    assert Q(20, 3) * error < delta**2
    assert (a.score(lower_state).lo > 7 * a.GRID and a.score(upper_state).lo > 7 * a.GRID)
    lower = Q(lower_state[0].lo, a.GRID)
    upper = Q(upper_state[0].hi, a.GRID)
    assert Q(3, 4) < lower < upper < Q(4, 3)
    # Finite-guide curvature and transfer put the tail maximum inside J+.
    window_lo = Q(enc.window.lo, a.GRID)
    window_hi = Q(enc.window.hi, a.GRID)
    separation = Q('1e-29')
    assert window_lo * (1 + separation) < lower and upper * (1 + separation) < window_hi
    log_separation = separation / (1 + separation)
    drop = Q(3, 20) * log_separation**2
    assert 7 * drop / (1 + drop) > 2 * error
    tail_range = a.Interval(lower * (1 - delta), upper / (1 - delta))
    assert tail_range.hi - tail_range.lo < a.GRID // 10**42
    return {
        'guide_inlets': list(map(str, (lo, hi))),
        'guide_log_score_derivative_e100': [lower_derivative.grid_pair(SIGNED_GRID),
                                            upper_derivative.grid_pair(SIGNED_GRID)],
        'guide_terminal_ratio_e100': a.Interval(lower, upper).grid_pair(SIGNED_GRID),
        'tail_optimizer_ratio_e100': tail_range.grid_pair(SIGNED_GRID),
    }


def main():
    inputs = source_bytes()
    depth124 = json.loads(inputs[ROOT124 / 'landed-full.stdout'])
    depth126 = json.loads(inputs[ROOT126 / 'landed-depth-126.json'])
    tie = json.loads(inputs[PHASE / 'tie-124/receipt.json'])
    endpoint = json.loads(inputs[PHASE / 'tie-124/endpoint-window.json'])
    phase = json.loads(inputs[PHASE / 'inputs.json'])
    dfa = quotient(inputs[REPLAY / 'ch39-folded-pell-native-language.py'])
    tags = orient_suffixes(dfa['TRANSITIONS'], dfa['ACCEPTING'], set(phase['suffixes']), tie['guide'])
    denominator = endpoint['dyadic_denominator']
    numerators = endpoint['terminal_window_numerators']
    strength = endpoint['strength_bracket']
    assert denominator == depth126['denominator'] == tie['terminal_window_denominator'] == 2**128
    assert numerators == depth126['terminal_window_e128_binary'] == tie['terminal_window_e128_binary']
    assert strength == depth126['closed_strength_bracket'] == tie['eta_bracket']
    assert depth124['terminal']['ratio_window'] == {'denominator': denominator, 'numerators': numerators}
    assert depth124['conditional_ceilings'][-1] == 0
    assert depth124['terminal']['native_direction_counts'] == {'above': 38, 'below': 3258586, 'overlap': 0}
    assert depth126['frontier_class_intervals'] == 78300 and depth126['minimum_terminal_gap_numerator'] > 0
    assert set(depth126['per_suffix']) == set(phase['suffixes'])

    a = SimpleNamespace(**run_path(str(PHASE / 'tie-124/matched.py')))
    eta = tuple(map(Q, strength))
    window = tuple(Q(n, denominator) for n in numerators)
    enc = a.Enclosure(eta, window, window)
    guide = tie['guide']
    guide_word = guide['period'] * guide['periods_in_finite_guide'] + guide['ending']
    guide_inlets = tuple(map(Q, guide['inlet_bracket']))
    error = a.weighted(guide_word)
    assert error == 5 * Q(5, 8)**232 * Q(17, 40)**192 < Q('5e-116')
    left, right = [a.trace(guide_word, a.Interval(r), enc.c, enc.e)[-1][0] for r in guide_inlets]
    assert left.hi < enc.window.lo <= enc.window.hi < right.lo
    guide_path = a.trace(guide_word, a.Interval(*guide_inlets), enc.c, enc.e)
    records = {}
    for canonical in sorted(phase['suffixes']):
        suffix = canonical.translate(MIRROR)
        records[suffix] = contrast_bound(a, eta, window, guide_word, guide_path, error, suffix)
    survivors = {s for s, row in records.items() if row['score_minus_tail_e100'][1] >= 0}
    assert sorted(s[:4] for s in survivors) == ['1322', '2322']
    assert max(record['score_minus_tail_e100'][1] for s, record in records.items()
               if s not in survivors) == -11715433558888857
    s2322 = next(s for s in survivors if s.startswith('2322'))
    preceding_33 = contrast_bound(a, eta, window, guide_word, guide_path, error, '33' + s2322)
    assert preceding_33['score_minus_tail_e100'][1] == -118634521016891
    assert min(row['divisor_lower_e12'] for row in (*records.values(), preceding_33)) >= 812898482373

    opt = optimizer(a, guide_word, guide_inlets, enc, error)
    opt_lo, opt_hi = (Q(n, SIGNED_GRID) for n in opt['tail_optimizer_ratio_e100'])
    for suffix in sorted(survivors):
        record = records[suffix]
        upper = Q(record['score_minus_tail_e100'][1], SIGNED_GRID)
        squared = Q(20, 3) * upper / (THRESHOLD - upper)
        delta = Q('3.8e-43' if suffix.startswith('1322') else '3.4e-43')
        assert 0 < squared < delta**2
        refined = a.Interval(opt_lo * (1 - delta), opt_hi / (1 - delta))
        assert enc.window.lo < refined.lo < refined.hi < enc.window.hi
        record['conditional_log_radius_squared'] = str(squared)
        record['refined_terminal_ratio_e100'] = refined.grid_pair(SIGNED_GRID)
        record['log_radius_upper'] = str(delta)

    report = {
        'depth124': depth124['terminal']['native_direction_counts'],
        'depth126': {'classes': depth126['frontier_class_intervals'],
                     'minimum_gap_numerator': depth126['minimum_terminal_gap_numerator'],
                     'gap_denominator': denominator},
        'source_sha256': {str(k): v for k, v in PINS.items()},
        'strength_bracket': strength,
        'original_terminal_window_numerators': numerators,
        'original_terminal_window_denominator': denominator,
        'quotient': tags,
        'guide_word': guide_word,
        'guide_transfer_error': str(error),
        'guide_optimizer': opt,
        'physical_even_suffixes': records,
        'physical_even_preceding_33': {'suffix': '33' + s2322, **preceding_33},
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
