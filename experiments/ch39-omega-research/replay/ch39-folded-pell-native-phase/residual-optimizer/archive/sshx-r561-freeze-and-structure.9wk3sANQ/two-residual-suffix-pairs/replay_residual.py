"""Replay the residual Pell suffix obstruction with pinned read-only archives."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

EVIDENCE = Path('/tmp/ch39-8453-evidence')
ARCHIVE = EVIDENCE / 'sshx-r560-real-gap.Mix1LIfX/all-depth-frontier-invariant'
ENDPOINT = EVIDENCE / 'sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh/depth119-to-122-endpoint'
INCLUSIVE_AUDIT = EVIDENCE / 'sshx-r546-physical-closure-and-sharper-bound.yxuCor1a/strict-119-port-audit/AUDIT.md'
PINS = {
    ARCHIVE / 'proof.md': 'e740a5ef04b28a7ee1adf446cacdbcf9119729c4f4efbaf27543b89fb8bc0cae',
    ARCHIVE / 'frontier.py': '3250249f8b3c5f0b9bb126f24eee57d8bae84c11f48ea45c17e41bd3b63abf8f',
    ARCHIVE / 'frontier-receipt.json': '2a119a614d5285acf983523bf11609a038928f58ef13a5e15e470dc0ce77939d',
    ENDPOINT / 'PROOF.md': '58d36d7863070d4061678a026fce2fbc62f2fb21310388fb942b8c911a968e8b',
    ENDPOINT / 'endpoint-data.json': '7c8937dc2f3df2acef8ea6678dc950e057eed5ab77b8e56a883899f738d35d27',
    INCLUSIVE_AUDIT: 'b293ecd95f0a0631414b5c26be6f5d908d0b69877ce30c8d6bd864ece06e6050',
}
SCALE = 10**100
WITNESS_PREFIX = '31132231'
MAX_CONTEXT = 9


def load_sources():
    raw = {path: path.read_bytes() for path in PINS}
    for path, payload in raw.items():
        assert hashlib.sha256(payload).hexdigest() == PINS[path], path
    frontier = SimpleNamespace(**run_path(str(ARCHIVE / 'frontier.py')))
    inputs = frontier.source_bytes()
    arithmetic = SimpleNamespace(**run_path(str(frontier.PHASE / 'tie-124/matched.py')))
    return raw, frontier, inputs, arithmetic


def follow(edges, word, tag=0):
    for row in word:
        tag = edges[tag][int(row) - 1]
    return tag


def chart_word(arithmetic, enc, word):
    state = (arithmetic.Interval(Q(3, 4)), *(arithmetic.Interval(0) for _ in range(3)))
    for row in word:
        state = enc.step(state, row)
    return state


def exact_depth_record(arithmetic, enc, word):
    state = chart_word(arithmetic, enc, word)
    ratio = state[0]
    score = arithmetic.score(state)
    outside = ratio.hi < enc.window.lo or ratio.lo > enc.window.hi
    return {
        'ratio_e100': ratio.grid_pair(SCALE),
        'score_e100': score.grid_pair(SCALE),
        'excluded': outside or score.hi < Q(196, 25) * arithmetic.GRID,
    }


def scan(frontier, arithmetic, strength, window, word, path, error, suffix, advantage):
    enc = arithmetic.Enclosure(strength, window, window)
    previous = [None]
    layers = []
    for length in range(MAX_CONTEXT + 1):
        contexts = [''] if length == 0 else [row + tail for tail in previous for row in '123']
        if not contexts:
            break
        candidates = {}
        for context in sorted(contexts):
            record = frontier.contrast_bound(arithmetic, strength, window, word, path, error, context + suffix)
            if record['score_minus_tail_e100'][1] >= advantage:
                record['rooted_exact_depth'] = exact_depth_record(arithmetic, enc, context + suffix)
            candidates[context] = record
        previous = [
            context for context, record in candidates.items()
            if record['score_minus_tail_e100'][1] >= advantage
        ]
        layers.append({
            'depth': len(suffix) + length,
            'contexts': candidates,
            'survivors_at_this_or_greater_depth': previous,
        })
    return layers


def check_optimizer(frontier, arithmetic, archived, word, enc, error):
    lo, hi = map(Q, archived['guide_optimizer']['guide_inlets'])
    left, slope_left = frontier.guide_derivative(arithmetic, word, lo, enc)
    right, slope_right = frontier.guide_derivative(arithmetic, word, hi, enc)
    assert slope_left.lo > 0 > slope_right.hi
    assert min(arithmetic.score(left).lo, arithmetic.score(right).lo) > 7 * arithmetic.GRID
    # The archived curvature and transfer proof already puts the tail optimizer
    # inside J+, within 10^-57 of the guide optimizer in log ratio.
    delta = Q('1e-57')
    assert Q(20, 3) * error < delta**2
    interval = arithmetic.Interval(Q(left[0].lo, arithmetic.GRID) * (1 - delta),
                                   Q(right[0].hi, arithmetic.GRID) / (1 - delta))
    assert enc.window.lo < interval.lo < interval.hi < enc.window.hi
    assert interval.hi - interval.lo < arithmetic.GRID // 10**43 * 2
    assert list(interval.grid_pair(SCALE)) == archived['guide_optimizer']['tail_optimizer_ratio_e100']
    return interval, {
        'guide_inlets': [str(lo), str(hi)],
        'log_score_derivative_e100': [slope_left.grid_pair(SCALE), slope_right.grid_pair(SCALE)],
        'tail_optimizer_ratio_e100': interval.grid_pair(SCALE),
    }


def steering_targets(first_window, second_window):
    # The archived amplification proof with continuations of at most 84 rows.
    backward = Q(10, 11)
    exit_ratio = 2 * Q(5, 4)**84
    assert 4 * exit_ratio**2 * backward**560 / (1 - backward**2) < 1
    assert 2 * Q(236, 225)**363 < 2**30
    radius = Q('1e-48')
    inverse_margin = radius / ((1 + radius) * 2**30)
    assert 10 * Q(1, 500)**22 < inverse_margin
    targets = []
    for lower, upper in (first_window, second_window):
        center = (lower + upper) / 2
        inside = (center / (1 + radius), center * (1 + radius))
        assert lower < inside[0] < inside[1] < upper < 2
        targets.append([str(x) for x in inside])
    return {
        'block_parameter_m': 22,
        'maximum_continuation_length': 84,
        'amplification_upper': 2**30,
        'inverse_margin_lower': str(inverse_margin),
        'interior_ratio_windows_1322_then_2322': targets,
    }


def main():
    raw, frontier, inputs, arithmetic = load_sources()
    archived = json.loads(raw[ARCHIVE / 'frontier-receipt.json'])
    tie = json.loads(inputs[frontier.PHASE / 'tie-124/receipt.json'])
    quotient = frontier.quotient(inputs[frontier.REPLAY / 'ch39-folded-pell-native-language.py'])
    edges = quotient['TRANSITIONS']
    eta = tuple(map(Q, archived['strength_bracket']))
    window = tuple(Q(x, archived['original_terminal_window_denominator'])
                   for x in archived['original_terminal_window_numerators'])
    enc = arithmetic.Enclosure(eta, window, window)
    guide = archived['guide_word']
    assert guide == tie['guide']['period'] * tie['guide']['periods_in_finite_guide'] + tie['guide']['ending']
    path = arithmetic.trace(guide, arithmetic.Interval(*map(Q, tie['guide']['inlet_bracket'])), enc.c, enc.e)
    guide_endpoints = [
        arithmetic.trace(guide, arithmetic.Interval(Q(inlet)), enc.c, enc.e)[-1][0]
        for inlet in tie['guide']['inlet_bracket']
    ]
    assert guide_endpoints[0].hi < enc.window.lo <= enc.window.hi < guide_endpoints[1].lo
    error = arithmetic.weighted(guide)
    assert error == Q(archived['guide_transfer_error'])
    residual = [
        suffix for suffix, record in archived['physical_even_suffixes'].items()
        if record['score_minus_tail_e100'][1] >= 0
    ]
    assert len(archived['physical_even_suffixes']) == 58
    assert [suffix[:4] for suffix in residual] == ['1322', '2322']
    comparator = WITNESS_PREFIX + residual[0]
    mirror = comparator.translate(frontier.MIRROR)
    assert follow(edges, '31') == 0 and follow(edges, '32', 2) == 2
    assert follow(edges, '2') == 2 and follow(edges, comparator) == 4 and follow(edges, '2' + mirror) == 10
    witness = frontier.contrast_bound(arithmetic, eta, window, guide, path, error, comparator)
    advantage = witness['score_minus_tail_e100'][0]
    assert advantage > 0

    layers = {suffix: scan(frontier, arithmetic, eta, window, guide, path, error, suffix, advantage)
              for suffix in residual}
    first, second = (layers[suffix] for suffix in residual)
    assert not second[-1]['survivors_at_this_or_greater_depth']
    for layer in first + second:
        for entry in layer['contexts'].values():
            if 'rooted_exact_depth' in entry:
                assert entry['rooted_exact_depth']['excluded']
    optimizer, optimizer_record = check_optimizer(frontier, arithmetic, archived, guide, enc, error)
    upper = max(record['score_minus_tail_e100'][1] for record in first[-1]['contexts'].values())
    threshold = Q(196, 25)
    squared_radius = Q(20, 3) * Q(upper - advantage, SCALE) / (threshold - Q(upper, SCALE))
    radius = Q('2.9e-47')
    assert 0 < squared_radius < radius**2
    tightened = arithmetic.Interval(Q(optimizer.lo, arithmetic.GRID) * (1 - radius),
                                   Q(optimizer.hi, arithmetic.GRID) / (1 - radius))
    assert enc.window.lo < tightened.lo < tightened.hi < enc.window.hi
    narrowed_window = tuple(Q(value, SCALE) for value in tightened.grid_pair(SCALE))
    second_window = tuple(Q(value, SCALE) for value in
                          archived['physical_even_suffixes'][residual[1]]['refined_terminal_ratio_e100'])
    steering = steering_targets(narrowed_window, second_window)
    return {
        'source_sha256': {str(path): digest for path, digest in PINS.items()},
        'strength_bracket': archived['strength_bracket'],
        'original_ratio_interval': [str(x) for x in window],
        'optimizer': optimizer_record,
        'witness': {'period': '31', 'ending': comparator, 'terminal_tag': 4,
                    'exchanged_period': '32', 'exchanged_ending': mirror, 'exchanged_terminal_tag': 10,
                    **witness},
        'layers': layers,
        'ratio_steering': steering,
        'remaining_ratio_condition': {
            'minimum_depth': first[-1]['depth'] + 1,
            'score_minus_old_tail_upper_e100': upper,
            'squared_log_radius_upper': str(squared_radius),
            'strict_log_radius': str(radius),
            'terminal_ratio_e100': tightened.grid_pair(SCALE),
        },
    }


if __name__ == '__main__':
    print(json.dumps(main(), indent=2, sort_keys=True))
