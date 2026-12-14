"""Exact two-context certificate for the R562 admitted period-31 comparator."""

import hashlib
import json
from collections import deque
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

R562 = Path('/tmp/ch39-8453-evidence/sshx-r562-structural-and-delivery.AOheYuGZ')
SEAT = R562 / 'residual-tail-optimizer-derivative'
ATTEMPT = R562 / 'native-run-root/6b1fd9cfb680729bc614162d/attempt-1'
PINS = {
    SEAT / 'optimizer.py': 'f501ede2ce0f60ef6dc6f66de88f1fd8e3ebd86a0c94a48a1a7cd76af3396a09',
    SEAT / 'optimizer-receipt.json': 'c7cb600616be8696e89ddf2d7d03b9fe5d6fe226642abee6384e804a7d51c3ac',
    SEAT / 'proof.md': '898ba9b6935c4e46437c5e6545a25f909e6505f08ad4e0e7afbbaff48d3fe229',
    ATTEMPT / 'status.json': '55f649df270aafcf252a34c6e7b6a65caa4bf73b7e0fc9c51c63999ad6cdd72d',
    ATTEMPT / 'result.json': '4164806c9b53b27c3d5717e56ea0ce814e85694ca42c25d8457648a9a696232c',
}
ROWS = '123'
FIRST, SECOND = '1132231132231', '2132231132231'
SCALE = 10**107
UPGRADE = Q('4e-103')


def inputs():
    for path, digest in PINS.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
    status = json.loads((ATTEMPT / 'status.json').read_bytes())
    envelope = json.loads((ATTEMPT / 'result.json').read_bytes())
    assert set(envelope) == {'conclusion', 'log_ref'}
    assert status['status'] == 'COMPLETE' and status['stage'] == 'thinking'
    assert status['carrier_exit'] == 0 and status['verdict'] == 'propose'
    assert status['work_target'] == str(SEAT)
    assert status['result_ref'] == str(ATTEMPT / 'result.json')
    assert status['completion_sentinel_ref'] == str(ATTEMPT / 'completion.sentinel')
    assert (ATTEMPT / 'carrier.exit').read_text().strip() == '0'
    assert (ATTEMPT / 'completion.sentinel').read_text().strip() == 'complete'
    assert envelope['conclusion']['verdict'] == 'propose'
    for path, digest in PINS.items():
        if path.parent == SEAT:
            assert envelope['conclusion']['verification']['artifacts'][path.name] == {
                'path': str(path), 'sha256': digest,
            }
    return json.loads((SEAT / 'optimizer-receipt.json').read_bytes())


def candidate_path(a, enc, eta, window, word):
    cut = enc.window
    for row in reversed(word):
        cut /= enc.c if row == '3' else enc.side_gain
    cut = Q(cut.lo, a.GRID), Q(cut.hi, a.GRID)
    return a.Enclosure(eta, window, cut).candidate_trace('', word)


def product_graph(edges, orient, target, stem, stopped, leaf):
    """Reverse preimage transitions, including all visits after reaching a leaf."""
    def preimage(tags, row):
        return tuple(tag for tag, exits in enumerate(edges) if exits[int(orient(row))-1] in tags)

    cut = (target,)
    for row in reversed(stem):
        cut = preimage(cut, row)
    start = ('', cut)
    ids = {start: 0}
    waiting = deque([start])
    states = []
    while waiting:
        context, cut = waiting.popleft()
        entry = {
            'context': context,
            'cut_tags': cut,
            'rooted_stop': 0 in cut,
            'stop': ('depth_87' if context == '' else stopped.get(context)),
            'cylinder': leaf.get(context),
            'edges': {},
        }
        for row in ROWS:
            child_context = context if context in leaf else row + context
            assert child_context in leaf or child_context in stopped
            next_state = (child_context, preimage(cut, row))
            if next_state not in ids:
                ids[next_state] = len(ids)
                waiting.append(next_state)
            entry['edges'][orient(row)] = ids[next_state]
        states.append(entry)
    for state in states:
        if state['cylinder'] is not None:
            assert all(states[i]['cylinder'] == state['cylinder'] for i in state['edges'].values())
        else:
            assert state['stop'] is not None
    return states


def main():
    prior = inputs()
    optimizer = SimpleNamespace(**run_path(str(SEAT / 'optimizer.py')))
    a, frontier, eta, window, residual, edges, _, source = optimizer.load()
    assert prior['closure']['strength'] == list(map(str, eta))
    assert prior['closure']['terminal_ratio_window'] == list(map(str, window))
    assert prior['closure']['threshold'] == '196/25'
    assert Q(16257, 20000) <= 1-eta[1] <= 1-eta[0] <= Q(203233, 250000)
    suffix = residual[0]
    assert len(suffix) == 74 and suffix == prior['1322']['even_suffix']
    assert prior['1322']['layers'][-1]['survivors'] == [FIRST, SECOND]
    assert prior['1322']['minimum_depth'] == 88
    assert '31' == prior['comparator']['period'] and '32' == prior['comparator']['odd_period']
    ending = prior['comparator']['ending']
    block = '132231'
    assert ending == block*2 + suffix == FIRST[1:] + suffix
    enc = a.Enclosure(eta, window, window)
    mirror = lambda word: word.translate(frontier.MIRROR)
    reference = '31' * 300 + ending
    reference_jet_path = optimizer.path_for(a, enc, reference, True)
    reference_path = [state[:4] for state in reference_jet_path]
    error = a.weighted(reference)
    assert error < Q('1e-190') and error == Q(prior['comparator']['transfer_error'])
    follow = lambda word, tag=0: optimizer.follow(edges, word, tag)
    assert follow('31') == 0 and follow(ending) == 4
    assert follow('2') == 2 and follow('32', 2) == 2 and follow(mirror(ending), 2) == 10
    phase = [Q(n, 10**105) for n in prior['1322']['closed_phase_window_e105']]
    assert window[0] < phase[0] < phase[1] < window[1]
    old_lo, old_hi = [Q(n, 10**100) for n in prior['1322']['old_admitted_optimizer_ratio_e100']]
    log_distance = Q('7e-88') + 2*Q('1e-96')
    assert phase[0] < old_lo*(1-log_distance) < old_hi/(1-log_distance) < phase[1]

    def contrast(word):
        candidate = candidate_path(a, enc, eta, window, word)
        shared = a.trailing_word(word, reference)
        span = len(shared)+1
        diff, lower = a.backward_contrast(shared, reference_path[-span:], candidate[-span:], enc)
        tail_diff = diff + a.Interval(-error, error)
        return {
            'shared_rows': len(shared),
            'min_divisor_times_1e12_lower': lower*10**12//a.GRID,
            'score_minus_admitted_times_1e107': tail_diff.grid_pair(SCALE),
        }

    proof_bands = {FIRST: {}, SECOND: {}}
    leaf = {FIRST: {}, SECOND: {}}

    def certify(context, prepend, outcome, bound, side):
        record = contrast(prepend + context + suffix)
        endpoint = Q(record['score_minus_admitted_times_1e107'][side], SCALE)
        assert (endpoint < bound if side else endpoint > bound), (context, prepend, endpoint, bound)
        proof_bands[context][prepend] = record
        leaf[context][prepend] = outcome

    for row in ROWS:
        certify(SECOND, row, 'exclude_by_P', -Q('3e-102'), 1)
    for prepend in ('1', '2', '33'):
        certify(FIRST, prepend, 'exclude_by_P', 0, 1)
    for row in ROWS:
        certify(FIRST, row+'13', 'exclude_by_Q', Q('2e-103'), 1)
    for left, right in product(ROWS, repeat=2):
        prepend = left+right+'23'
        floor = UPGRADE if prepend == '3223' else Q('2.5e-103')
        certify(FIRST, prepend, 'outscore_P_threshold_open', floor, 0)

    witness = '3223'+FIRST+suffix
    upgrade_even = '1'+witness
    upgrade_odd = mirror(upgrade_even)
    assert upgrade_even == block*3 + suffix
    assert follow(upgrade_even) == 4 and follow(upgrade_odd, 2) == 10
    # The shorter odd continuation can be used directly after root-0 steering.
    assert follow(mirror(witness)) == 10
    # Steering loops return to 0 before the continuation.
    assert follow('21') == 0 and follow('3231') == 0 and follow('323131') == 0

    # Also compare two long pure guides with the R562 score-and-jet secants.
    upgraded_guide = '31' * 300 + upgrade_even
    upgraded_path = optimizer.path_for(a, enc, upgraded_guide, True)
    (guide_score_gap, *_), comparison = optimizer.compare(
        a, enc, reference, reference_jet_path, upgraded_guide, upgraded_path,
    )
    combined_error = error + a.weighted(upgraded_guide)
    gap_between_tails = guide_score_gap + a.Interval(-combined_error, combined_error)
    assert Q(gap_between_tails.lo, a.GRID) > UPGRADE

    stops = {FIRST: {}, SECOND: {}}
    for prepend in ('3', '13', '23', *(r+'23' for r in ROWS)):
        word = prepend + FIRST + suffix
        ratio = a.trace(word, enc.I(Q(3, 4)), enc.c, enc.e)[-1][0]
        assert ratio.hi < enc.window.lo or enc.window.hi < ratio.lo, prepend
        physical = word if len(word) % 2 == 0 else mirror(word)
        tag = 4 if len(word) % 2 == 0 else 10
        assert follow(physical) == tag
        stops[FIRST][prepend] = {
            'physical_word': physical,
            'depth': len(word),
            'tag': tag,
            'rooted_ratio_times_1e107': ratio.grid_pair(SCALE),
        }

    graphs = {}
    roots_at_positive = set()
    for label, transform, target in (('even', str, 4), ('odd', mirror, 10)):
        graphs[label] = {}
        for context in (FIRST, SECOND):
            states = product_graph(edges, transform, target, context+suffix, stops[context], leaf[context])
            for state in states:
                if state['rooted_stop'] and state['cylinder'] == 'outscore_P_threshold_open':
                    roots_at_positive.add(label)
            graphs[label][context] = states
    assert roots_at_positive == {'even', 'odd'}

    print(json.dumps({
        'scope': prior['closure'],
        'suffix': suffix,
        'reference_period': '31',
        'reference_ending': ending,
        'reference_pure_periods': 300,
        'reference_transfer_error': str(error),
        'source_sha256': {str(path): digest for path, digest in PINS.items()} |
                         {str(base / name): digest
                          for base, pins in ((optimizer.SEAT, optimizer.PINS),
                                             (optimizer.PRIOR, optimizer.PRIOR_PINS))
                          for name, digest in pins.items()} |
                         {str(path): hashlib.sha256(data).hexdigest() for path, data in source.items()},
        'upgrade': {'periods': {'even': '31', 'odd': '32'}, 'block': block,
                    'endings': {'even': upgrade_even, 'odd': upgrade_odd},
                    'root_steering_continuations': {'even': upgrade_even, 'odd': mirror(witness)},
                    'admitting_tags': {'even': 4, 'odd': 10}, 'squared_score_gap_strict_lower': str(UPGRADE),
                    'finite_guide_cross_check': comparison,
                    'finite_guide_cross_check_transfer_error': str(combined_error),
                    'finite_guide_cross_check_tail_gap_times_1e107': gap_between_tails.grid_pair(SCALE)},
        'threshold_residual_necessary_prepend_suffix': '23',
        'threshold_residual_minimum_depth': 91,
        'cylinder_bounds': proof_bands,
        'labels': leaf,
        'rooted_short_stops': stops,
        'prepend_automaton': graphs,
    }, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
