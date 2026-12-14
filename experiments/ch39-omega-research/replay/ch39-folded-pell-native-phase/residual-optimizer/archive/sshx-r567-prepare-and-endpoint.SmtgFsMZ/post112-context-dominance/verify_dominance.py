"""Replay matched Pell cylinder comparisons and the two-context prepend cover."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

BASE = Path('/tmp/ch39-8453-evidence')
ROUND = BASE / 'sshx-r566-final-context-and-proof.QdsaAD8b'
SEAT = ROUND / 'remaining-depth91-endpoint'
ATTEMPT = ROUND / 'native-run-root/6b1fe2d7d1b8a48c7de173f3/attempt-1'
REPLAY = (BASE / '8453-depth124-closure-root.qOFUI7LW/relocated delivery'
          / 'experiments/ch39-omega-research/replay')
PINS = {
    SEAT / 'compare_profiles.py': '746e0426835033be5eecacabca85f1b373a2fd48f25451d2ec990cc8673912cd',
    SEAT / 'comparison-receipt.json': '49c0de3edd65bc61e4fb89cb39e24557cd2c3009f728e6e7a97ac508c3de45c2',
    SEAT / 'proof.md': '2c0d7c3274bbb98a0f7d7047b213ba6bf5d56c4c1bc2f7bdeb87654ccef02fee',
    ATTEMPT / 'result.json': '6225b5ef0920f222ea29a9fb38ef6478c1156f527ccf5a9853f1aeac7c978e78',
    ATTEMPT / 'status.json': 'b8397acf48489dba104ab804c557e7586fd2bc7d2ecd6c2b16b36dcacd4736b5',
    REPLAY / 'ch39-folded-pell-all-tags-closure.md': '9b6d0ae2c7922ffbcd6d11ad79db09f928051178a274b6e91174905541d00d02',
    REPLAY / 'ch39-folded-pell-fixed-retention.md': '1ebbf135641fb9c3997b987149e751860983aace924f0e9f1414af257ad48682',
    REPLAY / 'ch39-folded-pell-native-phase/tie-124/matched.py': 'b4779a22a5ca6df81534a7297a3e8f5cc9fb31cd08bbbb23cfb5fc4af3bb6d95',
}
ROWS = '123'
U = '132231'
GRID = 10**215
Q_CONTRACTION = Q(7, 10)
LAST_DEPTH = 153


def read_json(path):
    return json.loads(path.read_bytes())


def inputs():
    for path, digest in PINS.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
    status = read_json(ATTEMPT / 'status.json')
    assert status['stage'] == 'thinking' and status['status'] == 'COMPLETE'
    assert status['carrier_exit'] == 0 and status['verdict'] == 'propose'
    assert status['work_target'] == str(SEAT)
    assert status['result_ref'] == str(ATTEMPT / 'result.json')
    assert status['completion_sentinel_ref'] == str(ATTEMPT / 'completion.sentinel')
    assert (ATTEMPT / 'carrier.exit').read_text().strip() == '0'
    assert (ATTEMPT / 'completion.sentinel').read_text().strip() == 'complete'
    conclusion = read_json(ATTEMPT / 'result.json')['conclusion']
    assert conclusion['verdict'] == 'propose' and conclusion['issue'] == 8453
    for name, artifact in conclusion['verification']['artifacts'].items():
        path = SEAT / name
        assert artifact == {'path': str(path), 'sha256': PINS[path]}
    prior = read_json(SEAT / 'comparison-receipt.json')
    old = SimpleNamespace(**run_path(str(SEAT / 'compare_profiles.py')))
    a, edges, eta, window, suffix = old.load()
    assert prior['range'] == {'eta': list(map(str, eta)),
                              'terminal_ratio': list(map(str, window))}
    assert conclusion['scope']['S_even'] == suffix and len(suffix) == 74
    assert prior['threshold'] == conclusion['scope']['squared_threshold'] == '196/25'
    assert prior['minimum_residual_depth'] == conclusion['residual']['minimum_depth'] == 113
    assert Q(16257, 20000) <= 1-eta[1] <= 1-eta[0] <= Q(203233, 250000)
    assert Q(0) < window[0] < window[1]
    return a, edges, eta, window, suffix, prior, old, conclusion


def certificate():
    a, edges, eta, window, suffix, prior, old, conclusion = inputs()
    # Use the same integer arithmetic on a finer grid in the private module instance.
    a.GRID = a.Interval.__init__.__globals__['GRID'] = GRID
    enc = a.Enclosure(eta, window, window)

    def mirror(word):
        return word.translate(old.MIRROR)

    def follow(word, tag=0):
        return old.follow(edges, word, tag)

    contexts = prior['residual_even_contexts_before_S']
    assert contexts == conclusion['residual']['necessary_even_contexts_before_S']
    assert list(map(mirror, contexts)) == prior['residual_odd_contexts_before_mirror_S']
    assert len(contexts) == 2
    first, second = [context + suffix for context in contexts]
    assert len(first) == len(second) == 112 and first[1:] == second[1:]
    connector_words = {0: ''}
    frontier = [0]
    while frontier:
        tag = frontier.pop(0)
        for row in ROWS:
            output = follow(row, tag)
            if output not in connector_words:
                connector_words[output] = connector_words[tag] + row
                frontier.append(output)
    assert len(connector_words) == len(edges) == 16

    def make_profile(period, ending, repetitions):
        routes = {}
        for orientation, loop, terminal, target in [
            ('even', period, ending, 4),
            ('odd', mirror(period), mirror(ending), 10),
        ]:
            assert len(loop) % 2 == 0
            assert all(loop != loop[:n]*(len(loop)//n)
                       for n in range(1, len(loop)) if len(loop) % n == 0)
            tag = next(tag for tag in range(len(edges))
                       if follow(loop, tag) == tag and follow(terminal, tag) == target)
            connector = connector_words[tag]
            assert follow(connector + loop + terminal) == target
            assert len(connector + terminal) % 2 == (orientation == 'odd')
            routes[orientation] = {'period': loop, 'ending': terminal, 'cut_tag': tag,
                                   'root_connector': connector, 'terminal_tag': target}
        guide = period * repetitions + ending
        error = 5 * Q_CONTRACTION ** len(guide)
        assert error < Q('1e-180')
        path = old.path_for(a, enc, guide, True)
        details = {'routes': routes, 'guide_repetitions': repetitions,
                   'guide_length': len(guide), 'transfer_ceiling_times_grid': a.Interval(error).hi}
        return guide, path, error, details

    inherited = prior['W']
    x = '3113132231132231' + first
    y = '322' + x
    z = '2311' + y
    v = '1' + y
    witness = '113' + U*3 + v
    profiles = {
        'W': make_profile(inherited['even_period'], inherited['even_ending'], 300),
        'P0': make_profile(U, first, 180),
        'P1': make_profile(U, x, 180),
        'P2': make_profile(U, y, 180),
        'P3': make_profile(U, z, 180),
        'P4': make_profile(U, v, 180),
        'P5': make_profile(U, witness, 180),
    }
    assert [len(word) for word in (x, y, z, v, witness)] == [128, 131, 135, 132, 153]

    def contrast(reference, word):
        guide, guide_path, error, _ = profiles[reference]
        path = old.path_for(a, enc, word, False)
        difference, divisor = old.compare(a, enc, guide, guide_path, word, path)
        total = difference + a.Interval(-error, error)
        assert divisor * 10000 > 8128 * GRID
        return {'shared_rows': len(a.trailing_word(word, guide)),
                'minimum_divisor_lower_times_grid': divisor,
                'candidate_minus_profile_times_grid': [total.lo, total.hi]}

    refutations = {}
    for reference, improvement, word, strict in [
        ('W', 'P0', U*2 + first, Q('6.9e-141')),
        ('P0', 'P1', x[1:], Q('3.6e-144')),
        ('P1', 'P2', y, Q('1.9e-148')),
        ('P2', 'P3', '311' + y, Q('3e-152')),
        ('P3', 'P4', U + v, Q('2.6e-157')),
        ('P4', 'P5', witness, Q('4.2e-174')),
    ]:
        record = contrast(reference, word)
        assert Q(record['candidate_minus_profile_times_grid'][0], GRID) > strict
        assert profiles[improvement][0].endswith(word)
        refutations[reference] = dict(record, better_profile=improvement, cylinder_even=word,
                                      cylinder_odd=mirror(word), strict_lower=str(strict))

    def rooted_stop(word):
        physical = word if len(word) % 2 == 0 else mirror(word)
        tag = follow(physical)
        target = 4 if len(word) % 2 == 0 else 10
        ratio = a.trace(word, enc.I(Q(3, 4)), enc.c, enc.e)[-1][0]
        disjoint = ratio.hi < enc.window.lo or ratio.lo > enc.window.hi
        return {'physical_root_tag': tag, 'required_tag': target,
                'rooted_ratio_times_grid': [ratio.lo, ratio.hi],
                'ratio_disjoint': disjoint, 'excluded': disjoint or tag != target}

    live = [(0, ''), (1, '')]
    layers = []
    leaf_count = stop_count = 0
    first_open_stop = None
    for depth in range(112, LAST_DEPTH+1):
        records = []
        remaining = []
        reference = 'P2' if depth < 134 else 'P3' if depth < 138 else 'P4'
        for context, prepend in live:
            word = prepend + (first, second)[context]
            assert len(word) == depth
            record = dict(contrast(reference, word), context=context, prepend=prepend)
            if record['candidate_minus_profile_times_grid'][1] < 0:
                leaf_count += 1
            else:
                remaining.append((context, prepend))
                record['stop'] = rooted_stop(word)
                stop_count += 1
                if depth >= 113 and not record['stop']['excluded'] and first_open_stop is None:
                    first_open_stop = [depth, context, prepend]
            records.append(record)
        layers.append({'depth': depth, 'reference': reference, 'comparisons': records,
                       'remaining': remaining})
        live = [(context, row + prepend) for context, prepend in remaining for row in ROWS]
        if not live or first_open_stop is not None:
            break
    safe_depth = layers[-1]['depth'] if first_open_stop is None else first_open_stop[0]-1
    assert safe_depth == LAST_DEPTH and live
    assert all(record['stop']['ratio_disjoint']
               for layer in layers for record in layer['comparisons'] if 'stop' in record)
    assert all(context == 0 for context, _ in layers[1]['remaining'])
    assert all(record['candidate_minus_profile_times_grid'][0] <= 0
               for layer in layers[:-1] if layer['reference'] == 'P4'
               for record in layer['comparisons'])
    witness_record = next(record for record in layers[-1]['comparisons']
                          if record['context'] == 0 and record['prepend'] + first == witness)
    assert Q(witness_record['candidate_minus_profile_times_grid'][0], GRID) > Q('4.2e-174')
    return {
        'threshold': '196/25', 'range': prior['range'], 'grid': str(GRID),
        'suffix_even': suffix, 'suffix_odd': mirror(suffix),
        'contexts_even': contexts, 'contexts_odd': list(map(mirror, contexts)),
        'source_pins': {str(path): digest for path, digest in PINS.items()},
        'profiles': {name: profile[3] for name, profile in profiles.items()},
        'strict_counterexamples': refutations,
        'repeat_step_obstruction': {'depth': LAST_DEPTH, 'reference': 'P4',
                                    'strict_witness': witness_record},
        'prepend_cover': {'layers': layers,
                          'permanent_exclusions': leaf_count, 'root_tests': stop_count,
                          'first_unresolved_root_stop': first_open_stop,
                          'last_all_stops_excluded': safe_depth},
    }


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2, sort_keys=True, allow_nan=False))
