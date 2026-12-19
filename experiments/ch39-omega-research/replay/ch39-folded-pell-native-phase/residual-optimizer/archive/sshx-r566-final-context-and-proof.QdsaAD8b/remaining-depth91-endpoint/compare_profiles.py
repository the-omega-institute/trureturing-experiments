"""Explore matched score dominance in the pinned depth-91 context."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

BASE = Path('/tmp/ch39-8453-evidence/sshx-r564-optimizer-and-scope.mNr5Pfpo')
PINNED = BASE / 'alternating-period-dominance'
ATTEMPT = BASE / 'native-run-root/6b1fdee5e3228be4e95d1cd8/attempt-1'
NATIVE_PINS = {
    'result.json': '5689047c8d16e36a2d3891a1e1e07c2065907ad35818816f0c8b870a71edfce1',
    'status.json': '9954e30cf70cb52db06527bb07f5cc8f18873b52c2abfcbf5ca4fd752f9fcfd8',
}
STEM = '231132231132231'
BLOCK = '132231'
MIRROR = str.maketrans('12', '21')
PINS = {
    PINNED / 'prepend_automaton.py': '00343bdfa6d680b07c9c8cda272c4e9884f355024c2b36d1610a7c7b32384600',
    PINNED / 'prepend-receipt.json': '05854f50b189664e0310031bdb2bd9acf11762cb90c061c0ea6e1ebad6a59dd0',
    PINNED / 'proof.md': '4ae8b07ceb4c0e6e0c0b249b204e7ffe872ebd553466d5d249aee7fecb72d7ad',
}


def load():
    for name, digest in NATIVE_PINS.items():
        assert hashlib.sha256((ATTEMPT / name).read_bytes()).hexdigest() == digest, name
    status = json.loads((ATTEMPT / 'status.json').read_bytes())
    result = json.loads((ATTEMPT / 'result.json').read_bytes())
    assert status['status'] == 'COMPLETE' and status['stage'] == 'thinking'
    assert status['carrier_exit'] == 0 and result['conclusion']['verdict'] == 'propose'
    assert status['work_target'] == str(PINNED)
    assert status['result_ref'] == str(ATTEMPT / 'result.json')
    assert status['completion_sentinel_ref'] == str(ATTEMPT / 'completion.sentinel')
    assert (ATTEMPT / 'carrier.exit').read_text().strip() == '0'
    assert (ATTEMPT / 'completion.sentinel').read_text().strip() == 'complete'
    for path, digest in PINS.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
        assert result['conclusion']['verification']['artifacts'][path.name] == {
            'path': str(path), 'sha256': digest,
        }
    receipt = json.loads((PINNED / 'prepend-receipt.json').read_bytes())
    for name, digest in receipt['source_sha256'].items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == digest, name
    old = SimpleNamespace(**run_path(str(PINNED / 'prepend_automaton.py')))
    old.inputs()
    optimizer = SimpleNamespace(**run_path(str(old.SEAT / 'optimizer.py')))
    a, _, eta, window, residual, edges, _, _ = optimizer.load()
    assert receipt['scope']['strength'] == list(map(str, eta))
    assert receipt['scope']['terminal_ratio_window'] == list(map(str, window))
    assert receipt['threshold_residual_minimum_depth'] == 91
    assert receipt['threshold_residual_necessary_prepend_suffix'] + old.FIRST == STEM
    assert residual[0] == receipt['suffix'] and len(residual[0]) == 74
    return a, edges, eta, window, residual[0]


def path_for(a, enc, word, pure):
    cut = enc.window
    for row in reversed(word):
        cut /= enc.c if row == '3' else enc.side_gain
    path = [(cut, *((a.Interval(0),) * 3 if pure else enc.box))]
    for row in word:
        path.append(enc.step(path[-1], row))
    for _ in range(a.PASSES):
        path[-1] = (a.intersect(path[-1][0], enc.window), *path[-1][1:])
        for i, row in reversed(list(enumerate(word))):
            r, ss, t, h = path[i]
            gain = enc.c if row == '3' else (1 + (1 if row == '1' else -1) * enc.e * h) / (1 - enc.e)
            path[i] = (a.intersect(r, path[i+1][0] / gain), ss, t, h)
        for i, row in enumerate(word):
            image = enc.step(path[i], row)
            path[i+1] = tuple(a.intersect(u, v) for u, v in zip(path[i+1], image, strict=True))
    return path


def compare(a, enc, reference, ref_path, candidate, cand_path):
    length = len(a.trailing_word(candidate, reference))
    return a.backward_contrast(reference[-length:], ref_path[-length-1:], cand_path[-length-1:], enc)


def follow(edges, word, tag=0):
    for row in word:
        tag = edges[tag][int(row)-1]
    return tag


def certificate():
    a, edges, eta, window, suffix = load()
    enc = a.Enclosure(eta, window, window)
    stem = STEM + suffix
    witness_prepend = '3113132231132'
    witness = witness_prepend + stem
    ending = '13223113223113223113132231132' + stem
    period = '3231'
    assert ending.endswith(witness)
    assert len(stem) == 89 and len(witness) == 102 and len(ending) == 118
    assert (BLOCK * 3 + suffix).endswith(stem)
    assert follow(edges, '2') == 2

    def certify_admission(even_loop, even_ending, even_cut, odd_cut):
        odd_loop = even_loop.translate(MIRROR)
        odd_ending = even_ending.translate(MIRROR)
        assert follow(edges, even_loop, even_cut) == even_cut
        assert follow(edges, odd_loop, odd_cut) == odd_cut
        assert follow(edges, even_ending, even_cut) == 4
        assert follow(edges, odd_ending, odd_cut) == 10
        return {'even': [even_cut, even_loop, 4], 'odd': [odd_cut, odd_loop, 10]}

    admissions = {f'P_{k}': certify_admission('31', BLOCK * k + suffix, 0, 2)
                  for k in range(11)}
    admissions['P_infinity'] = certify_admission(BLOCK, suffix, 4, 10)
    admissions['W'] = certify_admission(period, ending, 0, 2)
    assert follow(edges, BLOCK) == 4
    assert follow(edges, '2' + BLOCK.translate(MIRROR)) == 10
    assert follow(edges, witness) == 4
    assert follow(edges, '2' + witness.translate(MIRROR)) == 10
    for loop in ('31', '21', '3231', '323131'):
        assert len(loop) % 2 == 0 and follow(edges, loop) == 0

    def against(guide):
        path = path_for(a, enc, guide, True)
        error = a.weighted(guide)
        assert error < Q('1e-180')

        def bound(word, profile_guide=False):
            right = path_for(a, enc, word, profile_guide)
            gap, divisor = compare(a, enc, guide, path, word, right)
            transfer = error + (a.weighted(word) if profile_guide else 0)
            total = gap + a.Interval(-transfer, transfer)
            record = {
                'shared_rows': len(a.trailing_word(guide, word)),
                'minimum_divisor_lower_times_1e12': divisor * 10**12 // a.GRID,
                'score_difference_times_grid': [total.lo, total.hi],
                'transfer_error_upper_times_grid': a.Interval(transfer).hi,
            }
            return total, record

        return bound

    ninth_guide = '31' * 300 + BLOCK * 9 + suffix
    relative_to_ninth = against(ninth_guide)
    family = {}
    for k in range(9):
        candidate = '31' * 300 + BLOCK * k + suffix
        difference, family[str(k)] = relative_to_ninth(candidate, True)
        assert Q(difference.hi, a.GRID) < -Q('1e-145'), k
    difference, family['k_at_least_10_and_infinity'] = relative_to_ninth(BLOCK * 10 + suffix)
    assert Q(difference.hi, a.GRID) < -Q('6.8e-152')

    difference, witness_band = relative_to_ninth(witness)
    assert Q(difference.lo, a.GRID) > Q('1.83e-114')

    long_guide = period * 150 + ending
    relative_to_long = against(long_guide)
    difference, repeated_branch = relative_to_long(BLOCK * 5 + suffix)
    assert Q(difference.hi, a.GRID) < -Q('1.85e-114')

    # A discarded context is absorbing under prepend. All other contexts are
    # expanded one row at a time. A failed root test affects the current stop.
    live = ['']
    layers = []
    for depth in range(90, 113):
        comparisons = {}
        remaining = []
        for older in live:
            for row in '123':
                prefix = row + older
                word = prefix + stem
                assert len(word) == depth
                difference, record = relative_to_long(word)
                comparisons[prefix] = record
                if difference.hi < 0:
                    continue
                remaining.append(prefix)
                r = a.trace(word, enc.I(Q(3, 4)), enc.c, enc.e)[-1][0]
                assert r.hi < enc.window.lo or r.lo > enc.window.hi, (depth, prefix)
                record['rooted_ratio_times_1e12'] = r.grid_pair(10**12)
                physical = word if depth % 2 == 0 else word.translate(MIRROR)
                record['rooted_native_tag'] = follow(edges, physical)
        layers.append({'depth': depth, 'live': remaining, 'comparisons': comparisons})
        live = remaining
    assert live == ['13223113223113132231132', '23223113223113132231132']
    return {
        'range': {'eta': list(map(str, eta)), 'terminal_ratio': list(map(str, window))},
        'threshold': '196/25',
        'grid': str(a.GRID),
        'stem_even': stem,
        'stem_odd': stem.translate(MIRROR),
        'P_family': {
            'period': '31', 'block': BLOCK, 'suffix': suffix,
            'differences_from_P9': family,
            'P9_guide_repetitions': 300,
        },
        'W': {
            'even_period': period, 'even_ending': ending,
            'odd_period': period.translate(MIRROR), 'odd_ending': ending.translate(MIRROR),
            'finite_guide_repetitions': 150,
        },
        'admissions': admissions,
        'witness': {
            'even_root_steering_continuation': witness,
            'odd_root_steering_continuation': '2' + witness.translate(MIRROR),
            'difference_from_P9': witness_band,
        },
        'U5_cylinder_difference_from_W': repeated_branch,
        'frontier': layers,
        'minimum_residual_depth': 113,
        'residual_even_contexts_before_S': [prefix + STEM for prefix in live],
        'residual_odd_contexts_before_mirror_S': [(prefix + STEM).translate(MIRROR) for prefix in live],
        'source_pins': ({str(path): digest for path, digest in PINS.items()}
                        | {str(ATTEMPT / name): digest for name, digest in NATIVE_PINS.items()}),
        'transitive_source_pins_ref': str(PINNED / 'prepend-receipt.json'),
    }


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2, sort_keys=True, allow_nan=False))
