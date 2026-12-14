"""Audit the pinned R566 comparison and independently enclose rooted Pell ratios."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace


SOURCE = Path('/tmp/ch39-8453-evidence/sshx-r566-final-context-and-proof.QdsaAD8b')
TARGET = SOURCE / 'remaining-depth91-endpoint'
NATIVE = SOURCE / 'native-run-root/6b1fe2d7d1b8a48c7de173f3/attempt-1'
PINS = {
    NATIVE / 'result.json': '6225b5ef0920f222ea29a9fb38ef6478c1156f527ccf5a9853f1aeac7c978e78',
    NATIVE / 'status.json': 'b8397acf48489dba104ab804c557e7586fd2bc7d2ecd6c2b16b36dcacd4736b5',
    TARGET / 'compare_profiles.py': '746e0426835033be5eecacabca85f1b373a2fd48f25451d2ec990cc8673912cd',
    TARGET / 'comparison-receipt.json': '49c0de3edd65bc61e4fb89cb39e24557cd2c3009f728e6e7a97ac508c3de45c2',
    TARGET / 'proof.md': '2c0d7c3274bbb98a0f7d7047b213ba6bf5d56c4c1bc2f7bdeb87654ccef02fee',
}
REPLAY = Path('/tmp/ch39-8453-evidence/8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay')
THEORY_PINS = {
    REPLAY / 'ch39-folded-pell-native-language.md': '2e7570cbeeb6baf0fc1268197e05ecc56346dc9935aedd6031db2d979a8f281b',
    REPLAY / 'ch39-folded-pell-signed-obstruction/README.md': '85f043a95b0b4c40ea6060b4a3abcb6b8f2f8e5d4f6e0d06b0895edb69ea57f8',
    REPLAY / 'ch39-folded-pell-native-phase/tie-124/README.md': '15cb98021c5fba67a125a788885666ceb24f7c9b15883d98f5251d96f30d45b6',
}
ROWS = '123'
MIRROR = str.maketrans('12', '21')


def read_json(path):
    return json.loads(path.read_bytes())


def verify_hashes(pins):
    for path, digest in pins.items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest, path


def follow(edges, word, tag=0):
    for row in word:
        tag = edges[tag][int(row) - 1]
    return tag


def preimages(edges, word, goal):
    return [tag for tag in range(len(edges)) if follow(edges, word, tag) == goal]


def pauli_root(word, c, interval):
    # Coordinates of (I + x(A+D) + aF + bN + zQ)/4 for qq^T/10.
    x, a, b, z = map(interval, (Q(4, 5), Q(3, 5), Q(3, 5), 1))
    for row in word:
        x, a, b, z = (value if row == retained else c * value
                      for value, retained in zip((x, a, b, z), '3123', strict=True))
        denominator = 1 + 2*x*x + a*a + b*b + z*z
        x, a, b, z = (2*x*(1+z)/denominator, 2*(a+b*z)/denominator,
                      2*(b+a*z)/denominator, 2*(z+x*x+a*b)/denominator)
    return (a+b)/(2*x), (2*x+a+b)*(2*x+a+b)


def projective_root(word, c, interval):
    # Projective coordinates (2*x, a+b, 1-z, a-b)/(1+z).
    u, v, t, d = map(interval, (Q(4, 5), Q(3, 5), 0, 0))
    e = (1-c)/(1+c)
    for row in word:
        if row == '3':
            U, V, J, K = u, c*v, t, c*d
        else:
            signed_e = e if row == '1' else -e
            normalizer = 1 + e*t
            U = (1-e)*u/normalizer
            V = (v+signed_e*d)/normalizer
            J = (e+t)/normalizer
            K = (d+signed_e*v)/normalizer
        denominator = 1 + U*U + V*V
        u, v, t, d = (2*U/denominator, 2*V/denominator,
                      (J*J+K*K)/denominator, 2*J*K/denominator)
    arm = 2*(u+v)/(1+t)
    return v/u, arm*arm


def audit():
    verify_hashes(PINS | THEORY_PINS)
    status = read_json(NATIVE / 'status.json')
    envelope = read_json(NATIVE / 'result.json')
    assert set(envelope) == {'conclusion', 'log_ref'}
    assert status['status'] == 'COMPLETE' and status['carrier_exit'] == 0
    assert status['stage'] == 'thinking' and status['verdict'] == 'propose'
    assert status['work_target'] == str(TARGET)
    assert status['result_ref'] == str(NATIVE / 'result.json')
    assert status['completion_sentinel_ref'] == str(NATIVE / 'completion.sentinel')
    assert (NATIVE / 'carrier.exit').read_bytes() == b'0\n'
    assert (NATIVE / 'completion.sentinel').read_bytes() == b'complete\n'
    result = envelope['conclusion']
    assert result['verdict'] == 'propose' and result['issue'] == 8453
    assert result['scope']['seed'] == [2, 1, 1, -2]
    assert result['scope']['inlet_R_s_squared_t_h'] == ['3/4', '0', '0', '0']
    for path, digest in PINS.items():
        if path.parent == TARGET:
            assert result['verification']['artifacts'][path.name] == {
                'path': str(path), 'sha256': digest,
            }
    receipt = read_json(TARGET / 'comparison-receipt.json')
    prior = read_json(Path(receipt['transitive_source_pins_ref']))
    verify_hashes(receipt['source_pins'] | prior['source_sha256'])
    original = SimpleNamespace(**run_path(str(TARGET / 'compare_profiles.py')))
    kernel, edges, eta, window, suffix = original.load()
    assert eta == tuple(map(Q, receipt['range']['eta']))
    assert window == tuple(map(Q, receipt['range']['terminal_ratio']))
    assert list(map(str, eta)) == result['scope']['eta']
    assert list(map(str, window)) == result['scope']['terminal_ratio']
    assert receipt['threshold'] == prior['scope']['threshold'] == '196/25'
    assert suffix == prior['suffix'] == result['scope']['S_even']
    assert window[0] < window[1] and len(suffix) == 74
    assert Q(16257, 20000) <= 1-eta[1] < 1-eta[0] <= Q(203233, 250000)
    for c in (1-eta[1], Q(16257, 20000)):
        for word in ('31231', '32132', '123', '213'):
            assert projective_root(word, c, Q) == pauli_root(word, c, Q)
    grid = kernel.GRID
    assert grid == int(receipt['grid'])
    enc = kernel.Enclosure(eta, window, window)

    # Native acceptance is determined by the literal word and root tag 0.
    even_tags = {0, 4, 5, 6, 7, 8, 14, 15}
    odd_tags = set(range(16)) - even_tags
    for tags, other in ((even_tags, odd_tags), (odd_tags, even_tags)):
        assert all(set(edges[tag]) <= other for tag in tags)
    assert preimages(edges, suffix, 4) == sorted(even_tags)
    assert preimages(edges, suffix.translate(MIRROR), 10) == sorted(odd_tags)
    assert all(follow(edges, suffix.translate(MIRROR), tag) == 14 for tag in even_tags)
    assert all(follow(edges, suffix, tag) == 9 for tag in odd_tags)

    entry = prior['threshold_residual_necessary_prepend_suffix'] + '1132231132231'
    stem = entry + suffix
    assert stem == receipt['stem_even'] and len(stem) == 89
    assert stem.translate(MIRROR) == receipt['stem_odd']
    assert prior['threshold_residual_minimum_depth'] == 91

    period = receipt['W']['even_period']
    ending = receipt['W']['even_ending']
    assert period == '3231' and period != period[:2]*2 and period != period[0]*4
    assert len(ending) == 118 and ending.endswith(stem)
    assert receipt['W']['odd_period'] == period.translate(MIRROR)
    assert receipt['W']['odd_ending'] == ending.translate(MIRROR)
    assert follow(edges, '2') == 2
    for loop in ('31', '21', '3231', '323131'):
        assert len(loop) % 2 == 0 and follow(edges, loop) == 0

    def admit(loop, tail, even_cut, odd_cut):
        for literal_loop, literal_tail, cut, goal in (
                (loop, tail, even_cut, 4),
                (loop.translate(MIRROR), tail.translate(MIRROR), odd_cut, 10)):
            assert follow(edges, literal_loop, cut) == cut
            assert follow(edges, literal_tail, cut) == goal

    admit(period, ending, 0, 2)
    block = receipt['P_family']['block']
    assert block == '132231'
    assert follow(edges, block) == 4
    assert follow(edges, block.translate(MIRROR), 2) == 10
    assert follow(edges, block, 4) == 4
    assert follow(edges, block.translate(MIRROR), 10) == 10
    for k in range(11):
        admit('31', block*k + suffix, 0, 2)
    admit(block, suffix, 4, 10)

    w_guide = period * receipt['W']['finite_guide_repetitions'] + ending
    p9_guide = '31' * receipt['P_family']['P9_guide_repetitions'] + block*9 + suffix
    assert len(w_guide) == 718 and len(p9_guide) == 728
    odd_w_guide, odd_p9_guide = (word.translate(MIRROR) for word in (w_guide, p9_guide))
    odd_w_path = original.path_for(kernel, enc, odd_w_guide, True)
    odd_p9_path = original.path_for(kernel, enc, odd_p9_guide, True)

    def compare_odd(guide, guide_path, normalized_word, pure=False):
        word = normalized_word.translate(MIRROR)
        path = original.path_for(kernel, enc, word, pure)
        diff, divisor = original.compare(kernel, enc, guide, guide_path, word, path)
        transfer = kernel.weighted(guide) + (kernel.weighted(word) if pure else 0)
        total = diff + kernel.Interval(-transfer, transfer)
        return {
            'shared_rows': len(kernel.trailing_word(guide, word)),
            'minimum_divisor_lower_times_1e12': divisor * 10**12 // grid,
            'score_difference_times_grid': [total.lo, total.hi],
            'transfer_error_upper_times_grid': kernel.Interval(transfer).hi,
        }

    for k in range(9):
        record = receipt['P_family']['differences_from_P9'][str(k)]
        assert record == compare_odd(odd_p9_guide, odd_p9_path, '31'*300 + block*k + suffix, True)
        assert Q(record['score_difference_times_grid'][1], grid) < -Q('1e-145')
    record = receipt['P_family']['differences_from_P9']['k_at_least_10_and_infinity']
    assert record == compare_odd(odd_p9_guide, odd_p9_path, block*10 + suffix)
    assert Q(record['score_difference_times_grid'][1], grid) < -Q('6.8e-152')
    record = receipt['U5_cylinder_difference_from_W']
    assert record == compare_odd(odd_w_guide, odd_w_path, block*5 + suffix)
    assert Q(record['score_difference_times_grid'][1], grid) < -Q('1.85e-114')
    witness = receipt['witness']['even_root_steering_continuation']
    odd_witness = receipt['witness']['odd_root_steering_continuation']
    assert ending.endswith(witness) and witness.endswith(stem)
    assert odd_witness == '2' + witness.translate(MIRROR)
    assert len(witness) % 2 == 0 and len(odd_witness) % 2 == 1
    assert follow(edges, witness) == 4 and follow(edges, odd_witness) == 10
    record = receipt['witness']['difference_from_P9']
    assert record == compare_odd(odd_p9_guide, odd_p9_path, witness)
    assert Q(record['score_difference_times_grid'][0], grid) > Q('1.83e-114')

    ratio_grid = 10**12

    def ratios(normalized_word):
        exchanged = normalized_word.translate(MIRROR)
        even_r, even_h = projective_root(normalized_word, enc.c, kernel.Interval)
        odd_r, odd_h = projective_root(exchanged, enc.c, kernel.Interval)
        assert (even_r.lo, even_r.hi, even_h.lo, even_h.hi) == (odd_r.lo, odd_r.hi, odd_h.lo, odd_h.hi)
        pair = even_r.grid_pair(ratio_grid)
        lo, hi = (Q(endpoint, ratio_grid) for endpoint in pair)
        if hi < window[0]:
            side, gap = 'below', window[0] - hi
        elif lo > window[1]:
            side, gap = 'above', lo - window[1]
        else:
            raise AssertionError((normalized_word, pair, window))
        return {
            'both_literal_ratios_times_1e12': list(pair),
            'even_literal_root_tag': follow(edges, normalized_word),
            'exchanged_literal_root_tag': follow(edges, exchanged),
            'relative_to_closed_window': side,
            'strict_separation_lower': str(gap),
        }, gap

    assert [layer['depth'] for layer in receipt['frontier']] == list(range(90, 113))
    frontier = []
    live = {''}
    for layer in receipt['frontier']:
        depth = layer['depth']
        children = layer['comparisons']
        assert set(children) == {row + parent for parent in live for row in ROWS}
        live = set()
        rooted = {}
        upper_numerators = {}
        for prefix, original_record in children.items():
            word = prefix + stem
            assert len(word) == depth
            odd_record = compare_odd(odd_w_guide, odd_w_path, word)
            assert all(original_record[key] == value for key, value in odd_record.items()), (depth, prefix)
            lower, upper = original_record['score_difference_times_grid']
            assert lower <= upper and original_record['minimum_divisor_lower_times_1e12'] > 0
            if upper < 0:
                assert 'rooted_ratio_times_1e12' not in original_record
                upper_numerators[prefix] = str(upper)
            else:
                live.add(prefix)
                rooted[prefix], _ = ratios(word)
                assert rooted[prefix]['both_literal_ratios_times_1e12'] == original_record['rooted_ratio_times_1e12']
                physical_tag = rooted[prefix]['exchanged_literal_root_tag' if depth % 2 else 'even_literal_root_tag']
                assert physical_tag == original_record['rooted_native_tag'] == (10 if depth % 2 else 4)
        assert live == set(layer['live'])
        frontier.append({
            'depth': depth,
            'strict_score_upper_numerators': upper_numerators,
            'rooted_ratio_checks': rooted,
        })

    even_contexts = [prefix + entry for prefix in sorted(live)]
    odd_contexts = [context.translate(MIRROR) for context in even_contexts]
    assert even_contexts == receipt['residual_even_contexts_before_S']
    assert odd_contexts == receipt['residual_odd_contexts_before_mirror_S']
    assert even_contexts == result['residual']['necessary_even_contexts_before_S']
    assert odd_contexts == result['residual']['necessary_odd_contexts_before_exchanged_S']
    assert receipt['minimum_residual_depth'] == result['residual']['minimum_depth'] == 113
    assert result['residual']['excluded_depths_in_R564_scope_inclusive'] == [91, 112]
    contexts = []
    boundary = []
    for even, odd in zip(even_contexts, odd_contexts, strict=True):
        even_word, odd_word = even + suffix, odd + suffix.translate(MIRROR)
        assert len(even_word) == len(odd_word) == 112
        even_cuts = preimages(edges, even_word, 4)
        odd_cuts = preimages(edges, odd_word, 10)
        assert even_cuts and set(even_cuts) <= even_tags
        assert odd_cuts and set(odd_cuts) <= odd_tags
        contexts.append({'even_before_S': even, 'odd_before_exchanged_S': odd,
                         'even_cut_tags': even_cuts, 'odd_cut_tags': odd_cuts})
        for row in ROWS:
            boundary_ratios, _ = ratios(row + even_word)
            boundary.append({'normalized_prepend': row, 'even_context_before_S': even,
                             **boundary_ratios})
    assert len(boundary) == 6

    in_scope = [layer for layer in frontier if 91 <= layer['depth'] <= 112]
    gaps = [Q(check['strict_separation_lower']) for layer in in_scope
            for check in layer['rooted_ratio_checks'].values()]
    strict_uppers = [int(value) for layer in in_scope
                     for value in layer['strict_score_upper_numerators'].values()]
    assert len(gaps) == 43 and len(strict_uppers) == 86
    return {
        'source_sha256': {str(path): digest for path, digest in (PINS | THEORY_PINS).items()}
                         | receipt['source_pins'] | prior['source_sha256'],
        'model': {'seed': [2, 1, 1, -2], 'pauli_seed_x_a_b_z': ['4/5', '3/5', '3/5', '1'],
                  'ratio': '(a+b)/(2*x) = v/u', 'eta_closed': list(map(str, eta)),
                  'exact_pauli_to_projective_cross_checks': 8,
                  'ratio_window_closed': list(map(str, window)), 'squared_threshold': '196/25',
                  'root_tag': 0, 'physical_terminal_tags': {'even': 4, 'odd': 10}},
        'exact_signed_grid': str(grid),
        'rooted_ratio_grid': ratio_grid,
        'odd_matched_recheck': {'frontier_comparisons': 132, 'family_and_cylinder_comparisons': 12,
                                'all_original_interval_records_matched': True},
        'strict_depths': [91, 112],
        'strict_depth_counts': {'children': len(gaps)+len(strict_uppers),
                                'permanent_score_discards': len(strict_uppers), 'rooted_ratio_checks': len(gaps)},
        'largest_strict_score_upper': str(Q(max(strict_uppers), grid)),
        'minimum_rooted_ratio_separation': str(min(gaps)),
        'frontier': frontier,
        'necessary_contexts': contexts,
        'even_suffix_S': suffix,
        'odd_suffix': suffix.translate(MIRROR),
        'depth_113_boundary_ratio_checks': boundary,
        'minimum_depth_113_ratio_separation': str(min(Q(check['strict_separation_lower']) for check in boundary)),
    }


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2, sort_keys=True, allow_nan=False))
