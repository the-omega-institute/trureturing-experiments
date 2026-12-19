"""Exact depth-128 ratio and matched-score screen for Book #8453."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from runpy import run_path

ROOT = Path('/tmp/ch39-8453-evidence')
PRIOR = (ROOT / 'sshx-r551-sharp-consumers.8Lb8AlWv/native-run-root'
         / '6b1fac161b5baad663a4e811/attempt-1/result.json')
AUDIT = ROOT / 'sshx-r548-after-restart.6YwqxkxV/depth120-123-equality'
G_CERT = ROOT / 'sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh/admitted-tail-after-2311/certificate.json'
DEPTH, SCALE, SCORE_DIGITS = 128, 2**128, 160
ROWS = '123'
EVEN = {0, 4, 5, 6, 7, 8, 14, 15}
ODD = set(range(16)) - EVEN
EXCHANGE = str.maketrans('12', '21')
SIGNED_DIGITS = 105
PINS = {}


def pinned(path, expected):
    payload = path.read_bytes()
    assert sha256(payload).hexdigest() == expected, path
    PINS[str(path)] = expected
    return payload


def layers(gains, advance):
    boxes = [{(0, ''): (3*SCALE//4, 3*SCALE//4, 1)}]
    for length in range(1, DEPTH-74+1):
        layer = {}
        for (centers, context), (lo, hi, count) in boxes[-1].items():
            for row in ROWS:
                nxt = centers + (row == '3'), (context + row)[-3:]
                lower, upper = advance(lo, hi, gains[context][row])
                old_lo, old_hi, old_count = layer.get(nxt, (lower, upper, 0))
                layer[nxt] = min(lower, old_lo), max(upper, old_hi), count+old_count
        for (centers, context), (_, _, count) in layer.items():
            free = length-len(context)
            free_centers = centers-context.count('3')
            assert count == comb(free, free_centers)*2**(free-free_centers)
        assert sum(n for _, _, n in layer.values()) == 3**length
        boxes.append(layer)
    return boxes


def ratio_screen(suffix, layer, gains, advance, window, center_candidates=None):
    counts, words = Counter(), Counter()
    factors, overlaps = {}, []
    min_gap = {}
    fixed_centers = suffix.count('3')
    for (centers, context), (lo, hi, count) in sorted(layer.items()):
        total_centers = centers + fixed_centers
        if center_candidates is not None and total_centers not in center_candidates:
            continue
        if context not in factors:
            factor, history = (SCALE, SCALE), context
            for row in suffix:
                factor = advance(*factor, gains[history][row])
                history = (history + row)[-3:]
            factors[context] = factor
        bounds = advance(lo, hi, factors[context])
        gap = max(window[0]-bounds[1], bounds[0]-window[1])
        if gap <= 0:
            kind = 'overlap'
            overlaps.append((centers, context, count, bounds))
        else:
            kind = 'below' if bounds[1] < window[0] else 'above'
            min_gap[kind] = min(min_gap.get(kind, gap), gap)
        counts[kind] += 1
        words[kind] += count
    return counts, words, min_gap, overlaps


def main():
    assert __debug__
    prior = json.loads(pinned(PRIOR, 'fe3d4cacf1bb5093565dec4e3ad6659a1e0ea52452678f7db47f16862bb36b1d'))['conclusion']
    audited = json.loads(pinned(AUDIT / 'audit-data.json',
        'a4bf9aa600349ce689e5faec31217cb5f3e9b08486bd4a46541faea9e22e4d32'))
    audit_source = AUDIT / 'audit_endpoint.py'
    pinned(audit_source, 'b67b26442bf4110dfbeb06f239c49255e8d9d468ae529e4c8a25dd8fa80ae378')
    audit = run_path(str(audit_source))
    paths = [audit['PINNED'] / (s+'.json') for s in ('three-pair', 'tight-gap', 'finite', 'adaptive')]
    ledgers = [json.loads(pinned(path, audit['PINS'][path])) for path in paths]
    eta, exact_j, frontier, removed, localization = audit['signed_cover'](*ledgers)
    window = audit['quantize'](*exact_j)
    assert json.loads(json.dumps(localization)) == audited['signed_localization']
    assert list(map(str, eta)) == audited['strength_bracket'] == prior['exact_evidence']['strength_bracket']
    assert list(window) == audited['terminal_window_dyadic'] == prior['exact_evidence']['terminal_window_numerators']
    target = tuple(Q(n, SCALE) for n in window)
    assert len(frontier) == 58 and {len(w) for w in frontier} == {74}
    native_path = audit['RELOCATED'] / 'supplier/ch39-folded-pell-native-language.py'
    edges, accepting = audit['read_dfa'](pinned(native_path, audit['PINS'][native_path]))
    assert accepting == {0, 2, 4, 10}
    assert all((tag in EVEN) != (out in EVEN) for tag, row in enumerate(edges) for out in row)
    follow = audit['follow']
    tags = [1] + [0]*15
    for _ in range(54):
        updated = [0]*16
        for tag, row in enumerate(edges):
            for out in row:
                updated[out] += tags[tag]
        tags = updated
    assert {tag for tag, n in enumerate(tags) if n} == EVEN and sum(tags) == 3**54
    for word in frontier:
        assert word.endswith('132')
        assert not word.translate(EXCHANGE) in frontier
        for tag in range(16):
            assert follow(edges, word, tag) == (14 if tag in EVEN else 10)
            assert follow(edges, word.translate(EXCHANGE), tag) == (4 if tag in EVEN else 9)

    gains = audit['gain_table'](eta)
    advance = audit['advance']
    ratio_layers = layers(gains, advance)
    coarse_classes, coarse_words = Counter(), Counter()
    coarse = {}
    center_candidates = set()
    for canonical in sorted(frontier):
        word = canonical.translate(EXCHANGE)
        counts, words, gaps, overlaps = ratio_screen(word, ratio_layers[54], gains, advance, window)
        assert sum(words.values()) == 3**54
        center_candidates.update(k+word.count('3') for k, *_ in overlaps)
        coarse_classes.update(counts)
        coarse_words.update(words)
        coarse[word] = {'words': dict(words), 'classes': dict(counts), 'minimum_gap_numerators': gaps}
    assert sum(coarse_words.values()) == 58*3**54
    signed = {}
    for word in sorted(frontier):
        row = ledgers[2]['signed']['maps'][word]
        direct_upper = row['log_H_word_over_H_E_e105'][1]
        rebased_upper = (next(rec['upper_over_E_e105'] for rec in ledgers[1]['frontier']
                              if rec['canonical'][0] == word))
        upper = min(direct_upper, rebased_upper)
        assert Q(upper, 10**SIGNED_DIGITS) == Q(row['combined_upper'])
        assert upper and (upper < 0) == (word in removed)
        signed[word] = {'direct_upper': direct_upper, 'rebased_upper': rebased_upper, 'minimum_upper': upper}
    assert len(removed) == 29

    guide_data = json.loads(pinned(G_CERT, '575b10f09dddaee67ed23dbc64734e07d0f860ab23a13ffc7f5697f54833234a'))
    assert tuple(map(Q, guide_data['eta_closed'])) == eta
    for path, digest in guide_data['inputs_sha256'].items():
        pinned(Path(path), digest)
    backward_path, = (p for p in guide_data['inputs_sha256'] if p.endswith('/recompute.py'))
    kern = run_path(backward_path)
    I, unit, step = kern['I'], kern['UNIT'], kern['arithmetic']['step']
    c = I.bounds(1-eta[1], 1-eta[0])
    e = (1-c)/(1+c)
    terminal = I.bounds(*target)
    guide_end = (
        '22323113223113223113223113223231132231132231132231132231131322311'
        '32231132231132231131322311322311322311322311322312312312132132'
    )
    guide_end = guide_end.translate(EXCHANGE)
    period, access = '31', '1'
    repetitions = 245
    guide_word = period*repetitions + guide_end
    loop = follow(edges, access, 0)
    assert len(guide_end) == 127 and guide_end[-74:].translate(EXCHANGE) in frontier
    assert follow(edges, period, loop) == loop == 1
    assert follow(edges, guide_end, loop) == 4
    # Generate a narrow trial inlet on a decimal grid, then certify its straddle
    # at every strength independently of the trial iteration.
    mid_eta, mid_ratio = sum(eta)/2, sum(target)/2
    mid_c = I.point(1-mid_eta)
    mid_e = mid_eta/(2-mid_eta)
    n3 = guide_word.count('3')
    estimate = mid_ratio*(1-mid_e)**(len(guide_word)-n3)/(1-mid_eta)**n3
    inlet_grid = 10**100
    estimate = Q((estimate*inlet_grid).__floor__(), inlet_grid)
    for _ in range(24):
        observed = kern['path'](guide_word, I.point(estimate), mid_c)[-1][0]
        trial = 2*unit*estimate*mid_ratio/(observed.low+observed.high)
        estimate = Q((trial*inlet_grid).__floor__(), inlet_grid)
    inlet = tuple(estimate*(1+sign*Q(1, 10**18)) for sign in (-1, 1))
    path = kern['matched_path'](guide_word, inlet, terminal, c)
    transfer = kern['cost'](guide_word)
    assert transfer < Q(1, 10**165)
    transfer_box = I.bounds(-transfer, transfer)
    m = Q(137, 10000)
    box = I.bounds(0, Q(1, 16)), I.bounds(0, m), I.bounds(-m, m)

    def intersect(a, b):
        low, high = max(a.low, b.low), min(a.high, b.high)
        assert low <= high
        return I(low, high)

    def physical_boxes(word):
        """Backward project the terminal ratio and forward refine transverse states."""
        hs = [box[2]]*len(word)
        for _ in range(3):
            ratios = [terminal]
            for row, h in reversed(list(zip(word, hs, strict=True))):
                sigma = 1 if row == '1' else -1
                factor = c if row == '3' else (1+sigma*e*h)/(1-e)
                ratios.append(ratios[-1]/factor)
            cuts = list(reversed(ratios))
            states = [(cuts[0], *box)]
            for row, bound in zip(word, cuts[1:], strict=True):
                state = step(states[-1], row, c)
                states.append(tuple(intersect(x, y) for x, y in zip(state, (bound, *box), strict=True)))
            hs = [intersect(h, state[3]) for h, state in zip(hs, states[:-1], strict=True)]
        return states

    def matched_sign(physical, states):
        shared = 0
        for a, b in zip(reversed(physical), reversed(guide_word)):
            if a != b:
                break
            shared += 1
        assert shared >= 40
        contrast, pivot = kern['matched_difference'](
            physical[-shared:], path[-shared-1:], states[-shared-1:], terminal, c)
        bounds = (contrast+transfer_box).out(SCORE_DIGITS)
        return {'shared_rows': shared, 'H_word_minus_guide_profile_e160': bounds,
                'minimum_pivot_floor_e12': pivot*10**12//unit}

    threshold = Q(196, 25)
    def exact_word(word):
        tag_path = [0]
        for row in word:
            tag_path.append(edges[tag_path[-1]][int(row)-1])
        assert tag_path[-1] == 4
        state = kern['path'](word, I.point(Q(3, 4)), c)[-1]
        excess = kern['score'](state)-threshold
        assert Q(excess.low, unit)+threshold > 4
        return {'word': word, 'centers': word.count('3'), 'tag_path': tag_path,
                'ratio_e100': state[0].out(100), 'H_minus_threshold_e100': excess.out(100),
                'ratio_misses_window': Q(state[0].high, unit) < target[0] or Q(state[0].low, unit) > target[1],
                'negative_score_excess': excess.high < 0}

    # Every surviving node is split by one chronological row on the left.
    pending = sorted((w.translate(EXCHANGE) for w in frontier-set(removed)), reverse=True)
    tree, tested = {}, {}
    candidate_words = 0
    while pending:
        word = pending.pop()
        free = DEPTH-len(word)
        _, words, gaps, overlaps = ratio_screen(word, ratio_layers[free], gains, advance, window, center_candidates)
        node = {'coarse_ratio_overlap_words': words['overlap']}
        tree[word] = node
        if not overlaps:
            node.update(disposition='ratio', minimum_gap_numerator=min(gaps.values(), default=None))
            continue
        if not free:
            witness = exact_word(word)
            tested[word] = witness
            if witness['ratio_misses_window'] or witness['negative_score_excess']:
                node['disposition'] = 'exact_exclude'
                continue
        states = physical_boxes(word)
        inlet_box = states[0][0].out(SCORE_DIGITS)
        inlet_bounds = tuple(Q(n, 10**SCORE_DIGITS) for n in inlet_box)
        gaps_at_inlet = []
        for centers, context, *_ in overlaps:
            lo, hi, _ = ratio_layers[free][centers, context]
            gaps_at_inlet.append(max(inlet_bounds[0]-Q(hi, SCALE), Q(lo, SCALE)-inlet_bounds[1]))
        if min(gaps_at_inlet) > 0:
            node.update(disposition='inlet_ratio', inlet_needed_e160=inlet_box,
                        inlet_gap_lower_e160=(min(gaps_at_inlet)*10**SCORE_DIGITS).__floor__())
            continue
        sign = matched_sign(word, states)
        node['matched_sign'] = sign
        if sign['H_word_minus_guide_profile_e160'][1] < 0:
            node['disposition'] = 'negative'
        elif free:
            node['disposition'] = 'split'
            pending.extend(row+word for row in reversed(ROWS))
        else:
            node['disposition'] = 'open'
            candidate_words += 1
    dispositions = Counter(n['disposition'] for n in tree.values())
    assert len(tree) == 29+3*dispositions['split']
    for word, record in tree.items():
        if record['disposition'] == 'split':
            assert all(row+word in tree for row in ROWS)
        if len(word) > 74:
            assert tree[word[1:]]['disposition'] == 'split'
    return {
        'depth': DEPTH, 'strength_bracket': list(map(str, eta)),
        'ratio_window_numerators': window, 'ratio_denominator': SCALE,
        'inlet_tags_and_prefix_counts': {tag: n for tag, n in enumerate(tags) if n},
        'native_terminal_tags': {'canonical': 14, 'exchange': 4},
        'center_candidates': sorted(center_candidates),
        'frontier_accepted_joins': sum(coarse_words.values()),
        'coarse_ratio': {'classes': dict(coarse_classes), 'words': dict(coarse_words), 'per_suffix': coarse},
        'E_upper_comparison_e105': signed,
        'admitted_guide': {'word': guide_word, 'root_entry': access, 'period': period,
                           'loop_tag': loop, 'ending': guide_end, 'terminal_tag': 4,
                           'inlet_bracket': list(map(str, inlet)),
                           'transfer_ceiling_e170': (transfer*10**170).__ceil__()},
        'signed_predecessor_tree': tree, 'tree_dispositions': dict(dispositions),
        'exact_accepted_words': tested,
        'residual_upper': candidate_words, 'input_sha256': PINS,
    }


if __name__ == '__main__':
    print(json.dumps(main(), sort_keys=True, allow_nan=False, indent=2))
