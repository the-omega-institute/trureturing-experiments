"""Regenerate the exact class (3,2) exclusion from the marked-phase census."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from multiprocessing import get_context
from pathlib import Path

import interval_kernel as grid


RETENTION_ENDPOINTS = ('0.8128804', '0.812899059431737')
BAND = tuple(int(Fraction(value) * grid.S) for value in RETENTION_ENDPOINTS)
SWAP = str.maketrans('12', '21')
# The landed native-language quotient, in chronological row order 1, 2, 3.
TRANSITIONS = (
    (1, 2, 3), (4, 5, 6), (0, 5, 7), (0, 8, 6),
    (9, 10, 9), (1, 10, 11), (1, 12, 9), (13, 2, 11),
    (13, 12, 3), (4, 14, 14), (4, 14, 14), (15, 5, 14),
    (15, 14, 6), (15, 8, 7), (9, 10, 9), (9, 12, 11),
)
ACCEPTING = (0, 2, 4, 10)
OUTER = {0, 2, 3, 7, 8, 13}
RECURRENT_EXCHANGE = {4: 10, 10: 4, 9: 14, 14: 9}
FIRST_DEPTH, FIRST_PASSES = 3, 2
REFINEMENT_DEPTH, REFINEMENT_PASSES = 1, 5
FINAL_DEPTH, FINAL_PASSES = 16, 4


def json_line(value, *, sort_keys=False):
    return (json.dumps(value, separators=(',', ':'), allow_nan=False, sort_keys=sort_keys)
            + '\n').encode('ascii')


def marked_words():
    """Choose both gaps, the two direct switches, and the changing internal gap."""
    edges = tuple(range(1, 17))
    for gaps in combinations(edges, 2):
        for switches in combinations([edge for edge in edges if edge not in gaps], 2):
            for changing_gap in gaps:
                flips = (*switches, changing_gap)
                for first_length in range(1, 8):
                    gap_lengths = dict(zip(gaps, (first_length, 8 - first_length)))
                    side = '2'  # Side after the marked singleton, shifted to the end.
                    fragments = []
                    for edge in edges:
                        if edge in flips:
                            side = side.translate(SWAP)
                        fragments.extend(('3' * gap_lengths.get(edge, 0), side))
                    assert side == '1'
                    yield ''.join(fragments) + '32'


def follow(state, rows):
    for row in rows:
        state = TRANSITIONS[state][row]
    return state


def rotations(word):
    return tuple(word[index:] + word[:index] for index in range(len(word)))


def census():
    for state, exchanged in RECURRENT_EXCHANGE.items():
        for row, exchanged_row in enumerate((1, 0, 2)):
            assert RECURRENT_EXCHANGE[TRANSITIONS[state][row]] == TRANSITIONS[exchanged][exchanged_row]
    assert all(TRANSITIONS[state][2] not in OUTER
               or TRANSITIONS[TRANSITIONS[state][2]][2] not in OUTER for state in OUTER)
    assert all(set(targets).isdisjoint(OUTER)
               for state, targets in enumerate(TRANSITIONS) if state not in OUTER)

    words = sorted(marked_words())
    canonical = set(words)
    assert len(words) == len(canonical) == comb(16, 2) * comb(14, 2) * 2 * 7 == 152880

    # Map each eligible phase to its orbit representative. The same orbit may
    # contain more than one marked phase, including phases of both suffixes.
    phase_orbit = {}
    orbit_multiplicities = {}
    for word in words:
        assert len(word) == 26 and word.count('3') == 9 and '33' in word
        edges = tuple(zip(word, word[1:] + word[:1], strict=True))
        assert sum(a == '3' and b != '3' for a, b in edges) == 3
        assert sum(a != b and '3' not in (a, b) for a, b in edges) == 2
        for phase, suffix, tag in ((word, '132', 10), (word.translate(SWAP), '231', 4)):
            assert phase.endswith(suffix)
            rows = tuple(int(row) - 1 for row in phase)
            assert tuple(q for q in ACCEPTING if follow(q, rows) == q) == (tag,)
            if phase in phase_orbit:
                continue
            orbit = rotations(phase)
            assert len(set(orbit)) == 26
            key = min(orbit)
            eligible = [item for item in orbit if item.endswith(('132', '231'))]
            for item in eligible:
                assert item not in phase_orbit
                assert (item if item.endswith('132') else item.translate(SWAP)) in canonical
                phase_orbit[item] = key
            orbit_multiplicities[key] = (
                sum(item.endswith('132') for item in eligible),
                sum(item.endswith('231') for item in eligible),
            )

    for key, multiplicities in orbit_multiplicities.items():
        mirror = min(rotations(key.translate(SWAP)))
        assert key != mirror and orbit_multiplicities[mirror] == multiplicities[::-1]
    hist = Counter(orbit_multiplicities.values())
    assert len(phase_orbit) == 305760 and len(orbit_multiplicities) == 283920
    assert hist == {(0, 1): 131040, (0, 2): 3640, (1, 0): 131040,
                    (1, 1): 14560, (2, 0): 3640}
    return words, phase_orbit, {
        'phase_counts_per_orientation': {'132_tag_10': len(words), '231_tag_4': len(words)},
        'total_marked_phases': len(phase_orbit),
        'rotation_orbits': len(orbit_multiplicities),
        'rotation_orbits_modulo_exchange': len(orbit_multiplicities) // 2,
        'suffix_multiplicity_columns': ['132', '231', 'rotation orbits'],
        'suffix_multiplicity_histogram': [[*key, value] for key, value in sorted(hist.items())],
    }


def closed_split(box, retention, retention_weight):
    split_retention = retention_weight * (retention[1] - retention[0]) > box[0][1] - box[0][0]
    lo, hi = retention if split_retention else box[0]
    if hi - lo < 2:
        return ()
    middle = (lo + hi) // 2
    intervals = ((lo, middle), (middle, hi))
    if split_retention:
        return tuple((box, interval) for interval in intervals)
    return tuple(((interval, *box[1:]), retention) for interval in intervals)


def first_batch(words):
    reasons, maps, margins = Counter(), Counter(), {}
    cells = []
    rejections = bytearray()
    for word in words:
        pending = [(grid.START, BAND, '')]
        while pending:
            box, retention, branch = pending.pop()
            for _ in range(FIRST_PASSES):
                maps[len(branch)] += 1
                narrowed, reason = grid.return_box(word, box, retention, margins)
                if reason:
                    reasons[reason] += 1
                    rejections.extend(json_line([word, branch, retention, box, reason]))
                    break
                box = narrowed
            else:
                children = closed_split(box, retention, 800) if len(branch) < FIRST_DEPTH else ()
                if children:
                    pending.extend((child, c, branch + str(i))
                                   for i, (child, c) in reversed(list(enumerate(children))))
                else:
                    cells.append([word, branch, retention, box])
    return reasons, maps, margins, cells, rejections


def first_pass(words, parallel_map):
    reasons, maps, margins = Counter(), Counter(), {}
    cells, ledger = [], sha256()
    batches = (words[start:start + 256] for start in range(0, len(words), 256))
    for counts, depth_maps, gaps, opened, rejected in parallel_map(first_batch, batches, 1):
        reasons.update(counts)
        maps.update(depth_maps)
        for reason, gap in gaps.items():
            margins[reason] = min(gap, margins.get(reason, gap))
        cells.extend(opened)
        ledger.update(rejected)
    open_phases = len({word for word, *_ in cells})
    return {
        'grid_denominator': grid.S,
        'retention_grid_bounds': BAND,
        'max_depth': FIRST_DEPTH,
        'passes_per_node': FIRST_PASSES,
        'word_counts': {'excluded': len(words) - open_phases, 'unresolved': open_phases},
        'rejection_leaf_counts': dict(reasons),
        'maps_by_depth': dict(maps),
        'multiplier_margins_in_grid_units': margins,
        'rejection_ledger_sha256': ledger.hexdigest(),
        'unresolved_cells': cells,
    }


# This metadata is part of the original R508 refinement ledger encoding.
R508_SOURCES = {
    'score': '13f670df4e3f07419c1fb44ffd890823e4de39df4e08d678b70680bb45053050',
    'sweep': '2e3f0f95f5e08039045b35fd2a97a88face1698476ef426142f3e1e5f79be026',
}
LEDGER_DIGESTS = {
    'critical-cover.json': 'b6cf15f6f6e0337a0ea30333129cb1780b80d89b86a508697ee118529b138d12',
    'critical-refinement.json': '86cd6419780c50d55e886f1c852bbe2a6f5f3e477793aee0bb6ce9d7caddef06',
    'exhaustive-cover.json': 'dc79fdd1904a445eaf33f892c7afc909ed60bdb3ebc1fa845e3953b704172cc0',
}


def initial_stations(word, box, retention):
    e0, e1, _, _ = grid.parameter_box(*retention)
    stations = [box]
    for row in word[:-1]:
        output, _, _ = grid.advance(row, stations[-1], *retention, e0, e1)
        stations.append(output)
    ratio, radial, (t0, t1), (h0, h1) = stations[-1]
    stations[-1] = ratio, radial, (max(t0, grid.T_BEFORE), t1), (h0, min(h1, grid.H_BEFORE))
    return stations


def refine_cell(root):
    word, first_branch, retention, box = root
    initial = initial_stations(word, box, retention)
    rejects, opened = [], []
    sweeps = splits = 0
    for index, station in enumerate(initial):
        if (margin := grid.gap(station)) > 0:
            rejects.append([word, first_branch, 'initial_station', margin, index, retention])
            return sweeps, splits, rejects, opened

    pending = [(initial, retention, '')]
    while pending:
        stations, c, branch = pending.pop()
        for _ in range(REFINEMENT_PASSES):
            reason, margin, steps, _, c = grid.cyclic_sweep(word, stations, c)
            sweeps += 1
            if reason:
                assert margin > 0
                rejects.append([word, first_branch + branch, reason, margin, steps, c])
                break
        else:
            children = closed_split(stations[0], c, 800) if len(branch) < REFINEMENT_DEPTH else ()
            if children:
                splits += 1
                pending.extend(([child, *stations[1:]], sub_c, branch + str(i))
                               for i, (child, sub_c) in reversed(list(enumerate(children))))
            else:
                opened.append([word, first_branch + branch, c, stations[0]])
    return sweeps, splits, rejects, opened


def derivative_cap():
    c = grid.CMIN
    # F is positive and decreasing on the parent bracket. The other
    # factor in |F'|, (8 - 9c)/(c(1 + c)), is also decreasing there.
    cap = Fraction(21, 20) * grid.prefactor(c) * (8 - 9*c) / (c*(1 + c))
    low, high = (Fraction(endpoint, grid.S) for endpoint in BAND)
    assert 0 < grid.CMIN <= low <= high <= grid.CMAX < Fraction(8, 9)
    assert cap < Fraction(1, 2)
    return cap


def refinement_pass(first, phase_count, parallel_map):
    roots = first['unresolved_cells']
    cells, margins, counts, ledger = [], {}, Counter(), sha256()
    for sweeps, splits, rejects, opened in parallel_map(refine_cell, roots, 32):
        counts['sweeps'] += sweeps
        counts['splits'] += splits
        for rejection in rejects:
            _, _, reason, margin, _, _ = rejection
            counts[reason] += 1
            margins[reason] = min(margins.get(reason, margin), margin)
            ledger.update(json_line(rejection))
        cells.extend(opened)
    assert len(roots) + counts['splits'] == len(cells) + sum(counts[reason] for reason in margins)
    words_open = sorted({word for word, *_ in cells})
    return {
        'retention_grid_bounds': BAND,
        'grid_denominator': grid.S,
        'inherited_cells': len(roots),
        'maximum_sweeps_per_node': REFINEMENT_PASSES,
        'maximum_extra_split_depth': REFINEMENT_DEPTH,
        'stats': counts,
        'minimum_margins_in_native_units': margins,
        'rejection_ledger_sha256': ledger.hexdigest(),
        'dependency_sha256': R508_SOURCES,
        'retention_contraction_derivative_cap': str(derivative_cap()),
        'excluded_words': phase_count - len(words_open),
        'unresolved_words': words_open,
        'unresolved_cells': cells,
    }


def cover_root(word, parent, retention, box):
    records = {}
    sweeps = 0

    def visit(branch, stations, c):
        nonlocal sweeps
        if (margin := grid.gap(stations[-1])) > 0:
            records[branch] = ['reject', 'terminal_input', margin, 25]
            return
        for _ in range(FINAL_PASSES):
            reason, margin, steps, _, c = grid.cyclic_sweep(word, stations, c)
            sweeps += 1
            if reason:
                records[branch] = ['reject', reason, margin, steps]
                return

        children = closed_split(stations[0], c, 250) if len(branch) < FINAL_DEPTH else ()
        if not children:
            records[branch] = ['open', c, stations[0]]
            return
        (left_box, left_c), (right_box, right_c) = children
        if left_c != c:
            axis, intervals = 4, (left_c, right_c)
        else:
            axis, intervals = 0, (left_box[0], right_box[0])
        lo, middle = intervals[0]
        assert middle == intervals[1][0]
        records[branch] = ['split', axis, lo, middle, intervals[1][1]]
        for index, (child, sub_c) in enumerate(children):
            visit(branch + str(index), [child, *stations[1:]], sub_c)

    visit('', initial_stations(word, box, retention), retention)
    return {'parent': parent, 'c': retention, 'box': box, 'sweeps': sweeps, 'tree': records}


def inspect_tree(root, counts, margins, strict_depths):
    """Check every recorded child, including the closed overlap at a split."""
    seen = 0
    tree = root['tree']

    def check(branch, retention, box):
        nonlocal seen
        seen += 1
        assert len(branch) <= FINAL_DEPTH
        kind, *data = tree[branch]
        if kind == 'reject':
            reason, margin, station = data
            assert margin > 0 and 1 <= station <= 26
            counts[reason] += 1
            margins[reason] = min(margins.get(reason, margin), margin)
            strict_depths[len(branch)] += 1
        elif kind == 'open':
            counts['open'] += 1
        else:
            axis, lo, mid, hi = data
            assert kind == 'split' and axis in (0, 4) and len(branch) < FINAL_DEPTH
            parent_lo, parent_hi = retention if axis == 4 else box[0]
            assert parent_lo <= lo < mid < hi <= parent_hi and mid == (lo + hi) // 2
            counts['split'] += 1
            for label, sub in (('0', (lo, mid)), ('1', (mid, hi))):
                if axis == 4:
                    check(branch + label, sub, box)
                else:
                    check(branch + label, retention, (sub, *box[1:]))

    check('', root['c'], root['box'])
    assert seen == len(tree)


def cover_phase(entry):
    word, phase_roots = entry
    roots = [cover_root(word, *root) for root in phase_roots]
    counts, margins, depths = Counter(), {}, Counter()
    for root in roots:
        inspect_tree(root, counts, margins, depths)
    assert sum(depths.values()) + counts['open'] == len(roots) + counts['split']
    return word, {
        'mirror': word.translate(SWAP),
        'counts': counts,
        'minimum_positive_margins': margins,
        'roots': roots,
    }, depths


def final_pass(refined, parallel_map):
    grouped = {}
    root_keys = set()
    for word, branch, c, box in refined['unresolved_cells']:
        assert (word, branch) not in root_keys and BAND[0] <= c[0] <= c[1] <= BAND[1]
        root_keys.add((word, branch))
        grouped.setdefault(word, []).append((branch, c, box))
    assert sorted(grouped) == refined['unresolved_words']

    phases = {}
    counts, depths, margins = Counter(), Counter(), {}
    sweeps = open_phases = 0
    for word, phase, strict_depths in parallel_map(cover_phase, sorted(grouped.items()), 8):
        phases[word] = phase
        counts.update(phase['counts'])
        depths.update(strict_depths)
        for reason, margin in phase['minimum_positive_margins'].items():
            margins[reason] = min(margins.get(reason, margin), margin)
        sweeps += sum(root['sweeps'] for root in phase['roots'])
        open_phases += bool(phase['counts']['open'])
    assert open_phases == counts['open'] == 0
    ledger = {'max_depth': FINAL_DEPTH, 'passes': FINAL_PASSES, 'grid': grid.S, 'band': BAND,
              'phases': phases}
    summary = {
        'inherited_phases': len(grouped),
        'inherited_boxes': len(root_keys),
        'splits': counts.pop('split'),
        'sweeps': sweeps,
        'strict_leaves': sum(depths.values()),
        'strict_leaves_by_reason': counts,
        'strict_leaves_by_depth': dict(sorted(depths.items())),
        'minimum_strict_margins': margins,
        'deepest_split_leaf': max(depths),
        'unresolved_phases': open_phases,
        'unresolved_boxes': counts['open'],
    }
    return ledger, summary


def check_ledger(name, report, *, sort_keys):
    data = json_line(report, sort_keys=sort_keys)
    digest = sha256(data).hexdigest()
    if digest != LEDGER_DIGESTS[name]:
        raise ValueError(f'{name} SHA-256 mismatch: {digest}')
    return data


def sequential_map(function, items, chunksize=1):
    return map(function, items)


def replay(words, phase_orbit, census_result, mapper):
    first = first_pass(words, mapper)
    first_data = check_ledger('critical-cover.json', first, sort_keys=True)
    second = refinement_pass(first, len(words), mapper)
    second_data = check_ledger('critical-refinement.json', second, sort_keys=True)
    third, final = final_pass(second, mapper)
    third_data = check_ledger('exhaustive-cover.json', third, sort_keys=False)

    orbits_with_open_phases = Counter(phase_orbit[phase] for word in second['unresolved_words']
                                    for phase in (word, word.translate(SWAP)))
    residual_orbit_counts = dict(sorted(Counter(orbits_with_open_phases.values()).items()))
    assert residual_orbit_counts == {1: 8596, 2: 74}
    assert first['word_counts'] == {'excluded': 140235, 'unresolved': 12645}
    assert len(first['unresolved_cells']) == 22421 and sum(first['maps_by_depth'].values()) == 587716
    assert second['excluded_words'] == 148508 and final['inherited_phases'] == 4372
    assert final['inherited_boxes'] == 6916 and final['strict_leaves'] == 84289
    assert final['splits'] == 77373 and final['sweeps'] == 427386 and final['deepest_split_leaf'] == 12
    combined = 2 * (second['excluded_words'] + final['inherited_phases'] - final['unresolved_phases'])
    assert combined == census_result['total_marked_phases'] == 305760
    report = {
        'book_issue': 8453,
        'scope': {
            'model': 'Definite-sheet Pell seed (2,1,1,-2), native J.5 pinching, normalized squaring, fixed Bell readout',
            'class_r_b': [3, 2],
            'return_length': 26,
            'side_rows': 17,
            'row_3_steps': 9,
            'positive_nonseed': 'u > 0, v > 0',
            'closures': ['fixed-strength accepted closure K_eta', 'joint accepted word-graph closure fiber J_eta'],
            'threshold': 'L = 2(u+v)/(1+t) >= 14/5',
            'shared_retention': 'c = 1 - eta',
            'closed_retention_band': RETENTION_ENDPOINTS,
            'retention_grid_bounds': BAND,
            'grid_denominator': grid.S,
        },
        'denominator': census_result,
        'canonical_passes': [
            {
                'stage': 'R508 first pass',
                'excluded_cumulative': first['word_counts']['excluded'],
                'unresolved_phases': first['word_counts']['unresolved'],
                'unresolved_boxes': len(first['unresolved_cells']),
                'block_maps': sum(first['maps_by_depth'].values()),
                'strict_leaves_by_reason': first['rejection_leaf_counts'],
            },
            {
                'stage': 'R508 refined',
                'excluded_cumulative': second['excluded_words'],
                'unresolved_phases': final['inherited_phases'],
                'unresolved_boxes': final['inherited_boxes'],
                'splits': second['stats']['splits'],
                'sweeps': second['stats']['sweeps'],
                'strict_leaves_by_reason': {reason: second['stats'][reason]
                                            for reason in second['minimum_margins_in_native_units']},
            },
            {'stage': 'R509 complete', 'excluded_cumulative': combined // 2, **final},
        ],
        'combined_R508_excluded': 2 * second['excluded_words'],
        'combined_R509_additional_exclusions': combined - 2 * second['excluded_words'],
        'combined_R509_excluded': combined,
        'R508_refined_open_rotation_orbits_by_open_phase_count': residual_orbit_counts,
        'reproduced_ledger_sha256': LEDGER_DIGESTS,
    }
    return report, {
        'critical-cover.json': first_data,
        'critical-refinement.json': second_data,
        'exhaustive-cover.json': third_data,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', default=1, type=int, help='worker processes (default: 1)')
    parser.add_argument('--census-only', action='store_true', help='recompute just the marked-phase census')
    parser.add_argument('--ledger-dir', type=Path, help='write the three regenerated ledgers here')
    args = parser.parse_args()
    if not __debug__:
        parser.error('run without Python optimization so all certificate checks execute')
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    if args.census_only and args.ledger_dir:
        parser.error('--ledger-dir requires a full replay')

    grid.check_point_enclosures()
    derivative_cap()
    words, phase_orbit, census_result = census()
    if args.census_only:
        print(json.dumps(census_result, indent=2, allow_nan=False))
        return
    if args.jobs == 1:
        report, ledgers = replay(words, phase_orbit, census_result, sequential_map)
    else:
        with get_context('spawn').Pool(args.jobs) as pool:
            report, ledgers = replay(words, phase_orbit, census_result, pool.imap)
    if args.ledger_dir:
        args.ledger_dir.mkdir(parents=True, exist_ok=True)
        for name, data in ledgers.items():
            (args.ledger_dir / name).write_bytes(data)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
