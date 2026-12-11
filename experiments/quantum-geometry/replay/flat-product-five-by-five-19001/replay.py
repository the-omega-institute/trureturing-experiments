"""Replay the conservative R169 slot 2 ledger from pinned portable inputs."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import gzip
import hashlib
from io import BytesIO
import json
from math import prod
from pathlib import Path
import tarfile

HERE = Path(__file__).resolve().parent
GRID = 838860800000
STEP = 409600000
AXES = (0, 2, 4)
ROOT = (0, GRID // 4, 0, GRID // 2, 0, GRID)
THRESHOLD = '19001/1000'
WHOLE = 'full_coordinate_excluded'
PARTIAL = 'partial_cost_exclusion'
PENDING = 'pending_whole_coordinate_certificate'


def encode(row):
    return (json.dumps(row, separators=(',', ':'), allow_nan=False) + '\n').encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def matches(data, pin):
    return len(data) == pin['bytes'] and digest(data) == pin['sha256']


def read_inputs(pins):
    archive = (HERE / 'inputs.tar.gz').read_bytes()
    assert pins['schema_version'] == 1 and matches(archive, pins['bundle']), 'input bundle pin'
    inputs = {}
    with tarfile.open(fileobj=BytesIO(archive), mode='r:gz') as tar:
        for member in tar:
            name = member.name
            assert member.isfile() and name in pins['inputs'] and name not in inputs, name
            pin = pins['inputs'][name]['original']
            assert member.size == pin['bytes'], name
            data = tar.extractfile(member).read()
            assert matches(data, pin), name
            inputs[name] = data
    assert inputs.keys() == pins['inputs'].keys()
    return inputs


def contains(outer, inner):
    return all(outer[i] <= inner[i] < inner[i + 1] <= outer[i + 1] for i in AXES)


def volume(box):
    return prod(box[i + 1] - box[i] for i in AXES)


def boxstats(boxes):
    boxes = sorted(set(boxes))
    total = sum(map(volume, boxes))
    return dict(boxes=len(boxes), coordinate_volume=str(Q(total, GRID**3)),
                root_fraction=str(Q(total, volume(ROOT))), integer_volume=total,
                endpoints_sha256=digest(b''.join(map(encode, boxes))))


def dimension(a, b):
    widths = [min(a[i + 1], b[i + 1]) - max(a[i], b[i]) for i in AXES]
    return -1 if min(widths) < 0 else sum(width > 0 for width in widths)


def rows(data):
    return [json.loads(line) for line in data.splitlines()]


def contacts_with(parents, boxes):
    bins = defaultdict(list)
    for index, parent in parents.items():
        for column in range(parent[0] // STEP, parent[1] // STEP + 1):
            bins[column].append((index, parent))
    counts = Counter()
    touched = 0
    for box in boxes:
        candidates = {index: parent
                      for column in range(box[0] // STEP, box[1] // STEP + 1)
                      for index, parent in bins[column]}
        dimensions = [dimension(parent, box) for parent in candidates.values()]
        contacts = [value for value in dimensions if value >= 0]
        counts.update(contacts)
        touched += bool(contacts)
    assert counts[3] == 0
    return dict(closed_contact_pairs_by_dimension={str(k): v for k, v in sorted(counts.items())},
                leaves_with_any_closed_contact=touched, positive_volume_overlap=0)


def replay(pins, inputs):
    native = json.loads(inputs['native-final.json'])
    assert native['threshold'] == '19003/1000' and native['global_inclusive_threshold'] == 'closed'
    assert native['grid'] == GRID and native['closed_residual']['boxes'] == 0
    groups = defaultdict(set)
    old_classified = hashlib.sha256()
    previous = None
    for label, endpoints in rows(inputs['historical-final.jsonl']):
        box = tuple(endpoints)
        assert contains(ROOT, box)
        identity = (label, box)
        assert previous is None or previous < identity, identity
        previous = identity
        groups[label].add(box)
        old_classified.update(encode(['excluded', label, box]))
    all_boxes = set().union(*groups.values())
    assert len(all_boxes) == sum(map(len, groups.values())) == native['partition_leaves'] == 211691
    assert old_classified.hexdigest() == native['partition_sha256'] == pins['accepted_19003']['partition_sha256']
    old_partition = boxstats(all_boxes)
    assert old_partition['endpoints_sha256'] == native['excluded_endpoints_sha256']
    assert old_partition['integer_volume'] == volume(ROOT) == native['root']['integer_volume']
    assert groups.keys() == native['by_exclusion_pass'].keys()
    for label, group in groups.items():
        stats = boxstats(group)
        assert all(stats[key] == value for key, value in native['by_exclusion_pass'][label].items()), label

    parents = json.loads(inputs['r115/remaining.json'])['cells']
    assert len(parents) == 7489
    polars = {int(index): tuple(row['box'])
              for index, row in json.loads(inputs['polar_parents.json']).items()}
    historical_polars = native['additional_certificates']['polar_completion_trace']['parents']
    assert polars == {int(index): tuple(row['box']) for index, row in historical_polars.items()}
    early_rows = rows(inputs['early_28.jsonl'])
    early = {row['parent']: tuple(row['box']) for row in early_rows}
    assert len(polars) == 1746 and len(early) == len(early_rows) == 28
    assert not early.keys() & polars.keys()
    assert all(Q(row['minimum_gap']) > 0 for row in early_rows)
    parent_report = json.loads(inputs['parent_report.json'])
    assert parent_report['threshold'] == THRESHOLD
    assert parent_report['certified'] == 1746 and not parent_report['failed']
    bands = sum(parent_report['certified_bands_by_refinement'].values())
    assert bands == 134895 and parent_report['min_margin_ticks'][0] > 0

    # Every post-R115 leaf descends from a single R115 residual parent.
    # Restrict the search to its R113 coarse cube and require complete volume
    # tiling of each selected closed parent by the inherited partition.
    parent_sets = [('R165_slot9', polars), ('R167_slot3', early)]
    bins = defaultdict(list)
    for name, domains in parent_sets:
        for index, box in domains.items():
            assert 0 <= index < len(parents) and tuple(parents[index]) == box
            key = tuple(box[i] // STEP for i in AXES)
            assert all(box[i + 1] <= (key[k] + 1) * STEP for k, i in enumerate(AXES))
            bins[key].append((name, index, box))
    owners = {}
    covered_volume = Counter()
    early_labels = {'R113_root', 'R113_coarse', 'R113_fine_overlay', 'R114', 'R115'}
    for label, boxes in groups.items():
        if label in early_labels:
            continue
        for box in boxes:
            key = tuple(box[i] // STEP for i in AXES)
            assert all(box[i + 1] <= (key[k] + 1) * STEP for k, i in enumerate(AXES))
            for name, index, parent in bins[key]:
                if dimension(parent, box) == 3:
                    assert contains(parent, box) and box not in owners
                    owners[box] = (name, index)
                    covered_volume[name, index] += volume(box)
    for name, domains in parent_sets:
        for index, parent in domains.items():
            assert covered_volume[name, index] == volume(parent), (name, index)
    polar_all = {box for box, (name, _) in owners.items() if name == 'R165_slot9'}
    early_all = {box for box, (name, _) in owners.items() if name == 'R167_slot3'}
    r164_leaves = groups['R164_physical_polar_closure']
    r117_r119 = groups['R117'] | groups['R119_untouched']
    assert r164_leaves <= polar_all and r117_r119 <= early_all
    selected_data = inputs['final_transfer.jsonl']
    assert digest(selected_data) == native['physical_polar_closure']['selected']['tagged_sha256']
    selected = rows(selected_data)
    assert len(selected) == len(r164_leaves) == 27404
    assert {tuple(row[2]) for row in selected} == r164_leaves
    assert all(owners[tuple(row[2])] == ('R165_slot9', row[3]) for row in selected)

    root_raw = inputs['r113/forward.rows.json.gz']
    root_rows = rows(gzip.decompress(root_raw))
    assert {tuple(box) for box, reason, *_ in root_rows if reason != -1} == groups['R113_root']
    floor = json.loads(inputs['floor.json'])
    fixture = json.loads(inputs['reason259_port.json'])
    assert fixture['threshold_inclusive'] == THRESHOLD
    assert fixture['grid'] == GRID and fixture['r113_root_rows_sha256'] == digest(root_raw)
    fixture_by_row = {row['row_zero_based']: row for row in fixture['rows']}
    floor_table = floor['rows']
    assert len(fixture_by_row) == len(fixture['rows']) == len(floor_table) == 12
    assert {row['row_zero_based'] for row in floor_table} == fixture_by_row.keys()
    floor_disabled = set()
    floor_retained = set()
    for row in floor_table:
        index = row['row_zero_based']
        box = row['box_ticks']
        replacement = fixture_by_row[index]
        assert root_rows[index][:2] == [box, 259]
        assert replacement['box_ticks'] == box and replacement['root_address'] == row['root_address']
        margin = Q(row['at_19001'])
        assert margin == Q(replacement['floor_margin_19001'])
        if row['survives']:
            assert margin > 0 and replacement['certificate'][1] == 259
            floor_retained.add(tuple(box))
        else:
            assert margin <= 0 and row['replacement_verified_by_R113']
            assert replacement['certificate'][:3] == [box, 261, 'projector-support']
            assert Q(replacement['R112_margin']) == Q(row['alternate_support']['R112']['root_margin']) > 0
            floor_disabled.add(tuple(box))
    assert len(floor_disabled) == 11 and len(floor_retained) == 1

    root_stability = set()
    for box, reason, *_ in root_rows:
        if reason != 0:
            continue
        sl, sh, _, th, rl, _ = (Q(value, GRID) for value in box)
        upper = min(th, 2 * th - rl)
        points = [sl, sh] + [p for p in (upper, Q(1, 6)) if sl <= p <= sh]
        margin = min(Q(1, 1000) + Q(43, 2000) + 3 * s * s - min(s, upper) for s in points)
        if margin >= 0:
            root_stability.add(tuple(box))
    assert len(root_stability) == 920
    disabled = floor['inherited_reason_zero']['disabled']
    assert len(disabled) == 513
    recovered = set()
    unresolved = set()
    for row in disabled:
        assert root_rows[row['row_zero_based']][:2] == [row['box_ticks'], 0]
        destination = recovered if row['inherited_driver_reason_19001'] is not None else unresolved
        destination.add(tuple(row['box_ticks']))
    assert len(recovered) == 15 and len(unresolved) == 498
    assert not root_stability & (recovered | unresolved)

    reopened = json.loads(inputs['reopened.json'])
    reopen_map = {tuple(row['endpoints']): row for row in reopened}
    assert len(reopened) == len(reopen_map) == 7738
    for label in ('R114', 'R115'):
        assert {box for box, row in reopen_map.items() if row['family'] == label} == groups[label]
    collars = json.loads(inputs['collars.json'])
    collar_by_key = {tuple(row['key']): row for row in collars}
    keys = {(row['family'], row['parent_index'], row['outer_path']) for row in reopened}
    assert len(keys) == len(collars) == 7738 and keys == collar_by_key.keys()
    for row in reopened:
        key = (row['family'], row['parent_index'], row['outer_path'])
        collar = collar_by_key[key]
        assert Q(collar['epsilon_upper']) == Q(row['epsilon_max'])
        rectangles = collar['excluded_closed_rectangles']
        assert len(rectangles) == 3
        assert all(rect['positive_margin_ticks_1e12'][0] > 0 for rect in rectangles.values())
    signed = json.loads(inputs['signed.json'])
    assert len(signed) == 1283
    assert Counter(row['status'] for row in signed) == {'gap-impossible': 407, 'positive': 876}
    fourth = json.loads(inputs['fourth_rectangle.json'])
    assert fourth['threshold_inclusive'] == THRESHOLD and fourth['grid'] == GRID
    fourth_boxes = {tuple(row['endpoints']) for row in fourth['leaves']}
    assert len(fourth_boxes) == len(fourth['leaves']) == 138
    assert fourth_boxes == {box for box, row in reopen_map.items()
                            if row['family'] == 'R115' and row['r113_coarse_payload'] == 4}
    assert all(Q(row['new_exact_margin']) > 0 for row in fourth['leaves'])

    contacts = {}
    for label, boxes in [('R113_root_reason_259_failed', floor_disabled),
                         ('R113_root_reason_259_retained', floor_retained),
                         ('R114', groups['R114']), ('R115', groups['R115'])]:
        contacts[label] = contacts_with(polars, boxes)
        assert not boxes & polar_all
    direct_sets = [('R167_slot0_reason259_replacements', floor_disabled),
                   ('R167_slot0_reason259_retained', floor_retained),
                   ('R167_slot0_reason0_retained', root_stability),
                   ('R167_slot0_reason0_driver_replacements', recovered)]
    direct = {box: name for name, boxes in direct_sets for box in boxes}
    assert len(direct) == sum(len(boxes) for _, boxes in direct_sets) == 947
    assert direct.keys() <= groups['R113_root'] and not direct.keys() & owners.keys()
    whole = owners.keys() | direct.keys()
    assert len(polar_all) == 54733 and len(early_all) == 2368 and len(whole) == 58048
    assert not whole & reopen_map.keys()

    stats = {}
    ledger = bytearray()
    counts = Counter()
    volumes = Counter()
    for label, boxes in sorted(groups.items()):
        stats[label] = dict(
            old_19003=boxstats(boxes), R165_slot9_full_parent=boxstats(boxes & polar_all),
            R167_slot3_full_parent=boxstats(boxes & early_all),
            R167_slot0_root_replacements_and_retained=boxstats(boxes & direct.keys()),
            full_coordinate_19001=boxstats(boxes & whole),
            pending_full_coordinate=boxstats(boxes - whole))
        for box in sorted(boxes):
            row = dict(old_exclusion_pass=label, endpoints=box)
            if box in owners:
                name, index = owners[box]
                row.update(current_status=WHOLE, supplier=name, r115_residual_index=index)
            elif box in direct:
                row.update(current_status=WHOLE, supplier=direct[box])
            elif box in reopen_map:
                source = reopen_map[box]
                row.update(current_status=PARTIAL, original_parent_index=source['parent_index'],
                           original_outer_path=source['outer_path'],
                           r113_coarse_payload=source['r113_coarse_payload'],
                           cost_rectangles=4 if box in fourth_boxes else 3,
                           signed_conditional=(label == 'R115'))
            else:
                row['current_status'] = PENDING
                if box in unresolved:
                    row['specific_failure'] = 'R167 reason 0 driver did not exclude'
            counts[row['current_status']] += 1
            volumes[row['current_status']] += volume(box)
            ledger.extend(encode(row))
    assert counts == {WHOLE: 58048, PARTIAL: 7738, PENDING: 145905}
    assert sum(volumes.values()) == volume(ROOT)
    summary = dict(
        threshold_inclusive=THRESHOLD, grid=GRID, old_partition=old_partition,
        old_final_partition_sha256=native['partition_sha256'], by_exclusion_pass=stats,
        polar=dict(parents=len(polars), certified_bands=bands, old_final_transferred=len(r164_leaves),
                   all_old_final_leaves=boxstats(polar_all),
                   additional_old_final_leaves=boxstats(polar_all - r164_leaves),
                   closed_parent_ids_sha256=digest(b''.join(
                       encode([index, box]) for index, box in sorted(polars.items())))),
        early=dict(parents=len(early), all_old_final_leaves=boxstats(early_all),
                   original_R117_R119=len(r117_r119), additional_old_final_leaves=boxstats(early_all - r117_r119)),
        root=dict(by_reason_259=dict(failed=boxstats(floor_disabled), retained=boxstats(floor_retained),
                                    status='entire 12 closed root boxes re-excluded'),
                  by_reason_0=dict(archived=2200, original_other_direct=767, stability_retained=920,
                                   stability_disabled=513, inherited_driver_replacements=15,
                                   driver_without_exclusion=498),
                  readmitted=boxstats(direct), unresolved_498=boxstats(unresolved)),
        full_coordinate_19001=boxstats(whole), pending_full_coordinate=boxstats(all_boxes - whole),
        reopened=dict(R114=boxstats(groups['R114']), R115=boxstats(groups['R115']),
                      R115_by_probe=dict(Counter(str(row['r113_coarse_payload']) for row in reopened
                                                 if row['family'] == 'R115')),
                      whole_coordinate_recovered_by_polar=0, contacts_with_R165_parents=contacts,
                      cost_rectangles=3 * len(reopened), fourth_rectangle_leaves=len(fourth_boxes),
                      conditional_signed_parents=len(signed)),
        source_section_names=dict(by_exclusion_pass='native-final.json:by_exclusion_pass',
                                  polar_parents='additional_certificates.polar_completion_trace.parents',
                                  polar_selected='physical_polar_closure.selected', root_input='r113_root_rows',
                                  R114_input='r114_cert', R115_input='r115_cert',
                                  R115_parent_input='r115_residual', R116_input='r116_cert'))
    summary_data = (json.dumps(summary, sort_keys=True, indent=2, allow_nan=False) + '\n').encode()
    return {'ledger.jsonl': ledger, 'ledger-summary.json': summary_data}, counts, volumes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='new directory for the two replay outputs')
    args = parser.parse_args()
    if not __debug__:
        parser.error('run with assertions enabled')
    if args.output.exists():
        parser.error(f'output directory already exists: {args.output}')
    pins = json.loads((HERE / 'pins.json').read_bytes())
    outputs, counts, volumes = replay(pins, read_inputs(pins))
    for name, data in outputs.items():
        assert matches(data, pins['expected_outputs'][name]), f'R169 output differs: {name}'
    args.output.mkdir(mode=0o700)
    for name, data in outputs.items():
        (args.output / name).write_bytes(data)
    print(json.dumps({'leaf_counts': counts,
                      'root_volume_fractions': {state: str(Q(value, volume(ROOT)))
                                                for state, value in volumes.items()},
                      'matches_r169_bytes': True}, sort_keys=True))


if __name__ == '__main__':
    main()
