"""Replay the six R418/R419 panels against a pinned portable R417 base."""
from bisect import bisect_right
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

# Isolated mode omits the script directory from the import path.
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import canonical as c
import geometry as geo
import verify
from canonical import Q


def check_packing(packing):
    assert packing['reserve'] > 0 and packing['top_pair_guard_reserve'] > 0
    assert packing['top_pair_deficit_cap'] <= Q(13, 200)


def rebuild(panel, floor, inherited_source):
    lo, hi = map(Q, panel['closed_y'])
    u = geo.U = Q(panel['mark'])
    roots, packing = geo.root_bounds(lo, hi)
    check_packing(packing)
    counts = (1-c.A-c.A/u, 1+c.A-c.A/u)
    assert min(counts) > 0

    saved = {}
    ledger = {}
    sources = set()
    bands = c.band(lo, hi, u, deficit=floor, marked_deficit=verify.trace_floor,
                   accepted=saved, factored_branches=verify.BRANCHES, r415=True)
    assert bands.keys() == roots.keys()
    for branch in verify.BRANCHES:
        root, compare = bands[branch]
        assert root == roots[branch]
        leaves = ledger[branch] = {}
        pending = [('', root)]
        while pending:
            address, box = pending.pop()
            row = compare(*box)
            if row is None:
                assert len(address) < verify.MAX_DEPTH, (lo, hi, branch, address, box)
                low, high = geo.split(box)
                pending.extend(((address+'1', high), (address+'0', low)))
                continue
            kind, reserve, gap, rho = row
            assert (reserve is None if kind == 'empty' else reserve is not None and reserve > 0)
            assert gap is None or gap > 0
            if rho is not None:
                residual_trace = 1-c.A-hi-u+box[0]
                q = c.erased_floor(u, residual_trace, box[3])
                assert 0 < rho == c.grid_floor(q) <= q
                seed = inherited_source(rho)
                if seed is not None:
                    assert 0 < Q(seed) <= rho <= u
                    sources.add(seed)
            if kind == 'mixed_exchange':
                terms = c.mixed_terms(saved.pop((branch, box)), box, reserve, lo, rho, floor)
                assert min(terms['reserves']) == reserve
            leaves[address] = (box, *row)

    assert not saved
    rows = [row for leaves in ledger.values() for row in leaves.values()]
    summary = dict(
        closed_y=(lo, hi), mark=u, trial=c.TRIAL, margin=c.MARGIN,
        counts={branch: dict(Counter(row[1] for row in leaves.values()))
                for branch, leaves in ledger.items()},
        roots=roots, moving_seam_z=(geo.seam(lo), geo.seam(hi)),
        count_reserves=counts, leaves=len(rows), missing={},
        max_depth=max(len(address) for leaves in ledger.values() for address in leaves),
        packing_reserve=packing['reserve'], f_cutoff=roots[geo.SMALL][3],
        min_reserve_e12=min(row[2] for row in rows if row[2] is not None)*c.SCALE//1,
        min_squared_gap_e12=min(row[3] for row in rows if row[3] is not None)*c.SCALE//1,
        ledger_sha256=c.digest(ledger), large_factored=True, phase_rows=len(sources),
    )
    assert summary['ledger_sha256'] == panel['ledger_sha256'], panel
    certificate = dict(summary=summary, ledger=ledger)
    geometry = geo.audit(certificate, controls=True)
    return (certificate, geometry), sources


def endpoint(entry, y):
    geo.U = Q(entry[0]['summary']['mark'])
    face = geo.signed_endpoint(y, (entry,))
    check_packing(face['high_f'])
    verify.check_erasure_controls(face)
    return geo.U, face


def predecessor_endpoint(predecessor, first_y):
    for name, digest in predecessor['files_sha256'].items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name

    # Sweep the earlier face from the regenerated R417 ledger.
    receipt = verify.replay_r417()
    assert c.digest(receipt) == predecessor['receipt_sha256']
    face = receipt['endpoints'][-1]
    assert receipt['trial'] == c.TRIAL
    assert receipt['verified_closed_y'][-1] == face['y'] == first_y
    return receipt['marked_square'], face


def check_join(expected, y, left, right):
    marks = [u for u, _ in (left, right)]
    seams = [Q(face['seam']) for _, face in (left, right)]
    assert str(y) == expected['y'] and list(map(str, marks)) == expected['marks']
    assert list(map(str, seams)) == expected['seams']
    assert [c.digest(face) for _, face in (left, right)] == expected['signed_face_digests']
    if marks[0] == marks[1]:
        assert seams[0] == seams[1]
        return

    z, f = sum(seams)/2, Q(1, 100)
    comparisons = []
    for (u, face), seam in zip((left, right), seams, strict=True):
        difference = z-seam
        branch = geo.SMALL if difference < 0 else geo.LARGE
        section = face['exact_signed_faces'][branch]
        a, b = map(Q, section['z'])
        fl, fh = map(Q, section['f'])
        assert a <= z <= b and fl <= f <= fh
        erased = min(u, u+difference-f)
        assert 0 < erased < u
        comparisons.append(dict(branch=branch, R_minus_u=difference, erasure=erased))
    assert comparisons[0]['branch'] != comparisons[1]['branch']
    if 'midpoint_probe' in expected:
        assert c.encode(dict(z=z, f=f, comparisons=comparisons)) == c.encode(expected['midpoint_probe'])


def direct_control(panel, direct, old_floor, new_floor, entry):
    lo, hi = map(Q, panel['closed_y'])
    u = geo.U = Q(panel['mark'])
    rho, deficit = Q(direct['rho']), Q(direct['D'])
    control = direct['matched_cell']
    branch, address = control['branch'], control['address']
    old_root, old_compare = c.band(lo, hi, u, deficit=old_floor, marked_deficit=verify.trace_floor,
                                  accepted={}, factored_branches=verify.BRANCHES, r415=True)[branch]
    assert address and set(address) <= {'0', '1'}
    box = old_root
    for bit in address:
        box = geo.split(box)[int(bit)]
    assert c.digest(box) == control['box_sha256']
    # The matched control can be finer than an accepted terminal cell.
    leaves = entry[0]['ledger'][branch]
    (ancestor,) = (path for path in leaves if address.startswith(path))
    parent = leaves[ancestor][0]
    assert parent[0] <= box[0] <= box[1] <= parent[1]
    assert parent[2] <= box[2] <= box[3] <= parent[3]
    assert old_compare(*box) is None
    assert u == rho and old_floor(rho) == Q(control['old_D']) < deficit
    assert 1-c.A-hi-u+box[0]-box[3] > u
    saved = {}
    new_root, new_compare = c.band(lo, hi, u, deficit=new_floor, marked_deficit=verify.trace_floor,
                                  accepted=saved, factored_branches=verify.BRANCHES, r415=True)[branch]
    assert old_root == new_root
    kind, reserve, gap, cell_rho = new_compare(*box)
    assert kind == 'mixed_exchange' and gap is None and cell_rho == rho
    terms = c.mixed_terms(saved.pop((branch, box)), box, reserve, lo, rho, new_floor)
    assert terms['D'] == deficit and terms['price'] == Q(control['price'])
    assert [v*c.SCALE//1 for v in terms['reserves']] == control['phase_reserves_e12']


def replay(r418, r419):
    assert r418['schema'] == 1 == r419['schema'] and Q(r418['trial']) == c.TRIAL
    assert len(r418['panels']) == 5
    panels = [*r418['panels'], r419['panel']]
    joins = [*r418['joins'], r419['join']]
    first_y = Q(panels[0]['closed_y'][0])
    prior_interval = r418['predecessor']['displayed_interval']
    assert prior_interval == ['0', str(first_y)]
    left = predecessor_endpoint(r418['predecessor'], first_y)

    seeds = verify.phase_seed_rows(json.loads((HERE/'panels.json').read_bytes()))
    keys = sorted(map(Q, seeds))

    def source(rho):
        i = bisect_right(keys, rho)
        return str(keys[i-1]) if i else None

    def inherited(rho):
        key = source(rho)
        return Q(seeds[key][0]) if key is not None else Q(0)

    direct = r419['direct_phase']
    rho, deficit = Q(direct['rho']), Q(direct['D'])
    n = round(4/rho-2)
    proof = verify.certify(rho, deficit, tuple(map(Q, (n, n-1, n+1))),
                           depth_limit=direct['depth_limit'])
    assert proof['ceiling'] <= Q(proof['ceiling_e12'], c.SCALE) < 0
    assert min(proof['minimum_denominator'], proof['minimum_norm_guard']) > 0
    assert c.digest(proof) == direct['proof_sha256']

    def stronger(r):
        return max(inherited(r), deficit if r >= rho else Q(0))

    edge = first_y
    entries, sources = [], []
    for panel, join, floor in zip(panels, joins, [inherited]*5+[stronger], strict=True):
        lo, hi = map(Q, panel['closed_y'])
        assert edge == lo < hi
        entry, used = rebuild(panel, floor, source)
        check_join(join, lo, left, endpoint(entry, lo))
        left = endpoint(entry, hi)
        edge = hi
        entries.append(entry)
        sources.append(used)
        print(f'Verified {lo} to {hi}, mark {panel["mark"]}', file=sys.stderr, flush=True)

    assert c.digest(left[1]) == r419['right_face_sha256']
    direct_control(panels[-1], direct, inherited, stronger, entries[-1])

    batches = [*r418['phase_batches'], dict(panel_count=1, **r419['inherited_phase'])]
    phase_rows = set().union(*sources)
    geo.U = max(map(Q, phase_rows))
    phases = verify.replay_phases({key: seeds[key] for key in sorted(phase_rows, key=Q)})
    offset = 0
    phase_audits = []
    for batch in batches:
        stop = offset + batch['panel_count']
        selected = set().union(*sources[offset:stop])
        audit = verify.phase_audit({key: phases[key] for key in selected})
        assert audit['rows'] == batch['rows'] and audit['sha256'] == batch['sha256']
        phase_audits.append(audit)
        offset = stop
    assert offset == len(panels)
    summaries = [entry[0]['summary'] for entry in entries]
    signs = {branch: sum(len(entry[0]['ledger'][branch]) for entry in entries)
             for branch in verify.BRANCHES}
    return dict(trial=c.TRIAL, added_closed_y=(first_y, edge),
                joined_lower_closed_y=(Q(prior_interval[0]), edge),
                terminal_leaves=sum(signs.values()), leaves_by_sign=signs,
                panel_summaries=summaries, joins=joins, right_face=left[1],
                inherited_phase_audits=phase_audits, direct_phase=proof)


if __name__ == '__main__':
    if len(sys.argv) != 1 or sys.flags.optimize:
        raise SystemExit('usage: python3 -IBS verify-r418-r419.py (assertions required)')
    r418 = json.loads((HERE/'r418.json').read_bytes())
    r419 = json.loads((HERE/'r419.json').read_bytes())
    sys.stdout.buffer.write(c.encode(replay(r418, r419)))
