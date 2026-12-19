"""Verify closed lower panels using the Python standard library."""
from bisect import bisect_right
import json
from pathlib import Path
import sys

# Isolated mode omits the script directory from the import path.
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import canonical as c
import geometry
from canonical import Q
from incidence import trace_floor
from phase import certify

EDGES = tuple(map(Q, ('197/800', '493/2000', '987/4000',
                     '247/1000', '2471/10000', '4943/20000',
                     '99/400', '31/125')))
BRANCHES = (geometry.SMALL, geometry.LARGE)
FACTORED_LABELS = ('R411', 'R413')
MAX_DEPTH = 28


def floor_source(rho):
    return c.grid_floor(rho, 10000)


def replay_phases(inputs):
    phases = {}
    for raw_rho, (raw_deficit, ratio) in inputs.items():
        rho, deficit = Q(raw_rho), Q(raw_deficit)
        assert 0 < rho <= geometry.U and 0 < deficit < Q(1, 5)
        assert str(rho) == raw_rho and floor_source(rho) == rho
        if ratio is None:
            assert Q(22, 100) < rho < Q(34, 100)
            n = round(4/rho-2)
            proof = certify(rho, deficit, tuple(map(Q, (n, n-1, n+1))), depth_limit=16)
            assert proof['ceiling'] <= Q(proof['ceiling_e12'], c.SCALE) < 0
            assert min(proof['minimum_denominator'], proof['minimum_norm_guard']) > 0
            phases[raw_rho] = dict(D=deficit, proof=proof)
        else:
            assert (2*ratio+1)*rho > 1
            assert 0 < ratio and type(ratio) is int
            actual_deficit, (actual_ratio, ceiling, tiles) = c.legacy_phase(rho)
            assert (actual_deficit, actual_ratio) == (deficit, ratio)
            assert ceiling < 0 < tiles
            phases[raw_rho] = dict(D=deficit, ratio=ratio, ceiling=ceiling, tiles=tiles)
    return phases


def reconstruct(root, addresses):
    """Visit the complete binary tree and recover each closed terminal box."""
    paths = set(addresses)
    assert len(paths) == len(addresses) and paths
    assert all(len(path) <= MAX_DEPTH and set(path) <= {'0', '1'} for path in paths)
    prefixes = {path[:i] for path in paths for i in range(len(path))}
    assert paths.isdisjoint(prefixes)
    todo = [('', root)]
    while todo:
        path, box = todo.pop()
        if path in paths:
            yield path, box
        else:
            assert path in prefixes, path
            children = zip('01', c.bisect_box(box), strict=True)
            todo.extend((path+bit, child) for bit, child in reversed(tuple(children)))


def replay_panel(panel, lo, hi):
    summary = panel['summary']
    assert tuple(map(Q, summary['closed_y'])) == (lo, hi)
    assert Q(summary['width']) == hi-lo
    phases = replay_phases(panel['phase_inputs'])
    assert c.digest(phases) == panel['phases_sha256']
    floors = {Q(rho): row['D'] for rho, row in phases.items()}

    def deficit(rho):
        return floors.get(floor_source(rho), Q(0))

    used_sources = set()
    saved_mixed = {}
    bands = c.band(lo, hi, geometry.U, deficit=deficit, marked_deficit=trace_floor,
                   accepted=saved_mixed)
    assert set(bands) == set(panel['paths']) == set(BRANCHES)
    ledger, mixed_endpoints = {}, {}
    for branch in BRANCHES:
        root, compare = bands[branch]
        assert root == tuple(map(Q, summary['roots'][branch]))
        leaves = {}
        for path, box in reconstruct(root, panel['paths'][branch]):
            comparison = compare(*box)
            assert comparison is not None, (lo, hi, branch, path)
            kind, reserve, gap, rho = comparison
            assert (reserve is None if kind == 'empty' else reserve is not None and reserve > 0)
            assert gap is None or gap > 0
            if rho is not None:
                residual_trace = 1-c.A-hi-geometry.U+box[0]
                erased = c.erased_floor(geometry.U, residual_trace, box[3])
                source = floor_source(rho)
                assert 0 < source <= rho == c.grid_floor(erased) <= erased
                assert source in floors, (lo, hi, branch, path, rho)
                used_sources.add(source)
            if kind == 'mixed_exchange':
                terms = c.mixed_terms(saved_mixed.pop((branch, box)), box, reserve, lo, rho, deficit)
                mixed_endpoints[f'{branch}/{path}'] = terms['reserves']
            leaves[path] = (box, *comparison)
        assert len(leaves) == len(panel['paths'][branch])
        ledger[branch] = leaves
    assert not saved_mixed and used_sources == floors.keys()
    assert c.digest([ledger, mixed_endpoints]) == panel['arithmetic_sha256'], (lo, hi)
    assert len(phases) == summary['phase_rows']
    assert max(len(path) for leaves in ledger.values() for path in leaves) == summary['maximum_depth']
    result = dict(summary=summary, ledger=ledger)
    audit = geometry.audit(result, controls=True)
    return (result, audit), phases


def rebuild_factored_panel(summary, lo, hi, factored_branches, phase_pool, *, r415=False):
    """Discover both signed trees by exact comparisons from their closed roots."""
    assert tuple(map(Q, summary['closed_y'])) == (lo, hi)
    assert tuple(summary['factored_branches']) == factored_branches
    keys = sorted(phase_pool)

    def phase_source(rho):
        index = bisect_right(keys, rho)
        return keys[index-1] if index else None

    def deficit(rho):
        source = phase_source(rho)
        return Q(0) if source is None else phase_pool[source]['D']

    saved_mixed = {}
    bands = c.band(lo, hi, geometry.U, deficit=deficit, marked_deficit=trace_floor,
                   accepted=saved_mixed, factored_branches=factored_branches, r415=r415)
    assert set(bands) == set(BRANCHES)
    ledger, mixed_endpoints = {}, {}
    used_sources = set()
    for branch in BRANCHES:
        root, compare = bands[branch]
        assert root == tuple(map(Q, summary['roots'][branch]))
        pending = [('', root)]
        leaves = ledger[branch] = {}
        while pending:
            path, box = pending.pop()
            row = compare(*box)
            if row is None:
                assert len(path) < MAX_DEPTH, (lo, hi, branch, path, box)
                lower, upper = c.bisect_box(box)
                pending.extend(((path+'1', upper), (path+'0', lower)))
                continue
            kind, reserve, gap, rho = row
            assert (reserve is None if kind == 'empty' else reserve is not None and reserve > 0)
            assert gap is None or gap > 0
            if rho is not None:
                Rl = 1-c.A-hi-geometry.U+box[0]
                erased = c.erased_floor(geometry.U, Rl, box[3])
                assert 0 < rho == c.grid_floor(erased) <= erased
                source = phase_source(rho)
                if source is None:
                    assert deficit(rho) == 0 and box[2] > 0
                else:
                    assert 0 < source <= rho
                    used_sources.add(source)
            if kind == 'mixed_exchange':
                terms = c.mixed_terms(saved_mixed.pop((branch, box)), box, reserve, lo, rho, deficit)
                mixed_endpoints[f'{branch}/{path}'] = terms['reserves']
            leaves[path] = (box, *row)

    assert not saved_mixed and len(used_sources) == summary['phase_rows']
    assert c.digest(ledger) == summary['ledger_sha256'], (lo, hi)
    assert max(len(path) for leaves in ledger.values() for path in leaves) == summary['maximum_depth']
    assert min(min(ends) for ends in mixed_endpoints.values())*c.SCALE//1 == summary['min_mixed_e12']
    result = dict(summary=summary, ledger=ledger)
    audit = geometry.audit(result, controls=True)
    phases = {str(source): phase_pool[source] for source in used_sources}
    return (result, audit), phases, c.digest([ledger, mixed_endpoints])


def phase_audit(phases):
    signed = [row['proof'] for row in phases.values() if 'proof' in row]
    legacy = [row for row in phases.values() if 'ratio' in row]
    assert len(signed)+len(legacy) == len(phases)
    return dict(rows=len(phases), signed=len(signed), legacy=len(legacy),
                signed_tiles=sum(proof['tiles'] for proof in signed),
                legacy_tiles=sum(row['tiles'] for row in legacy),
                maximum_signed_ceiling_e12=max(proof['ceiling_e12'] for proof in signed),
                sha256=c.digest(phases))


def check_erasure_controls(endpoint):
    probes = endpoint['packed_probes']
    expected = [probe['erasure'] for probe in probes]
    u = geometry.U
    assert [c.erased_floor(u, probe['R'], probe['f']) for probe in probes] == expected
    for rule in (lambda R, f: min(u, R), lambda R, f: R-f,
                 lambda R, f: u if R >= u else R-f):
        assert [rule(probe['R'], probe['f']) for probe in probes] != expected


def r415_witness_controls(certificate, phase_pool):
    keys = sorted(phase_pool)

    def deficit(rho):
        index = bisect_right(keys, rho)
        return phase_pool[keys[index-1]]['D'] if index else Q(0)

    for control in certificate['matched_witness_controls']:
        lo, hi = map(Q, control['y'])
        box = tuple(map(Q, control['box']))
        branch = control['branch']
        saved = {}
        root, compare = c.band(lo, hi, geometry.U, deficit=deficit, marked_deficit=trace_floor,
                               accepted=saved, factored_branches=BRANCHES, r415=True)[branch]
        actual_box = root
        for bit in control['address']:
            assert bit in '01'
            actual_box = c.bisect_box(actual_box)[int(bit)]
        assert actual_box == box
        kind, reserve, _, rho = compare(*box)
        assert kind == control['kind'] == 'mixed_exchange' and rho == Q(control['rho'])
        assert keys[bisect_right(keys, rho)-1] == Q(control['phase_source'])
        terms = c.mixed_terms(saved.pop((branch, box)), box, reserve, lo, rho, deficit)
        assert terms['D'] == Q(control['D']) and 2*terms['D'] == Q(control['joint_minimum_shortage'])
        assert terms['price'] == Q(control['price']) and terms['T'] == Q(control['T_perp_floor'])
        assert terms['edge'] == Q(control['edge'])
        assert terms['active_z'] == tuple(map(Q, control['active_z']))
        assert terms['completion_deficit'] == Q(control['completion_deficit'])
        assert [v*c.SCALE//1 for v in terms['reserves']] == control['endpoint_reserve_floors_e12']
        _, old_compare = c.band(lo, hi, geometry.U, deficit=deficit, marked_deficit=trace_floor,
                                 accepted={}, factored_branches=BRANCHES)[branch]
        assert old_compare(*box) is control['r413_comparison'] is None

    first = certificate['matched_witness_controls'][0]
    lo, hi = map(Q, first['y'])
    zl, zh, fl, fh = map(Q, first['box'])
    ablation = certificate['witness_floor_ablation']
    erased = c.erased_floor(geometry.U, 1-c.A-hi-geometry.U+zl, fh)
    rho = c.grid_floor(erased)
    assert erased == Q(ablation['erased_floor']) and rho == Q(ablation['grid_erasure'])
    assert (rho+fl)/(2*(1-fl)+rho) == Q(ablation['fallback_single_witness_floor'])
    _, compare = c.band(lo, hi, geometry.U, deficit=lambda rho: Q(0), marked_deficit=trace_floor,
                         accepted={}, factored_branches=BRANCHES, r415=True)[first['branch']]
    assert compare(zl, zh, fl, fh) is ablation['comparison'] is None


def phase_seed_rows(panels):
    seeds = {}
    for panel in panels:
        for rho, row in panel['phase_inputs'].items():
            assert seeds.setdefault(rho, row) == row
    return seeds


def replay_r415():
    c.verify_moments()
    c.verify_atom_moments()
    c.verify_mixed_weights()
    panels = json.loads((HERE/'panels.json').read_text(encoding='utf-8'))
    provenance = json.loads((HERE/'provenance.json').read_text(encoding='utf-8'))
    certificate = json.loads((HERE/'r415.json').read_text(encoding='utf-8'))
    edges = tuple(map(Q, ('31/125', '497/2000', '199/800', '249/1000')))
    assert edges[0] == EDGES[-1]
    seeds = phase_seed_rows(panels)
    phase_pool = {Q(rho): dict(D=Q(row[0])) for rho, row in seeds.items()}
    predecessor = provenance['factored_portable_rebuilds'][-1]
    assert predecessor['label'] == 'R413'
    old, old_used, _ = rebuild_factored_panel(predecessor['summary'], *EDGES[-2:],
                                              BRANCHES, phase_pool)
    audited, receipts, new_used = [old], [], set()
    for panel, lo, hi in zip(certificate['panels'], edges[:-1], edges[1:], strict=True):
        entry, used, arithmetic_sha = rebuild_factored_panel(panel, lo, hi, BRANCHES,
                                                             phase_pool, r415=True)
        assert entry[1]['high_f']['top_pair_deficit_cap'] <= Q(13, 200)
        audited.append(entry)
        new_used.update(used)
        receipts.append(dict(summary=panel, geometry=entry[1], arithmetic_sha256=arithmetic_sha))

    phases = replay_phases({rho: seeds[rho] for rho in old_used.keys() | new_used})
    assert phase_audit({rho: phases[rho] for rho in old_used}) == provenance[
        'r413_phase_audits']['fresh_phase_audit']
    audit = phase_audit({rho: phases[rho] for rho in new_used})
    assert audit == certificate['phase_audit']
    r415_witness_controls(certificate, phase_pool)
    endpoints = []
    for y in edges:
        incident = tuple(entry for entry in audited if y in entry[1]['y'])
        assert len(incident) == (1 if y == edges[-1] else 2)
        endpoint = geometry.signed_endpoint(y, incident)
        check_erasure_controls(endpoint)
        endpoints.append(endpoint)
    return dict(trial=c.TRIAL, marked_square=geometry.U, verified_closed_y=(edges[0], edges[-1]),
                terminal_leaves=sum(panel['summary']['leaves'] for panel in receipts),
                panels=receipts, endpoints=endpoints, phase_audit=audit,
                matched_witness_controls=certificate['matched_witness_controls'],
                witness_floor_ablation=certificate['witness_floor_ablation'],
                predecessor_ledger_sha256=predecessor['summary']['ledger_sha256'])


def r417_controls(certificate, phase_pool, entries):
    keys = sorted(phase_pool)

    def source(rho):
        index = bisect_right(keys, rho)
        return keys[index-1] if index else None

    def deficit(rho):
        seed = source(rho)
        return Q(0) if seed is None else phase_pool[seed]['D']

    def comparison(control, floor, *, r415=True, saved=None):
        lo, hi = map(Q, control['closed_y'])
        branch = control['branch']
        root, compare = c.band(lo, hi, geometry.U, deficit=floor, marked_deficit=trace_floor,
                               accepted={} if saved is None else saved,
                               factored_branches=BRANCHES, r415=r415)[branch]
        box = root
        for bit in control['address']:
            assert bit in '01'
            box = c.bisect_box(box)[int(bit)]
        assert box == tuple(map(Q, control['box']))
        erased = c.erased_floor(geometry.U, 1-c.A-hi-geometry.U+box[0], box[3])
        assert c.grid_floor(erased) == Q(control['rho'])
        return box, compare(*box), erased

    matched = certificate['matched_phase_control']
    controls = (matched, *certificate['additional_phase_ablations'])
    for control, (panel, _) in zip(controls, entries, strict=True):
        assert control['closed_y'] == panel['summary']['closed_y']
        saved = {}
        box, row, erased = comparison(control, deficit, saved=saved)
        assert (box, *row) == panel['ledger'][control['branch']][control['address']]
        kind, reserve, gap, rho = row
        assert erased == Q(control['erasure']) and rho == Q(control['rho'])
        assert source(rho) == Q(control['source'])
        terms = c.mixed_terms(saved.pop((control['branch'], box)), box, reserve,
                              Q(control['closed_y'][0]), rho, deficit)
        assert not saved and terms['D'] == Q(control['D'])
        phase = dict(kind=kind, D=terms['D'], T=terms['T'], price=terms['price'],
                     active_z=terms['active_z'], edge=terms['edge'],
                     reserves_e12=[v*c.SCALE//1 for v in terms['reserves']],
                     value_e12=reserve*c.SCALE//1, gap_e12=None)
        assert kind == 'mixed_exchange' and gap is None and c.encode(phase) == c.encode(control['phase'])
        assert comparison(control, lambda _: Q(0))[1] is control['ablation'] is None
        if control is matched:
            f = box[2]
            assert (rho+f)/(2*(1-f)+rho) == Q(control['fallback_D'])
            assert 2*terms['D'] == Q(control['joint_shortage_floor'])
            assert terms['completion_deficit'] == Q(control['completion_deficit'])
            assert comparison(control, deficit, r415=False)[1] is control['r413_comparison'] is None

    broader = certificate['broader_slab_control']
    rho, direct = Q(broader['rho']), Q(broader['direct_D'])
    assert source(rho) == Q(broader['old_seed'])
    assert deficit(rho) == Q(broader['old_D']) and direct == deficit(rho)+Q(1,100000)
    assert comparison(broader, deficit)[1] is broader['old_comparison'] is None
    n = round(4/rho-2)
    proof = certify(rho, direct, tuple(map(Q, (n, n-1, n+1))), depth_limit=18)
    assert proof['tiles'] == broader['direct_phase_tiles']
    assert proof['ceiling'] <= Q(proof['ceiling_e12'], c.SCALE) < 0
    assert proof['ceiling_e12'] == broader['direct_phase_ceiling_e12']
    assert min(proof['minimum_denominator'], proof['minimum_norm_guard']) > 0

    def direct_floor(r):
        return max(deficit(r), direct if r >= rho else Q(0))

    _, (kind, affine, gap, _), _ = comparison(broader, direct_floor)
    assert kind == broader['repaired_kind'] == 'pair_cofactor'
    assert affine > 0 and affine*c.SCALE//1 == broader['affine_side_e12']
    assert gap > 0 and gap*c.SCALE//1 == broader['squared_excess_e12']


def replay_r417():
    c.verify_moments()
    c.verify_atom_moments()
    c.verify_mixed_weights()
    panels = json.loads((HERE/'panels.json').read_text(encoding='utf-8'))
    predecessor = json.loads((HERE/'r415.json').read_text(encoding='utf-8'))['panels'][-1]
    certificate = json.loads((HERE/'r417.json').read_text(encoding='utf-8'))
    edges = tuple(map(Q, ('249/1000', '2491/10000', '623/2500', '997/4000')))
    assert tuple(map(Q, predecessor['closed_y'])) == (Q(199,800), edges[0])
    seeds = phase_seed_rows(panels)
    phase_pool = {Q(rho): dict(D=Q(row[0])) for rho, row in seeds.items()}
    assert set(certificate['phase_audits']) == set(map(str, edges[1:]))
    old, old_used, _ = rebuild_factored_panel(predecessor, Q(199,800), edges[0],
                                              BRANCHES, phase_pool, r415=True)
    audited, receipts, used = [old], [], []
    for panel, lo, hi in zip(certificate['panels'], edges[:-1], edges[1:], strict=True):
        entry, rows, arithmetic_sha = rebuild_factored_panel(panel, lo, hi, BRANCHES,
                                                             phase_pool, r415=True)
        assert entry[1]['high_f']['top_pair_deficit_cap'] <= Q(13,200)
        audited.append(entry)
        used.append(rows.keys())
        receipts.append(dict(summary=panel, geometry=entry[1], arithmetic_sha256=arithmetic_sha))

    phases = replay_phases({rho: seeds[rho] for rho in set(old_used).union(*used)})
    phase_audits = {}
    for hi, rows in zip(edges[1:], used, strict=True):
        audit = phase_audit({rho: phases[rho] for rho in rows})
        assert audit == certificate['phase_audits'][str(hi)]
        phase_audits[str(hi)] = audit
    r417_controls(certificate, phase_pool, audited[1:])

    endpoints = []
    for y in edges:
        incident = tuple(entry for entry in audited if y in entry[1]['y'])
        assert len(incident) == (1 if y == edges[-1] else 2)
        endpoint = geometry.signed_endpoint(y, incident)
        check_erasure_controls(endpoint)
        endpoints.append(endpoint)
    return dict(trial=c.TRIAL, marked_square=geometry.U, verified_closed_y=(edges[0], edges[-1]),
                terminal_leaves=sum(panel['summary']['leaves'] for panel in receipts),
                predecessor_ledger_sha256=predecessor['ledger_sha256'], panels=receipts,
                endpoints=endpoints, phase_audits=phase_audits,
                matched_phase_control=certificate['matched_phase_control'],
                additional_phase_ablations=certificate['additional_phase_ablations'],
                broader_slab_control=certificate['broader_slab_control'])


def replay():
    c.verify_moments()
    c.verify_atom_moments()
    c.verify_mixed_weights()
    panels = json.loads((HERE/'panels.json').read_text(encoding='utf-8'))
    provenance = json.loads((HERE/'provenance.json').read_text(encoding='utf-8'))
    factored = provenance['factored_portable_rebuilds']
    assert tuple(panel['label'] for panel in factored) == FACTORED_LABELS
    assert len(panels)+len(factored) == len(EDGES)-1
    audited, receipts, phase_pool = [], [], {}
    split = len(panels)
    for panel, lo, hi in zip(panels, EDGES[:split], EDGES[1:split+1], strict=True):
        entry, phases = replay_panel(panel, lo, hi)
        audited.append(entry)
        receipts.append(dict(summary=panel['summary'], geometry=entry[1],
                             arithmetic_sha256=panel['arithmetic_sha256'],
                             phases_sha256=panel['phases_sha256']))
        for raw_rho, phase in phases.items():
            assert phase_pool.setdefault(Q(raw_rho), phase) == phase

    factored_phases = []
    for panel, lo, hi, branches in zip(factored, EDGES[split:-1], EDGES[split+1:],
                                      (BRANCHES[:1], BRANCHES), strict=True):
        summary = panel['summary']
        entry, phases, arithmetic_sha = rebuild_factored_panel(summary, lo, hi, branches, phase_pool)
        audited.append(entry)
        factored_phases.append(phases)
        receipts.append(dict(label=panel['label'], summary=summary, geometry=entry[1],
                             arithmetic_sha256=arithmetic_sha, phases_sha256=c.digest(phases)))
    old_phases, fresh_phases = factored_phases
    phase_audits = dict(
        fresh_phase_audit=phase_audit(fresh_phases),
        additional_predecessor_phase_audit=phase_audit(
            {rho: row for rho, row in old_phases.items() if rho not in fresh_phases}),
    )
    assert phase_audits == provenance['r413_phase_audits']
    endpoints = []
    for y in EDGES:
        incident = tuple(entry for entry in audited if y in entry[1]['y'])
        assert len(incident) == (1 if y in (EDGES[0], EDGES[-1]) else 2)
        endpoint = geometry.signed_endpoint(y, incident)
        check_erasure_controls(endpoint)
        endpoints.append(endpoint)
    return dict(
        trial=c.TRIAL, marked_square=geometry.U,
        verified_closed_y=(EDGES[0], EDGES[-1]),
        terminal_leaves=sum(panel['summary']['leaves'] for panel in receipts),
        panels=receipts,
        endpoints=endpoints,
        factored_phase_audits=phase_audits,
        erasure_mutations_rejected=['min(u,R)', 'R-f', 'saturation at R=u'],
    )


if __name__ == '__main__':
    if sys.argv[1:] == ['--r415']:
        sys.stdout.buffer.write(c.encode(replay_r415()))
    elif sys.argv[1:] == ['--r417']:
        sys.stdout.buffer.write(c.encode(replay_r417()))
    elif len(sys.argv) == 1:
        sys.stdout.buffer.write(c.encode(replay()))
    else:
        raise SystemExit('usage: verify.py [--r415|--r417]')
