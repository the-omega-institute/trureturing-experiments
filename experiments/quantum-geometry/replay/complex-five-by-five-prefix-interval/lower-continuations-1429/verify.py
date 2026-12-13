"""Verify seven closed lower panels using the Python standard library."""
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


def rebuild_factored_panel(summary, lo, hi, factored_branches, phase_pool):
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
                   accepted=saved_mixed, factored_branches=factored_branches)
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
    sys.stdout.buffer.write(c.encode(replay()))
