"""Certify whole closed frontier cells using the R107 projector inequality."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import runpy

here = Path(__file__).resolve().parent
support = runpy.run_path(str(here/'flat-product-five-by-five-projector-cover.py'))
GRID = support['GRID']
ROOT = (0, GRID//4, 0, GRID//2, 0, GRID)
SIMPLEX = support['SIMPLEX']
enclosure = support['enclosure']
subdivide = support['subdivide']
PHYSICAL_PASSES = ('plane', 'completion', 'imbalance', 'tangent')


@lru_cache(maxsize=None)
def load_enclosure(physical_pass):
    if physical_pass is None:
        return enclosure
    assert physical_pass in PHYSICAL_PASSES
    module = runpy.run_path(str(here/'flat-product-five-by-five-325-support.py'))
    return module['make_enclosure'](physical_pass, support)


def margin_covers(epsilon, margin, depth, reverse):
    # An uncertifiable simplex vertex makes every containing triangle
    # uncertifiable under these endpoint enclosures.
    for vertex in SIMPLEX:
        point = margin(*(epsilon*x for x in vertex))
        if point is None or point <= 0:
            return None
    pending = [('', SIMPLEX)]
    leaves = []
    minimum = None
    while pending:
        address, triangle = pending.pop()
        upper = [max(values)*epsilon for values in zip(*triangle)]
        gap = margin(*upper)
        if gap is not None and gap > 0:
            leaves.append(address)
            minimum = gap if minimum is None else min(minimum, gap)
        elif len(address) < depth:
            children = [(address+str(i), child)
                        for i, child in enumerate(subdivide(triangle))]
            pending.extend(children if reverse else reversed(children))
        else:
            return None
    assert minimum > 0
    return [str(minimum), sorted(leaves)]


def cell_cert(box, eta, depth, reverse, *, enclose=enclosure):
    sl, _, _, th, rl, _ = (Q(x, GRID) for x in box)
    floor = eta+3*sl**2+Q(43,2000)-min(th,2*th-rl)
    if floor >= 0:
        return ['spectral-floor', str(floor), []]
    data = enclose(box, eta)
    if data is None:
        return None
    rule, bounds = data
    if rule == 'energy-corner':
        return [rule, str(bounds), []]
    witnesses = margin_covers(*bounds, depth, reverse)
    return [rule, *witnesses] if witnesses is not None else None


def children(box):
    axis = max((4,2,0), key=lambda i: (box[i+1]-box[i])*(3 if i==0 else 2))
    lo, hi = box[axis:axis+2]
    mid = (lo+hi)//2
    assert lo < mid < hi
    return (box[:axis]+(lo,mid)+box[axis+2:], box[:axis]+(mid,hi)+box[axis+2:])


def refine(box, eta, simplex_depth, outer_depth, reverse, *, enclose=enclosure):
    pending = [(box, '')]
    certificates, remaining = [], []
    while pending:
        cell, address = pending.pop()
        cert = cell_cert(cell, eta, simplex_depth, reverse, enclose=enclose)
        if cert is not None:
            certificates.append([cell, *cert])
        elif len(address) < outer_depth:
            lo, hi = children(cell)
            pair = [(lo, address+'0'), (hi, address+'1')]
            pending.extend(pair if reverse else reversed(pair))
        else:
            remaining.append(cell)
    return certificates, remaining


def load(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    assert set(data) == {'grid','eta','cells'} and data['grid'] == GRID
    cells = list(map(tuple, data['cells']))
    assert cells == sorted(set(cells))
    assert all(len(b) == 6 and all(type(x) is int for x in b) for b in cells)
    assert all(l <= lo < hi <= h for b in cells
               for l, lo, hi, h in zip(ROOT[::2], b[::2], b[1::2], ROOT[1::2]))
    return sha256(raw).hexdigest(), Q(data['eta']), cells


def save(path, obj):
    raw = (json.dumps(obj, separators=(',', ':'), sort_keys=True)+'\n').encode()
    path.write_bytes(raw)
    return sha256(raw).hexdigest()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--eta', type=Q)
    parser.add_argument('--depth', type=int, default=6)
    parser.add_argument('--outer-depth', type=int, default=0)
    parser.add_argument('--reverse', action='store_true')
    parser.add_argument('--physical-pass', choices=PHYSICAL_PASSES)
    opts = parser.parse_args()
    digest, outer_eta, cells = load(opts.input)
    eta = opts.eta if opts.eta is not None else outer_eta
    if opts.physical_pass is not None and eta != Q(13, 4000):
        parser.error('the registered physical passes require --eta 13/4000')
    enclose = load_enclosure(opts.physical_pass)
    certs, remaining = [], []
    for box in reversed(cells) if opts.reverse else cells:
        closed, still_open = refine(box, eta, opts.depth, opts.outer_depth, opts.reverse, enclose=enclose)
        certs.extend(closed)
        remaining.extend(still_open)
    certs.sort()
    remaining.sort()
    if opts.outer_depth == 0:
        assert sorted([row[0] for row in certs]+remaining) == cells

    opts.output.mkdir(exist_ok=True)
    report = {
        'grid': GRID, 'source_sha256': digest, 'source_count': len(cells), 'source_eta': str(outer_eta),
        'eta': str(eta), 'threshold_inclusive': str(19+eta),
        'closed': dict(Counter(row[1] for row in certs)), 'remaining': len(remaining),
        'new_outer_depth': opts.outer_depth, 'max_simplex_depth': opts.depth, 'simplex_leaves': sum(len(row[3]) for row in certs),
        'remaining_volume_of_root': str(sum(prod(h-l for l,h in zip(b[::2],b[1::2])) for b in remaining)/Q(GRID**3,8)),
        'certificates_sha256': save(opts.output/'certificates.json', certs),
        'remaining_sha256': save(opts.output/'remaining.json',
                                 {'grid': GRID, 'eta': str(eta), 'cells': remaining}),
        'minimum_margins': {rule: str(min(Q(r[2]) for r in certs if r[1] == rule))
                            for rule in sorted({r[1] for r in certs})},
    }
    save(opts.output/'report.json', report)
    print(json.dumps(report, indent=2, sort_keys=True))
    return bool(remaining)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Python assertions must be enabled')
    raise SystemExit(main())
