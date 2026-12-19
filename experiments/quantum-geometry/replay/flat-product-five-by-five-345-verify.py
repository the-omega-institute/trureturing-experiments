"""Verify a frontier refinement from endpoints and exact simplex witnesses."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import runpy

here = Path(__file__).resolve().parent
support = runpy.run_path(str(here/'flat-product-five-by-five-projector-cover.py'))
GRID = support['GRID']
enclosure = support['enclosure']


def volume(box):
    return prod(h-l for l,h in zip(box[::2],box[1::2]))


def prefix_cover(addresses, max_depth):
    assert addresses and addresses == sorted(set(addresses))
    unique = set(addresses)
    assert all(len(a) <= max_depth and set(a) <= set('0123') for a in addresses)
    assert not any(a[:i] in unique for a in addresses for i in range(len(a)))
    assert sum(4**(max_depth-len(a)) for a in addresses) == 4**max_depth


def simplex_upper(address):
    a,b,c = ((1,0,0),(0,1,0),(0,0,1))
    for char in address:
        ab,bc,ca,a2,b2,c2 = (tuple(x+y for x,y in zip(u,v))
                              for u,v in ((a,b),(b,c),(c,a),(a,a),(b,b),(c,c)))
        a,b,c = ((a2,ab,ca),(ab,b2,bc),(ca,bc,c2),(ab,bc,ca))[int(char)]
    return tuple(Q(max(column), 2**len(address)) for column in zip(a,b,c))


def read(path, expected=None):
    raw = path.read_bytes()
    digest = sha256(raw).hexdigest()
    if expected is not None:
        assert digest == expected, path
    return digest, json.loads(raw)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('input', type=Path)
    p.add_argument('target', type=Path)
    physical_passes = ('plane', 'completion', 'imbalance', 'tangent')
    p.add_argument('--physical-pass', choices=physical_passes)
    args = p.parse_args()
    enclose = enclosure
    if args.physical_pass is not None:
        frontier = runpy.run_path(str(here/'flat-product-five-by-five-345-frontier.py'))
        enclose = frontier['load_enclosure'](args.physical_pass)
    _, report = read(args.target/'report.json')
    _, source = read(args.input, report['source_sha256'])
    _, remaining = read(args.target/'remaining.json', report['remaining_sha256'])
    _, certs = read(args.target/'certificates.json', report['certificates_sha256'])
    eta = Q(report['eta'])
    if args.physical_pass is not None:
        assert eta == Q(13, 4000)
    assert source['grid'] == remaining['grid'] == report.get('grid', GRID) == GRID
    assert source['eta'] == report['source_eta'] and remaining['eta'] == report['eta']
    assert Q(report['threshold_inclusive']) == 19+eta
    assert len(source['cells']) == report['source_count']
    assert len(remaining['cells']) == report['remaining']
    assert certs == sorted(certs)
    for cells in (source['cells'], remaining['cells'], [r[0] for r in certs]):
        assert sorted(set(map(tuple,cells))) == list(map(tuple,cells))
        assert all(len(b)==6 and all(type(x) is int for x in b) and
                   all(0 <= lo < hi <= upper for lo,hi,upper in
                       zip(b[::2],b[1::2], (GRID//4,GRID//2,GRID))) for b in cells)

    terminals = {tuple(box) for box in remaining['cells']}
    assert not terminals.intersection(tuple(row[0]) for row in certs)
    terminals.update(tuple(row[0]) for row in certs)
    pending = [(tuple(box),0) for box in source['cells']]
    visited = set()
    splits = 0
    max_depth = 0
    while pending:
        box, depth = pending.pop()
        assert box not in visited
        visited.add(box)
        max_depth = max(max_depth,depth)
        if box in terminals:
            terminals.remove(box)
            continue
        assert depth < report.get('new_outer_depth',0)
        widths = [(box[j+1]-box[j])*w for j,w in ((0,3),(2,2),(4,2))]
        axis = 2*max(range(3), key=lambda i: (widths[i],i))
        middle = (box[axis]+box[axis+1])//2
        assert box[axis] < middle < box[axis+1]
        low = box[:axis+1]+(middle,)+box[axis+2:]
        high = box[:axis]+(middle,)+box[axis+1:]
        pending.extend(((low,depth+1),(high,depth+1)))
        splits += 1
    assert not terminals
    assert len(certs)+len(remaining['cells']) == len(source['cells'])+splits
    remaining_volume = sum(map(volume, remaining['cells']))
    assert sum(map(volume, source['cells'])) == remaining_volume+sum(volume(r[0]) for r in certs)
    assert Q(report['remaining_volume_of_root']) == Q(remaining_volume*8,GRID**3)

    counts = Counter()
    minimum = {}
    points = 0
    for box, rule, value, addresses in certs:
        counts[rule] += 1
        margin = Q(value)
        minimum[rule] = min(minimum.get(rule,margin),margin)
        if rule == 'spectral-floor':
            sl,th,rl = (Q(box[i],GRID) for i in (0,3,4))
            assert not addresses and margin == eta+3*sl**2+Q(43,2000)-min(th,2*th-rl) >= 0
            continue
        data = enclose(box,eta)
        assert data is not None and data[0] == rule
        if rule == 'energy-corner':
            assert not addresses and data[1] == margin > 0
        else:
            assert rule == 'projector-support'
            epsilon, gap = data[1]
            prefix_cover(addresses, report['max_simplex_depth'])
            margins = [gap(*(epsilon*x for x in simplex_upper(a))) for a in addresses]
            assert all(m is not None and m > 0 for m in margins)
            assert min(margins) == margin
            points += len(addresses)
    assert dict(counts) == report['closed']
    assert {k:str(v) for k,v in minimum.items()} == report['minimum_margins']
    assert report['simplex_leaves'] == points
    print(json.dumps({'eta':str(eta),'source_cells':len(source['cells']),
                      'closed_leaves':len(certs),'remaining_leaves':len(remaining['cells']),
                      'midpoint_splits':splits,'max_added_depth':max_depth,
                      'simplex_leaves':points,'source_integer_volume':sum(map(volume, source['cells'])),
                      'remaining_integer_volume':remaining_volume}, sort_keys=True))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Python assertions must be enabled')
    main()
