"""Exact two-action concave-tent comparison; no native matrix action.

Only the sufficient moment supplier is optimized. A rejected tent supplier
does not reject the actual positive weights or arbitrary comparison weights.
"""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import hashlib
import json
import sys
import time

P = 2**28
D = 2**20
DELTA = F(58443, 524288)
LOSS = F(1435648021, 344064000)


def clip(polygon, aa, bb, cc):
    """Intersect an exact, possibly degenerate polygon with ax+by+c>=0."""
    if not polygon:
        return []
    out = []
    previous = polygon[-1]
    old = aa*previous[0]+bb*previous[1]+cc
    for current in polygon:
        new = aa*current[0]+bb*current[1]+cc
        if (old < 0) != (new < 0):
            fraction = old/(old-new)
            out.append(tuple(p+fraction*(q-p)
                             for p, q in zip(previous, current)))
        if new >= 0:
            out.append(current)
        previous, old = current, new
    unique = []
    for point in out:
        if not unique or point != unique[-1]:
            unique.append(point)
    if len(unique) > 1 and unique[0] == unique[-1]:
        unique.pop()
    return unique


def feasible(rows):
    """a,b>0,g>=0, normalized a+b+g=1; every row Aa+Bb+Cg>=0."""
    polygon = [(F(1), F(0)), (F(0), F(1)), (F(0), F(0))]
    visited = 0
    for aa, bb, cc in rows:
        visited += 1
        divisor = gcd(gcd(abs(aa), abs(bb)), abs(cc)) or 1
        aa, bb, cc = aa//divisor, bb//divisor, cc//divisor
        polygon = clip(polygon, aa-cc, bb-cc, cc)
        if not polygon:
            return dict(admitted=False, reason='empty closed polygon',
                        rows_visited=visited)
    a = sum((x for x, y in polygon), F())/len(polygon)
    b = sum((y for x, y in polygon), F())/len(polygon)
    g = 1-a-b
    assert a >= 0 and b >= 0 and g >= 0
    if a == 0 or b == 0:
        return dict(admitted=False, reason='no strictly positive endpoint pair',
                    rows_visited=visited,
                    polygon=[[str(x), str(y)] for x, y in polygon])
    return dict(admitted=True, weights=[str(a), str(b), str(g)],
                rows_visited=visited,
                polygon=[[str(x), str(y)] for x, y in polygon])


def row_data(block, radius):
    assert isinstance(radius, int) and radius >= 0
    v = block['weights']
    assert len(v) == len(block['fourth_rows']) == len(block['residue_rows'])
    assert len(v) == len(block['weighted_row_numerators']) > 0
    assert min(block['fourth_rows']) >= 0 and min(block['residue_rows']) >= 0
    assert min(map(int, block['weighted_row_numerators'])) >= 0
    m, q = min(v), max(v)
    assert 0 < m < q
    for vi, bi, ci, hi in zip(v, block['fourth_rows'],
                              map(int, block['weighted_row_numerators']),
                              block['residue_rows']):
        assert m*bi <= ci <= q*bi
        d = 2*radius*radius-hi
        if d < 0:
            yield (-1, -1, -1)
            return
        e, f = vi-m, q-vi
        ce, cf = ci-m*bi, q*bi-ci
        aa = d*d*e-2*P*P*ce
        bb = d*d*f-2*P*P*cf
        cc = d*d*2*min(e, f)-2*P*P*2*min(ce, cf)
        yield aa, bb, cc


def audit(block, radius, answer):
    """Independently evaluate the positive tent profile and moment supplier."""
    a, b, g = map(F, answer['weights'])
    v = block['weights']
    m, q = min(v), max(v)
    denominator = a.denominator*b.denominator*g.denominator
    ai, bi, gi = [int(x*denominator) for x in (a, b, g)]
    assert ai > 0 and bi > 0 and gi >= 0
    minimum = None
    for vi, row, action, residue in zip(v, block['fourth_rows'],
                                       map(int, block['weighted_row_numerators']),
                                       block['residue_rows']):
        weight = ai*(vi-m)+bi*(q-vi)+2*gi*min(vi-m, q-vi)
        supplied = ai*(action-m*row)+bi*(q*row-action)
        supplied += 2*gi*min(action-m*row, q*row-action)
        sign = 2*radius*radius-residue
        slack = sign*sign*weight-2*P*P*supplied
        assert weight > 0 and supplied >= 0 and sign >= 0 and slack >= 0
        minimum = slack if minimum is None else min(minimum, slack)
    return dict(rows=len(v), minimum_integer_slack=str(minimum),
                integer_parameters=[str(ai), str(bi), str(gi)])


def main():
    native, affine, dest = map(Path, sys.argv[1:])
    source = json.loads(native.read_text())
    previous = json.loads(affine.read_text())
    assert source['status'] == 'complete' and not source['unresolved']
    assert len(source['receipts']) == len(previous['receipts']) > 0
    assert source['carriers'] == [x['carrier'] for x in source['receipts']]
    receipts = []
    start = time.monotonic()
    for block, old in zip(source['receipts'], previous['receipts']):
        assert block['carrier'] == old['carrier']
        upper = old['affine_k']
        initial = feasible(row_data(block, upper))
        assert initial['admitted']  # Contains every positive affine weight.
        assert not feasible(row_data(block, 0))['admitted']
        lower = 0
        while upper-lower > 1:
            mid = (upper+lower)//2
            answer = feasible(row_data(block, mid))
            if answer['admitted']:
                upper, initial = mid, answer
            else:
                lower = mid
        rejected = feasible(row_data(block, upper-1))
        assert not rejected['admitted']
        verified = audit(block, upper, initial)
        floor = F(block['Gamma_lower'])/2-DELTA-F(upper, D)-LOSS
        row = dict(carrier=block['carrier'], tent_supplier_k=upper,
                   affine_k=old['affine_k'], integer_gain=old['affine_k']-upper,
                   floor=str(floor), accepted=initial, preceding=rejected,
                   direct_witness_audit=verified)
        receipts.append(row)
        print(json.dumps({k: row[k] for k in ['carrier', 'tent_supplier_k',
              'affine_k', 'integer_gain', 'floor']}), flush=True)
        dest.write_text(json.dumps(dict(status='running', receipts=receipts),
                                   indent=2)+'\n')
    minimum, carrier = min((F(x['floor']), x['carrier']) for x in receipts)
    report = dict(status='pass', receipts=receipts, band_floor=str(minimum),
                  minimum_carrier=carrier, rows=sum(len(x['weights']) for x in source['receipts']),
                  source_sha256=hashlib.sha256(native.read_bytes()).hexdigest(),
                  affine_sha256=hashlib.sha256(affine.read_bytes()).hexdigest(),
                  implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  seconds=time.monotonic()-start, new_matrix_actions=0,
                  conservative_moment_supplier_only=True,
                  unrestricted_weight_optimization=False, Lean_verified=False)
    dest.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'receipts'}))


if __name__ == '__main__':
    main()
