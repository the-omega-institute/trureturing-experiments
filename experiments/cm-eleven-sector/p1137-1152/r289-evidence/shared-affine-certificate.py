"""Exact simultaneous affine witnesses for retained complete comparison actions.

Pure rational scientific postprocessing. A shared-parameter rejection excludes
only that common parameter; individual positive weights may remain feasible.
No matrix products, floating point, external executables, or Lean claims.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

D, P = 2**20, 2**28
DELTA = F(58443, 524288)
LOSS = F(1435648021, 344064000)


def rows_at_radius(block, radius, scale):
    v, b, h = block['weights'], block['fourth_rows'], block['residue_rows']
    c = list(map(int, block['weighted_row_numerators']))
    assert len(v) == len(b) == len(c) == len(h) > 0
    assert min(v) > 0 and min(b) >= 0 and min(c) >= 0 and min(h) >= 0
    assert radius >= 0 and scale > 0
    m, q = min(v), max(v)
    n, t = radius.numerator, radius.denominator
    for i, (vi, bi, ci, hi) in enumerate(zip(v, b, c, h)):
        assert m*bi <= ci <= q*bi
        d = 2*n*n - hi*t*t
        if d < 0:
            yield dict(kind='sign', carrier=block['carrier'], row=i, sign=str(d))
            return
        z, factor = d*d, 2*scale*scale*t**4
        if m == q:
            assert ci == m*bi
            aa, bb = 0, z-factor*bi
        else:
            aa = z*(vi-m)-factor*(ci-m*bi)
            bb = z*(q-vi)-factor*(q*bi-ci)
        yield dict(kind='row', carrier=block['carrier'], row=i,
                   A=str(aa), B=str(bb))


def intersect(rows):
    lower, upper = F(0), None
    lower_row = upper_row = None
    count = 0
    for row in rows:
        count += 1
        if row['kind'] == 'sign':
            return dict(admitted=False, reason='sign', obstruction=row,
                        rows_visited=count)
        aa, bb = int(row['A']), int(row['B'])
        if aa == 0 and bb < 0:
            return dict(admitted=False, reason='constant', obstruction=row,
                        rows_visited=count)
        if aa < 0 and bb <= 0:
            return dict(admitted=False, reason='nonpositive upper',
                        obstruction=row, rows_visited=count)
        if aa > 0 and F(-bb, aa) > lower:
            lower, lower_row = F(-bb, aa), row
        if aa < 0 and (upper is None or F(bb, -aa) < upper):
            upper, upper_row = F(bb, -aa), row
        if upper is not None and lower > upper:
            al, bl = int(lower_row['A']), int(lower_row['B'])
            au, bu = int(upper_row['A']), int(upper_row['B'])
            eliminated = (-au)*bl+al*bu
            assert al > 0 and au < 0 and eliminated < 0
            return dict(admitted=False, reason='separated bounds',
                        lower=str(lower), upper=str(upper),
                        lower_row=lower_row, upper_row=upper_row,
                        negative_elimination=str(eliminated), rows_visited=count)
    if lower > 0:
        ratio = lower
    elif upper is None:
        ratio = F(1)
    else:
        ratio = upper/2
    # Prefer a short rational witness when one is available. This finite
    # search is optional presentation, never an acceptance requirement.
    for denominator in range(1, 1001):
        numerator = max(1, -((-lower.numerator*denominator)//lower.denominator))
        candidate = F(numerator, denominator)
        if upper is None or candidate <= upper:
            ratio = candidate
            break
    assert ratio > 0 and ratio >= lower and (upper is None or ratio <= upper)
    return dict(admitted=True, ratio=str(ratio), lower=str(lower),
                upper=str(upper) if upper is not None else None,
                lower_row=lower_row, upper_row=upper_row, rows_visited=count)


def at_floor(data, floor):
    def rows():
        for block in data['receipts']:
            radius = D*(F(block['Gamma_lower'])/2-DELTA-LOSS-floor)
            if radius < 0:
                yield dict(kind='sign', carrier=block['carrier'], row=None,
                           sign=str(radius), reason='negative radius')
                return
            yield from rows_at_radius(block, radius, P)
    return intersect(rows())


def check_witness(data, floor, ratio):
    """Direct a+b*v evaluation, independent of the endpoint row coefficients."""
    checked = 0
    maximum_bits = 0
    minimum_slack = None
    for block in data['receipts']:
        v = block['weights']
        m, q = min(v), max(v)
        radius = D*(F(block['Gamma_lower'])/2-DELTA-LOSS-floor)
        n, t = radius.numerator, radius.denominator
        if m == q:
            a, beta = 1, 0
        else:
            a = ratio.denominator*q-ratio.numerator*m
            beta = ratio.numerator-ratio.denominator
        for vi, bi, ci, hi in zip(v, block['fourth_rows'],
                                map(int, block['weighted_row_numerators']),
                                block['residue_rows']):
            w, action = a+beta*vi, a*bi+beta*ci
            d = 2*n*n-hi*t*t
            slack = d*d*w-2*P*P*t**4*action
            assert w > 0 and action >= 0 and d >= 0 and slack >= 0
            minimum_slack = slack if minimum_slack is None else min(minimum_slack, slack)
            maximum_bits = max(maximum_bits, w.bit_length(), action.bit_length())
            checked += 1
    return dict(complete_rows=checked, minimum_integer_slack=str(minimum_slack),
                maximum_weight_or_action_bits=maximum_bits)


def main():
    source, dest = map(Path, sys.argv[1:])
    raw = source.read_bytes()
    data = json.loads(raw)
    assert data['status'] == 'complete' and not data['unresolved']
    lower = F(0)
    upper = min(F(v['Gamma_lower'])/2-DELTA-LOSS for v in data['receipts'])
    accepted, rejected = at_floor(data, lower), at_floor(data, upper)
    assert accepted['admitted'] and not rejected['admitted']
    steps = []
    while upper-lower > F(1, 65536):
        midpoint = (lower+upper)/2
        result = at_floor(data, midpoint)
        steps.append(dict(floor=str(midpoint), admitted=result['admitted']))
        if result['admitted']:
            lower, accepted = midpoint, result
        else:
            upper, rejected = midpoint, result
    # Round down to a readable hundredth, and test a short witness there.
    readable = F((lower*100).__floor__(), 100)
    short = at_floor(data, readable)
    assert short['admitted']
    audit = check_witness(data, readable, F(short['ratio']))
    final_audit = check_witness(data, lower, F(accepted['ratio']))
    report = dict(status='pass', readable_floor=str(readable),
                  short_witness=short, readable_witness_audit=audit,
                  feasible_floor=str(lower), infeasible_floor=str(upper),
                  bracket_width=str(upper-lower), accepted=accepted,
                  rejected=rejected, accepted_witness_audit=final_audit,
                  bisection=steps, source_receipts_sha256=hashlib.sha256(raw).hexdigest(),
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  shared_parameter_only=True, all_weight_optimization=False,
                  Lean_verified=False, new_matrix_products=0)
    dest.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({k: report[k] for k in ['status', 'readable_floor',
          'feasible_floor', 'infeasible_floor', 'bracket_width']}))


if __name__ == '__main__':
    main()
