"""Independent boundary examples and normalized-coordinate row audit."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import json
import sys

B = Path(__file__).parent
spec = importlib.util.spec_from_file_location('shared', B/'shared-affine-certificate.py')
producer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(producer)
assertions = 0


def expect(value):
    global assertions
    assertions += 1
    assert value


def matrix_block(matrix, v, h=None, carrier=0):
    return dict(carrier=carrier, weights=v,
                fourth_rows=[sum(row) for row in matrix],
                weighted_row_numerators=[str(sum(a*x for a, x in zip(row, v)))
                                         for row in matrix],
                residue_rows=h if h is not None else [0]*len(v))


def normalized(data, floor):
    """Use t in (0,1), evaluating original a+b*v actions directly."""
    lower, upper = F(0), F(1)
    lower_open = upper_open = True
    for block in data['receipts']:
        v = block['weights']
        m, q = min(v), max(v)
        radius = producer.D*(F(block['Gamma_lower'])/2-producer.DELTA-producer.LOSS-floor)
        if radius < 0:
            return False, None, None
        for vi, bi, ci, hi in zip(v, block['fourth_rows'],
                                map(int, block['weighted_row_numerators']),
                                block['residue_rows']):
            d = 2*radius*radius-hi
            if d < 0:
                return False, None, None
            # Normalize endpoint weights to 1-t and t. No denominator
            # clearing or endpoint A,B coefficients from the producer.
            if m == q:
                intercept = d*d-2*producer.P**2*bi
                slope = F(0)
            else:
                intercept = d*d*(q-vi)-2*producer.P**2*(q*bi-ci)
                slope = d*d*(2*vi-m-q)-2*producer.P**2*(2*ci-(m+q)*bi)
            if slope == 0:
                if intercept < 0:
                    return False, None, None
            elif slope > 0:
                bound = -intercept/slope
                if bound > lower:
                    lower, lower_open = bound, False
            else:
                bound = -intercept/slope
                if bound < upper:
                    upper, upper_open = bound, False
    feasible = lower < upper or (lower == upper and not lower_open and not upper_open)
    return feasible, lower, upper


def examples():
    blocks = [matrix_block([[23, 6], [6, 28]], [1, 3], carrier=1),
              matrix_block([[28, 6], [6, 23]], [1, 3], carrier=2)]
    results = [producer.intersect(producer.rows_at_radius(b, F(2), 1)) for b in blocks]
    expect(results[0]['admitted'] and F(results[0]['ratio']) == F(3, 2))
    expect(results[1]['admitted'] and F(results[1]['ratio']) == F(2, 3))
    rows = [row for b in blocks for row in producer.rows_at_radius(b, F(2), 1)]
    joint = producer.intersect(rows)
    expect(not joint['admitted'] and joint['reason'] == 'separated bounds')
    expect(joint['lower_row']['carrier'] != joint['upper_row']['carrier'])
    expect(int(joint['negative_elimination']) < 0)
    # Both L blocks are PSD squares with positive kernels, so the joint
    # common-parameter obstruction cannot exclude separate positive weights.
    expect(9*4-6*6 == 0 and 4*9-6*6 == 0)
    expect(9*2-6*3 == 0 and -6*2+4*3 == 0)
    expect(4*3-6*2 == 0 and -6*3+9*2 == 0)
    expect(producer.intersect([dict(kind='row', A='1', B='0')])['admitted'])
    expect(not producer.intersect([dict(kind='row', A='-1', B='0')])['admitted'])
    expect(not producer.intersect([dict(kind='row', A='0', B='-1')])['admitted'])
    expect(producer.intersect([dict(kind='row', A='0', B='0')])['admitted'])
    constant = matrix_block([[1, 0], [0, 1]], [2, 2])
    expect(producer.intersect(producer.rows_at_radius(constant, F(1), 1))['admitted'])
    sign = matrix_block([[0]], [1], h=[1])
    expect(not producer.intersect(producer.rows_at_radius(sign, F(0), 1))['admitted'])
    # An admitted singleton must be strictly inside the positive interval.
    expect(producer.intersect([dict(kind='row', A='2', B='-3'),
                               dict(kind='row', A='-2', B='3')])['ratio'] == '3/2')
    expect(not producer.intersect([dict(kind='row', A='1', B='0'),
                                   dict(kind='row', A='-1', B='0')])['admitted'])
    # The theta=5 endpoint for the explicit three-coordinate example is
    # excluded, but every theta=5+epsilon admits a small positive parameter.
    expect(not producer.intersect([dict(kind='row', A='-2', B='0'),
                                   dict(kind='row', A='4', B='0'),
                                   dict(kind='row', A='10', B='0')])['admitted'])
    nearby = producer.intersect([dict(kind='row', A='-4', B='2'),
                                 dict(kind='row', A='9', B='1'),
                                 dict(kind='row', A='11', B='0')])
    expect(nearby['admitted'] and F(nearby['ratio']) == F(1, 2))
    expect(0 < F(nearby['ratio']) <= F(1, 2))
    return joint


def main():
    initial_source = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    joint = examples()
    output = dict(status='pass', boundary_assertions=assertions,
                  cross_carrier_counterexample=joint, Lean_verified=False,
                  source_sha256=initial_source)
    if len(sys.argv) == 4:
        source, result, dest = map(Path, sys.argv[1:])
        data = json.loads(source.read_bytes())
        claimed = json.loads(result.read_bytes())
        expect(claimed['source_receipts_sha256'] == hashlib.sha256(source.read_bytes()).hexdigest())
        for floor_key, interval_key, truth in [('feasible_floor', 'accepted', True),
                                               ('infeasible_floor', 'rejected', False),
                                               ('readable_floor', 'short_witness', True)]:
            floor = F(claimed[floor_key])
            feasible, lo, hi = normalized(data, floor)
            expect(feasible == truth)
            if truth:
                ratio = F(claimed[interval_key]['ratio'])
                t = ratio/(1+ratio)
                expect(0 < t < 1 and lo <= t <= hi)
                for block in data['receipts']:
                    v = block['weights']
                    m, q = min(v), max(v)
                    r = producer.D*(F(block['Gamma_lower'])/2-producer.DELTA-producer.LOSS-floor)
                    for vi, bi, ci, h in zip(v, block['fourth_rows'],
                                            map(int, block['weighted_row_numerators']),
                                            block['residue_rows']):
                        aa, beta = (q-t*(m+q), 2*t-1) if m != q else (F(1), F(0))
                        w, action = aa+beta*vi, aa*bi+beta*ci
                        d = 2*r*r-h
                        expect(w > 0 and action >= 0 and d >= 0)
                        expect(d*d*w >= 2*producer.P**2*action)
        bad = claimed['rejected']
        if bad['reason'] == 'separated bounds':
            row_l, row_u = bad['lower_row'], bad['upper_row']
            aa, bb = int(row_l['A']), int(row_l['B'])
            cc, dd = int(row_u['A']), int(row_u['B'])
            expect(aa > 0 and cc < 0 and (-cc)*bb+aa*dd == int(bad['negative_elimination']) < 0)
        output.update(exact_assertions=assertions,
                      complete_rows_per_witness=sum(len(v['weights']) for v in data['receipts']),
                      audited_witnesses=2, independent_coordinate='t=s/(1+s) in (0,1)',
                      receipts_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                      result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),
                      independent_full_native_replay=False)
        expect(hashlib.sha256(Path(__file__).read_bytes()).hexdigest() == initial_source)
        output['exact_assertions'] = assertions
        dest.write_text(json.dumps(output, indent=2)+'\n')
    else:
        print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
