"""Certify an attained algebraic bottleneck using two retained native rows."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import json
import math
import sys

B = Path(__file__).parent
spec = importlib.util.spec_from_file_location('shared', B/'shared-affine-certificate.py')
s = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)


def multiply(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def evaluate(poly, x):
    value = F(0)
    for coefficient in reversed(poly):
        value = value*x+coefficient
    return value


def main():
    source, result, dest = map(Path, sys.argv[1:])
    data, reported = json.loads(source.read_bytes()), json.loads(result.read_bytes())
    assert reported['source_receipts_sha256'] == hashlib.sha256(source.read_bytes()).hexdigest()
    bad = reported['rejected']
    assert bad['reason'] == 'separated bounds'
    lower, upper = F(reported['feasible_floor']), F(reported['infeasible_floor'])
    assert 0 <= lower < upper
    blocks = {v['carrier']: v for v in data['receipts']}
    pair = [bad['lower_row'], bad['upper_row']]
    coefficients, raw_keys, parameters = [], [], []
    for row in pair:
        block, i = blocks[row['carrier']], row['row']
        v, b, c, h = (block['weights'][i], block['fourth_rows'][i],
                      int(block['weighted_row_numerators'][i]), block['residue_rows'][i])
        m, q = min(block['weights']), max(block['weights'])
        assert m < q, 'This native active-pair certificate requires nonconstant weights.'
        center = F(block['Gamma_lower'])/2-s.DELTA-s.LOSS
        # z(F)=(2D^2(center-F)^2-h)^2, with ascending coefficients.
        z = multiply([2*s.D*s.D*center*center-h, -4*s.D*s.D*center, 2*s.D*s.D],
                     [2*s.D*s.D*center*center-h, -4*s.D*s.D*center, 2*s.D*s.D])
        aa, bb = [x*(v-m) for x in z], [x*(q-v) for x in z]
        aa[0] -= 2*s.P*s.P*(c-m*b)
        bb[0] -= 2*s.P*s.P*(q*b-c)
        coefficients.append((aa, bb))
        raw_keys.append((row['carrier'], v, b, c, h))
        parameters.append(dict(carrier=row['carrier'], row=i, v=v, b=b, c=str(c), h=h,
                               m=m, q=q, center=str(center),
                               A=list(map(str, aa)), B=list(map(str, bb))))
    (al, bl), (au, bu) = coefficients
    expect_lower = lambda x: -evaluate(bl, x)/evaluate(al, x)
    expect_upper = lambda x: -evaluate(bu, x)/evaluate(au, x)
    assert evaluate(al, upper) > 0 and evaluate(au, lower) < 0
    assert evaluate(bl, lower) < 0 and evaluate(bu, upper) > 0
    sl = max(expect_lower(lower), expect_upper(upper))
    sh = min(expect_lower(upper), expect_upper(lower))
    assert 0 < sl <= sh
    polynomial = [a-b for a, b in zip(multiply(al, bu), multiply(au, bl))]
    while polynomial[-1] == 0:
        polynomial.pop()
    common_denominator = math.lcm(*(x.denominator for x in polynomial))
    integer_polynomial = [int(x*common_denominator) for x in polynomial]
    common_divisor = math.gcd(*integer_polynomial)
    primitive = [x//common_divisor for x in integer_polynomial]
    assert evaluate(primitive, lower) > 0 and evaluate(primitive, upper) < 0
    checked, active, assertions = 0, [], 0
    for block in data['receipts']:
        center = F(block['Gamma_lower'])/2-s.DELTA-s.LOSS
        radius = s.D*(center-upper)
        assert radius > 0
        m, q = min(block['weights']), max(block['weights'])
        assert m < q, 'This native active-pair certificate requires nonconstant weights.'
        for i, (v, b, c, h) in enumerate(zip(block['weights'], block['fourth_rows'],
                                             map(int, block['weighted_row_numerators']),
                                             block['residue_rows'])):
            d = 2*radius*radius-h
            assert d >= 0
            assertions += 1
            key = (block['carrier'], v, b, c, h)
            if key in raw_keys:
                active.append([block['carrier'], i])
                continue
            for endpoint in [sl, sh]:
                # Original a+b*v representation, with rational normalized
                # radius; no polynomial coefficients or producer row clearing.
                a, beta = q-endpoint*m, endpoint-1
                weight, action = a+beta*v, a*b+beta*c
                assert weight > 0 and action >= 0
                assert d*d*weight >= 2*s.P*s.P*action
                assertions += 2
            checked += 1
    output = dict(status='pass', exact_assertions=assertions, inactive_rows=checked,
                  active_rows=active, total_rows=checked+len(active),
                  active_parameters=parameters, primitive_polynomial_ascending=list(map(str, primitive)),
                  polynomial_degree=len(primitive)-1, isolating_floor_lower=str(lower),
                  isolating_floor_upper=str(upper), parameter_lower=str(sl), parameter_upper=str(sh),
                  attained_shared_parameter_maximum=True, unrestricted_weight_optimum=False,
                  mathematical_justification='positive lower bound strictly increases; positive upper bound strictly decreases; all inactive rows pass the entire box',
                  source_receipts_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  source_result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  Lean_verified=False, new_native_matrix_products=0)
    dest.write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({k: output[k] for k in ['status', 'polynomial_degree', 'inactive_rows',
          'active_rows', 'total_rows', 'exact_assertions']}))


if __name__ == '__main__':
    main()
