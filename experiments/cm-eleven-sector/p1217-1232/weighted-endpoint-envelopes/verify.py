"""Accept saved positive weights against complete original FIRST-square blocks.

Standard library only; no spectral solver, witness construction or native rerun.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json

EXPECTED = '515cc72cc73a2282a6c1ecd63d2c04d840eae5b5e124b4377fb0c7161993c673'
SCALE = 2**40


def chord(a, b):
    x, y = sorted((abs(a), abs(b)), reverse=True)
    if 12*y <= 5*x:
        return 2*x + (2*y+4)//5
    if 4*y <= 3*x:
        return (7*x+4*y+3)//4
    return (53*x+46*y+34)//35


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=here.parent/'r307-square-certificates.json')
    parser.add_argument('--certificate', type=Path, default=here/'certificate.json')
    args = parser.parse_args()
    raw = args.source.read_bytes()
    assert sha256(raw).hexdigest() == EXPECTED
    data = json.loads(raw)
    cert = json.loads(args.certificate.read_text())
    assert cert['source_sha256'] == EXPECTED and cert['status'] == 'pass'
    assert data['native_exit_code'] == 0 and data['status'] == 'complete'
    assert data['dimension'] == 5632 and cert['block_count'] == 32
    assert cert['dimension_per_block'] == 11
    assert [r['carrier'] for r in data['receipts']] == list(range(1217, 1233))
    assert len(cert['blocks']) == 32
    stream = sha256()
    minima = {'tight': None, 'chord': None}
    inequalities = 0
    for index, block in enumerate(cert['blocks']):
        carrier = 1217 + index//2
        sample, endpoint = ((0, 0), (4, 511))[index % 2]
        assert (block['carrier'], block['sample'], block['endpoint']) == (carrier, sample, endpoint)
        values = data['receipts'][index//2]['square_entries'][sample]
        assert len(values) == 121
        z = [[tuple(map(int, values[11*i+j])) for j in range(11)] for i in range(11)]
        w = block['integer_weights']
        assert len(w) == 11 and all(type(v) is int and v > 0 for v in w)
        tight = [[0]*11 for _ in range(11)]
        wide = [[0]*11 for _ in range(11)]
        for i in range(11):
            assert z[i][i][1] == 0 and z[i][i][0] > 0
            tight[i][i] = wide[i][i] = 2*z[i][i][0]
            for j in range(i+1, 11):
                a, b = z[i][j]
                assert z[j][i] == (a, -b)
                n = a*a+b*b
                q = isqrt(n)
                q += q*q < n
                assert q*q >= n and (q == 0 or (q-1)**2 < n)
                c = chord(a, b)
                assert c >= 0 and c*c >= 4*n
                tight[i][j] = tight[j][i] = -2*q
                wide[i][j] = wide[j][i] = -c
        for name, matrix, numerator, denominator, field in (
                ('tight', tight, 683, 50, 'weighted_reserve'),
                ('chord', wide, 27, 2, 'original_chord_reserve')):
            dots = [sum(a*b for a, b in zip(row, w)) for row in matrix]
            for v, wi in zip(dots, w):
                assert denominator*v > numerator*SCALE*wi
                inequalities += 1
            reserve = min(Fraction(v, SCALE*wi) for v, wi in zip(dots, w))
            assert reserve == Fraction(block[field])
            if minima[name] is None or reserve < minima[name]['value']:
                minima[name] = {'value': reserve, 'source': [carrier, endpoint]}
        stream.update(json.dumps({'key': [carrier, endpoint], 'comparison': tight,
                                  'chord_comparison': wide, 'weights': w},
                                 separators=(',', ':')).encode()+b'\n')
    assert inequalities == 704
    assert stream.hexdigest() == cert['integer_witness_stream_sha256']
    for name, field in (('tight', 'weighted_minimum'), ('chord', 'original_chord_minimum')):
        assert minima[name]['value'] == Fraction(cert[field]['value'])
        assert minima[name]['source'] == cert[field]['source']
        minima[name]['value'] = str(minima[name]['value'])
    assert sha256(args.source.read_bytes()).hexdigest() == EXPECTED
    print(json.dumps({'status': 'pass', 'integer_row_inequalities': inequalities,
                      'blocks': 32, 'sectors_per_block': 11, 'minimum_reserves': minima,
                      'source_sha256': EXPECTED,
                      'witness_stream_sha256': stream.hexdigest(),
                      'native_kernel_rerun': False, 'lean_verification': False}, indent=2))


if __name__ == '__main__':
    main()
