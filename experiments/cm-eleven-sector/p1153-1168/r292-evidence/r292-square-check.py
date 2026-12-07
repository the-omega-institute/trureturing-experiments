"""Complete eleven-sector p=1153..1168 squared-row certificates; manual, not Lean.

The native producer covers every scalar row. Arbitrary-precision products below
independently check five full sector blocks, including both finite endpoints.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib, importlib.util, json, math, struct, subprocess, time
import numpy as np

B = Path(__file__).parent
D = 2**20
TARGET = F(2057305236341, 409600000000)  # Preserve the accepted p=3 floor.
DELTA = 44*322*(F(200, 2**25)+F(2, D))
assert DELTA == F(58443, 524288)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def gamma_lower(p):
    t = F(327680*p)
    ss = t*t
    head = sum((2*ss/(F(2*j+1, 2)*(F(2*j+1, 2)**2+ss))
                for j in range(64)), F())
    y = 1+4*ss/129**2
    exponent = 0
    while y >= 2:
        y /= 2
        exponent += 1

    def ell(z):
        w = (z-1)/(z+1)
        return 2*sum((w**(2*k+1)/F(2*k+1) for k in range(12)), F())

    raw = head+exponent*ell(F(2))+ell(y)
    return F(raw*10**9//1, 10**9)


def main():
    start = time.monotonic()
    path = B/'r292-coefficients.npz'
    initial_digest = digest(path)
    a = np.load(path)
    carriers = a['carriers'].tolist()
    assert carriers == list(range(1153, 1169))
    qr, qi = a['qr'], a['qi']
    assert qr.shape == qi.shape == (16, 11, 11, 512)
    assert not qr[:, :, :, 0].any() and not qi[:, :, :, 0].any()
    payload = bytearray(struct.pack('<qq', len(carriers), 512))
    for ix, p in enumerate(carriers):
        payload.extend(struct.pack('<q', p))
        payload.extend(qr[ix].astype('<i8').tobytes())
        payload.extend(qi[ix].astype('<i8').tobytes())
    result = subprocess.run([str(B/'r292-block-square')], input=payload,
                            capture_output=True)
    (B/'r292-block-square.stdout').write_bytes(result.stdout)
    (B/'r292-block-square.stderr').write_bytes(result.stderr)
    assert result.returncode == 0 and not result.stderr, result.returncode
    receipts = [json.loads(line) for line in result.stdout.splitlines()]
    assert [v['carrier'] for v in receipts] == carriers
    spec = importlib.util.spec_from_file_location('intervals', B/'r85-complete-integrals.py')
    o = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(o)
    terms, _ = o.signed_arithmetic()
    assert len(terms) == len(dict(terms)) == 322
    assert [n for n, _ in terms if n in (25, 625, 15625)] == [25, 625, 15625]
    assert sum((F(max(map(abs, aa)), o.S) for _, aa in terms), F()) < 97
    for n, _ in terms:
        x = o.scale(o.logq(n), F(524288, 10))
        d = x[0]//o.S
        assert d == x[1]//o.S and d % 1024 != 1023
        assert 0 < d//1024 < 512 and d//1024+1 <= 512
    checks = [(0, 0), (0, 511), (1, 7), (173, 410), (511, 511)]
    for ix, v in enumerate(receipts):
        p = v['carrier']
        maxq = max(int(abs(qr[ix]).max()), int(abs(qi[ix]).max()))
        assert maxq == int(v['max_coefficient_component']) < 2*D
        assert 512*512*11*maxq*maxq < 2**62
        twice = int(v['twice_square_row_upper'])
        rt = int(v['candidate_norm_root'])
        assert 2*(rt-1)**2 < twice <= 2*rt*rt < 2**63

        def q(d, s, t):
            if d >= 0:
                return int(qr[ix, s, t, d]), int(qi[ix, s, t, d])
            return int(qr[ix, t, s, -d]), -int(qi[ix, t, s, -d])

        for z, (i, j) in enumerate(checks):
            for s in range(11):
                for t in range(11):
                    re = im = 0
                    for k in range(512):
                        for u in range(11):
                            ar, ai = q(k-i, s, u)
                            br, bi = q(j-k, u, t)
                            re += ar*br-ai*bi
                            im += ar*bi+ai*br
                    assert [str(re), str(im)] == v['square_entries'][z][11*s+t]
        lower = gamma_lower(p)
        tp2 = F(327680*p)**2
        head = sum((2*tp2/(F(2*j+1, 2)*(F(2*j+1, 2)**2+tp2))
                    for j in range(64)), F())
        logbox = o.logq(1+4*tp2/129**2)
        assert head+F(logbox[0], o.S) > lower
        C = F(rt, D)+DELTA
        matching = lower/2-C
        v.update(Gamma_lower=str(lower), complete_arithmetic_norm_upper=str(C),
                 matching_lower=str(matching), target=str(TARGET),
                 margin=str(matching-TARGET), squared_row_pass=matching > TARGET,
                 independent_square_entries=605)
        print(json.dumps({k: val for k, val in v.items() if k != 'square_entries'}), flush=True)
    assert digest(path) == initial_digest
    report = dict(status='complete', scope='all eleven-sector p=1153..1168 squared rows',
                  native_exit_code=result.returncode, receipts=receipts,
                  unresolved=[v['carrier'] for v in receipts if not v['squared_row_pass']],
                  dimension=5632, coefficient_error=str(DELTA),
                  coefficient_file_sha256=initial_digest,
                  coefficient_array_sha256={k: hashlib.sha256(a[k].astype('<i8').tobytes()).hexdigest()
                                            for k in ['qr', 'qi', 'carriers']},
                  sources={n: digest(B/n) for n in ['r292-coefficients.py',
                           'r292-block-square.cpp', 'r292-square-check.py', 'r85-complete-integrals.py']},
                  seconds=time.monotonic()-start)
    (B/'r292-square-certificates.json').write_text(json.dumps(report, indent=2)+'\n')
    print('Squared-row pass:', 16-len(report['unresolved']), '/16; unresolved:', report['unresolved'], flush=True)


if __name__ == '__main__':
    main()
