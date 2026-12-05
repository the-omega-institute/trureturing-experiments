"""Refine precisely the unresolved p=913..928 squared-row bounds; not Lean.

At most two 242 MiB matrix carriers; the preceding complete run measured below 600 MiB child RSS.
Successful carriers are removed after independent entry checks and hashing.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib, importlib.util, json, math, struct, subprocess, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
B = Path(__file__).parent
spec = importlib.util.spec_from_file_location('square160', B/'r253-square-check.py')
square_module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(square_module)
D, TARGET, DELTA, gamma_lower = (square_module.D, square_module.TARGET,
                               square_module.DELTA, square_module.gamma_lower)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def trunc(x, divisor):
    return (1 if x >= 0 else -1)*(abs(x)//divisor)


def main():
    started = time.monotonic()
    square_path = B/'r253-square-certificates.json'
    square_digest = digest(square_path)
    squared = json.loads(square_path.read_text())
    assert squared['status'] == 'complete'
    coefficient_path = B/'r253-coefficients.npz'
    assert digest(coefficient_path) == squared['coefficient_file_sha256']
    a = np.load(coefficient_path)
    assert a['carriers'].tolist() == list(range(913, 929))
    receipts = []
    def refine(p):
        ix = p-913
        assert squared['receipts'][ix]['carrier'] == p
        qr, qi = a['qr'][ix], a['qi'][ix]
        payload = bytearray(struct.pack('<qqq', 1, 512, p))
        payload.extend(qr.astype('<i8').tobytes())
        payload.extend(qi.astype('<i8').tobytes())
        matrix_path = B/f'r253-rounded-square-p{p}.bin'
        assert not matrix_path.exists(), 'Preserve unresolved previous carrier before continuing'
        start = time.monotonic()
        result = subprocess.run([str(B/'r253-fourth-power'), str(matrix_path)],
                                input=payload, capture_output=True)
        (B/f'r253-fourth-p{p}.stdout').write_bytes(result.stdout)
        (B/f'r253-fourth-p{p}.stderr').write_bytes(result.stderr)
        assert result.returncode == 0 and not result.stderr, (p, result.returncode)
        v = json.loads(result.stdout)
        assert v['carrier'] == p and v['dimension'] == 5632
        n, E = v['dimension'], v['rounded_square_denominator']
        assert E == 4096
        rows, rt = int(v['twice_rounded_fourth_row_upper']), int(v['rounded_square_norm_root'])
        assert 2*(rt-1)**2 < rows <= 2*rt*rt < 2**63
        assert matrix_path.stat().st_size == 2*n*n*4
        matrix_digest = digest(matrix_path)
        R = np.memmap(matrix_path, dtype='<i4', mode='r', shape=(2, n, n))
        for z, (i, j) in enumerate([(0, 0), (0, 511), (1, 7), (173, 410), (511, 511)]):
            for s in range(11):
                for t in range(11):
                    re, im = map(int, squared['receipts'][ix]['square_entries'][z][11*s+t])
                    assert int(R[0, 11*i+s, 11*j+t]) == trunc(re, 2**28)
                    assert int(R[1, 11*i+s, 11*j+t]) == trunc(im, 2**28)
        for z, (i, j) in enumerate([(0, 0), (0, 5631), (511, 1001), (1408, 2000), (5631, 5631)]):
            re = im = 0
            for k in range(n):
                ar, ai = int(R[0, i, k]), int(R[1, i, k])
                br, bi = int(R[0, j, k]), int(R[1, j, k])
                re += ar*br+ai*bi
                im += ai*br-ar*bi
            assert [str(re), str(im)] == v['square_entries'][z]
        # Independently reconstruct every integer weight from the saved full R.
        diag=np.zeros(n,dtype=np.int64)
        for i in range(n):
            ar=np.asarray(R[0,i],dtype=np.int64);ai=np.asarray(R[1,i],dtype=np.int64)
            diag[i]=np.sum(ar*ar+ai*ai,dtype=np.int64)
        weights=[max(1,math.isqrt(int(x))+(math.isqrt(int(x))**2<int(x))) for x in diag]
        assert weights==v['diagonal_weights'] and min(weights)==int(v['weight_min']) and max(weights)==int(v['weight_max'])
        for z,(i,j) in enumerate([(0,0),(0,5631),(511,1001),(1408,2000),(5631,5631)]):
            re,im=map(int,v['square_entries'][z])
            if i==j:assert re==int(diag[i]) and im==0
        maxq = max(int(abs(qr).max()), int(abs(qi).max()))
        maxr = int(v['max_rounded_square_component'])
        assert 512*512*11*maxq*maxq < 2**62
        assert 8*n*n*maxr*maxr < 2**61
        residue_twice = int(v['twice_residue_row_upper'])
        residue_allowance = F(residue_twice,2*D*D)
        uniform_allowance = F(99*n-29,70*E)
        assert 0 <= residue_allowance < uniform_allowance
        uniform_square_bound = F(rt,E)+uniform_allowance
        conservative_square_bound = F(rt+2*n,E)
        square_bound = F(rt,E)+residue_allowance
        x = square_bound*D*D
        root = math.isqrt(x.numerator//x.denominator)
        if F(root*root) < x:
            root += 1
        assert F((root-1)**2) < x <= F(root*root)
        staged_chord_root=root
        original_B=rows
        weighted_B=int(v['twice_weighted_fourth_row_upper'])
        Bbest=min(original_B,weighted_B)
        H=residue_twice;P=2**28
        def accepts(k):
            d=2*k*k-H
            return d>=0 and d*d>=2*Bbest*P*P
        lo,hi=0,1
        while not accepts(hi):hi*=2
        while lo<hi:
            mid=(lo+hi)//2
            if accepts(mid):hi=mid
            else:lo=mid+1
        root=lo
        assert accepts(root) and (root==0 or not accepts(root-1)) and root<=staged_chord_root
        C = F(root, D)+DELTA
        lower = gamma_lower(p)
        assert lower == F(squared['receipts'][ix]['Gamma_lower'])
        matching = lower/2-C
        v.update(status='pass' if matching > TARGET else 'unresolved',
                 native_exit_code=result.returncode,
                 Gamma_lower=str(lower), coefficient_error=str(DELTA),
                 Q_squared_norm_upper=str(square_bound), residue_allowance=str(residue_allowance),
                 uniform_allowance=str(uniform_allowance), uniform_Q_squared_norm_upper=str(uniform_square_bound),
                 conservative_Q_squared_norm_upper=str(conservative_square_bound),
                 complete_arithmetic_norm_upper=str(C), matching_lower=str(matching),
                 target=str(TARGET), strict_margin=str(matching-TARGET),
                 weighted_fourth_B=weighted_B,unweighted_fourth_B=original_B,best_fourth_B=Bbest,
                 weighted_quartic_k=root,staged_chord_k=staged_chord_root,
                 new_method='weighted Schur with chord residue and sign-guarded quartic',
                 complete_weight_checks=n,
                 independent_rounded_square_entries=605, independent_fourth_entries=5,
                 rounded_square_sha256=matrix_digest, seconds=time.monotonic()-start)
        (B/f'r253-fourth-p{p}.json').write_text(json.dumps(v, indent=2)+'\n')
        print(json.dumps({k: x for k, x in v.items() if k not in ['square_entries','diagonal_weights']}), flush=True)
        assert digest(matrix_path) == matrix_digest
        del R
        matrix_path.unlink()
        return v
    with ThreadPoolExecutor(max_workers=2) as pool:
        receipts = list(pool.map(refine, squared['unresolved']))
    assert digest(square_path) == square_digest
    assert digest(coefficient_path) == squared['coefficient_file_sha256']
    report = dict(status='complete', refined_carriers=squared['unresolved'],
                  receipts=receipts, square_receipt_sha256=square_digest,
                  sources={name: digest(B/name) for name in ['r253-fourth-power.cpp',
                           'r253-fourth-check.py']},
                  unresolved=[v['carrier'] for v in receipts if v['status'] != 'pass'],
                  seconds=time.monotonic()-started)
    (B/'r253-fourth-certificates.json').write_text(json.dumps(report, indent=2)+'\n')
    print('Fourth-power refinements complete; unresolved:', report['unresolved'], flush=True)


if __name__ == '__main__':
    main()
