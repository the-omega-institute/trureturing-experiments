"""Exact comparison-only exclusion from two retained matrix actions.

Scientific postprocessing of complete native receipts, not Lean verification.
No full matrix is reconstructed and no new matrix action is claimed.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, math, sys

D, P, E = 2**20, 2**28, 1024
DELTA = F(58443, 524288)
LOSS = F(1435648021, 344064000)


def moments(weights, rows, action, hs):
    assert len(weights) == len(rows) == len(action) == len(hs) > 0
    assert min(weights) > 0 and min(rows) >= 0 and min(action) >= 0 and min(hs) >= 0
    # Native symmetry supplies this exact consistency relation, not its converse.
    assert sum(action) == sum(w*b for w, b in zip(weights, rows))
    diag = [[sum((w**j)*(h**k) for w, h in zip(weights, hs))
             for k in range(3)] for j in range(3)]
    bilinear = [sum(rows), sum(action), sum(w*c for w, c in zip(weights, action))]
    return dict(diagonal=diag, bilinear=bilinear, max_H=max(hs))


def compression(n, e, data, scale=P):
    assert n >= 0 and e > 0 and scale > 0
    return tuple(4*n**4*a - 4*n*n*e*e*b + e**4*c - 2*scale*scale*e**4*t
                 for (a, b, c), t in zip(data['diagonal'], data['bilinear']))


def is_psd(g):
    a, b, c = g
    return a >= 0 and c >= 0 and a*c >= b*b


def negative_coefficients(g):
    a, b, c = g
    assert not is_psd(g)
    if a < 0:
        x, y = 1, 0
    elif c < 0:
        x, y = 0, 1
    elif a > 0:
        assert a*c < b*b
        x, y = -b, a
    else:
        assert a == 0 and b != 0
        x, y = -(c+1), 2*b
    common = math.gcd(abs(x), abs(y))
    assert common > 0
    x //= common
    y //= common
    energy = a*x*x + 2*b*x*y + c*y*y
    assert energy < 0
    return x, y, energy


def admitted(n, e, data, mode='two', scale=P):
    if 2*n*n < data['max_H']*e*e:
        return False
    g = compression(n, e, data, scale)
    return is_psd(g) if mode == 'two' else g[0 if mode == 'unit' else 2] >= 0


def least(data, upper, e=E, mode='two', scale=P):
    assert admitted(upper*e, e, data, mode, scale)
    lo, hi = 0, upper*e
    while lo < hi:
        mid = (lo+hi)//2
        if admitted(mid, e, data, mode, scale):
            hi = mid
        else:
            lo = mid+1
    assert admitted(lo, e, data, mode, scale)
    assert lo == 0 or not admitted(lo-1, e, data, mode, scale)
    return lo


def main():
    source, paired, dest = map(Path, sys.argv[1:])
    raw = source.read_bytes()
    data = json.loads(raw)
    primal = json.loads(paired.read_bytes())
    assert data['status'] == 'complete' and not data['unresolved']
    assert primal['status'] == 'pass'
    assert primal['source_receipts_sha256'] == hashlib.sha256(raw).hexdigest()
    rows = []
    for v, p in zip(data['receipts'], primal['receipts']):
        assert v['carrier'] == p['carrier']
        ws, bs, hs = v['weights'], v['fourth_rows'], v['residue_rows']
        ns = list(map(int, v['weighted_row_numerators']))
        assert len(ws) == len(bs) == len(hs) == len(ns) == 5632
        m = moments(ws, bs, ns, hs)
        upper = p['selected_k']
        roots = {mode: least(m, upper, mode=mode) for mode in ['unit', 'diagonal', 'two']}
        assert roots['two'] >= max(roots['unit'], roots['diagonal'])
        t = roots['two']
        assert t > 0
        reject = t-1
        g = compression(reject, E, m)
        witness = dict(kind='sign',minimum_sign=str(2*reject*reject-E*E*max(hs)))
        if 2*reject*reject >= E*E*max(hs):
            a, beta, energy = negative_coefficients(g)
            # Independent rowwise evaluation, without the moment polynomial.
            xs = [a+beta*w for w in ws]
            mx = [a*b+beta*c for b, c in zip(bs, ns)]
            direct = sum((2*reject*reject-h*E*E)**2*x*x
                         - 2*P*P*E**4*x*y for h, x, y in zip(hs, xs, mx))
            assert direct == energy < 0 and any(xs)
            witness = dict(kind='negative quadratic direction',unit_coefficient=str(a),
                           diagonal_coefficient=str(beta),energy=str(energy),
                           direct_row_energy=str(direct),compression=list(map(str,g)))
        lower = F(reject, E)
        assert lower < upper
        gamma = F(v['Gamma_lower'])
        lower_floor = gamma/2 - DELTA - F(upper, D) - LOSS
        upper_floor = gamma/2 - DELTA - lower/D - LOSS
        assert lower_floor == F(p['floor']) < upper_floor
        rows.append(dict(carrier=v['carrier'],primal_k=upper,
                         rejected_comparison_radius=str(lower),
                         first_accepted_two_probe_radius=str(F(t,E)),
                         unit_probe_radius=str(F(roots['unit'],E)),
                         diagonal_probe_radius=str(F(roots['diagonal'],E)),
                         strict_headroom_upper=str((upper-lower)/D),
                         two_probe_gain_over_single=str(F(t-max(roots['unit'],roots['diagonal']), E*D)),
                         accepted_floor=str(lower_floor),strict_floor_cap=str(upper_floor),
                         witness=witness,moments=m,source_native_exit=v['native_exit_code']))
    assert len(rows) == len(data['receipts']) == len(primal['receipts']) == 16
    lower_band, lower_p = min((F(x['accepted_floor']), x['carrier']) for x in rows)
    upper_band, upper_p = min((F(x['strict_floor_cap']), x['carrier']) for x in rows)
    assert lower_band == F(primal['band_floor']) < upper_band
    report = dict(status='pass',receipts=rows,complete_rows=16*5632,
                  denominator=E,compression_matrices_per_radius='2 by 2',
                  accepted_band_floor=str(lower_band),accepted_band_minimum=lower_p,
                  strict_all_weight_band_cap=str(upper_band),cap_minimum=upper_p,
                  strict_remaining_band_improvement_cap=str(upper_band-lower_band),
                  strict_two_probe_improvements=sum(F(x['two_probe_gain_over_single'])>0 for x in rows),
                  source_receipts_sha256=hashlib.sha256(raw).hexdigest(),
                  source_primal_sha256=hashlib.sha256(paired.read_bytes()).hexdigest(),
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  no_full_matrix_reconstruction=True,no_additional_native_action=True,
                  comparison_only=True,Lean_verified=False,independent_full_native_replay=False)
    dest.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='receipts'},indent=2))


if __name__ == '__main__':
    main()
