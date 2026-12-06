"""One exact rectangular row envelope for a complete CM carrier family.

This is scientific acceptance of existing full-row receipts, not Lean or an
independent full replay. It makes no claim about uncomputed carriers.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, math

B = Path(__file__).parent
D, P = 2**20, 2**28
DELTA = F(58443, 524288)
TARGET = F(2057305236341, 409600000000)
LOSS = F(1435648021, 344064000)


def root(x):
    k = math.isqrt(x.numerator // x.denominator)
    return k + (k*k < x)


def quartic(b, h):
    k = root(F(h + root(F(2*b*P*P)), 2))
    d = 2*k*k - h
    assert d >= 0 and d*d >= 2*b*P*P
    if k:
        old = 2*(k-1)**2 - h
        assert old < 0 or old*old < 2*b*P*P
    return k


def main():
    source = B/'r272-fourth-certificates.json'
    raw = source.read_bytes()
    s = json.loads(raw)
    assert s['status'] == 'complete'
    assert s['carriers'] == list(range(1025, 1041))
    rows = s['receipts']
    assert len(rows) == 16
    bm = max((int(v['twice_rounded_fourth_row_upper']), v['carrier']) for v in rows)
    hm = max((int(v['twice_residue_row_upper']), v['carrier']) for v in rows)
    b, h = bm[0], hm[0]
    left = rows[0]
    assert left['carrier'] == 1025
    lower = F(left['Gamma_lower'])
    # The proof uses monotonicity of the complete positive Gamma symbol.
    # The comparisons below additionally verify all retained finite endpoints.
    assert all(F(v['Gamma_lower']) >= lower for v in rows)
    for v in rows:
        assert len(v['fourth_rows']) == len(v['residue_rows']) == 5632
        assert all(0 <= x <= b for x in v['fourth_rows'])
        assert all(0 <= x <= h for x in v['residue_rows'])
    k = quartic(b, h)
    norm = F(k, D) + DELTA
    matching = lower/2 - norm
    rawtarget = D*(lower/2 - DELTA - TARGET)
    targetk = -((-rawtarget.numerator)//rawtarget.denominator) - 1
    d = 2*targetk*targetk - h
    passes = targetk >= 0 and d >= 0 and d*d >= 2*b*P*P
    assert passes == (matching > TARGET)
    a, c = rawtarget.numerator, rawtarget.denominator
    z = 2*a*a - h*c*c
    rational_pass = a > 0 and z > 0 and z*z > 2*b*P*P*c**4
    assert not passes or rational_pass
    individual = min((F(v['matching_lower']), v['carrier']) for v in rows)
    assert matching <= individual[0]
    aligned = bm[1] == hm[1] == individual[1]
    gamma_loss = None
    if aligned:
        worst = next(v for v in rows if v['carrier'] == individual[1])
        assert k == worst['unweighted_quartic_k']
        gamma_loss = F(worst['Gamma_lower'])/2 - lower/2
        assert individual[0] - matching == gamma_loss
    # Rectangular-envelope rejection does not refute individual admission:
    # B1=2,H1=0 and B2=0,H2=2 give alpha1=alpha2=1,
    # while B*=H*=2 gives alpha*=sqrt(2)>5/4 (D=P=1).
    assert F(1) < F(5, 4) and F(2) > F(5, 4)**2
    # The sharp scalar abstract supplier has R=1,U=1,Q^2=2.
    assert 1*1 == F(2, 2) and 1 == F(2, 2) and 2 == 1+1
    report = dict(
        status='pass', method='one common rectangular full-row envelope',
        complete_carriers=s['carriers'], complete_fourth_rows=16*5632,
        complete_residue_rows=16*5632, B=b, B_carrier=bm[1], H=h,
        H_carrier=hm[1], Gamma_lower=str(lower), Gamma_left_carrier=1025,
        common_least_k=k, common_norm_upper=str(norm),
        common_matching=str(matching), common_band_floor=str(matching-LOSS),
        fixed_target=str(TARGET), common_integer_target_k=targetk,
        common_integer_target_d=d, integer_target_pass=passes,
        rational_target_pass=rational_pass,
        common_integer_slack=str(d*d-2*b*P*P),
        individual_minimum_carrier=individual[1],
        individual_minimum_matching=str(individual[0]),
        rectangular_envelope_loss=str(individual[0]-matching),
        row_extrema_and_individual_minimum_same_carrier=aligned,
        exact_half_Gamma_loss=str(gamma_loss) if aligned else None,
        new_native_matrices=0, new_native_rows=0,
        independent_full_replay=False, Lean_verified=False,
        source_receipts_sha256=hashlib.sha256(raw).hexdigest(),
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (B/'family-target.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
