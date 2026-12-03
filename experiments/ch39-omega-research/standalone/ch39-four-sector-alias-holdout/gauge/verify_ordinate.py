import hashlib
import json
import sys
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PIN = HERE / 'pinned'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main(certificate):
    part = json.loads(certificate.read_bytes())
    digest = part.pop('certificate_sha256')
    require(digest == hashlib.sha256((json.dumps(part, sort_keys=True, separators=(',', ':'), allow_nan=False) + '\n').encode('ascii')).hexdigest(), 'part certificate hash')
    require(part['part'] == 825 and part['height'] == [207350000000, 207600000000], 'strip identity')
    require(len(part['hits']) == 1, 'exactly one listed hit')
    hit, = part['hits']
    ordinal = hit['ordinal']
    n0, n1, exponent = hit['dyadic_height']
    require(ordinal == 766838725799 and n1 == n0 + 1 and exponent == -52, 'listed ordinal and dyadics')
    require(hit['height_endpoint_counts'] == [ordinal - 1, ordinal], 'recorded counts')
    ctx.prec, ctx.threads = 192, 1
    lo, hi = [arb(n) * arb(2)**exponent for n in (n0, n1)]
    require(part['height'][0] < lo < hi < part['height'][1], 'ordinate in strip')
    fixed = run_path(str(PIN / 'ch39-two-fixed-mass-actual-zeros.py'))
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (lo, hi)]
    require(counts == [ordinal - 1, ordinal], 'fresh full-strip counts')
    signs = [fixed['hardy_sign'](t) for t in (lo, hi)]
    require(signs[0] == -signs[1], 'fresh Hardy signs')
    scanner = run_path(str(PIN / 'ch39-polygon-zero-alias-scan.py'))
    reference = scanner['load_input']('ch39-outer-actual-zero-exact-gauge.json')['actual_zeros']['2852211511']['arithmetic']
    height = lo.union(hi)
    ref_lo, ref_hi = [arb(int(n))*arb(2)**e for n, e in reference['height_dyadics']]
    reference_h = ref_lo.union(ref_hi)
    old = scanner['matrix_readings'](reference_h)
    new = scanner['matrix_readings'](height)
    distance = scanner['norm']([v - u for v, u in zip(new, old, strict=True)])
    require(distance < arb('0.00002'), 'original five-return alias criterion')
    print(json.dumps(dict(part=part['part'], ordinal=ordinal, height=hit['dyadic_height'], counts=counts,
                          hardy_Z_signs=signs, five_return_sup_distance=distance.str(18),
                          certificate_sha256=digest, certificate_file_sha256=hashlib.sha256(certificate.read_bytes()).hexdigest()),
                     indent=2, sort_keys=True))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
