"""Reconcile surviving R251 certificates; no matrix rebuild or Lean claim."""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, math

B = Path(__file__).parent
E = B if (B/'r251-square-certificates.json').exists() else B.parent/'r251-evidence'
read = lambda n: json.loads((E/n).read_text())
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
sq, fo, run = map(read, ['r251-square-certificates.json', 'r251-fourth-certificates.json', 'r251-computation-result.json'])
assert sq['status'] == fo['status'] == run['status'] == 'complete'
assert sq['native_exit_code'] == 0 and fo['unresolved'] == []
assert sq['unresolved'] == fo['refined_carriers'] == list(range(897, 913))
assert fo['square_receipt_sha256'] == sha(E/'r251-square-certificates.json')
sources = {}
for record in [sq, fo]:
    for name, h in record['sources'].items():
        assert sha(E/name) == h, name
        sources[name] = h
for step in run['steps']:
    assert step['exit_code'] == 0 and sha(E/step['source']) == step['source_sha256']
for record in read('r251-native-compile.json'):
    assert record['exit_code'] == 0 and not record['stderr']
    assert sha(E/Path(record['command'][-3]).name) == record['source_sha256']
assert not (E/'r251-block-square.stderr').read_bytes()
raw_square = [json.loads(x) for x in (E/'r251-block-square.stdout').read_text().splitlines()]
D, E0, n, P = 2**20, 4096, 5632, 2**28
delta = 44*322*(F(200, 2**25)+F(2, D))
loss = F(45056021, 172032000)/2+F(97, 24)
target = F(2057305236341, 409600000000)
assert delta == F(58443, 524288) and loss == F(1435648021, 344064000)

def core(z, terms):
    w = (z-1)/(z+1)
    lo = 2*sum((w**(2*j+1)/F(2*j+1) for j in range(terms)), F())
    return lo, lo+2*w**(2*terms+1)/((2*terms+1)*(1-w*w))

def gamma(p):
    t2 = (327680*p)**2
    head = sum((F(16*t2, (2*j+1)*((2*j+1)**2+4*t2)) for j in range(64)), F())
    y, exponent = 1+F(4*t2, 129**2), 0
    while y >= 2:
        y /= 2
        exponent += 1
    raw = head+exponent*core(F(2), 12)[0]+core(y, 12)[0]
    published = F(raw*10**9//1, 10**9)
    lo, hi = core(y, 50)
    l2, h2 = core(F(2), 50)
    lower, upper = head+lo+exponent*l2, head+hi+exponent*h2
    assert published < lower <= upper < published+F(1, 10**6)
    return published, str(lower-published)

def ceilroot(x):
    k = math.isqrt(x.numerator//x.denominator)
    k += k*k < x
    assert (k-1)**2 < x <= k*k
    return k

accepted = []
for p, s, v, raw in zip(range(897, 913), sq['receipts'], fo['receipts'], raw_square):
    assert p == s['carrier'] == v['carrier'] == raw['carrier']
    assert all(s[k] == value for k, value in raw.items())
    assert v == read(f'r251-fourth-p{p}.json')
    assert not (E/f'r251-fourth-p{p}.stderr').read_bytes()
    assert all(v[k] == value for k, value in read(f'r251-fourth-p{p}.stdout').items())
    assert v['native_exit_code'] == 0 and v['status'] == 'pass'
    assert (v['dimension'], v['rounded_square_denominator'], v['independent_rounded_square_entries'], v['independent_fourth_entries']) == (n, E0, 605, 5)
    assert s['independent_square_entries'] == 605 and not s['squared_row_pass']
    maxq, maxr = int(s['max_coefficient_component']), int(v['max_rounded_square_component'])
    assert maxq < 2*D and 512**2*11*maxq**2 < 2**62
    assert 99*6*512*11*maxq**2 < 2**63 and 8*n*n*maxr**2 < 2**61
    bb, r, H = (int(v[k]) for k in ['twice_rounded_fourth_row_upper', 'rounded_square_norm_root', 'twice_residue_row_upper'])
    assert 2*(r-1)**2 < bb <= 2*r*r < 2**61
    assert 0 < H < 3*n*P < 2**61
    residue, uniform, conservative = F(H, 2*D*D), F(99*n-29, 70*E0), F(2*n, E0)
    assert 1 < residue < F(107, 100) < uniform < conservative
    assert F(v['residue_allowance']) == residue and F(v['uniform_allowance']) == uniform
    roots = [ceilroot((F(r, E0)+a)*D*D) for a in [residue, uniform, conservative]]
    assert roots == sorted(roots) and len(set(roots)) == 3
    assert F(v['Q_squared_norm_upper']) == F(r, E0)+residue
    assert F(v['uniform_Q_squared_norm_upper']) == F(r, E0)+uniform
    assert F(v['conservative_Q_squared_norm_upper']) == F(r, E0)+conservative
    lower, gamma_margin = gamma(p)
    C = F(roots[0], D)+delta
    matching = lower/2-C
    assert lower == F(s['Gamma_lower']) == F(v['Gamma_lower'])
    assert C == F(v['complete_arithmetic_norm_upper'])
    assert matching == F(v['matching_lower']) > target
    assert matching-target == F(v['strict_margin']) and F(v['target']) == target
    accepted.append(dict(carrier=p, B=bb, r=r, H=H, k=roots[0], uniform_k=roots[1], conservative_k=roots[2],
                         Gamma_lower=str(lower), norm_upper=str(C), matching_lower=str(matching),
                         Gamma_strict_margin=gamma_margin))
minimum, carrier = min((F(v['matching_lower']), v['carrier']) for v in accepted)
floor = minimum-loss
assert carrier == 910 and minimum == F(5510601762877, 512000000000)
assert floor == F(70858636364167, 10752000000000) > F(659, 100)
assert target-loss == F(7312209438161, 8601600000000) > F(17, 20)
report = dict(status='pass', source_round=251, source_hashes=sources,
              accepted=accepted, minimum_carrier=carrier, matching_minimum=str(minimum),
              crossing_loss=str(loss), band_mixed_floor=str(floor), display_floor='659/100',
              display_margin=str(floor-F(659, 100)), prefix_floor=str(target-loss),
              positive_matching_blocks=911, prefix_dimension=2*911*n,
              remaining_positive_blocks=149999-912, independent_Gamma_enclosures=16,
              complete_fourth_power_rows=16*n, complete_upper_triangle_entries=16*n*(n+1)//2,
              original_independent_first_square_entries=16*605, original_independent_fourth_entries=16*5,
              new_band_uses='complete chord residue ceilings and staged square roots',
              radical_or_quartic_new_band_claim=False, native_matrices_recomputed=False,
              independent_complete_audit=False, lean_verification=False)
(B/'r252-certificate-check.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ['source_hashes','accepted']}, indent=2))
