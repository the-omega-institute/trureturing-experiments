"""Reconcile original bounded scientific receipts; do not regenerate matrices."""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, math

B = Path(__file__).parent
E = B if (B/'r245-acceptance.json').exists() else B.parent/'r245-evidence'
read = lambda n: json.loads((E/n).read_text())
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
a = read('r245-acceptance.json')
sq, fo = read('r245-square-certificates.json'), read('r245-fourth-certificates.json')
gr, res = read('r245-independent-Gamma.json'), read('r245-residue-certificates.json')
run, base = read('r245-computation-result.json'), read('r245-baseline-endpoints.json')
assert a['status'] == gr['status'] == res['status'] == base['status'] == 'pass'
assert sq['status'] == fo['status'] == run['status'] == 'complete'
for name, digest in a['source_hashes'].items():
    assert sha(E/name) == digest, name
for stage in run['steps']:
    assert stage['exit_code'] == 0
    assert sha(E/stage['source']) == stage['source_sha256']
assert fo['square_receipt_sha256'] == sha(E/'r245-square-certificates.json')
assert sq['unresolved'] == fo['refined_carriers'] == list(range(849,865))
assert not fo['unresolved'] and sq['native_exit_code'] == res['native_exit_code'] == 0
assert sq['coefficient_file_sha256'] == res['coefficient_sha256']
for record in [sq, fo]:
    for name, digest in record['sources'].items():
        assert sha(E/name) == digest, name
for name, digest in res['source_sha256'].items():
    assert sha(E/name) == digest, name
assert (base['positive_carriers'],base['all_prior_subbands_checked']) == (847,56)
D, E0, n = 2**20, 4096, 5632
W = D*D//E0
delta = 44*322*(F(200,2**25)+F(2,D))
loss = F(45056021,172032000)/2+F(97,24)
assert delta == F(58443,524288) and loss == F(1435648021,344064000)

def log_box(y):
    power = 0
    while y >= 2:
        y /= 2
        power += 1
    def core(z):
        w = (z-1)/(z+1)
        lo = 2*sum((w**(2*k+1)/(2*k+1) for k in range(50)), F())
        return lo, lo+2*w**101/(101*(1-w*w))
    lo, hi = core(y)
    l2, h2 = core(F(2))
    return lo+power*l2, hi+power*h2

def root(x):
    k = math.isqrt(x.numerator//x.denominator)
    k += k*k < x
    assert (k-1)**2 < x <= k*k
    return k

matching = []
for p, s, v, g, rr, ac in zip(range(849,865),sq['receipts'],fo['receipts'],gr['rows'],res['receipts'],a['accepted']):
    assert p == s['carrier'] == v['carrier'] == g['p'] == rr['carrier'] == ac['carrier']
    assert v == read(f'r245-fourth-p{p}.json')
    assert v['status'] == 'pass' and v['native_exit_code'] == 0
    assert not (E/f'r245-fourth-p{p}.stderr').read_bytes()
    assert all(v[k] == value for k,value in read(f'r245-fourth-p{p}.stdout').items())
    assert (v['dimension'],v['rounded_square_denominator']) == (n,E0)
    assert (v['independent_rounded_square_entries'],v['independent_fourth_entries']) == (605,5)
    maxq,maxr = int(s['max_coefficient_component']),int(v['max_rounded_square_component'])
    assert 512**2*11*maxq**2 < 2**62
    assert 99*6*512*11*maxq**2 < 2**63
    assert 8*n*n*maxr**2 < 2**61
    r,bb,H = int(v['rounded_square_norm_root']),int(v['twice_rounded_fourth_row_upper']),int(v['twice_residue_row_upper'])
    assert 2*(r-1)**2 < bb <= 2*r*r < 2**61
    assert (bb,r,H) == (ac['B'],ac['r'],ac['H'])
    assert len(rr['rows']) == n and H == int(rr['twice_residue_row_upper']) == max(rr['rows']) < 3*n*W < 2**63
    assert rr['rows'][rr['maximizing_row']] == H
    assert {x['row'] for x in rr['direct_rows']} == {0,n-1,rr['maximizing_row']}
    for x in rr['direct_rows']:
        assert x['twice_residue_sum'] == rr['rows'][x['row']]
    alpha,uniform = F(H,2*D*D),F(99*n-29,70*E0)
    assert 1 < alpha < F(107,100) < uniform == F(557539,286720)
    k,ku,kc = root((F(r,E0)+alpha)*D*D),root((F(r,E0)+uniform)*D*D),root(F(r+2*n,E0)*D*D)
    assert (k,ku,kc) == (ac['k'],ac['uniform_k'],ac['conservative_k'])
    assert 2*(k-1)**2 < 2*W*r+H <= 2*k*k
    C,Cu,Cc = F(k,D)+delta,F(ku,D)+delta,F(kc,D)+delta
    assert C == F(ac['norm_upper']) == F(v['complete_arithmetic_norm_upper']) < Cu < Cc
    assert Cu == F(ac['uniform_norm_upper']) and Cc == F(ac['conservative_norm_upper'])
    L = F(ac['Gamma_lower'])
    assert L == F(s['Gamma_lower']) == F(v['Gamma_lower']) == F(g['Gamma_lower'])
    t2 = (327680*p)**2
    head = sum((F(16*t2,(2*j+1)*((2*j+1)**2+4*t2)) for j in range(64)),F())
    lo,hi = log_box(1+F(4*t2,129**2))
    assert head+lo > L and head+hi-L < F(1,10**6)
    assert head+lo-L == F(g['strict_lower_margin'])
    assert L/2-C == F(ac['matching_lower']) > F(2057305236341,409600000000)
    assert Cu-C == F(ac['exact_matching_gain_over_uniform'])
    matching.append((L/2-C,p))
weakest,carrier = min(matching)
mixed = weakest-loss
assert carrier == 849 and mixed == F(13904871660893,2150400000000) > F(129,20)
assert mixed-F(129,20) == F(34791660893,2150400000000)
assert F(a['uniform_band_mixed_floor']) == F(55262905002947,8601600000000)
assert F(129,20)-F(a['uniform_band_mixed_floor']) == F(217414997053,8601600000000)
full = {int(p):F(v['matching_lower']) for p,v in base['original_endpoint_rows'].items()}
full.update({p:m for m,p in matching})
assert set(full) == set(range(2,865)) and min((v,p) for p,v in full.items())[1] == 3
assert min(full.values())-loss == F(a['prefix_floor']) == F(7312209438161,8601600000000) > F(17,20)
assert (a['positive_matching_blocks'],a['prefix_dimension'],a['remaining_positive_blocks']) == (863,2*863*n,149999-864)
assert (res['complete_rows'],res['direct_complete_rows'],res['direct_scalar_entries']) == (90112,48,270336)
report = dict(status='pass',carriers=16,minimum_carrier=carrier,band_floor=str(mixed),display_floor='129/20',prefix_floor=a['prefix_floor'],original_source_hashes=len(a['source_hashes']),independent_Gamma_enclosures=16,complete_residue_rows=90112,direct_complete_residue_rows=48,native_matrices_recomputed=False,independent_complete_audit=False,lean_verification=False)
(B/'r246-certificate-check.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
