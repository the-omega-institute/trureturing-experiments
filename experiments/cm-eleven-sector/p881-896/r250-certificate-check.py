"""Reconcile retained complete scientific receipts without rebuilding matrices."""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, math

B = Path(__file__).parent
E = B if (B/'r249-acceptance.json').exists() else B.parent/'r249-evidence'
read = lambda name: json.loads((E/name).read_text())
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
a = read('r249-acceptance.json')
sq, fo = read('r249-square-certificates.json'), read('r249-fourth-certificates.json')
gr, direct = read('r249-independent-Gamma.json'), read('r249-direct-residue.json')
run, base = read('r249-computation-result.json'), read('r249-baseline-endpoints.json')
assert a['status'] == gr['status'] == direct['status'] == base['status'] == 'pass'
assert sq['status'] == fo['status'] == run['status'] == 'complete'
for name, digest in a['source_hashes'].items():
    assert sha(E/name) == digest, name
for step in run['steps']:
    assert step['exit_code'] == 0 and sha(E/step['source']) == step['source_sha256']
assert fo['square_receipt_sha256'] == sha(E/'r249-square-certificates.json')
assert sq['unresolved'] == fo['refined_carriers'] == list(range(881,897))
assert not fo['unresolved'] and sq['native_exit_code'] == 0
assert sq['coefficient_file_sha256'] == direct['coefficient_sha256']
for record in [sq,fo]:
    for name, digest in record['sources'].items():
        assert sha(E/name) == digest, name
for name, digest in direct['source_sha256'].items():
    assert sha(E/name) == digest, name
assert (base['positive_carriers'],base['all_prior_subbands_checked']) == (879,60)
D, E0, n = 2**20,4096,5632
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
        lo = 2*sum((w**(2*k+1)/(2*k+1) for k in range(50)),F())
        return lo,lo+2*w**101/(101*(1-w*w))
    lo,hi = core(y)
    l2,h2 = core(F(2))
    return lo+power*l2,hi+power*h2

def root(x):
    k = math.isqrt(x.numerator//x.denominator)
    k += k*k < x
    assert (k-1)**2 < x <= k*k
    return k

for p,s,v,g,rr,ac in zip(range(881,897),sq['receipts'],fo['receipts'],gr['rows'],direct['receipts'],a['accepted']):
    assert p == s['carrier'] == v['carrier'] == g['p'] == rr['carrier'] == ac['carrier']
    assert v == read(f'r249-fourth-p{p}.json') and v['status'] == 'pass' and v['native_exit_code'] == 0
    assert not (E/f'r249-fourth-p{p}.stderr').read_bytes()
    assert all(v[k] == value for k,value in read(f'r249-fourth-p{p}.stdout').items())
    assert (v['dimension'],v['rounded_square_denominator'],v['independent_rounded_square_entries'],v['independent_fourth_entries']) == (n,E0,605,5)
    maxq,maxr = int(s['max_coefficient_component']),int(v['max_rounded_square_component'])
    assert 512**2*11*maxq**2 < 2**62 and 99*6*512*11*maxq**2 < 2**63
    assert 8*n*n*maxr**2 < 2**61
    bb,r,H,Hc = [int(v[k]) for k in ['twice_rounded_fourth_row_upper','rounded_square_norm_root','twice_radical_residue_row_upper','twice_residue_row_upper']]
    assert (bb,r,H,Hc) == (ac['B'],ac['r'],ac['H'],ac['chord_H'])
    assert 2*(r-1)**2 < bb <= 2*r*r < 2**61
    assert len(v['radical_rows']) == len(v['chord_rows']) == n
    assert H == max(v['radical_rows']) < Hc == max(v['chord_rows']) < 3*n*W < 2**63
    assert all(0 <= x <= y for x,y in zip(v['radical_rows'],v['chord_rows']))
    assert v['radical_rows'][rr['radical_maximizing_row']] == H
    assert v['chord_rows'][rr['chord_maximizing_row']] == Hc
    assert {x['row'] for x in rr['direct_rows']} == {0,n-1,rr['radical_maximizing_row'],rr['chord_maximizing_row']}
    for x in rr['direct_rows']:
        assert x['radical_sum'] == v['radical_rows'][x['row']]
        assert x['chord_sum'] == v['chord_rows'][x['row']]
    allowances = [F(H,2*D*D),F(Hc,2*D*D),F(99*n-29,70*E0),F(2*n,E0)]
    assert allowances == sorted(allowances) and allowances[2] == F(557539,286720)
    roots = [root((F(r,E0)+x)*D*D) for x in allowances]
    assert roots == [ac[k] for k in ['staged_k','chord_k','uniform_k','conservative_k']]
    k=ac['k'];d=2*k*k-H;prev=2*(k-1)**2-H;A=2*bb*W*W
    assert d>=0 and d*d>=A and (prev<0 or prev*prev<A)
    assert (d,d*d,A,prev)==tuple(ac[key] for key in ['quartic_nonnegative_gap','quartic_square','quartic_threshold','predecessor_gap'])
    assert k<=roots[0] and F(roots[0]-k,D)==F(ac['gain_over_staged'])
    j=math.isqrt(A);j+=j*j<A;nn=(H+j+1)//2;ind=math.isqrt(nn);ind+=ind*ind<nn
    assert k==ind
    assert F(k,D)+delta==F(ac['norm_upper'])
    assert F(ac['Gamma_lower'])/2-F(ac['norm_upper'])==F(ac['matching_lower'])
    assert all(x<y for x,y in zip(roots,roots[1:]))
    assert 2*(roots[0]-1)**2 < 2*W*r+H <= 2*roots[0]**2
    for k,key in zip(roots,['staged_','chord_','uniform_','conservative_']):
        assert F(k,D)+delta == F(ac[key+'norm_upper'])
        assert F(ac['Gamma_lower'])/2-F(ac[key+'norm_upper']) == F(ac[key+'matching_lower'])
    L = F(ac['Gamma_lower'])
    assert L == F(s['Gamma_lower']) == F(v['Gamma_lower']) == F(g['Gamma_lower'])
    t2 = (327680*p)**2
    head = sum((F(16*t2,(2*j+1)*((2*j+1)**2+4*t2)) for j in range(64)),F())
    lo,hi = log_box(1+F(4*t2,129**2))
    assert head+lo > L and head+hi-L < F(1,10**6)
    assert head+lo-L == F(g['strict_lower_margin'])
    assert F(ac['exact_matching_gain_over_chord']) == F(roots[1]-ac['k'],D)
minimum = min((F(v['matching_lower']),v['carrier']) for v in a['accepted'])
assert minimum[1] == 889 and minimum[0]-loss == F(a['band_mixed_floor']) == F(136400263747253,21504000000000) > F(63,10)
assert minimum[0]-loss-F(63,10) == F(a['display_floor_margin'])
for key in ['chord_','uniform_']:
    actual = min((F(v[key+'matching_lower']),v['carrier']) for v in a['accepted'])
    assert actual[1] == 889 and actual[0]-loss == F(a[key+'band_mixed_floor'])
full = {int(p):F(v['matching_lower']) for p,v in base['original_endpoint_rows'].items()}
full.update({v['carrier']:F(v['matching_lower']) for v in a['accepted']})
assert set(full) == set(range(2,897)) and min((v,p) for p,v in full.items()) == (F(2057305236341,409600000000),3)
assert min(full.values())-loss == F(a['prefix_floor']) == F(7312209438161,8601600000000) > F(17,20)
assert (a['positive_matching_blocks'],a['prefix_dimension'],a['remaining_positive_blocks']) == (895,2*895*n,149103)
assert (direct['direct_complete_rows'],direct['direct_scalar_entries']) == (50,281600)
qd=read('r249-quartic-diagnostics.json');assert qd['status']=='pass' and qd['cases']==4601
for name,digest in qd['source_sha256'].items():assert sha(E/name)==digest
assert a['strict_quartic_improvements']==15 and a['five_same_source_bounds']
diag = read('r249-radical-diagnostics.json')
assert diag['status'] == 'pass' and diag['assertions'] == 110269
assert diag['source_sha256'] == sha(E/'r249-radical-diagnostics.py')
report = dict(status='pass',carriers=16,minimum_carrier=889,band_floor=a['band_mixed_floor'],display_floor='63/10',prefix_floor=a['prefix_floor'],original_source_hashes=len(a['source_hashes']),strict_quartic_improvements=15,quartic_cases=4601,independent_Gamma_enclosures=16,complete_radical_and_chord_rows=2*90112,direct_complete_residue_rows=50,all_five_same_source_norm_estimates=True,native_matrices_recomputed=False,removed_coefficient_arrays_rehashed=False,independent_complete_audit=False,lean_verification=False)
(B/'r250-certificate-check.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
