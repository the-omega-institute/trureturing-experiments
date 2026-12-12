"""Additional independent endpoint and stopping-floor diagnostics."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import contextlib, io, runpy, hashlib, json
from flint import arb
HERE=Path(__file__).resolve().parent
base=HERE/'second_right_review.py'
seal='02157d4005c4d4baf7c1f42f0bf7a1ec792b1db457e0eb81494a94f63fb5ffb5'
assert hashlib.sha256(base.read_bytes()).hexdigest()==seal
with contextlib.redirect_stdout(io.StringIO()):
    d=runpy.run_path(str(base))
# The sealed independent program is unchanged. Only new checks are counted here.
checks=Counter()
def ck(p,k):
    assert p,k
    checks[k]+=1
def en(a): return a.str(190,more=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
ck(sha(HERE/'second_right_review.json')=='45949da7c813c3cca82490d06760634229f73734e49d939674075736165da186','independent_original_result_seal_preserved')
rows=[]
for v in map(F,['251/500','201/400','16/31','17/33']):
    r=d['x'](v)
    delta=r-d['x0']
    dd=d['ab'](delta)
    coordinate=d['sc']+d['Y']*d['ab'](r-d['yc'])
    ck(delta==(1-v)/((d['D']*v+d['E'])*(d['D']+d['E']))>0,'exact_unimodular_displacement')
    ck(-1<coordinate<1 and 0<dd<arb(1)/2,'same_original_window_and_modulus_domain')
    omega=dd*(arb(3)/2-dd.log())
    lower=d['lo']+d['m']*dd-omega-arb('1e-300')
    upper=d['hi']+d['M']*dd+omega+arb('1e-300')
    floor=d['su']-d['center_lo']+(d['Y']*d['d0']).upper()+d['green']+d['transport']+d['complement']+(d['M']*dd).upper()+omega.upper()-d['rho'].upper()
    if v==F(251,500): ck(lower>0,'lower_251_over_500_positive')
    if v==F(201,400): ck(lower<0,'lower_201_over_400_not_certified')
    if v==F(16,31): ck(upper<0,'upper_16_over_31_negative')
    if v==F(17,33): ck(floor>0,'second_right_only_cannot_certify_17_over_33')
    arg=(1000*r+1)/(2001*r+2)
    ck(r.denominator==d['D']*v.numerator+d['E']*v.denominator,'full_reduced_denominators_retained')
    rows.append({'v':str(v),'uniform_right_lower':en(lower.lower()),'uniform_left_upper':en(upper.upper()),'fixed_second_right_only_certificate_floor':en(floor.lower()),'denominator_digits':[len(str(r.denominator)),len(str(arg.denominator))]})
ck(F(16,31)-F(251,500)==F(219,15500),'exact_coordinate_band_width')
# Rank each of the twenty actual occurrence radii, keeping finite-carrier radius separate.
radii={k:arb(v[1]).upper() for k,v in d['signed'].items()}
radii.update({k:arb(v).upper() for k,v in d['three'].items()})
for occurrence,key in [('source','complete_composite_radius_retained'),('odd_left','odd_left_cubic_remainder_retained'),('second_odd_left','second_odd_left_cubic_remainder_retained'),('odd_right','selected_complete_discrete_remainder')]:
    radii[occurrence]=arb(d['prior'][key]).upper()
radii['second_odd_right']=d['rho'].upper()
ck(set(radii)==set(d['original']) and len(radii)==20,'twenty_original_supplier_radii_ranked')
ranked=sorted(radii.items(),key=lambda kv:float(kv[1].log()),reverse=True)
for (_,a),(_,b) in zip(ranked,ranked[1:]): ck(a>=b,'rank_order_verified_directly')
out={'scope':'supplementary independent signs and fixed-supplier stopping floor','program_sha256':sha(Path(__file__)),'sealed_original_program_sha256':seal,'sealed_original_result_sha256':sha(HERE/'second_right_review.json'),'anchor_rows':rows,'conditional_coordinate_band':['251/500','16/31'],'exact_band_width':'219/15500','twenty_supplier_radii_descending':[{'occurrence':k,'radius':en(v)} for k,v in ranked],'finite_carrier_radius_separate':d['prior']['finite_radius_retained'],'original_pair_excluded':False,'Lean_acceptance_claimed':False,'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'checks':dict(checks),'new_checks_only':sum(checks.values())}
(HERE/'second_right_supplement.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
print('SOURCE_SHA256',sha(Path(__file__)))
print('RESULT_SHA256',sha(HERE/'second_right_supplement.json'))
