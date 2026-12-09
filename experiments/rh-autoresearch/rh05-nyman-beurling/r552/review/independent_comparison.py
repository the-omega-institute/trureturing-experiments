"""Comparison after independent literal and curvature results were fixed.

This comparison reads the producer only after independent acquisition; it is
not itself a third independent computation or Lean acceptance.
"""
from pathlib import Path
from collections import Counter
import json,hashlib
from flint import arb,ctx
ctx.prec=512
HERE=Path(__file__).resolve().parent
checks=Counter()
def ck(ok,label):
 assert ok,label;checks[label]+=1
literal_path=HERE/'independent_literal_center.json'
curv_path=HERE/'independent_log_curvature.json'
producer_path=HERE.parent/'signed_center.json'
literal=json.loads(literal_path.read_text());curv=json.loads(curv_path.read_text());producer=json.loads(producer_path.read_text())
ck(literal['source_sha256']==curv['source_sha256']==producer['source_sha256'],'unchanged_original_fixture_hash')
ck(literal['producer_source_read'] is False and literal['producer_result_read'] is False,'literal_result_independent_of_producer')
ck(curv['producer_source_read'] is False and curv['producer_result_read'] is False,'curvature_result_independent_of_producer')
ck(literal['remaining_E_occurrences']==producer['complete_E_occurrences']==22074,'complete_remaining_E_accounting')
ck(2*(2716+2789)+4*2766==22074,'exact_pair_occurrence_accounting')
ck(arb(literal['full_signed_center']).overlaps(arb(producer['complete_center'])),'independent_center_displays_overlap')
ck(arb(literal['D_log']).overlaps(arb(producer['D_log'])),'independent_literal_log_displays_overlap')
ck(arb(curv['D_log_curvature_enclosure']).overlaps(arb(producer['D_log'])),'independent_curvature_log_enclosure_overlaps')
ck(arb(literal['D_tail']).overlaps(arb(producer['D_tail'])),'independent_tail_displays_overlap')
ck(arb(literal['full_signed_center_internal_radius'])<arb('1e-1000'),'literal_internal_absolute_radius')
ck(arb(producer['absolute_arithmetic_radius'])<arb('1e-1000'),'producer_internal_absolute_radius')
for name,center in [('literal',arb(literal['full_signed_center'])),('producer',arb(producer['complete_center']))]:
 full=center+arb(0,arb('2.909').upper())
 ck(full<arb('-4.579e2631'),name+'_paid_coarse_negative_upper')
 ck(full>arb('-4.580e2631'),name+'_paid_coarse_negative_lower')
ck(producer['physical_endpoint_containment'] is False and producer['original_root_uniqueness'] is False,'physical_endpoint_boundary_retained')
out={'kind':'post-independent-result source audit and numerical comparison; no Lean or endpoint certificate',
 'literal_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),
 'curvature_sha256':hashlib.sha256(curv_path.read_bytes()).hexdigest(),
 'producer_sha256':hashlib.sha256(producer_path.read_bytes()).hexdigest(),
 'producer_source_sha256':hashlib.sha256((HERE.parent/'signed_center.py').read_bytes()).hexdigest(),
 'paid_coarse_fixture_interval':'-4.580e2631 < D < -4.579e2631, conditional on inherited written analytic suppliers',
 'center_comparison_scope':'serialized displays overlap; each native run separately checked a small internal absolute radius; no full-precision equality is inferred from display overlap',
 'stable_E_pair_sign_audit':'b*e(h,k)-a*e(H,K)=T-U*(kappa+log(h/k))+(a/H)*log(H*k/(K*h)); T=b/(h*k)-a/(H*K), U=b/h-a/H',
 'shared_sign_audit':'shared tau uses paired minus sign; shared d has plus e(H,K) because original a-sign is opposite',
 'stable_D_log_audit':'v_i=w*(1+q_i), q_i=1/(1000*bp_i); weighted d coefficient is J; (d2-r*d1)/delta=(bd-ad)/2; z=(q2-q1)/(1+q1), z/delta=-2001/(1000*bp1*bp2*(1+q1))',
 'source_occurrences':22080,'head_removals':6,'remaining_E_occurrences':22074,
 'physical_endpoint_containment':False,'actual_root_separation':False,
 'assertions':dict(checks),'total_assertions':sum(checks.values())}
(HERE/'independent_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
