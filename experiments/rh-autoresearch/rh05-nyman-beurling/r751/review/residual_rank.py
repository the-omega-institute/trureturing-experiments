"""Independent fixed-complement stopping floors for every current original residual."""
from pathlib import Path
from collections import Counter
import json,hashlib,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x,n=180):return x.str(n,more=True)
C=Counter()
def ck(x,k):
 assert x,k
 C[k]+=1
old=rd('r750/left1088.json');own=json.loads((HERE/'right128_review.json').read_text());right=rd('r735/signed_composite_right.json');r747=rd('r747/signed_odd_tail.json')
labels={}
for k,v in right['retained_twelve_signed_occurrences'].items():labels[v[1]]=k
for k in ['discretization','omitted_increment']:labels[old['all_twenty_original_components'][k]]=k
labels[rd('r745/native_right.json')['complete_strict_remainder']]='native_RIGHT2356'
labels[rd('r746/signed_left.json')['complete_fourth_order_error']]='signed_second_odd_left'
labels[r747['complete_fourth_order_error']]='signed_odd_left'
labels[rd('r748/second_right2357.json')['complete_strict_remainder']]='second_odd_right2357'
for k,v in r747['retained_two_other_coset_remainders'].items():
 if v in old['all_retained_radii']:labels[v]=k
labels[old['new_composite_radius']]='composite_source'
ck(len(labels)==20 and all(v in labels for v in old['all_retained_radii']),'every_original_residual_named')
rows=[]
for anchor in own['anchor_rows']:
 if anchor['v'] not in ['61/119','21/41']:continue
 upper=arb(anchor['uniform_left_upper'])
 ranked=[]
 for original in old['all_retained_radii']:
  rad=arb(own['complete_composite_radius'] if labels[original]=='composite_source' else original).upper()
  floor=upper-2*rad
  ranked.append({'component':labels[original],'current_radius':st(rad),'fixed_complement_best_upper':st(floor.lower()),'strict_negativity_in_principle':bool(floor<0)})
 ranked.sort(key=lambda z:arb(z['current_radius']).mid(),reverse=True)
 expanded=[]
 for name,s in [*old['retained_two_suppliers'].items(),('LEFT1088',old['selected_complete_remainder']),('RIGHT128',own['complete_strict_remainder']),('serialization_surcharge',old['serialization_surcharge_retained'])]:
  rad=arb(s).upper();floor=upper-2*rad
  expanded.append({'component':name,'current_radius':st(rad),'fixed_complement_best_upper':st(floor.lower()),'strict_negativity_in_principle':bool(floor<0)})
 expanded.sort(key=lambda z:arb(z['current_radius']).mid(),reverse=True)
 ck(len(ranked)==20 and len(expanded)==5,'complete_original_and_expanded_residuals')
 rows.append({'v':anchor['v'],'current_upper':anchor['uniform_left_upper'],'all_twenty_ranked_residuals':ranked,'expanded_composite':expanded})
ck(len(rows)==2,'both_next_candidates')
full=rd('r657/refined_source.json')
# Source metadata supplies identity, not a fresh full-tail realization.
meta={k:v for k,v in full.items()if k in ['old_K_bits','K_bits','first_j','last_j','h','full_infinite_source_tail','global_integrand_K_bits','new_signed_nodes']}
out={'scope':'fixed-complement source stopping floors only; no new source nodes','program_sha256':sha(Path(__file__)),'independent_RIGHT128_result_sha256':sha(HERE/'right128_review.json'),'anchor_rows':rows,'full_source_metadata':meta,'strict_negativity_in_principle_is_not_actual_sign':True,'original_pair_excluded':False,'Lean_acceptance_claimed':False,'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'residual_rank.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'])
for a in rows:
 print('ANCHOR',a['v'],'UPPER',arb(a['current_upper']).str(25))
 for z in a['all_twenty_ranked_residuals']+a['expanded_composite']:
  print(z['component'],arb(z['current_radius']).str(18),'FLOOR',arb(z['fixed_complement_best_upper']).str(18),z['strict_negativity_in_principle'])
print('SOURCE_SHA256',sha(Path(__file__)));print('RESULT_SHA256',sha(HERE/'residual_rank.json'))
