"""Independent original physical tube and stage-2794 branch acquisition.

Complete analytic/physical identities remain written conditional suppliers.
Cached finite acquisition is reused; no node is reevaluated.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,n):assert x,n;COUNTS[n]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def ob(v):return [v.lower().str(110,more=True),v.upper().str(110,more=True)]
def pair(q):return [str(q.numerator),str(q.denominator)]
def interval(v):return arb(v[0]).union(arb(v[1]))
def main():
 ctx.prec=1536
 independent=read(HERE/'independent_acquisition.json');inp=read(ROOT/'r519/input.json')
 ck(independent['program_sha256']==sha(HERE/'independent_acquire.py'),'independent_acquisition_program_hash')
 ck(independent['input_sha256']==sha(ROOT/'r519/input.json'),'same_original_input')
 correction=sum((arb(r['value']) for r in independent['nodes']),arb(0))/90
 oldsrc=read(ROOT/'r591/refined_source.json');finite=arb(oldsrc['finite_grid'])+correction
 er={k:arb(v) for k,v in independent['error_components'].items()}
 analytic=sum((v.upper() for v in er.values()),arb(0))
 raw_source=finite+arb(0,analytic.upper())
 ck(arb(independent['complete_source']).contains(raw_source),'independent_serialized_complete_contains_cached_reconstruction')
 source=raw_source.union(arb(independent['complete_source']))
 if '--consume' in sys.argv:
  producer=read(ROOT/'r592/refined_source.json')
  ck(producer['input_sha256']==independent['input_sha256'],'owner_same_input')
  ck(producer['old_source_sha256']==independent['old_source_sha256'],'owner_same_baseline_source')
  ck((producer['K_bits'],producer['B_bits'],producer['left'],producer['right'],producer['h'])==(416,432,25900,580,'1/90'),'owner_exact_final_parameters')
  ownnodes={r['j']:arb(r['value']) for r in independent['nodes']}
  # Transparent owner selected-node representation may be a list or dictionary.
  prows=producer['selected_nodes']
  pnodes={r['j']:arb(r['value']) for r in prows} if isinstance(prows,list) else {int(k.split(':')[-1]):arb(v) for k,v in prows.items()}
  ck(set(pnodes)==set(ownnodes)==set(range(-25900,-25800)),'same_exact_100_nodes')
  for j,v in ownnodes.items():ck(pnodes[j].contains(v),'owner_each_node_contains_independent_flattened')
  ck(arb(producer['correction']).contains(correction),'owner_correction_contains_independent_cached_sum')
  ck(arb(producer['finite_grid']).contains(finite),'owner_finite_contains_independent_cached_reconstruction')
  for k,v in er.items():ck(arb(producer['error_components'][k]).contains(v),'owner_each_analytic_debit_contains_independent')
  ck(producer['reverse_conversion_debit_already_in_baseline']==oldsrc['reverse_conversion_debit_already_in_baseline'],'reverse_conversion_debit_preserved')
  serialized=arb(producer['complete_source']);ck(serialized.contains(raw_source),'owner_serialized_complete_contains_independent_raw')
  ck(serialized.overlaps(arb(independent['complete_source'])),'owner_serialized_complete_overlaps_independent_serialized')
  source=source.union(serialized)
  ck(source.rad()>=serialized.rad(),'serialized_radius_charged')
 ctx.prec=22000
 inherited=load('r592_physical_independent_base',ROOT/'r590/review/independent_checks.py')
 phys=inherited.physical(inp,source)
 low,high=(Q(int(p[0]),int(p[1])) for p in phys['root_band'])
 old=read(ROOT/'r591/native_child.json')
 oldlow,oldhigh=(Q(int(p[0]),int(p[1])) for p in old['original_root_band'])
 ck(oldlow<low<high<oldhigh,'new_root_tube_nested_in_r591')
 ds,nxt=inherited.common_cf(low-int(inp['chart_integer']),high-int(inp['chart_integer']))
 oldds,_=inherited.common_cf(oldlow-int(inp['chart_integer']),oldhigh-int(inp['chart_integer']))
 ck(ds[:len(oldds)]==oldds and len(oldds)==2794,'all_r591_common_digits_preserved')
 sm=read(ROOT/'r519/smooth.json');physical=read(ROOT/'r558/joint_supplier.json')['physical']
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 anchor=smooth-source+arb(0,green);Y=arb(physical['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
 def val(x):
  ck(domain(x),'actual_fan_point_in_original_physical_domain')
  h=ab(abs(x-yc));return anchor+Y*ab(x-yc)+arb(0,(14*h+h*(-h.log()+arb(3)/2)).upper())
 row=next(r for r in phys['centers'] if r['stage']==2794)
 cut=Q(int(row['center'][0]),int(row['center'][1]));q,qp=int(row['q']),int(row['qprev']);alpha=Q(qp,q)
 ck(cut.denominator==q,'stage2794_full_reduced_original_denominator')
 ck(domain(cut) and domain(cut+Q(1,2*q*q)),'complete_actual_half_cylinder_domain')
 C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
 p=interval(row['p']);m=p-457
 ck(m>1,'complete_envelope_strictly_increasing')
 w0,w1=q*q*(low-cut),q*q*(high-cut)
 ck(0<w0<w1<Q(1,2),'roots_inside_actual_half_cylinder')
 phase0,phase1=1/w1-alpha,1/w0-alpha
 samples={}
 for n in range(1,41):
  child=cut+Q(1,q*(n*q+qp));qc=n*q+qp
  ck(child.denominator==qc,'child_full_reduced_physical_denominator')
  F=val(child);D=arb(qc)**3*F;sign=1 if F>0 else -1 if F<0 else 0
  samples[str(n)]={'center':pair(child),'full_q':str(qc),'q_bits':qc.bit_length(),
   'F':ob(F),'D':ob(D),'sign':sign,'in_new_root_band':low<=child<=high}
 unresolved=[n for n,v in samples.items() if v['sign']==0]
 negative=[int(n) for n,v in samples.items() if v['sign']<0]
 n0=min(negative) if negative else None
 fan={'cut':pair(cut),'q':str(q),'qprev':str(qp),'p':ob(p),'g0_prime_lower':ob(m),
  'normalized_roots':ob(ab(w0).union(ab(w1))),
  'reciprocal_phase':ob(ab(phase0).union(ab(phase1))),'samples':samples,
  'first_certified_negative_sample':n0,'unresolved_samples':unresolved,
  'original_pair_exclusion_claimed':False}
 if n0 is not None and all(samples[str(n)]['sign']==1 for n in range(1,n0)):
  Dn=interval(samples[str(n0)]['D']);R=ab(n0+alpha);w=1/R
  gp=p+R.log()-1-3*M*w*w+arb(0,(w*(550+521*R.log())).upper());pn=-R*gp-C
  ck(Dn<0 and -Dn>1 and pn<0,'first_negative_sample_fails_middle_slab')
  fan['first_negative_index']=n0;fan['first_negative_p']=ob(pn)
  fan['all_integer_first_fan_middle_slabs_excluded']=True
  Dcut=interval(row['D']);pminus=-p-2*C
  ck(Dcut<0 and -Dcut>1 and pminus<0,'terminal_negative_side_middle_slab_excluded')
  fan['terminal_one_slab_excluded']=True
 gap=interval(phys['complete_source_gap_consumer']['new_gap']);oldgap=interval(old['complete_source_gap_barrier'])
 oldq=int(old['centers'][-1]['q']);newq=int(phys['complete_source_gap_consumer']['q_latest'])
 ck(newq>=oldq,'latest_complete_source_gap_denominator_nondecreasing')
 if newq==oldq:ck(gap.overlaps(oldgap),'same_denominator_gap_enclosures_overlap')
 else:ck(gap.lower()>oldgap.upper(),'larger_denominator_strict_gap_improvement')
 out={'scope':'independent original physical consumer; uncompiled and conditional written analytic suppliers',
  'program_sha256':sha(Path(__file__)),'cached_acquisition_sha256':sha(HERE/'independent_acquisition.json'),
  'input_sha256':sha(ROOT/'r519/input.json'),'new_node_evaluations':0,
  'physical':phys,'stage2794_fan':fan,'common_cf_length':len(ds),'digits_after2794':ds[2794:],
  'next_digit_range':nxt,'contraction_from_r591':ob(ab((oldhigh-oldlow)/(high-low))),
  'complete_source_radius':ob(source.rad()),'counts':dict(COUNTS),'inherited_counts':dict(inherited.COUNT),
  'total_assertions':sum(COUNTS.values())+sum(inherited.COUNT.values()),
  'both_original_equations_fixed_T0_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
  'checker_regressions':{'initial_lower_vs_upper_preservation_exit':1,'same_denominator_uses_exact_identity_and_overlap':True,
   'initial_owner_containment_of_extra_union_exit':1,'initial_containment_of_independent_serialized_outer_ball_exit':1,
   'owner_contains_raw_and_overlaps_independent_serialized_before_outer_union':True},
  'retained_gap_lower_bound':max(gap.lower(),oldgap.lower()).str(110,more=True)}
 if '--consume' in sys.argv:out['owner_source_sha256']=sha(ROOT/'r592/refined_source.json')
 target=HERE/('independent_consumed.json' if '--consume' in sys.argv else 'independent_physical.json')
 target.write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('common_cf_length','digits_after2794','next_digit_range','contraction_from_r591','complete_source_radius','total_assertions')},indent=2))
 print(json.dumps({'first_negative_sample':n0,'unresolved_samples':unresolved,'fan_phase':fan['reciprocal_phase'],
  'signs':{n:r['sign'] for n,r in samples.items()},'gap':phys['complete_source_gap_consumer']['new_gap']},indent=2))
if __name__=='__main__':main()
