"""Independent physical consumption of the precise same-source replacement.

All analytic identities remain conditional written suppliers; no Lean claims.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys
from flint import arb, ctx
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
def iv(v):return arb(v[0]).union(arb(v[1]))
def main():
 ctx.prec=1664
 d=read(HERE/'independent_acquisition.json');inp=read(ROOT/'r519/input.json')
 oldsrc=read(ROOT/'r596/refined_source.json');base=read(ROOT/'r588/refined_source.json')
 ck(d['program_sha256']==sha(HERE/'independent_acquire.py'),'own_independent_acquisition_program_identity')
 ck(d['input_sha256']==sha(ROOT/'r519/input.json')==oldsrc['input_sha256'],'same_original_input')
 ck(d['old_source_sha256']==sha(ROOT/'r596/refined_source.json'),'same_previous_complete_source')
 ck(d['baseline_sha256']==sha(ROOT/'r588/refined_source.json'),'same_finite_baseline')
 ck(d['node_counts']=={'replacement_left':500,'replacement_cutoff_difference':241},'exact_741_replacement_partition')
 ck((d['K_bits'],d['B_bits'],d['left'],d['right'],d['h'])==(432,448,26800,580,'1/90'),'unchanged_complete_source_parameters')
 correction=sum((arb(r['value']) for r in d['nodes']),arb(0))/90
 finite=arb(base['finite_grid'])+correction
 for n in (591,593,594,595,596):
  h=read(ROOT/f'r{n}/refined_source.json')
  ck(d['retained_corrections'][str(n)]==h['correction'],'each_retained_finite_correction_unchanged')
  finite+=arb(h['correction'])
 ck(arb(d['finite_grid']).contains(finite),'serialized_finite_contains_all_node_reconstruction')
 er={k:arb(v) for k,v in d['error_components'].items()}
 ck(d['error_components']==oldsrc['error_components'] and len(er)==9,'all_nine_analytic_debits_literally_unchanged')
 analytic=sum((v.upper() for v in er.values()),arb(0));raw=finite+arb(0,analytic.upper())
 ck(arb(d['complete_source']).contains(raw),'serialized_complete_contains_raw_reconstruction')
 source=raw.union(arb(d['complete_source']))
 ck(arb(oldsrc['complete_source']).contains(source),'precise_same_source_contained_in_previous_source')
 ctx.prec=22000
 inherited=load('r597_review_physical_base',ROOT/'r590/review/independent_checks.py')
 phys=inherited.physical(inp,source)
 low,high=(Q(int(p[0]),int(p[1])) for p in phys['root_band'])
 old=read(ROOT/'r596/native_child.json')
 oldlow,oldhigh=(Q(int(p[0]),int(p[1])) for p in old['original_root_band'])
 ck(oldlow<low<high<oldhigh,'same_original_root_tube_strictly_nested_in_r596')
 ds,nxt=inherited.common_cf(low-int(inp['chart_integer']),high-int(inp['chart_integer']))
 oldds,_=inherited.common_cf(oldlow-int(inp['chart_integer']),oldhigh-int(inp['chart_integer']))
 ck(ds[:len(oldds)]==oldds and len(oldds)==2803,'all_r596_common_digits_preserved')
 sm=read(ROOT/'r519/smooth.json');physical=read(ROOT/'r558/joint_supplier.json')['physical']
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 anchor=smooth-source+arb(0,green);Y=arb(physical['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
 def val(x):
  ck(domain(x),'fan_point_in_original_physical_domain')
  h=ab(abs(x-yc));return anchor+Y*ab(x-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
 row=next(r for r in phys['centers'] if r['stage']==2803)
 cut=Q(int(row['center'][0]),int(row['center'][1]));q,qp=int(row['q']),int(row['qprev']);alpha=Q(qp,q)
 oldrow=next(r for r in old['centers'] if r['stage']==2803)
 ck(pair(cut)==oldrow['r'] and str(q)==oldrow['q'] and str(qp)==oldrow['qprev'],'identical_stage2803_endpoint_and_full_denominators')
 ck(row['epsilon']==-1 and cut.denominator==q,'odd_stage_reduced_full_denominator')
 ck(domain(cut) and domain(cut-Q(1,2*q*q)),'whole_actual_negative_half_cylinder_domain')
 w0,w1=q*q*(cut-high),q*q*(cut-low)
 ck(0<w0<w1<Q(1,2),'original_roots_in_same_negative_half_cylinder')
 phase0,phase1=1/w1-alpha,1/w0-alpha
 samples={};C=(2*arb.pi()).log()-arb.const_euler()-1
 for n in range(1,41):
  child=cut-Q(1,q*(n*q+qp));qc=n*q+qp
  ck(child.denominator==qc,'child_full_reduced_physical_denominator')
  F=val(child);D=arb(qc)**3*F;sign=1 if F>0 else -1 if F<0 else 0
  pc=arb(qc)*(Y+arb(0,(14+arb(qc).log()+2).upper()))-C
  slablog=None
  if sign<0:
   ck(pc>0 and D<0,'negative_child_positive_even_orientation_slope')
   slablog=(-D).log()+1-pc
   ck(slablog<(arb(1)/4).log(),'negative_child_below_middle_slab')
  samples[str(n)]={'center':pair(child),'full_q':str(qc),'q_bits':qc.bit_length(),
   'F':ob(F),'D':ob(D),'sign':sign,'p_positive':ob(pc),'slab_log':ob(slablog) if slablog is not None else None,
   'center_slab_excluded':bool(sign>0 or (slablog is not None and slablog<(arb(1)/4).log())),
   'in_new_root_band':low<=child<=high}
 positive=[int(n) for n,v in samples.items() if v['sign']>0];n0=min(positive) if positive else None
 fan={'stage':2803,'epsilon':-1,'cut':pair(cut),'q':str(q),'qprev':str(qp),'p':row['p'],
  'normalized_roots':ob(ab(w0).union(ab(w1))),'reciprocal_phase':ob(ab(phase0).union(ab(phase1))),
  'samples':samples,'first_certified_positive_sample':n0,
  'unresolved_samples':[int(n) for n,v in samples.items() if v['sign']==0],
  'original_pair_exclusion_claimed':False,'global_derivative_monotonicity_used':False}
 if n0 is not None:
  x0=Q(int(samples[str(n0)]['center'][0]),int(samples[str(n0)]['center'][1]))
  hmax=max(abs(x0-yc),abs(cut-yc));h=ab(hmax)
  ck(0<h<1,'uniform_tail_displacement_modulus_monotone_domain')
  lower=(anchor+Y*ab(x0-yc)-h*(14-h.log()+arb(3)/2)).lower()
  ck(Y>0 and domain(x0) and domain(cut),'uniform_tail_affine_and_domain_conditions')
  fan['uniform_positive_tail_lower']=ob(lower)
  fan['uniform_positive_tail_acquired']=bool(lower>0)
  fan['uniform_tail_interval']=[pair(x0),pair(cut)]
  fan['all_integer_center_slabs_excluded']=bool(lower>0 and all(samples[str(n)]['center_slab_excluded'] for n in range(1,n0)))
  ck(iv(row['D'])>0,'terminal_one_height_positive')
  fan['terminal_one_slab_excluded']=True
 gap=iv(phys['complete_source_gap_consumer']['new_gap']);oldgap=iv(old['complete_source_gap_barrier'])
 oldq=int(old['gap_barrier_full_denominator']);newq=int(phys['complete_source_gap_consumer']['q_latest'])
 ck(newq>=oldq,'gap_full_denominator_nondecreasing')
 if newq==oldq:ck(gap.overlaps(oldgap),'same_denominator_gap_enclosures_overlap')
 else:ck(gap.lower()>oldgap.upper(),'larger_full_denominator_improves_gap')
 out={'scope':'independent conditional physical consumption; not Lean or original-root existence/exclusion',
  'program_sha256':sha(Path(__file__)),'acquisition_sha256':sha(HERE/'independent_acquisition.json'),
  'input_sha256':sha(ROOT/'r519/input.json'),'new_node_evaluations':0,'physical':phys,'stage2803_fan':fan,
  'common_cf_length':len(ds),'digits_after2803':ds[2803:],'next_digit_range':nxt,
  'contraction_from_r596':ob(ab((oldhigh-oldlow)/(high-low))),'complete_source_radius':ob(source.rad()),
  'counts':dict(COUNTS),'inherited_counts':dict(inherited.COUNT),
  'total_assertions':sum(COUNTS.values())+sum(inherited.COUNT.values()),
  'both_original_equations_fixed_T0_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
  'retained_gap_lower_bound':max(gap.lower(),oldgap.lower()).str(110,more=True)}
 (HERE/'independent_physical.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('common_cf_length','digits_after2803','next_digit_range','contraction_from_r596','complete_source_radius','total_assertions','retained_gap_lower_bound')},indent=2))
 print(json.dumps({'first_positive_sample':n0,'unresolved_samples':fan['unresolved_samples'],'phase':fan['reciprocal_phase'],
  'uniform_positive_tail_acquired':fan.get('uniform_positive_tail_acquired'),
  'uniform_positive_tail_lower':fan.get('uniform_positive_tail_lower'),
  'signs':{n:r['sign'] for n,r in samples.items()},'third_child':samples['3']['F']},indent=2))
if __name__=='__main__':main()
