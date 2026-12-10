"""Independent original physical tube and fixed even stage-2800 fan.

Written analytic and physical suppliers remain conditional. Finite arithmetic
does not establish Lean acceptance or existence/exclusion of original roots.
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
 ctx.prec=1536
 d=read(HERE/'independent_acquisition.json');inp=read(ROOT/'r519/input.json');oldsrc=read(ROOT/'r594/refined_source.json')
 ck(d['program_sha256']==sha(HERE/'independent_acquire.py'),'acquisition_program_hash')
 ck(d['input_sha256']==sha(ROOT/'r519/input.json')==oldsrc['input_sha256'],'same_original_input')
 ck(d['old_source_sha256']==sha(ROOT/'r594/refined_source.json'),'same_baseline_source')
 ck(d['node_counts']=={'new_left':100},'exact_100_acquired_nodes')
 ck((d['K_bits'],d['B_bits'],d['left'],d['right'],d['h'])==(424,440,26400,580,'1/90'),'unchanged_frequency_and_prescribed_grid')
 correction=sum((arb(r['value']) for r in d['nodes']),arb(0))/90
 finite=arb(oldsrc['finite_grid'])+correction
 ck(arb(d['finite_grid']).contains(finite),'serialized_finite_contains_reconstruction')
 er={k:arb(v) for k,v in d['error_components'].items()}
 analytic=sum((v.upper() for v in er.values()),arb(0));raw=finite+arb(0,analytic.upper())
 ck(arb(d['complete_source']).contains(raw),'serialized_complete_contains_reconstruction')
 source=raw.union(arb(d['complete_source']))
 ck(arb(oldsrc['complete_source']).contains(source),'new_source_nested_in_r594')
 if '--consume' in sys.argv:
  producer=read(ROOT/'r595/refined_source.json')
  ck(producer['input_sha256']==d['input_sha256'],'owner_same_input')
  ck(producer['old_source_sha256']==d['old_source_sha256'],'owner_same_baseline')
  ck((producer['K_bits'],producer['B_bits'],producer['left'],producer['right'],producer['h'])==(424,440,26400,580,'1/90'),'owner_same_source_parameters')
  pnodes={r['j']:arb(r['value']) for r in producer['selected_nodes']}
  inodes={r['j']:arb(r['value']) for r in d['nodes']}
  ck(set(pnodes)==set(inodes),'same_exact_100_nodes')
  for key,v in inodes.items():ck(pnodes[key].contains(v),'each_owner_node_contains_independent')
  ck(arb(producer['correction']).contains(correction),'owner_correction_contains_independent')
  ck(arb(producer['finite_grid']).contains(finite),'owner_finite_contains_independent_raw')
  ck(arb(producer['complete_source']).contains(raw),'owner_complete_contains_independent_raw')
  for k in er:
   ck(arb(producer['error_components'][k]).overlaps(er[k]),'every_owner_debit_overlaps')
   if k!='left':ck(arb(producer['error_components'][k]).contains(arb(oldsrc['error_components'][k])),'each_nonleft_debit_retained')
  ck(producer['reverse_conversion_debit_already_in_baseline']==oldsrc['reverse_conversion_debit_already_in_baseline'],'baseline_reverse_conversion_debit_retained')
  source=source.union(arb(producer['complete_source']))
 ctx.prec=22000
 inherited=load('r595_independent_physical_base',ROOT/'r590/review/independent_checks.py')
 phys=inherited.physical(inp,source)
 low,high=(Q(int(p[0]),int(p[1])) for p in phys['root_band'])
 old=read(ROOT/'r594/native_child.json');oldlow,oldhigh=(Q(int(p[0]),int(p[1])) for p in old['original_root_band'])
 ck(oldlow<low<high<oldhigh,'original_root_tube_nested_in_r594')
 ds,nxt=inherited.common_cf(low-int(inp['chart_integer']),high-int(inp['chart_integer']))
 oldds,_=inherited.common_cf(oldlow-int(inp['chart_integer']),oldhigh-int(inp['chart_integer']))
 ck(ds[:len(oldds)]==oldds and len(oldds)==2800,'all_r594_common_digits_preserved')
 sm=read(ROOT/'r519/smooth.json');physical=read(ROOT/'r558/joint_supplier.json')['physical']
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 anchor=smooth-source+arb(0,green);Y=arb(physical['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
 def val(x):
  ck(domain(x),'fan_point_in_original_physical_domain')
  h=ab(abs(x-yc));return anchor+Y*ab(x-yc)+arb(0,(14*h+h*(-h.log()+arb(3)/2)).upper())
 row=next(r for r in phys['centers'] if r['stage']==2800)
 cut=Q(int(row['center'][0]),int(row['center'][1]));q,qp=int(row['q']),int(row['qprev']);alpha=Q(qp,q)
 oldrow=next(r for r in old['centers'] if r['stage']==2800)
 ck(pair(cut)==oldrow['r'] and str(q)==oldrow['q'] and str(qp)==oldrow['qprev'],'identical_stage2800_endpoint_and_full_denominator')
 ck(row['epsilon']==1 and cut.denominator==q,'even_stage_full_reduced_denominator')
 ck(domain(cut) and domain(cut+Q(1,2*q*q)),'entire_actual_positive_half_cylinder_domain')
 w0,w1=q*q*(low-cut),q*q*(high-cut)
 ck(0<w0<w1<Q(1,2),'actual_roots_in_same_positive_half_cylinder')
 phase0,phase1=1/w1-alpha,1/w0-alpha;samples={};C=(2*arb.pi()).log()-arb.const_euler()-1
 for n in range(1,41):
  child=cut+Q(1,q*(n*q+qp));qc=n*q+qp
  ck(child.denominator==qc,'child_full_reduced_physical_denominator')
  F=val(child);D=arb(qc)**3*F;sign=1 if F>0 else -1 if F<0 else 0
  pc=-arb(qc)*(Y+arb(0,(14+arb(qc).log()+2).upper()))-C
  slab=False
  if sign<0:
   ck(pc<0 and -D>1,'negative_child_negative_orientation_above_middle_slab')
   slab=True
  samples[str(n)]={'center':pair(child),'full_q':str(qc),'q_bits':qc.bit_length(),'F':ob(F),'D':ob(D),'sign':sign,
   'p_negative':ob(pc),'center_slab_excluded':bool(sign>0 or slab),'in_new_root_band':low<=child<=high}
 negative=[int(n) for n,v in samples.items() if v['sign']<0];n0=min(negative) if negative else None
 fan={'stage':2800,'epsilon':1,'cut':pair(cut),'q':str(q),'qprev':str(qp),'p':row['p'],
  'normalized_roots':ob(ab(w0).union(ab(w1))),'reciprocal_phase':ob(ab(phase0).union(ab(phase1))),
  'samples':samples,'first_certified_negative_sample':n0,
  'unresolved_samples':[int(n) for n,v in samples.items() if v['sign']==0],'original_pair_exclusion_claimed':False,
  'global_even_stage_derivative_monotonicity_reused':False}
 if n0 is not None:
  x0=Q(int(samples[str(n0)]['center'][0]),int(samples[str(n0)]['center'][1]))
  hmax=max(abs(x0-yc),abs(cut-yc));h=ab(hmax)
  ck(0<h<1,'uniform_tail_displacement_modulus_monotone_domain')
  deb=h*(14-h.log()+arb(3)/2)
  ck(Y>0 and domain(x0) and domain(cut),'uniform_tail_affine_and_domain_hypotheses')
  upper=(anchor+Y*ab(x0-yc)+deb).upper()
  fan['uniform_negative_tail_upper']=ob(upper)
  fan['uniform_negative_tail_acquired']=bool(upper<0)
  fan['uniform_tail_interval']=[pair(cut),pair(x0)]
  # The physical envelope controls values, while the retained complete
  # half-cylinder modulus controls all negative-side child slopes.
  M=arb.pi()**2/36;parentp=iv(row['p'])
  ck((550+521*arb(2).log())/2<456 and arb(2).log()-1-3*M/4>-1,'complete_half_cylinder_remainder_bound')
  ck(parentp-457>0,'all_R_ge_two_positive_parent_coordinate_derivative')
  qfirst=n0*q+qp;uniform_D_floor=arb(qfirst)**3*(-upper)
  ck(uniform_D_floor>1,'every_later_negative_child_above_unit_normalized_height')
  fan['all_R_ge_two_gp_lower']=ob(parentp-457)
  fan['uniform_negative_normalized_height_floor']=ob(uniform_D_floor)
  fan['all_integer_center_slabs_excluded']=bool(upper<0 and parentp-457>0 and uniform_D_floor>1 and all(samples[str(n)]['center_slab_excluded'] for n in range(1,n0)))
  pterminal=-iv(row['p'])-2*C;Dterminal=iv(row['D'])
  fan['terminal_one_slab_excluded']=bool(Dterminal>0 or (Dterminal<0 and -Dterminal>1 and pterminal<0))
  fan['terminal_one_p']=ob(pterminal)
 gap=iv(phys['complete_source_gap_consumer']['new_gap']);oldgap=iv(old['complete_source_gap_barrier'])
 oldq=int(old['gap_barrier_full_denominator']);newq=int(phys['complete_source_gap_consumer']['q_latest'])
 ck(newq>=oldq,'gap_denominator_nondecreasing')
 if newq==oldq:ck(gap.overlaps(oldgap),'same_denominator_gap_enclosures_overlap')
 else:ck(gap.lower()>oldgap.upper(),'larger_full_denominator_improves_gap')
 out={'scope':'independent conditional physical consumption; no Lean or original-root exclusion',
  'program_sha256':sha(Path(__file__)),'acquisition_sha256':sha(HERE/'independent_acquisition.json'),
  'input_sha256':sha(ROOT/'r519/input.json'),'new_node_evaluations':0,'physical':phys,'stage2800_fan':fan,
  'common_cf_length':len(ds),'digits_after2800':ds[2800:],'next_digit_range':nxt,
  'contraction_from_r594':ob(ab((oldhigh-oldlow)/(high-low))),'complete_source_radius':ob(source.rad()),
  'counts':dict(COUNTS),'inherited_counts':dict(inherited.COUNT),'total_assertions':sum(COUNTS.values())+sum(inherited.COUNT.values()),
  'both_original_equations_fixed_T0_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
  'retained_gap_lower_bound':max(gap.lower(),oldgap.lower()).str(110,more=True)}
 if '--consume' in sys.argv:out['owner_source_sha256']=sha(ROOT/'r595/refined_source.json')
 (HERE/('independent_consumed.json' if '--consume' in sys.argv else 'independent_physical.json')).write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('common_cf_length','digits_after2800','next_digit_range','contraction_from_r594','complete_source_radius','total_assertions','retained_gap_lower_bound')},indent=2))
 print(json.dumps({'first_negative_sample':n0,'unresolved_samples':fan['unresolved_samples'],'phase':fan['reciprocal_phase'],
  'uniform_negative_tail_acquired':fan.get('uniform_negative_tail_acquired'),'uniform_negative_tail_upper':fan.get('uniform_negative_tail_upper'),
  'terminal_one_slab_excluded':fan.get('terminal_one_slab_excluded'),'signs':{n:r['sign'] for n,r in samples.items()}},indent=2))
if __name__=='__main__':main()
