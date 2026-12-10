"""Independent same-phase omitted-block acquisition and literal physical tests.

Python >=3.12 and python-flint 0.8.0. All analytic suppliers are written
conditional inputs. This checker supplies no Lean or kernel acceptance.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys, time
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

def main():
 start=time.perf_counter();ctx.prec=1536
 inp=read(ROOT/'r519/input.json');old=read(ROOT/'r590/refined_source.json')
 inherited=load('r591_previous_independent',ROOT/'r590/review/independent_checks.py')
 flat=load('r591_flattened_independent',ROOT/'r501/flattened_laplace.py')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','unchanged_original_input')
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 ck(abs(a)<=1,'original_moving_coefficient')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(416,432,25800,580,'1/90'),'unchanged_current_cutoff_and_grid')
 oldev=flat.Evaluator(2**400+1,A,S);newev=flat.Evaluator(2**408+1,A,S)
 rows=[];total=arb(0)
 for j in range(-24659,-24625):
  t=(arb(j)/90).exp()
  p=t**3*flat.extract(flat.sub(newev.flattened(t),oldev.flattened(t)),a)/2
  ck(p.is_finite(),'finite_original_phase_node')
  ck(p.rad()<arb('1e-280'),'node_arithmetic_radius')
  total+=p;rows.append({'j':j,'flattened_difference':p.str(480,more=True)})
 ck(len(rows)==34,'exact_34_signed_original_phase_nodes')
 correction=total/90
 # The old omission is j=-24659..580. Split at -24626 inclusive;
 # the tail begins at the NEXT node -24625, without shifting any phase.
 ck(set(range(-24659,581))==set(range(-24659,-24625))|set(range(-24625,581)),'exact_old_omission_partition')
 ck(not(set(range(-24659,-24625))&set(range(-24625,581))),'disjoint_acquired_and_remaining_indices')
 er=inherited.errors(inp)
 for k,v in er.items():ck(arb(old['error_components'][k]).contains(v),'all_current_analytic_debits_recomputed')
 ck(arb(old['reverse_conversion_debit_already_in_baseline']).contains(arb(read(ROOT/'r588/refined_source.json')['reverse_conversion_debit_already_in_baseline'])),'reverse_conversion_debit_preserved')
 C2,C3=inherited.discrepancy(A,S,2**408)
 ts=(-arb(24626)/90).exp();n0=arb(2**400+1)
 ck(n0*ts>3,'remaining_Abel_log_envelope_decreasing')
 remaining=(ab(C2)+abs(a)*ab(C3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
 olderr=er['omitted_r588_cutoff_increment'];er['omitted_r588_cutoff_increment']=remaining
 ck(remaining<olderr/10000,'targeted_omission_reduction')
 analytic=sum((v.upper() for v in er.values()),arb(0))
 finite=arb(old['finite_grid'])+correction
 source=finite+arb(0,analytic.upper())
 ck(analytic<arb('1.104515e-248'),'complete_analytic_budget')
 out={'scope':'independent all-34 flattened acquisition, conditional written analytic suppliers; not Lean',
      'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
      'old_source_sha256':sha(ROOT/'r590/refined_source.json'),
      'flat_evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
      'inherited_checker_sha256':sha(ROOT/'r590/review/independent_checks.py'),
      'bits':1536,'signed_nodes':rows,'correction':correction.str(480,more=True),
      'finite_grid':finite.str(480,more=True),'analytic_radius':ob(analytic),
      'error_components':{k:ob(v) for k,v in er.items()},
      'remaining_omission':ob(remaining),'old_omission':ob(olderr),
      'remaining_Abel_n0_times_ts':ob(n0*ts),'complete_source':source.str(480,more=True)}
 # Save independent acquisition before any R591 owner output is read.
 pre=HERE/'independent_acquisition.json';pre.write_text(json.dumps(out,indent=2)+'\n')
 if '--consume' in sys.argv:
  producer=read(ROOT/'r591/refined_source.json')
  ck(producer['input_sha256']==out['input_sha256'],'owner_input_hash')
  # Support common transparent per-node keys without inspecting producer code.
  ck(arb(producer['correction']).overlaps(correction),'owner_signed_correction_overlap')
  ck(arb(producer['finite_grid']).overlaps(finite),'owner_updated_finite_overlap')
  for k,v in er.items():ck(arb(producer['error_components'][k]).contains(v),'owner_each_analytic_debit_contains_independent')
  owner_source=arb(producer['complete_source'])
  ck(owner_source.overlaps(source),'owner_complete_source_overlap')
  # Use a common outer enclosure to keep consumer comparisons honest.
  source=source.union(owner_source)
  out['owner_source_sha256']=sha(ROOT/'r591/refined_source.json')
  out['common_complete_source']=source.str(480,more=True)
 phys=inherited.physical(inp,source)
 ctx.prec=22000
 oldphys=read(ROOT/'r590/native_child.json')
 low,high=(Q(int(p[0]),int(p[1])) for p in phys['root_band'])
 oldlow,oldhigh=(Q(int(p[0]),int(p[1])) for p in oldphys['original_root_band'])
 ck(oldlow<low<high<oldhigh,'new_band_nested_in_r590')
 ds,nxt=inherited.common_cf(low-int(inp['chart_integer']),high-int(inp['chart_integer']))
 ck(ds[:2792]==inherited.common_cf(oldlow-int(inp['chart_integer']),oldhigh-int(inp['chart_integer']))[0],'all_r590_common_digits_preserved')
 sm=read(ROOT/'r519/smooth.json');physical=read(ROOT/'r558/joint_supplier.json')['physical']
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 anchor=smooth-source+arb(0,green)
 Y=arb(physical['fresh_Y_ball_absolute_precision_retained']);yc=Q(int(inp['y_num']),int(inp['y_den']))
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
 def val(x):
  ck(domain(x),'fan_point_in_original_physical_supplier_domain')
  h=ab(abs(x-yc));return anchor+Y*ab(x-yc)+arb(0,(14*h+h*(-h.log()+arb(3)/2)).upper())
 row=next(v for v in oldphys['centers'] if v['stage']==2792)
 cut=Q(int(row['r'][0]),int(row['r'][1]));q,qp=int(row['q']),int(row['qprev']);alpha=Q(qp,q)
 ck(cut.denominator==q,'stage2792_full_physical_denominator')
 u0,u1=q*q*(low-cut),q*q*(high-cut)
 phase0,phase1=1/u1-alpha,1/u0-alpha
 samples={}
 for n in range(1,7):
  child=cut+Q(1,q*(n*q+qp));qc=n*q+qp
  ck(child.denominator==qc,'literal_child_full_physical_denominator')
  F=val(child);D=arb(qc)**3*F;sign=1 if F>0 else -1 if F<0 else 0
  samples[str(n)]={'center':pair(child),'full_q':str(qc),'q_bits':qc.bit_length(),
     'F':ob(F),'D':ob(D),'sign':sign,'in_new_root_band':low<=child<=high}
 fourth=samples['4']
 ck(fourth['sign']!=0,'stage2792_fourth_child_sign_resolved')
 ck(not fourth['in_new_root_band'],'stage2792_fourth_child_outside_new_root_band')
 oldgap=arb(oldphys['complete_source_gap_barrier'][0]).union(arb(oldphys['complete_source_gap_barrier'][1]))
 newgap=arb(phys['complete_source_gap_consumer']['new_gap'][0]).union(arb(phys['complete_source_gap_consumer']['new_gap'][1]))
 ck(newgap.lower()>=oldgap.upper(),'r590_complete_source_gap_barrier_preserved')
 out['physical']=phys
 out['stage2792_fan']={'cut':pair(cut),'q':str(q),'qprev':str(qp),
    'normalized_roots':ob(ab(u0).union(ab(u1))),
    'reciprocal_phase':ob(ab(phase0).union(ab(phase1))), 'samples':samples,
    'original_pair_exclusion_claimed':False}
 out['r590_to_new_width_contraction']=ob(ab((oldhigh-oldlow)/(high-low)))
 out['counts']=dict(COUNTS);out['inherited_counts']=dict(inherited.COUNT)
 out['total_assertions']=sum(COUNTS.values())+sum(inherited.COUNT.values())
 out['seconds']=time.perf_counter()-start
 target=HERE/('independent_consumed.json' if '--consume' in sys.argv else 'independent_result.json')
 target.write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({'file':str(target),'correction':ob(correction),'analytic_radius':ob(analytic),
  'remaining_omission':ob(remaining),'common_cf_length':len(ds),'digits_after2792':ds[2792:],
  'unresolved_next_digit_range':nxt,'stage2792_fourth_F':fourth['F'],'stage2792_fourth_sign':fourth['sign'],
  'first_samples':{n:v['sign'] for n,v in samples.items()},'total_assertions':out['total_assertions'],
  'seconds':out['seconds']},indent=2),flush=True)
if __name__=='__main__':main()
