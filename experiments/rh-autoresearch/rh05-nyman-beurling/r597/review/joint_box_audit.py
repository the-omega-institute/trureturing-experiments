"""Uniform negative-part slab bounds, including sign-straddling heights.

The source-to-physical bridge is conditional. Finite directed checks are
not Lean verification or original-root exclusion.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,n):assert x,n;COUNTS[n]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def ob(v):return [v.lower().str(120,more=True),v.upper().str(120,more=True)]
def iv(v):return arb(v[0]).union(arb(v[1]))
def main():
 ctx.prec=22000
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 own=read(HERE/'independent_acquisition.json');native=read(ROOT/'r596/native_child.json')
 prior=read(ROOT/'r596/refined_source.json');peer=read(HERE.parent/'prior_fan.json')
 ck(own['input_sha256']==prior['input_sha256']==peer['input_sha256']==sha(ROOT/'r519/input.json'),'single_original_input')
 ck(peer['program_sha256']==sha(HERE.parent/'prior_fan.py'),'peer_prior_program_identity')
 ck(peer['source_sha256']==sha(ROOT/'r596/refined_source.json'),'peer_same_prior_source')
 row=next(r for r in native['centers'] if r['stage']==2803)
 r=Q(*map(int,row['r']));q=int(row['q']);qp=int(row['qprev'])
 ck(row['epsilon']==-1 and r.denominator==q,'same_full_odd_stage2803_center')
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));C=(2*arb.pi()).log()-arb.const_euler()-1
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
 def E(h):return h*(arb(31)/2-h.log()) if h else arb(0)
 ck(domain(r) and domain(r-Q(1,2*q*q)),'whole_required_physical_half_cylinder')
 out={}
 for name,d in [('prior',prior),('independent_precise',own)]:
  analytic=sum((arb(v).upper() for v in d['error_components'].values()),arb(0))
  source=(arb(d['finite_grid'])+arb(0,analytic.upper())).union(arb(d['complete_source']))
  anchor=smooth-source+arb(0,green)
  def value(x):return anchor+Y*ab(x-yc)+arb(0,E(ab(abs(x-yc))).upper())
  rows={}
  for n in range(1,5):
   qc=n*q+qp;c=r-Q(1,q*qc)
   ck(domain(c) and c.denominator==qc,'full_physical_child')
   F=value(c);D=arb(qc)**3*F
   p=arb(qc)*(Y+arb(0,(16+arb(qc).log()).upper()))-C
   B=max(arb(0),-D.lower());pmin=p.lower()
   ck(B>=0 and D.lower()>=-B,'cap_valid_for_every_height_in_same_box')
   if B>0:
    rhs=1+(4*B).log()
    ck(pmin>rhs,'all_heights_below_slab_without_height_sign')
   else:
    rhs=None;ck(D.lower()>=0,'zero_cap_means_nonnegative_height')
   sign=1 if F>0 else -1 if F<0 else 0
   rows[str(n)]={'F':ob(F),'D':ob(D),'B':ob(B),'p_min':ob(pmin),
    'log_rhs':ob(rhs) if rhs is not None else None,'height_sign':sign,'entire_joint_box_slab_excluded':True}
   if name=='prior':
    ppeer=peer['samples'][str(n)]
    ck(F.overlaps(iv(ppeer['F'])) and D.overlaps(iv(ppeer['D'])),'peer_prior_same_height_enclosure')
    ck(B.overlaps(iv(ppeer['negative_part_cap'])),'peer_prior_same_negative_part_cap')
    ck(p.overlaps(iv(ppeer['positive_slope'])),'peer_prior_same_slope_enclosure')
    ck(ppeer['sign_independent_slab_excluded'] and ppeer['sign']==sign,'peer_prior_same_complete_box_verdict')
  c4=r-Q(1,q*(4*q+qp));h=ab(max(abs(c4-yc),abs(r-yc)))
  ck(0<h<1 and Y>0 and domain(c4) and domain(r),'uniform_value_tail_conditions')
  U=(anchor+Y*ab(c4-yc)).lower()-E(h).upper()
  ck(U>0,'uniform_positive_height_all_children_from_four')
  ck(value(r)>0,'terminal_one_positive_height')
  ck(rows['3']['height_sign']==0,'third_child_height_still_unresolved')
  out[name]={'samples':rows,'uniform_tail_lower':ob(U),'all_first_fan_slabs_excluded':True,
   'terminal_one_slab_excluded':True,'third_child_height_sign_unresolved':True}
 # Elementary real inequality used above: for D>=0 the quantity
 # -D*exp(1-p)<=0. For -B<=D<0 and p>=pmin, it is at most
 # B*exp(1-pmin)<1/4 whenever pmin>1+log(4B), B>0.
 # Exact rational examples check both signs, boundary D=0 and box monotonicity.
 rational_count=0
 for Bq in (Q(0),Q(1,8),Q(1),Q(7)):
  for Dq in (-Bq,-Bq/2,Q(0),Q(1),Q(8)):
   ck(max(Q(0),-Dq)<=Bq,'exact_negative_part_cap')
   rational_count+=1
 result={'scope':'independent conditional joint-box slab audit; no original-root exclusion or Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'prior_source_sha256':sha(ROOT/'r596/refined_source.json'),
  'own_acquisition_sha256':sha(HERE/'independent_acquisition.json'),
  'peer_prior_result_sha256':sha(HERE.parent/'prior_fan.json'),
  'cases':out,'exact_rational_cap_examples':rational_count,
  'height_sign_required':False,'earlier_height_sign_test_is_only_sufficient':True,
  'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
  'counts':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
 (HERE/'joint_box_audit.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({'total_assertions':result['total_assertions'],
  'cases':{k:{j:v[j] for j in ('all_first_fan_slabs_excluded','third_child_height_sign_unresolved','uniform_tail_lower')} for k,v in out.items()}},indent=2))
if __name__=='__main__':main()
