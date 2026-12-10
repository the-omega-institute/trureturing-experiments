"""Independent next-cut error-floor measurement from the saved source.

Bounds retain a common original source and all physical suppliers. Error-box
obstructions do not assert realizable endpoint errors or original roots.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=150):return v.str(n,more=True)
def ob(v):return [st(v.lower()),st(v.upper())]
def pair(q):return [str(q.numerator),str(q.denominator)]
def main():
 ctx.prec=22000
 src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json')
 ck(src['program_sha256']==phy['program_sha256']==sha(HERE/'independent_acquisition.py'),'current_independent_producer')
 ck(phy['source_sha256']==sha(HERE/'independent_source.json'),'same_complete_source_identity')
 ck(phy['common_cf_length']==2808 and phy['next_digit_range']==[2,4],'same_new_joint_phase')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 ck(src['input_sha256']==phy['input_sha256']==sha(ROOT/'r519/input.json'),'fixed_original_input')
 yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 scale=arb(10)**sm['smooth_floor_places'];smoothmid=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 errs={k:arb(v) for k,v in src['error_components'].items()};analytic=sum((v.upper() for v in errs.values()),arb(0))
 finite=arb(src['finite_grid']);source=(finite+arb(0,analytic.upper())).union(arb(src['complete_source']))
 anchor=smoothmid+arb(0,(1/(2*scale)).upper())-source+arb(0,green)
 center=phy['centers'][-1];r=Q(*map(int,center['r']));q,qm=int(center['q']),int(center['qprev'])
 ck(center['stage']==2808 and center['epsilon']==1,'unchanged_even_current_center')
 rows={};lo,hi=(Q(*map(int,v)) for v in phy['original_root_band'])
 historical={k:v for k,v in errs.items() if k.startswith('omitted_') and k!='omitted_r601_cutoff_increment'}
 for n in (2,3,4,5):
  qq=n*q+qm;child=r+Q(1,q*qq);ck(child.denominator==qq,'full_physical_child_denominator')
  ck(abs(arb(sm['original_window_coordinate'])+Y*b(child-yc))<1,'child_in_physical_domain')
  h=b(abs(child-yc));physical=1/(2*scale)+green+h*(14-h.log()+arb(3)/2)
  F=anchor+Y*b(child-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
  nominal=smoothmid-finite.mid()+Y*b(child-yc)
  retained=finite.rad()+sum((v.lower() for v in historical.values()),arb(0))
  removable=sum((v.upper() for k,v in errs.items() if k not in historical),arb(0))+physical.upper()
  reachable=abs(nominal).upper()+removable.upper();margin=retained.lower()-reachable.upper()
  rows[str(n)]={'center':pair(child),'q':str(qq),'F':ob(F),'sign':1 if F>0 else -1 if F<0 else 0,'position':'below_both' if child<lo else 'above_both' if hi<child else 'inside_containing_band','nominal_height':ob(nominal),'retained_finite_and_historical_radius':ob(retained),'maximum_remaining_recovery_shift':ob(removable),'maximum_reachable_magnitude':ob(reachable),'strict_retained_box_obstruction_margin':ob(margin),'retained_box_obstruction':bool(margin>0)}
 ck(rows['2']['sign']==1 and rows['5']['sign']==-1,'surrounding_actual_child_signs')
 # This diagnostic measures a certificate representation; it does not
 # select physical realizations of a common uncertainty interval.
 out={'scope':'independent current-cut floor diagnostic; conditional analytic and physical suppliers; no original-pair exclusion or Lean','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),'children':rows,'historical_omissions':list(historical),'counts':dict(COUNT),'total_assertions':sum(COUNT.values()),'owner_r602_read':False,'actual_error_endpoint_realizability_claimed':False,'original_pair_exclusion_claimed':False}
 (HERE/'next_child_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({str(n):{k:v for k,v in row.items() if k not in ('center','q')} for n,row in rows.items()},indent=2))
 print('assertions',out['total_assertions'])
if __name__=='__main__':main()
