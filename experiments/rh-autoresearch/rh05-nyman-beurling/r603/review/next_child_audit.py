"""Independent current-child and component-floor audit, without new nodes.

Written analytic and physical supplier assumptions remain conditional.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNT[k]+=1
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(150,more=True)
def ob(x):return [st(x.lower()),st(x.upper())]
def main():
 ctx.prec=22000
 src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json')
 ck(src['program_sha256']==phy['program_sha256']==sha(HERE/'independent_acquisition.py'),'independent_producer_identity')
 ck(phy['source_sha256']==sha(HERE/'independent_source.json'),'saved_source_consumer_identity')
 ck(not src['owner_r603_read'] and not phy['owner_r603_read'],'blind_outputs_saved')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 finite=arb(src['finite_grid']);errors={k:arb(v) for k,v in src['error_components'].items()}
 source=(finite+arb(0,sum((x.upper() for x in errors.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places'];smoothmid=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 anchor=smoothmid+arb(0,(1/(2*scale)).upper())-source+arb(0,green)
 last=phy['centers'][-1];ck(last['stage']==2810 and last['epsilon']==1,'same_new_even_stage')
 r=Q(*map(int,last['r']));q=int(last['q']);qp=int(last['qprev'])
 lo,hi=(Q(*map(int,v)) for v in phy['original_root_band'])
 rows={}
 historical={k:v for k,v in errors.items() if k.startswith('omitted_') and k!='omitted_r602_cutoff_increment'}
 for n in range(1,9):
  qn=n*q+qp;child=r+Q(1,q*qn);h=b(abs(child-yc))
  ck(child.denominator==qn,'full_child_denominator')
  ck(abs(arb(sm['original_window_coordinate'])+Y*b(child-yc))<1,'actual_physical_domain')
  transport=h*(14-h.log()+arb(3)/2)
  F=anchor+Y*b(child-yc)+arb(0,transport.upper())
  nominal=smoothmid-finite.mid()+Y*b(child-yc)
  retained=finite.rad()+sum((x.lower() for x in historical.values()),arb(0))
  removable=sum((x.upper() for k,x in errors.items() if k not in historical),arb(0))+1/(2*scale)+green+transport
  margin=retained.lower()-abs(nominal).upper()-removable.upper()
  rows[str(n)]={'F':ob(F),'nominal':ob(nominal),'retained_floor':ob(retained),'maximum_remaining_shift':ob(removable),'retained_box_margin':ob(margin),'sign':1 if F>0 else -1 if F<0 else 0,'position':'below_both' if child<lo else 'above_both' if child>hi else 'inside_band','denominator_bits':qn.bit_length()}
 parts573=read(ROOT/'r573/incremental_source.json');finite_components={
  'r586_baseline':arb(read(ROOT/'r586/precise_grid.json')['finite_grid_enclosure']).rad(),
  'r573_new_left':(arb(parts573['parts']['new_left'])/90).rad(),
  'r573_overlap':(arb(parts573['parts']['overlap_difference'])/90).rad(),
  'r591_correction':arb(read(ROOT/'r591/refined_source.json')['correction']).rad()}
 ck(finite_components['r573_new_left']>arb('5.48e-263'),'dominant_retained_R573_radius')
 ck(finite_components['r591_correction']>arb('3.43e-263'),'second_retained_R591_radius')
 out={'scope':'independent conditional current-child/floor audit; no future node or sign acquired','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),'stage':2810,'children':rows,'finite_components':{k:st(v) for k,v in finite_components.items()},'analytic_components':{k:st(v) for k,v in errors.items()},'owner_r603_read':False,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_child_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('source_sha256','physical_sha256','program_sha256')},indent=2))
if __name__=='__main__':main()
