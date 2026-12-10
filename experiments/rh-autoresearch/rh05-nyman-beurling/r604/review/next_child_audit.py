"""Independent retained-source next-child audit; no future nodes.

All infinite analytic and physical suppliers remain conditional.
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
 ck(not src['owner_r604_read'] and not phy['owner_r604_read'],'blind_outputs_saved')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 finite=arb(src['finite_grid']);errors={k:arb(v) for k,v in src['error_components'].items()}
 source=(finite+arb(0,sum((x.upper() for x in errors.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places'];smoothmid=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 anchor=smoothmid+arb(0,(1/(2*scale)).upper())-source+arb(0,green)
 last=phy['centers'][-1];stage=last['stage'];eps=last['epsilon']
 ck(eps==(-1)**stage,'actual_new_stage_orientation')
 r=Q(*map(int,last['r']));q=int(last['q']);qp=int(last['qprev'])
 lo,hi=(Q(*map(int,v)) for v in phy['original_root_band'])
 rows={}
 historical={k:v for k,v in errors.items() if k.startswith('omitted_') and k!='omitted_r602_cutoff_increment'}
 u0,u1=sorted((eps*q*q*(lo-r),eps*q*q*(hi-r)));phase0,phase1=1/u1-Q(qp,q),1/u0-Q(qp,q)
 first,lastn=max(1,phase0.numerator//phase0.denominator-2),phase1.numerator//phase1.denominator+3
 ck(lastn-first<500,'finite_next_branch_screen')
 for n in range(first,lastn+1):
  qn=n*q+qp;child=r+Q(eps,q*qn);h=b(abs(child-yc))
  ck(child.denominator==qn,'full_child_denominator')
  ck(abs(arb(sm['original_window_coordinate'])+Y*b(child-yc))<1,'actual_physical_domain')
  transport=h*(14-h.log()+arb(3)/2)
  F=anchor+Y*b(child-yc)+arb(0,transport.upper())
  nominal=smoothmid-finite.mid()+Y*b(child-yc)
  retained=finite.rad()+sum((x.lower() for x in historical.values()),arb(0))
  removable=sum((x.upper() for k,x in errors.items() if k not in historical),arb(0))+1/(2*scale)+green+transport
  margin=retained.lower()-abs(nominal).upper()-removable.upper()
  rows[str(n)]={'F':ob(F),'nominal':ob(nominal),'retained_floor':ob(retained),'maximum_remaining_shift':ob(removable),'retained_box_margin':ob(margin),'sign':1 if F>0 else -1 if F<0 else 0,'position':'below_both' if child<lo else 'above_both' if child>hi else 'inside_band','denominator_bits':qn.bit_length()}
 out={'scope':'independent conditional next-child/floor audit; no future node or sign acquired','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),'stage':stage,'epsilon':eps,'children':rows,'phase':ob(b(phase0).union(b(phase1))),'analytic_components':{k:st(v) for k,v in errors.items()},'finite_radius':st(finite.rad()),'owner_r604_read':False,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'next_child_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({'stage':stage,'epsilon':eps,'phase':out['phase'],'finite_radius':out['finite_radius'],'total_assertions':out['total_assertions'],'child_signs':{k:v['sign'] for k,v in rows.items()}},indent=2))
if __name__=='__main__':main()
