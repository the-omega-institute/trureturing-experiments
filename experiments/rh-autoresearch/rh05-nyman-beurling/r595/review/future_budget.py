"""Independent unacquired cutoff budget and fixed-frequency box limits.

No future finite node or child height is acquired. Box feasibility is distinct
from a realizable source and from exclusion of the fixed original root pair.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(v,k):assert v,k;COUNT[k]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(140,more=True)
def ob(v):return [st(v.lower()),st(v.upper())]
def qpair(p):return Q(int(p[0]),int(p[1]))
def main():
 ctx.prec=1536
 inp=read(ROOT/'r519/input.json');acq=read(HERE/'independent_acquisition.json')
 physical=read(HERE/'independent_physical.json')
 m=load('r595_independent_budget',ROOT/'r590/review/independent_checks.py')
 A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
 K,B=2**432,2**448;n0=arb(2**424+1)
 k2,k3=m.discrepancy(A,S,K);b2,b3=m.discrepancy(A,S,B);g2,g3=m.discrepancy(A,S,S-1)
 mu=arb(1)/(6*arb(S)**2)
 def omit(j):
  t=(arb(j)/90).exp()
  return (ab(k2)+abs(a)*ab(k3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 target=arb('1e-258');first=-26400;last=first
 while not omit(last)<target:last+=1
 ck(last>=first and omit(last)<target<omit(last-1),'minimal_Abel_endpoint_in_retained_envelope')
 t=(arb(last)/90).exp();ck(n0*t>3,'decreasing_log_grid_Abel_envelope')
 tl=(-arb(26800)/90).exp()
 left=mu*tl/2+ab(k2)*tl*tl/(2*arb(1).exp())+abs(a)*ab(k3)*tl**3/18
 freq=mu/K+ab(b2)/(K+1)**2+ab(g2)/(B+1)**2
 freq+=abs(a)/3*(ab(b3)/(K+1)**3+ab(g3)/(B+1)**3)
 er={k:arb(v) for k,v in acq['error_components'].items()}
 inherited=sum((v.upper() for k,v in er.items() if k not in ('left','source')),arb(0))
 total=left+freq+inherited+omit(last)
 ck(total<sum((v.upper() for v in er.values()),arb(0)),'forecast_smaller_analytic_envelope')
 # At fixed current frequency, even an ideal left-tail debit of zero leaves
 # a common unknown signed source interval. This is a box obstruction only.
 floor=sum((v.upper() for k,v in er.items() if k!='left'),arb(0))
 ctx.prec=22000
 sm=read(ROOT/'r519/smooth.json');p=read(ROOT/'r558/joint_supplier.json')['physical']
 scale=arb(10)**sm['smooth_floor_places']
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Y=arb(p['fresh_Y_ball_absolute_precision_retained']);yc=Q(int(inp['y_num']),int(inp['y_den']))
 fmid=smooth-arb(acq['finite_grid'])+arb(0,green)
 row=next(r for r in physical['physical']['centers'] if r['stage']==2801)
 cut=qpair(row['center']);q,qp=int(row['q']),int(row['qprev']);ck(row['epsilon']==-1,'next_unresolved_odd_stage')
 rows=[]
 for n in range(1,41):
  x=cut-Q(1,q*(n*q+qp));h=ab(abs(x-yc))
  center=fmid+Y*ab(x-yc);debit=h*(14-h.log()+arb(3)/2)
  F=center+arb(0,(floor+debit).upper())
  # Center +/- only source-floor (with all other box coordinates at midpoint)
  # already changes the sign whenever |center| is smaller than floor.
  source_only=center+arb(0,er['source'].upper())
  rows.append({'n':n,'F_ideal_left':ob(F),'F_source_only':ob(source_only),
    'common_affine_value':ob(center),'uniform_left_shift_frequency_margin':ob(er['source'].lower()-er['left'].upper()-abs(center).upper()),
    'source_error_alone_straddles_zero':bool(source_only.contains(0)),
    'complete_fixed_K_box_straddles_zero':bool(F.contains(0)),
    'source_error_straddles_for_every_allowed_left_shift':bool(abs(center).upper()+er['left'].upper()<er['source'].lower())})
 robust=[r for r in rows if r['source_error_straddles_for_every_allowed_left_shift']]
 ck([r['n'] for r in robust]==[3,4,5],'same_common_left_shift_and_frequency_error_counterpair_at_three_children')
 margin=min(arb(r['uniform_left_shift_frequency_margin'][0]).lower() for r in robust)
 ck(margin>0,'joint_counterpair_strict_margin')
 out={'scope':'unacquired budget and common signed error-box obstruction; no future nodes or original-root exclusion',
  'program_sha256':sha(Path(__file__)),'independent_source_sha256':sha(HERE/'independent_acquisition.json'),
  'prospective_parameters':{'K_bits':432,'B_bits':448,'h':'1/90','left':26800,'right':580},
  'new_left_nodes':{'first':-26800,'last':-26401,'count':400},
  'signed_cutoff_difference':{'first':first,'last':last,'count':last-first+1,'old_K_bits':424,'new_K_bits':432},
  'Abel_target':st(target),'Abel_omission':st(omit(last)),'preceding_Abel_omission':st(omit(last-1)),
  'left_budget':st(left),'frequency_budget':st(freq),'retained_other_debits':st(inherited),
  'forecast_total_analytic':st(total),'all_historical_nonleft_nonfrequency_debits_retained':True,
  'fixed_K424_nonleft_floor':st(floor),'stage2801_samples':rows,
  'stage2801_source_only_unresolved':[r['n'] for r in rows if r['source_error_alone_straddles_zero']],
  'stage2801_full_box_unresolved':[r['n'] for r in rows if r['complete_fixed_K_box_straddles_zero']],
  'stage2801_source_obstruction_uniform_over_left_shift':[r['n'] for r in rows if r['source_error_straddles_for_every_allowed_left_shift']],
  'joint_shared_left_shift_frequency_counterpair':{'children':[3,4,5],
    'left_shift_absolute_bound':st(er['left'].upper()),'two_common_frequency_errors':ob(-er['source'].lower())+ob(er['source'].lower()),
    'strict_joint_margin':st(margin),'all_other_error_coordinates_at_permitted_midpoint':True,
    'actual_frequency_error_realizability_claimed':False},
  'future_node_acquisition_claimed':False,'Lean_verification_claimed':False,
  'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'future_budget.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k!='stage2801_samples'},indent=2))
if __name__=='__main__':main()
