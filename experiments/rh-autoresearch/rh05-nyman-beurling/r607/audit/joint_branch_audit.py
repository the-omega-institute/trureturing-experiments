"""Exact physical-chart orientation and conditional old-source fan audit.

No new source nodes or R607 owner/reviewer outputs are read. This does not
prove the analytic-source/transport suppliers or any original-root exclusion.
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
def ck(x,k):assert x,k;COUNT[k]+=1
def b(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(150,more=True)
def ob(x):return [st(x.lower()),st(x.upper())]
def main():
 ctx.prec=22000
 inp=read(ROOT/'r519/input.json');src=read(ROOT/'r606/refined_source.json');phy=read(ROOT/'r606/native_child.json');sm=read(ROOT/'r519/smooth.json')
 ck(sha(ROOT/'r519/input.json')==src['input_sha256']==phy['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_same_input')
 ck(src['program_sha256']==sha(ROOT/'r606/refine_source.py') and phy['program_sha256']==sha(ROOT/'r606/native_child.py'),'settled_prior_producers')
 c=phy['centers'][-1];r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);integer=int(inp['chart_integer'])
 p=(r-integer).numerator
 ck((c['stage'],c['epsilon'],r.denominator)==(2818,1,q),'actual_even_full_physical_center')
 # Solve pprev*q-p*qprev=1, including the original integer part only after.
 pp=(1+p*qp)//q
 ck(pp*q-p*qp==1,'actual_parent_continuant_determinant')
 alpha=Q(qp,q)
 for n in range(1,1001):
  qn=n*q+qp;child=r+Q(1,q*qn);cp=n*p+pp
  ck(child==integer+Q(cp,qn) and child.denominator==qn,'exact_full_child_denominator')
  ck(p*qn-cp*q==-1,'odd_child_determinant')
  u=q*q*(child-r)
  ck(1/u-alpha==n,'literal_reciprocal_child_index')
  nextchild=r+Q(1,q*((n+1)*q+qp))
  ck(r<nextchild<child,'all_child_intervals_oriented_down_toward_parent')
  # Child odd half-open cylinder has these two exact endpoints.
  nxt=integer+Q(cp+p,qn+q)
  ck(nxt==nextchild and nxt.denominator==qn+q,'complete_child_cylinder_endpoint')
  if n>=4:ck(r<child<=r+Q(1,q*(4*q+qp)),'infinite_tail_segment_finite_controls')
 er={k:arb(v) for k,v in src['error_components'].items()};finite=arb(src['finite_grid'])
 source=(finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']));c4=r+Q(1,q*(4*q+qp));hm=max(abs(r-yc),abs(c4-yc))
 ck(Y>0 and 0<b(hm)<1,'positive_affine_and_increasing_modulus')
 for x in (r,c4):ck(abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1,'whole_convex_segment_inside_supplier_domain')
 # Y is positive, so affine maximum is at c4. E'(h)=14.5-log h>0 on h<1.
 E=b(hm)*(arb(31)/2-b(hm).log());uniform_upper=(Fa+Y*b(c4-yc)).upper()+E.upper()
 ck(uniform_upper<0,'uniform_negative_on_entire_tail_child_cylinders')
 lo,hi=(Q(*map(int,v)) for v in phy['original_root_band'])
 ck(c4<lo<hi,'prior_complete_root_band_disjoint_tail_cylinders')
 # Shared-source cancellation, exact rational controls. Independent values
 # of a common anchor are not supplied to the two equations.
 for shift in range(-9,10):
  for yy,zz in ((Q(1,3),Q(5,7)),(Q(-2),Q(7,4)),(Q(1,100),Q(1,99))):
   aa=Q(shift,7);slope=Q(101,3);Ry=-aa-slope*yy;Rz=-aa-slope*zz
   ck(slope*(zz-yy)+Rz-Ry==0,'common_anchor_cancels_in_actual_chord')
 # A concrete interval-box diagnostic for unbounded negative-orientation fans.
 # It is NOT a physical source counterexample. Fixed Y and F, unbounded qn
 # make the log(qn) slope allowance cross p*=1+log(2|D|).
 toy=[];ctx.prec=2048
 for power in (1000,2000,4000):
  Qn=arb(2)**power;Ytoy=arb(100);Dtoy=-Qn**3
  C=(2*arb.pi()).log()-arb.const_euler()-1;R=16+Qn.log()
  pmin=-Qn*(Ytoy+R)-C;pmax=-Qn*(Ytoy-R)-C;pstar=1+(2*(-Dtoy)).log()
  ck(pmin<pstar<pmax,'unbounded_negative_fan_slope_box_allows_middle_slab')
  xi=-Dtoy*(1-pstar).exp();ck(xi.contains(arb(1)/2),'middle_slab_box_witness_half')
  toy.append({'q_bits':power+1,'pstar':ob(pstar),'slope_lower':ob(pmin),'slope_upper':ob(pmax),'slab_value':ob(xi)})
 # A containing band upper-bounds separation. There is no positive lower bound:
 # every 1/m subgap occurs inside the same band.
 for m in range(2,102):
  yy=lo+(hi-lo)/4;zz=yy+(hi-lo)/(2*m)
  ck(lo<yy<zz<hi and zz-yy<(hi-lo)/m,'arbitrarily_small_gap_inside_same_containing_band')
 out={'scope':'exact old-source orientation/common-anchor audit; no R607 owner outputs or source acquisition; not Lean',
  'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
  'prior_source_sha256':sha(ROOT/'r606/refined_source.json'),'prior_physical_sha256':sha(ROOT/'r606/native_child.json'),
  'r607_owner_outputs_read':False,'r607_independent_acquisition_outputs_read':False,
  'actual_stage':2818,'actual_parent_orientation':1,'all_first_children_orientation':-1,
  'full_child_denominator':'n*q+qprev','physical_child':'r+1/(q*(n*q+qprev))',
  'reciprocal_phase':'u=q^2*(x-r), t=1/u-qprev/q, t(c_n)=n',
  'prior_uniform_tail_height_upper':ob(uniform_upper),'all_n_ge4_actual_child_cylinders_have_negative_height_conditional':True,
  'first_fan_coefficient_slab_for_all_n_certified':False,'unbounded_slope_box_counterexample_is_physical':False,
  'unbounded_slope_box_controls':toy,
  'source_correction_sign':'add h*sum(new_left_nodes) to source finite; subtract same correction from F anchor',
  'gap_barrier':'log(1/Delta)>=q*(Y-14-Pj)-3/2-3*M under complete same-pair secant supplier',
  'missing_suppliers':['actual Bernoulli source realization and convergence','Green/physical anchor and pairwise transport','complete source secant estimate with literal N','uniform actual-pair signed remainder sufficient to exclude distinct roots'],
  'both_original_fixed_T0_equations_literal_N_retained':True,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,
  'Lean_verification_claimed':False,'verified_metric_delta':0,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'joint_branch_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('unbounded_slope_box_controls','missing_suppliers')},indent=2))
if __name__=='__main__':main()
