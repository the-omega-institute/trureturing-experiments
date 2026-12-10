"""Complete coupled reciprocal descent at the same original fixed level.

Directed supporting arithmetic does not certify the infinite analytic suppliers.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
import sympy as sy
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
FIXED='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
def ck(v,k):assert v,k;COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=120):return v.str(n,more=True)

def main():
 vv,HH=sy.symbols('v H',positive=True);di=1+HH*vv;tt=vv/di
 mm,ll,hh,ee,pu,pv,pzero,gg,i1,i2,a1,a2=sy.symbols('M lambda h e phi_u phi_v phi_0 g I1 I2 A1 A2')
 base=mm+ll*tt+hh+ee
 phi_u=pzero+gg+pv/vv**3-6*a2+2*a1/vv
 outer=tt**3*phi_u-6*i2+2*tt*i1
 knew=di**3*base-vv**3*(pzero+gg)+6*vv**3*a2-2*vv**2*a1+6*di**3*i2-2*vv*di**2*i1
 ck(sy.cancel(di**3*(base-outer)-knew+pv)==0,'full_cubic_Mobius_source_identity')
 for slot in [a1,a2,i1,i2]:
  ck(sy.diff(knew,slot)!=0,'every_complete_Volterra_integral_matters')
 ck(sy.cancel(sy.diff(di**3*(base-outer),pv)+1)==0,'literal_returned_source_coefficient_minus_one')
 ctx.prec=60000
 inp,sm,native,phy,src,band=[read(p) for p in ['r519/input.json','r519/smooth.json','r611/native_child.json','r558/joint_supplier.json','r630/refined_source.json','r630/fixed_seventh_level.json']]
 ck(sha(ROOT/'r519/input.json')==src['input_sha256']==FIXED,'same_original_input')
 ck(band['source_sha256']==sha(ROOT/'r630/refined_source.json'),'actual_previous_band_source_binding')
 ck(band['program_sha256']==src['program_sha256']==sha(ROOT/'r630/refine_x7.py'),'actual_previous_source_producer_binding')
 c=native['centers'][-1];q,q0=int(c['q']),int(c['qprev']);U=int(Q(*map(int,c['r']))*q);V=(U*q0+1)//q
 B,P=5*q+q0,5*U+V;theta=Q(q,B);alpha=Q(P,B);r0=7-theta
 D7,P7=34*q+7*q0,34*U+7*V
 ck(V*q-U*q0==1 and P7*B-P*D7==1,'original_and_next_chart_determinants')
 ell,r=Q('0.30882193407287'),Q('0.46306108735837')
 ck(arb(band['reciprocal_beta_strip'][0])>7+ab(ell) and arb(band['reciprocal_beta_strip'][1])<7+ab(r),'safe_outward_beta_band')
 ck(Q(3,10)<ell<r<Q(1,2),'strict_compact_cell_domain')
 amin,R=1/(r0+r),1/(r0+ell)
 ck(Q(1,8)<amin<R<Q(1,4),'normalized_original_positive_band')
 Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);C=arb.pi()**2/48
 cc=1-(2*arb.pi()).log()+arb.const_euler();delta0=5*arb(B)/Y;lam0=arb(B)*(Y-2-arb(B).log())
 ck(C<arb(1)/4 and delta0<arb(1)/4,'original_complete_operator_and_smooth_constants')
 ck(cc+arb(4).log()-1>0,'original_h_increasing_on_complete_segment')
 ck(ab(ell).log()+1-cc-ab(ell)>-1,'returned_gsec_at_least_minus_one')
 ck(8*C*ab(r)**2<1,'complete_returned_K_at_least_minus_one')
 coeff=1+ab(r0/r)
 bound=coeff*(lam0-delta0-8*C*ab(R)**2)-2*ab(r/ell**2)-1-ab(r*r*R*R)/(2*arb(B)**2)
 ck(bound>arb('2.79e4088'),'new_same_cell_gap_threshold')
 ck(bound>arb('8.00431490115612e4087'),'strict_gain_over_previous_complete_gap')
 # Rational controls verify exact coefficient monotonicity and physical charts.
 for i in range(1,33):
  x=ell+(r-ell)*Q(i,34)
  for j in range(i+1,34):
   y=ell+(r-ell)*Q(j,34);a=1/(r0+y);b=1/(r0+x)
   f=y*b/(x*x*a*a)
   ck(f>1+r0/r,'exact_joint_coefficient_control')
   vx,vy=1/y,1/x;w=lambda v:(7*v+1)/(34*v+5)
   X=lambda ww:(U+V*ww)/(q+q0*ww)
   xx,yy=X(w(vx)),X(w(vy));gap=yy-xx
   ck(gap>0 and vy-vx==B*B*gap/(a*b*x*y),'literal_physical_return_gap')
   ck(Q(B*B)*(xx-alpha)==a and Q(B*B)*(yy-alpha)==b,'actual_same_endpoints_after_double_reciprocal')
   # If N=ceil(1/(2 gap)), the complete two-ended Bernoulli tail at N
   # is abxy/(4 B² N gap), bounded using N gap>=1/2.
   n=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
   ck(Q(1,2)<=n*gap<1,'literal_original_ceil_cutoff')
   tail=a*b*x*y/(4*B*B*n*gap)
   ck(tail<=r*r*R*R/(2*B*B),'complete_original_N_return_tail')
   ck(a*b*(1+x**3)/(4*B*B*n*gap)<=R*R*(1+r**3)/(2*B*B),'both_full_tails_in_correlated_return')
 vl,vh=1/r,1/ell
 ck(Q(2)<vl<Q(3)<vh<Q(4),'exhaustive_next_integer_alternatives')
 D,p=3*D7+B,3*P7+P;x3=Q(p,D);qinv=D-D7
 ck(D==107*q+22*q0 and p==107*U+22*V and x3==(U+V*Q(22,107))/(q+q0*Q(22,107)),'full_actual_parent_map')
 ck((p*qinv)%D==1 and 0<qinv<D,'actual_parent_modular_inverse')
 eta=Q(D7,D)
 for v in [vl,Q(5,2),Q(3),Q(31,10),vh]:
  xx=Q(P7*v+P,D7*v+B)
  ck(D*D*(xx-x3)==(v-3)/(1+eta*(v-3)),'exact_new_parent_distance_transport')
  if v!=3:
   ss=D*D*(xx-x3)
   ck(Q(qinv,D)+1/ss==1+1/(v-3),'actual_inverse_and_both_return_orientations')
 yc=Q(int(inp['y_num']),int(inp['y_den']));dd=ab(x3-yc);dist=abs(dd)
 scale=arb(10)**sm['smooth_floor_places'];ck(sm['smooth_floor_places']==4037,'original_4037_place_smooth_floor')
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 errors=src['error_components'];ck(len(errors)==14 and all(arb(v)>0 for v in errors.values()),'all_fourteen_nonzero_analytic_debits')
 analytic=sum((arb(v).upper() for v in errors.values()),arb(0));source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
 transport=dist*(arb(31)/2-dist.log());level=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
 coord=arb(sm['original_window_coordinate'])+Y*dd
 ck(-1<coord<1,'actual_parent_inside_original_physical_window')
 ck(level.contains(0),'actual_parent_sign_remains_unresolved')
 source_only=smooth-arb(src['finite_grid'])+Y*dd+arb(0,green)+arb(0,transport.upper())+arb(0,arb(errors['source']).upper())
 ck(source_only.contains(0),'source_debit_alone_prevents_parent_sign_separation')
 # Universal two-sided original-parent identity, retaining both weighted errors.
 dlt=5*arb(D)/Y;ld=arb(D)*(Y-2-arb(D).log())
 Up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
 Kp=-2*arb(D).log()+cc+arb(2).log()+dlt+1
 parentlog=Up+(2*arb(D)).log()-(Up+Kp).log()
 ck(dlt<arb(1)/4 and Up+Kp>1,'complete_parent_common_level_domain')
 ck(arb('8.00431490115612e4087')>2*arb(D).log()+arb(4).log(),'original_gap_implies_new_parent_rho_lt_quarter')
 ck(parentlog>arb('3.81e4088'),'actual_parent_negative_level_window')
 # Coefficient identity for the full cubic Mobius source return is exact.
 for v in [Q(11,5),Q(5,2),Q(3),Q(16,5)]:
  d=r0*v+1;t=v/d
  ck(d**3*t**3/v**3==1,'returned_literal_Phi_coefficient_one')
 out={'scope':'conditional complete same-cell return and next actual-parent alternatives; original pair exclusion unproved',
 'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
 'supplier_sha256':{s:sha(ROOT/s) for s in ['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r628/integer_cell_return.json','r630/refined_source.json','r630/fixed_seventh_level.json']},
 'residual_u_band':[str(ell),str(r)],'returned_v_band':[st(ab(vl).lower()),st(ab(vh).upper())],
 'leading_gap_coefficient':st(coeff),'original_lambda0':st(lam0),
 'same_cell_gap_log_lower':st(bound.lower()),'gain_over_r627':st(bound/arb('8.00431490115612e4087')),
 'actual_parent_w':'22/107','parent_physical_denominator_digits':len(str(D)),
 'parent_original_H_denominator_digits':len(str(((1000*x3+1)/(2001*x3+2)).denominator)),
 'actual_parent_level':st(level),'actual_parent_level_bounds':[st(level.lower()),st(level.upper())],
 'source_debit_only_parent_interval':st(source_only),'parent_transport_allowance':st(transport),'complete_Green_allowance':st(green),
 'parent_straddle_gap_log_lower':st(Up.lower()),'parent_negative_level_log_inverse_lower':st(parentlog.lower()),
 'parent_modular_inverse':'73*q+15*q0','parent_eta':st(ab(eta)),
 'same_cells_unresolved':['(2,3)','(3,4)'],'integer_endpoint_case_unresolved':True,
 'literal_N_changed':False,'fixed_T0_changed':False,'all_fourteen_allowances_retained':True,
 'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
 'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'same_cell_descent.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ['leading_gap_coefficient','same_cell_gap_log_lower','gain_over_r627','returned_v_band','parent_physical_denominator_digits','parent_original_H_denominator_digits','actual_parent_level_bounds','parent_negative_level_log_inverse_lower','total_assertions']},indent=2))
if __name__=='__main__':main()
