"""Actual reciprocal-crossing remainder consumer, conditional on the crossing.

This is exact chart arithmetic and directed constants supporting a written
modulus argument. It does not prove actual root crossing or a signed full
original-source chord bound, and does not alter T0, either root equation orN.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=512
P=Path(__file__).resolve();HERE=P.parent;ROOT=HERE.parents[1]
C={}
def ck(v,k):assert v,k;C[k]=C.get(k,0)+1
def ab(v):v=Q(v);return arb(v.numerator)/v.denominator
def outer(v):return [v.lower().str(90,more=True),v.upper().str(90,more=True)]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def cf(v):
    v=Q(v);a=[]
    while v:
        n=v.numerator//v.denominator;a.append(n);v-=n
        if v:v=1/v
    return a
nativepath=ROOT/'r597/native_child.json';n=json.loads(nativepath.read_text())
p=next(x for x in n['centers'] if x['stage']==2803)
r=Q(*map(int,p['r']));q=int(p['q']);qp=int(p['qprev']);al=Q(qp,q)
low,high=[Q(*map(int,x)) for x in n['original_root_band']]
w1=q*q*(r-high);w2=q*q*(r-low)
t2=1/w2-al;t1=1/w1-al;ell=t1-t2;d=w2-w1
ck(q.bit_length()==4793,'unchanged_parent_full_denominator_bits')
ck(Q(1,5)<w1<w2<Q(1,3),'native_w_containing_domain')
ck(t2<3<t1,'containing_reciprocal_tube_crosses_integer_three')
ck(ell==d/(w1*w2),'actual_reciprocal_interval_identity_on_containing_endpoints')
ck(0<ell<1,'containing_tube_ell_less_than_one')
Hnative=max(abs(t1-3),abs(t2-3))
ck(Hnative<=ell,'containing_crossing_H_le_ell')
ck(Hnative<Q(2,3),'entire_native_tube_inside_integer_cusp_modulus_domain')
child=n['fixed_stage2803_fan']['samples']['3']
c3=Q(*map(int,child['center']));q3=int(child['q'])
ck(c3==r-Q(1,q*(3*q+qp)),'same_physical_third_child_cut')
ck(q3==3*q+qp and c3.denominator==q3,'same_full_physical_child_denominator')
wc=q*q*(r-c3)
ck(1/wc-al==3,'physical_child_maps_exactly_to_reciprocal_integer_cut')
# Direct finite continued-fraction transport at retained endpoints. The
# parent finite representation ends1; actual points retain that full prefix.
for x,w,t in [(low,w2,t2),(high,w1,t1)]:
    ax=x-x.numerator//x.denominator;bet=Q(1)
    for k in range(2803):bet*=ax;ax=1/ax-(1/ax).numerator//(1/ax).denominator
    ck(ax==w/(1-al*w),'exact_native_alpha_2803_transport')
    ck(bet==(1-al*w)/q,'exact_native_beta_2802_transport')
    ck(1/ax==t,'native_terminal_Gauss_reciprocal')
    ck(t-t.numerator//t.denominator==(1/ax)-(1/ax).numerator//(1/ax).denominator,'next_Gauss_phase_is_fract_t')
ck(Q(128)*Q(1,3)/Q(1,5)**2==Q(3200,3)<1100,'uniform_native_crossing_coefficient')
ck(w1*w2<1,'log_reciprocal_width_loss_bounded_by_log_one_over_d')
A=arb(29)*arb(10)**4073
prior=arb(n['complete_source_gap_barrier'][0]).union(arb(n['complete_source_gap_barrier'][1]))
ck(prior.lower()>A,'original_gap_barrier_strictly_stronger_than_A')
ck(9586*arb(2).log()<7000,'q_squared_exponent_bound')
logcorrection=arb(1100).log()+7000+(1+A).log()
ck(logcorrection<A/2,'crossing_remainder_superexponential_tail')
ck((1+A).log()<10000,'bounded_log_A_correction')
ck(arb(1100).log()<8,'coefficient_log_bound')
# A few exact actual subintervals test all endpoint order/crossing/tie cases.
for denominator in range(3,32):
  for j in range(denominator+1):
    a=Q(-1,10)+Q(j,denominator)*Q(1,5)
    for k in range(j,denominator+1):
      b=Q(-1,10)+Q(k,denominator)*Q(1,5)
      de=b-a;H=max(abs(a),abs(b))
      if a<=0<=b:
        ck(H<=de,'all_exact_actual_crossing_and_zero_tie_H_le_delta')
      if de:
        for m in (0,1,2):
          partial=de*Q(m,2)
          ck(0<=partial<=de<1,'partial_primitive_actual_mass_domain')
out={
 'scope':'Independent exact/directed support for the conditional ACTUAL crossing remainder bound only',
 'program_sha256':sha(P),'native_input_sha256':sha(nativepath),
 'original_r519_input_sha256':sha(ROOT/'r519/input.json'),
 'native':{'q_bits':q.bit_length(),'q_child_bits':q3.bit_length(),'alpha':outer(ab(al)),'w_containing_band':outer(ab(w1).union(ab(w2))),'t_containing_band':outer(ab(t2).union(ab(t1))),'containing_ell':outer(ab(ell)),'containing_H':outer(ab(Hnative))},
 'uniform_partial_primitive':'For actual t2<t1,ell=t1-t2<1,H=max(|t2-3|,|t1-3|)<2/3, R(s-3)-R(t2-3) is uniformly <=128*H*ell*(1+log(1/ell)); use the increment theorem on each partial interval and monotonicity of x(1+log(1/x)) on(0,1).',
 'weighted_Abel':'T_R=(1/d)*integral Rprime(t-3)/(alpha+t)^3dt, d=integral dt/(alpha+t)^2=w2-w1. Weighted integration by parts bounds|T_R|<=B*w2^3/d=128*H*w2^2/w1*(1+log(1/ell)).',
 'actual_crossing_premise':'If and only if the actual endpoints satisfy t2<=3<=t1 (equivalently original y<=c3<=z), H<=ell=d/(w1*w2). The fact the containing tube crosses3 does not establish this premise.',
 'crossing_conclusion':'Under that actual crossing premise: |T_R|<=128*d*w2/w1^2*(1+log(w1*w2/d))<1100*d*(1+log(1/d)) for native1/5<w1<w2<1/3.',
 'superexponential_conclusion':'Keep A=2.9e4074 and actual Delta. Existing log(1/Delta)>A and q<2^4793 implyd=q^2*Delta<exp(-A+7000). Since x(1+log(1/x)) increases on(0,1), the conditional remainder is<exp(-A/2). No exponential of the enormousA was numerically evaluated.',
 'log_exponent_correction':outer(logcorrection),
 'j_zero_validity':'In the defined family f_j(t)=beta[j-1](fract(t))*W(alpha_j(fract(t))), j0 gives beta[-1]=1,alpha0=identity and hencef0=W(fract(t)). At the native parent chart, alpha_2803=w/(1-alpha*w)=1/t and beta_2802=(1-alpha*w)/q. The exact Wilton FE W(1/t)=log(t)-(1/t)*W(fract(t)) supplies this phase after extracting one more Gauss term.',
 'remaining_source_obligation':'The above chart/FE proves the phase correspondence, not the complete originalF weighted coefficient/sign/Green transport or that both fixedT0 equations produceT0 with no other terms. Main signed cusp derivative, finite prefix terms and physical transport remain; no claim forj>0 or full signed chord is made.',
 'ties':'Actual t2=3 or t1=3 are allowed by continuous cusp primitive extension andH<=ell; equal roots are excluded by the originaly<z premise.',
 'original_fixed_T0_root_equations_modified':False,'literal_N_modified':False,'actual_root_crossing_established':False,'original_pair_excluded':False,'Lean_verified':False,'verified_metric_delta':0,
 'assertions':C,'total_assertions':sum(C.values())
}
(HERE/'crossing_consumer.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'assertions':out['total_assertions'],'native':out['native'],'log_exponent_correction':out['log_exponent_correction']},indent=2))
