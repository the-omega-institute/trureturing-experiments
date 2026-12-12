"""Compare sealed directed implementations and their complete physical consumers."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=60000
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((HERE/p).read_text())
count=0
def ck(v,k):
    global count
    assert v,k
    count+=1
main,review=rd('left1088.json'),rd('review/left1088_review.json')
ck(sha(HERE/'review/left1088_review.py')=='2209bb32d681a3ed309a22df0aadb57dbd471a27c82b20e0f5d14657b0bdbf32','independent_code_seal')
ck(sha(HERE/'review/left1088_review.json')=='636ff89934178a4e6ed8074da88804114c039a6692e7ee9687e287654b7d87c3','independent_result_seal')
for doc,p in [(main,'left1088.py'),(review,'review/left1088_review.py')]:
    ck(sha(HERE/p)==doc['program_sha256'],'own_program_identity')
    for rel,digest in doc['dependency_sha256'].items():
        ck(sha(HERE.parent/rel)==digest,'direct_dependency_identity')
for k in ['new_node_count','last_head_j','first_strict_remaining_j','cumulative_head_terms',
          'spacing','weight','literal_N','gap_barrier_retained','all_twenty_original_components']:
    ck(main[k]==review[k],'same_literal_'+k)
ck(main['last_head_j']==-124324 and main['first_strict_remaining_j']==-124325,'actual_acquired_and_strict_endpoints')
for p,r in zip(main['nodes'],review['nodes'],strict=True):
    ck(p['j']==r['j'] and p['coordinate']==r['coordinate'] and p['weight']==r['weight'],'same_fresh_physical_node')
    ck(arb(p['value']).contains(arb(r['value'])),'independent_finite_source_node_contained')
ck(arb(main['fresh_signed_head']).contains(arb(review['fresh_signed_head'])),
   'independent_fresh_head_contained')
# Each cumulative head encloses the same inherited uncertain input. Decimal
# radius rounding can enlarge either enclosure independently; inclusion of
# one rounded cumulative ball in the other is not a mathematical obligation.
ck(arb(main['signed_head']).overlaps(arb(review['signed_head'])), 'cumulative_uncertain_heads_overlap')
ck(abs(arb(main['signed_head']).mid()-arb(review['signed_head']).mid())<arb('1e-899'),
   'cumulative_head_midpoint_rounding_bounded')
for p,r in [('selected_complete_remainder','complete_strict_remainder'),
            ('global_finite_cubic_cap','complete_global_cubic_cap'),('new_composite_radius','complete_composite_radius')]:
    ck(arb(main[p]).overlaps(arb(review[r])),'complete_infinite_radius_agrees')
diffs=[]
for i,(p,r) in enumerate(zip(main['complete_parent_level_bounds'],review['complete_parent_level_bounds'],strict=True)):
    ck(arb(p)<arb(r) if i==0 else arb(r)<arb(p),'direct_parent_endpoint_inside_ball')
    delta=abs(arb(p)-arb(r));diffs.append(delta)
    ck(delta<arb('3e-305'),'parent_endpoint_rounding_difference')
mp={row['v']:row for row in main['anchor_rows']};rp={row['v']:row for row in review['anchor_rows']}
common=[v for v in mp if v in rp]
ck({'253/500','20/39','21/41'}.issubset(common),'required_common_anchors')
for v in common:
    p,r=mp[v],rp[v]
    for k in ['physical_denominator','Hphys_denominator']:
        ck(p[k]==r[k],'same_full_denominator')
    for k in ['window_coordinate','physical_displacement']:
        ck(arb(p[k]).overlaps(arb(r[k])),'same_anchor_in_original_W')
    ck(arb(p['LEFT_only_best_upper']).overlaps(arb(r['LEFT_remainder_only_best_upper'])),'same_individual_supplier_stopping_floor')
    ck(arb(p['uniform_right_lower'])<arb(r['uniform_right_lower']),'main_positive_lower_conservative')
    ck(arb(p['uniform_left_upper'])>arb(r['uniform_left_upper']),'main_negative_upper_conservative')
for rows in [mp,rp]:
    ck(arb(rows['253/500']['uniform_right_lower'])>0,'requested_positive')
    ck(arb(rows['20/39']['uniform_left_upper'])<0,'requested_negative')
    ck(arb(rows['21/41']['uniform_left_upper'])>0,'later_anchor_certificate_inconclusive')
ck(arb(mp['21/41']['LEFT_only_best_upper'])>0,'LEFT_only_later_anchor_obstruction')
ck(Q(20,39)-Q(253,500)==Q(133,19500),'exact_requested_width')
ck(arb(main['global_finite_cubic_cap'])<arb(main['direct_interval_cap']),'global_cubic_wins_at_actual_endpoint')
# Independent finite-cutoff crossover: both complete caps are evaluated BEFORE
# further node acquisition. The ratio increases as the endpoint moves left.
root=HERE.parent
rdroot=lambda p:json.loads((root/p).read_text())
ab=lambda q:arb(Q(q).numerator)/Q(q).denominator
inp=rdroot('r519/input.json');old=rdroot('r749/left512.json')
legacy=rdroot('r737/signed_composite_left.json')
K,L=2**488,2**496;S=int(inp['S']);h=w=arb(1)/360
budgets=legacy['prefix_budgets']
mu=ab(Q(1,6*S*S));a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
c2=ab(budgets[str(L)]['C2'])
c3=ab(Q(budgets[str(K)]['C3'])+Q(budgets[str(L)]['C3']))
D=mu*(L*(L+1)-K*(K+1))/4+c2*L+abs(a)*c3/6
alpha=mu*(3*h).expm1()/(2*D*h.expm1())
beta=c2*(3*h).expm1()/(arb(1).exp()*D*(2*h).expm1())
gamma=abs(a)*c3/(6*D)
ck(alpha>0 and beta>=0 and 0<gamma<1,'crossover_coefficient_domain')
critical=(beta+(beta*beta+4*(1-gamma)*alpha).sqrt())/(2*(1-gamma))
Told=arb(old['T']);crossing=(Told/critical).log()/h
ck(233<crossing<234,'continuous_crossover_location')
ratios={}
for k in (233,234,576):
    t=Told*(-h*k).exp();ratio=alpha/t**2+beta/t+gamma
    ck(ratio<1 if k==233 else ratio>1,'neighboring_grid_crossover')
    ratios[str(k)]=ratio.str(180,more=True)
# Rebuild additional original anchors from the main complete parent endpoints.
phy,sm,native=map(rdroot,['r558/joint_supplier.json','r519/smooth.json','r611/native_child.json'])
yc=Q(int(inp['y_num']),int(inp['y_den']));cc=native['centers'][-1]
q,q0=int(cc['q']),int(cc['qprev']);u0=Q(*map(int,cc['r']))*q
ck(u0.denominator==1,'extra_anchor_integer_chart_numerator')
u0=int(u0);u1,rem=divmod(u0*q0+1,q)
DD,EE=166884076*q+34305871*q0,2768313*q+569074*q0
PP,RR=166884076*u0+34305871*u1,2768313*u0+569074*u1
ck(rem==0 and PP*EE-RR*DD==-1 and DD>0 and EE>0,'extra_anchor_original_chart')
x=lambda v:(PP*Q(v)+RR)/(DD*Q(v)+EE)
x0=x(1);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
m,M=Y-1-5/Y,Y+1+5/Y;eps=arb('1e-300');sc=arb(sm['original_window_coordinate'])
ck(arb(1)/2-m<eps.log(),'extra_anchor_uniform_exterior_cost')
lo0,hi0=map(arb,main['complete_parent_level_bounds'])
extra=[]
for v in map(Q,['81/160','2531/5000','1013/2000','101/197','81/158','61/119']):
    point=x(v);delta=point-x0;ds=ab(delta)
    ck(delta==(1-v)/((DD*v+EE)*(DD+EE))>0,'extra_anchor_full_displacement')
    omega=ds*(arb(3)/2-ds.log());coord=sc+Y*ab(point-yc)
    ck(0<ds<arb(1)/2 and -1<coord<1,'extra_anchor_same_W')
    lo=(lo0.lower()+m*ds-omega-eps).lower()
    hi=(hi0.upper()+M*ds+omega+eps).upper()
    arg=(1000*point+1)/(2001*point+2)
    ck(point.denominator==DD*v.numerator+EE*v.denominator,'extra_anchor_full_reduced_denominator')
    extra.append({'v':str(v),'uniform_right_lower':lo.str(180,more=True),
                  'uniform_left_upper':hi.str(180,more=True),
                  'window_coordinate':coord.str(180,more=True),
                  'physical_displacement':ds.str(180,more=True),
                  'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator)})
em={v['v']:v for v in extra}
ck(arb(em['81/160']['uniform_right_lower'])>0,'stronger_uniform_positive')
ck(Q(20,39)-Q(81,160)==Q(41,6240),'stronger_exact_conditional_width')
# Prospective RIGHT32 cap. No unacquired node is evaluated or assigned a sign.
oldright=rdroot('r735/signed_composite_right.json')
ck(oldright['last_head_j']==-120710 and oldright['first_strict_remaining_j']==-120709,
   'actual_RIGHT96_endpoint_and_first_omitted')
n0=K+1
DDright=ab(budgets[str(L)]['C2'])+mu*(L-K)/2+abs(a)*ab(budgets[str(L)]['C3'])/(3*n0)
future=[]
for k in (0,16,32,64):
    j=-120710+k;t=(j*h).exp();first=t*h.exp()
    qq=(3*h-n0*first*h.expm1()).exp()
    ck(n0*t>3 and 0<qq<1,'prospective_complete_right_domain')
    integ=w/h*DDright*(-n0*t).exp()*(t*t+2*t/n0+2/arb(n0)**2)
    geom=w*DDright*n0*first**3*(-n0*first).exp()/(1-qq)
    radius=min(integ.upper(),geom.upper())
    if k==0:ck(arb(oldright['selected_complete_remainder']).contains(radius),'saved_complete_RIGHT96_cap')
    future.append({'fresh_nodes':k,'last_new_j':j,'first_strict_remaining_j':j+1,
                   'complete_cap':radius.str(180,more=True),'nodes_acquired':False,
                   'future_anchor_sign_certified':False})
rightcap=arb(oldright['selected_complete_remainder']).upper()
for row in extra:
    # This conservative main-ball floor is supplementary; the review program
    # separately rebuilds individual-source floors from all raw constituents.
    row['RIGHT96_only_parent_ball_best_upper']=(arb(row['uniform_left_upper'])-2*rightcap).str(180,more=True)
ck(arb(em['81/158']['RIGHT96_only_parent_ball_best_upper'])<0,'RIGHT96_only_target_not_excluded')
ext=rd('review/anchor_right32.json')
ck(sha(HERE/'review/anchor_right32.py')=='09d673193da353a1ef38d6471fda47d12b65d6aeeb255909fdb51bf93d53e453','independent_extension_code_seal')
ck(sha(HERE/'review/anchor_right32.json')=='a999a7c167ba445909fee39ad4a1186eb1d8454366815d48edc034bc85900f20','independent_extension_result_seal')
ck(ext['independent_LEFT1088_result_sha256']==sha(HERE/'review/left1088_review.json'),'extension_uses_sealed_independent_parent')
for rel,digest in ext['dependency_sha256'].items():
    ck(sha(root/rel)==digest,'independent_extension_input_identity')
ep={row['v']:row for row in ext['anchor_rows']}
for row in extra:
    other=ep[row['v']]
    for key in ['physical_denominator','Hphys_denominator']:
        ck(row[key]==other[key],'additional_full_denominators_agree')
    ck(arb(row['window_coordinate']).overlaps(arb(other['window_coordinate'])),'additional_same_original_window')
    ck(arb(row['uniform_right_lower'])<arb(other['uniform_right_lower']),'additional_main_lower_conservative')
    ck(arb(row['uniform_left_upper'])>arb(other['uniform_left_upper']),'additional_main_upper_conservative')
    ck(abs(arb(row['RIGHT96_only_parent_ball_best_upper'])-arb(other['RIGHT96_only_best_upper']))<arb('3e-305'),'additional_individual_RIGHT96_floor_agrees')
    row['LEFT_only_parent_ball_best_upper']=(arb(row['uniform_left_upper'])-2*arb(main['selected_complete_remainder'])).str(180,more=True)
ck(arb(em['81/158']['LEFT_only_parent_ball_best_upper'])>0,'LEFT_only_target_obstruction')
ck(arb(ep['81/160']['uniform_right_lower'])>0,'independent_stronger_positive')
ck(arb(ep['20/39']['uniform_left_upper'])<0,'independent_requested_negative')
ck(arb(ep['21/41']['RIGHT96_only_best_upper'])>0,'RIGHT96_only_later_anchor_obstruction')
ck(ext['prospective_fresh_count']==32 and ext['prospective_fresh_j']==[-120709,-120678]
   and ext['prospective_first_strict_remaining_j']==-120677,'same_prospective_complete_RIGHT32_grid')
ck(arb(future[2]['complete_cap']).overlaps(arb(ext['prospective_complete_radius'])),'independent_prospective_complete_RIGHT32_cap_agrees')
ck(ext['prospective_node_values_acquired'] is False and ext['future_sign_certified'] is False,'no_unacquired_values_or_sign_claim')
ck(sha(HERE/'review/original_prefix_checks.py')=='a2df159f5b6a41f98912d6569dd10baafef477c25fa5cdd549384bab3c966e74','finite_prefix_code_seal')
ck(sha(HERE/'review/original_prefix_checks.json')=='595544df2560099406f6346b14eb81196801ceadf7fafbeff7456e5aa45f1cde','finite_prefix_result_seal')
mean=ext['uncentered_mean_counterexample']
ck(mean['claimed_D4']==0 and arb(mean['nonzero_error_at_t1'])>0
   and arb(mean['nonzero_error_at_t1'])<ab(Q(mean['corrected_mean_D4'])),'uncentered_mean_remainder_regression')
out={'program_sha256':sha(Path(__file__)),'main_sha256':sha(HERE/'left1088.json'),
     'independent_code_sha256':sha(HERE/'review/left1088_review.py'),
     'independent_result_sha256':sha(HERE/'review/left1088_review.json'),
     'common_anchors':common,'maximum_parent_endpoint_difference':max(diffs).str(180,more=True),
     'requested_conditional_width':'133/19500','stronger_conditional_width':'41/6240',
     'crossover_after_LEFT512':{'continuous_node_count':crossing.str(180,more=True),
                              'first_cubic_winner_extra_nodes':234,'ratios':ratios},
     'extra_anchor_rows':extra,'prospective_RIGHT_only':future,
     'extension_code_sha256':sha(HERE/'review/anchor_right32.py'),
     'extension_result_sha256':sha(HERE/'review/anchor_right32.json'),
     'checks':count,'Lean_acceptance_claimed':False,'original_pair_excluded':False}
(HERE/'compare_left1088.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',count,'WIDTH',out['stronger_conditional_width'],'MAX_PARENT_DIFF',max(diffs).str(30))
for row in extra:print(row['v'],arb(row['uniform_right_lower']).str(25),arb(row['uniform_left_upper']).str(25))
