"""Independent reassembly of the complete original-source x7 consumer.

The full grid is the owner's directed acquisition. Independent exact algebra,
scalar samples and 62 independently acquired frequency rows audit that input.
Infinite source/physical/smooth suppliers remain conditional, and no Lean
acceptance or general original-pair exclusion is asserted.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from importlib.util import spec_from_file_location,module_from_spec
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
 assert v,k
 COUNT[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
def ab(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def st(x,n=160):return x.str(n,more=True)
def load(n,p):
 s=spec_from_file_location(n,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m
ctx.prec=4096
inp=rd('r519/input.json');old=rd('r629/refined_source.json');inc=rd('r630/source_increment.json');base=rd('r630/precise_base.json')
ck(sha('r519/input.json')==old['input_sha256']==inc['input_sha256']==base['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','unchanged_original_input')
ck(inc['program_sha256']==sha('r630/refine_x7.py') and base['program_sha256']==sha('r630/recover_carrier.py'),'owner_producer_binding')
ck(inc['old_source_sha256']==sha('r629/refined_source.json'),'source_increment_prior_binding')
ck(inc['evaluator_sha256']==sha('r501/flattened_laplace.py') and inc['discrepancy_sha256']==sha('r563/denominator_discrepancy.py'),'mathematical_evaluator_binding')
ck((base['K_bits'],base['left'],base['right'],base['h'],base['bits'])==(368,22804,562,'1/90',1536),'literal_fresh_base_grid')
# The blocks form one exact partition, each evaluated once.
blocks=[]
for path,digest in base['block_sha256'].items():
 p='r630/'+path;d=rd(p)
 ck(sha(p)==digest,'every_complete_base_block_hash')
 ck(d['program_sha256']==base['program_sha256'] and d['input_sha256']==base['input_sha256'],'each_block_same_source_input')
 ck((d['K_bits'],d['h'],d['bits'])==(368,'1/90',1536),'each_block_same_functional')
 ck(d['nodes']==d['last']-d['first']+1,'each_block_exact_node_count')
 ck(arb(d['sum']).rad()>=arb(d['arithmetic_radius']),'each_block_arithmetic_radius_retained')
 blocks.append(d)
blocks.sort(key=lambda d:d['first'])
ck(len(blocks)==46 and blocks[0]['first']==-22804 and blocks[-1]['last']==562,'base_original_endpoints_and_blocks')
ck(sum(d['nodes'] for d in blocks)==23367,'all_23367_original_base_nodes')
ck(all(a['last']+1==b['first'] for a,b in zip(blocks,blocks[1:])),'base_no_overlap_or_missing_node')
fresh=sum((arb(d['sum']) for d in blocks),arb(0))
ck(arb(base['finite_approx']).contains(fresh),'fresh_base_reconstructed_from_blocks')
ck(arb(rd('r519/review/source704.json')['finite_approx']).contains(fresh),'same_original_base_inside_previous_carrier')
ck(fresh.rad()<arb('2e-349'),'fresh_base_measured_radius')
samples=rd('r630/review/base_sample_audit.json')
ck(samples['scalar_program_sha256']==sha('r501/review/scalar_flatten.py') and samples['paired_program_sha256']==base['program_sha256'],'independent_sample_binding')
for row in samples['samples']:
 block=next(d for d in blocks if d['first']==row['block_first'])
 sample=next(d for d in block['samples'] if d['j']==row['j'])
 independent=arb(row['independent_scalar']);actual=arb(sample['weighted_value'])
 ck(independent.overlaps(actual) and abs(independent-actual)<arb('1e-320'),'all_eight_independent_scalar_block_samples')
# Reconstruct the baseline by replacing its one original base component;
# no subtraction of an interval with lost decimal center is used.
d={n:rd(f'r{n}/refined_source.json') for n in [593,594,595,596,597,601,602,603,604,605,606,607,608,609,610,611,619,626,629]}
raw=rd('r586/precise_grid.json');p573=rd('r573/incremental_source.json')
parts=[fresh,arb(p573['parts']['old_right'])/90,
 arb(d[604]['repaired_r573_new_left']),arb(d[603]['repaired_r587_extension']),
 arb(d[604]['repaired_r591_correction']),arb(d[602]['repaired_r588_correction']),
 arb(0,arb(raw['omitted_grid_difference_radius']).upper()),arb(d[606]['repaired_overlap'])]
parts += [arb(d[n]['correction']) for n in [593,594,595,596,601,602,603,604,605]]
parts += [arb(v) for v in d[597]['replacement_corrections'].values()]
finite=sum(parts,arb(0))
ck(arb(d[606]['reconstructed_old_finite_grid']).contains(finite),'pre606_component_reconstruction')
for n in [606,607,608,609,610,611,619,626,629]:
 finite+=arb(d[n]['correction'])
 ck(arb(d[n]['finite_grid']).contains(finite),'each_retained_finite_increment_matches')
# Exact new acquisition ranges begin immediately after the last acquired
# same-frequency-difference endpoint in r626.
hist=[('omitted_r588_cutoff_increment',400,408,-24525,-24522),
('omitted_new_cutoff_increment',408,416,-25035,-25030),
('omitted_r593_cutoff_increment',416,424,-25545,-25539),
('omitted_r596_cutoff_increment',424,432,-26057,-26049),
('omitted_r602_cutoff_increment',432,440,-26572,-26561),
('omitted_r605_cutoff_increment',440,448,-27090,-27075),
('omitted_r606_cutoff_increment',448,456,-27614,-27592),
('omitted_r608_cutoff_increment',456,464,-28147,-28114),
('omitted_r611_cutoff_increment',464,472,-28706,-28644)]
A,S=int(inp['A']),int(inp['S']);aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);disc=load('independent_r630_disc','r563/denominator_discrepancy.py')
errors=dict(old['error_components']);bk=disc.budget(Q(A,S),2**472);mu=arb(1)/(6*arb(S)**2)
def left(M):
 t=(-arb(M)/90).exp()
 return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
ck(left(29354).overlaps(arb(errors['left'])),'old_complete_left_allowance_recomputed')
errors['left']=st(left(29454),180)
allrows=inc['selected_nodes'];expected=[('left',None,472,j) for j in range(-29454,-29354)]
ck(max(r['j'] for r in d[626]['selected_nodes'] if r['stage']=='left')==-29155 and min(r['j'] for r in d[626]['selected_nodes'] if r['stage']=='left')==-29354,'old_left_endpoint_acquired')
for name,ob,nb,previous,terminal in hist:
 oldrows=[r for r in d[626]['selected_nodes'] if r['stage']==name]
 ck(max(r['j'] for r in oldrows)==previous,'historical_last_acquired_exact_endpoint')
 b=disc.budget(Q(A,S),2**nb);n0=arb(2**ob+1)
 def tail(J):
  t=(arb(J)/90).exp();ck(n0*t>3,'complete_Abel_monotone_domain')
  return (ab(b['C2'])+abs(a)*ab(b['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 ck(tail(previous).overlaps(arb(errors[name])),'old_complete_frequency_Abel_allowance')
 errors[name]=st(tail(terminal),180)
 ck(arb(inc['error_components'][name]).overlaps(arb(errors[name])),'new_complete_frequency_Abel_allowance')
 expected += [(name,ob,nb,j) for j in range(previous+1,terminal+1)]
ck([(r['stage'],r['old_bits'],r['new_bits'],r['j']) for r in allrows]==expected,'all_265_exact_new_acquisition_ranges_no_double_count')
for key,value in errors.items():
 if key not in {'left'}|{r[0] for r in hist}:
  ck(inc['error_components'][key]==old['error_components'][key],'every_untargeted_debit_verbatim')
 ck(arb(inc['error_components'][key]).overlaps(arb(value)),'every_new_debit_independently_recomputed_or_preserved')
ck(len(errors)==14 and all(arb(v)>0 for v in errors.values()),'all_fourteen_nonzero_allowances')
ck(inc['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius'],'reverse_conversion_radius_retained')
ind=rd('r630/review/extended_increment.json');ours=[r for r in allrows if r['stage']==hist[-1][0]]
ck(ind['program_sha256']==sha('r630/review/extended_increment.py'),'independent_62_row_producer_binding')
ck(len(ours)==len(ind['rows'])==62,'all_62_independent_cutoff_rows')
for actual,independent in zip(ours,ind['rows']):
 ck(actual['j']==independent['j'],'independent_scalar_same_original_node')
 ck(arb(actual['value']).overlaps(arb(independent['value'])) and abs(arb(actual['value'])-arb(independent['value']))<arb('1e-350'),'independent_scalar_new_frequency_node_agreement')
correction=sum((arb(r['value'])/90 for r in allrows),arb(0))
ck(arb(inc['correction']).overlaps(correction),'new_correction_rebuilt_from_all_265_rows')
finite+=correction
analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
source=finite+arb(0,analytic.upper());owner=rd('r630/refined_source.json');olevel=rd('r630/fixed_seventh_level.json')
ck(arb(owner['finite_grid']).contains(finite),'owner_finite_interval_contains_independent_reassembly')
ck(arb(owner['complete_source']).contains(source),'owner_complete_source_contains_independent_reassembly')
ck(analytic<arb('4.512e-283'),'complete_recomputed_analytic_radius')
# Recompute the original same-fixed-T0 physical level, native affine
# envelope and root-band consumer with fresh exact original inputs.
ctx.prec=60000
sm,native,phy=rd('r519/smooth.json'),rd('r611/native_child.json'),rd('r558/joint_supplier.json')
c=native['centers'][-1];q,q0=int(c['q']),int(c['qprev']);U=int(Q(*map(int,c['r']))*q);V=(U*q0+1)//q
ck(V*q-U*q0==1,'original_unimodular_physical_chart')
B,P,Qp=5*q+q0,5*U+V,4*q+q0;alpha=Q(P,B);theta=Q(q,B);D=7*B-q;p=34*U+7*V;x7=Q(p,D)
ck(x7==alpha+Q(B,D)/(B*B) and theta+Q(D,B)==7,'actual_x7_not_new_phase')
ck(len(str(D))==1457 and len(str(((1000*x7+1)/(2001*x7+2)).denominator))==4092,'full_physical_and_original_H_denominators')
yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'same_moving_coefficient')
ck(sm['smooth_floor_places']==4037,'full_smooth_floor')
scale=arb(10)**4037;smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
def level(xx):
 dd=ab(xx-yc);dist=abs(dd);tr=dist*(arb(31)/2-dist.log())
 ck(-1<arb(sm['original_window_coordinate'])+Y*dd<1,'same_original_physical_window')
 return smooth-source+Y*dd+arb(0,(tr+green).upper())
f7,fa=level(x7),level(alpha)
ck(f7>arb('1.9328e-282') and f7<arb('2.8369e-282'),'same_fixed_T0_x7_strict_positive_margin')
ck(arb(olevel['same_fixed_T0_level']).contains(f7),'owner_x7_enclosure_contains_independent_reassembly')
E2=2*(2+arb(Qp).log()+5/Y)/arb(Qp)**2+8/arb(Qp)**3+2/arb(Qp)**4
ck(f7.lower()>2*E2,'positive_margin_exceeds_complete_native_error')
tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
w=lambda t:(arb(B)+q*t)/(5*arb(B)-q0*t)
blo,bhi=ab(theta)+1/thi,ab(theta)+1/tlo
ck(tlo>0 and 5*arb(B)-q0*thi>0,'complete_inverse_chart_positive_domain')
ck(7<blo and bhi<8,'all_original_roots_inside_one_open_integer_cell')
ck(arb(olevel['reciprocal_beta_strip'][0])<=blo.lower() and arb(olevel['reciprocal_beta_strip'][1])>=bhi.upper(),'owner_beta_strip_encloses_independent_reassembly')
# The actual physical cutoff N remains ceil(1/(2Delta)); reciprocal
# phases inherit it. These exact identities check both correlated tails.
for m in range(2,42):
 delta=Q(1,m**3+1);N=(delta.denominator+2*delta.numerator-1)//(2*delta.numerator)
 ck(Q(1,2)<=N*delta<1,'literal_N_exact_regression')
 aa,bb=Q(1,8),Q(1,7);tau=B*B*delta/(aa*bb)
 ck(Q(1,4*N)/tau==aa*bb/(4*B*B*N*delta),'full_first_source_tail_uses_physical_N')
 xx,yy=Q(1,3),Q(2,3)
 first=Q(1,4*N)/tau;second=xx*yy/(4*N*tau)
 ck(first+xx*xx/yy*second==aa*bb*(1+xx**3)/(4*B*B*N*delta),'both_correlated_source_tails_same_physical_N')
result={'scope':'independent reassembly conditional on inherited source/physical/smooth suppliers; full23367-node grid is owner acquisition','program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'owner_source_sha256':sha('r630/refined_source.json'),'owner_level_sha256':sha('r630/fixed_seventh_level.json'),'fresh_base_sha256':sha('r630/precise_base.json'),'source_increment_sha256':sha('r630/source_increment.json'),'independent_scalar_base_samples':8,'independently_acquired_frequency_rows':62,'new_source_rows_reassembled':len(allrows),'base_nodes_partition_checked':sum(d['nodes'] for d in blocks),'x7_level_bounds':[st(f7.lower()),st(f7.upper())],'same_alpha_level':st(fa),'reciprocal_beta_strip':[st(blo.lower()),st(bhi.upper())],'native_w_strip':[st(w(tlo).lower()),st(w(thi).upper())],'complete_analytic_radius':st(analytic),'complete_carrier_radius':st(finite.rad()),'all_fourteen_nonzero_allowances_retained':True,'same_fixed_T0_x7_positive':True,'remaining_open_cell':[7,8],'remaining_integer_parents':[],'literal_N_changed':False,'same_cell_pair_excluded':False,'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
(HERE/'final_cross_review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ['x7_level_bounds','reciprocal_beta_strip','complete_carrier_radius','complete_analytic_radius','total_assertions']},indent=2))
