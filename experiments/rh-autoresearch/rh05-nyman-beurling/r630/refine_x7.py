"""Same-fixed-level refinement using a reconstructed carrier and signed rows.

All fourteen analytic allowances remain nonzero. Infinite physical, smooth,
and source reconstruction suppliers remain inherited assumptions.
"""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import hashlib,json,sys,time
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
FIXED='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
def ck(v,k): assert v,k;COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def st(v,n=650):return v.str(n,more=True)
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def load(n,p):
 s=spec_from_file_location(n,p);m=module_from_spec(s);s.loader.exec_module(m);return m

HISTORY=[('omitted_r588_cutoff_increment',400,408,-24525,-24522),
('omitted_new_cutoff_increment',408,416,-25035,-25030),
('omitted_r593_cutoff_increment',416,424,-25545,-25539),
('omitted_r596_cutoff_increment',424,432,-26057,-26049),
('omitted_r602_cutoff_increment',432,440,-26572,-26561),
('omitted_r605_cutoff_increment',440,448,-27090,-27075),
('omitted_r606_cutoff_increment',448,456,-27614,-27592),
('omitted_r608_cutoff_increment',456,464,-28147,-28114),
('omitted_r611_cutoff_increment',464,472,-28706,-28644)]

def acquire():
 ctx.prec=3072;start=time.perf_counter()
 inp,old=read('r519/input.json'),read('r629/refined_source.json')
 ck(sha(ROOT/'r519/input.json')==old['input_sha256']==FIXED,'same_original_input')
 ck(old['program_sha256']==sha(ROOT/'r629/fixed_integer_level.py'),'previous_source_producer_binding')
 flat=load('fresh_flat',ROOT/'r501/flattened_laplace.py')
 disc=load('fresh_disc',ROOT/'r563/denominator_discrepancy.py')
 A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']));a=Q(int(inp['a_num']),int(inp['a_den']))
 ck(yc%1==Q(A,S) and a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'original_phase_and_moving_coefficient')
 aa,h=ab(a),arb(1)/90;ev={b:flat.Evaluator(2**b+1,A,S) for b in range(400,473,8)}
 @cache
 def budget(b):return disc.budget(Q(A,S),2**b)
 def left(M):
  data=budget(472);t=(-M*h).exp();mu=arb(1)/(6*arb(S)**2)
  return mu*t/2+ab(data['C2'])*t*t/(2*arb(1).exp())+abs(aa)*ab(data['C3'])*t**3/18
 def tail(J,ob,nb):
  data=budget(nb);n0=arb(2**ob+1);t=(J*h).exp()
  ck(n0*t>3,'complete_Abel_monotone_domain')
  return (ab(data['C2'])+abs(aa)*ab(data['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 errors=dict(old['error_components']);ck(left(29354).overlaps(arb(errors['left'])),'previous_left_recomputed')
 errors['left']=st(left(29454),180)
 for key,ob,nb,J,end in HISTORY:
  ck(tail(J,ob,nb).overlaps(arb(errors[key])),'every_old_complete_Abel_debit_recomputed')
  errors[key]=st(tail(end,ob,nb),180)
  ck(arb(errors[key])<arb('1e-287'),'new_terminal_Abel_target')
 targeted={'left'}|{x[0] for x in HISTORY}
 for k,v in old['error_components'].items():
  if k not in targeted:ck(errors[k]==v,'all_untargeted_analytic_debits_verbatim')
 ck(len(errors)==14 and all(arb(v)>0 for v in errors.values()),'all_fourteen_nonzero_analytic_debits')
 stages=[('left',None,472,-29454,-29355)]+[(k,ob,nb,J+1,end) for k,ob,nb,J,end in HISTORY]
 rows=[];parts={}
 for name,ob,nb,first,last in stages:
  subtotal=arb(0)
  for j in range(first,last+1):
   t=(j*h).exp();v=flat.extract(ev[nb].flattened(t),aa)
   if ob is not None:v-=flat.extract(ev[ob].flattened(t),aa)
   v*=t**3/2;ck(v.is_finite() and v.rad()<arb('1e-400'),'directed_new_original_grid_node')
   encoded=st(v);ck(arb(encoded).contains(v),'outward_node_serialization')
   rows.append({'stage':name,'old_bits':ob,'new_bits':nb,'j':j,'value':encoded});subtotal+=v
  parts[name]=st(h*subtotal)
  print(json.dumps({'stage':name,'nodes':last-first+1,'seconds':round(time.perf_counter()-start,2)}),flush=True)
 correction=sum((arb(v) for v in parts.values()),arb(0))
 ck(len(rows)==265,'all_new_265_nodes_once')
 ck(len({(r['stage'],r['j']) for r in rows})==265,'no_duplicate_new_source_row')
 out={'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,'old_source_sha256':sha(ROOT/'r629/refined_source.json'),
      'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
      'K_bits':472,'B_bits':488,'left':29454,'right':588,'h':'1/90','strip_half_width':'3*pi/8',
      'selected_nodes':rows,'parts':parts,'correction':st(correction),'error_components':errors,'nodes':len(rows),
      'analytic_radius':st(sum((arb(v).upper() for v in errors.values()),arb(0)),180),
      'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
 (HERE/'source_increment.json').write_text(json.dumps(out,indent=2)+'\n')
 return out

def assemble():
 ctx.prec=4096
 base,old=read('r630/precise_base.json'),read('r629/refined_source.json')
 ck(base['program_sha256']==sha(HERE/'recover_carrier.py'),'fresh_base_producer_binding')
 ck(base['input_sha256']==FIXED and base['nodes']==23367,'same_23367_original_base_nodes')
 ck((base['K_bits'],base['left'],base['right'],base['h'])==(368,22804,562,'1/90'),'same_finite_base_functional')
 for path,digest in base['block_sha256'].items():ck(sha(HERE/path)==digest,'all_fresh_base_blocks_bound')
 d={n:read(f'r{n}/refined_source.json') for n in [593,594,595,596,597,601,602,603,604,605,606,607,608,609,610,611,619,626,629]}
 for n,v in d.items():
  program={619:'fixed_parent_level.py',626:'fixed_fifth_level.py',629:'fixed_integer_level.py'}.get(n,'refine_source.py')
  ck(v['program_sha256']==sha(ROOT/f'r{n}/{program}'),'every_retained_increment_producer_bound')
 raw,p573=read('r586/precise_grid.json'),read('r573/incremental_source.json')
 ck(arb(raw['retained_finite']).contains(arb(base['finite_approx'])),'finer_base_replaces_same_broad_carrier')
 parts={'fresh_K368_reference':arb(base['finite_approx']),
 'R573_old_right':arb(p573['parts']['old_right'])/90,
 'R573_new_left_replacement':arb(d[604]['repaired_r573_new_left']),
 'R587_extension_replacement':arb(d[603]['repaired_r587_extension']),
 'R591_difference_replacement':arb(d[604]['repaired_r591_correction']),
 'R588_difference_replacement':arb(d[602]['repaired_r588_correction']),
 'baseline_reverse_conversion_allowance':arb(0,arb(raw['omitted_grid_difference_radius']).upper()),
 'repaired_overlap':arb(d[606]['repaired_overlap'])}
 for n in [593,594,595,596,601,602,603,604,605]:parts[f'R{n}_correction']=arb(d[n]['correction'])
 for k,v in d[597]['replacement_corrections'].items():parts[f'R597_{k}']=arb(v)
 finite=sum(parts.values(),arb(0))
 ck(arb(d[606]['reconstructed_old_finite_grid']).contains(finite),'same_reconstructed_pre606_finite_grid')
 for n in [606,607,608,609,610,611,619,626,629]:
  parts[f'R{n}_correction']=arb(d[n]['correction']);finite+=parts[f'R{n}_correction']
  ck(arb(d[n]['finite_grid']).contains(finite),'each_same_finite_increment_chain_nested')
 ck(finite.rad()<arb('1e-289'),'actual_reconstructed_carrier_radius')
 inc=read('r630/source_increment.json');ck(inc['program_sha256']==sha(Path(__file__)),'new_increment_producer_binding')
 fine=finite+arb(inc['correction']);errors=inc['error_components'];analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
 complete=fine+arb(0,analytic.upper())
 ck(arb(old['complete_source']).contains(complete),'complete_new_source_nested_in_old_source')
 out={k:v for k,v in inc.items() if k not in ['selected_nodes','parts','assertions','total_assertions']}
 out.update({'fresh_base_sha256':sha(HERE/'precise_base.json'),'reconstructed_parts':{k:st(v) for k,v in parts.items()},
 'reconstructed_previous_finite_grid':st(finite),'reconstructed_previous_carrier_radius':st(finite.rad(),180),
 'finite_grid':st(fine),'raw_finite_radius':st(fine.rad(),180),'complete_source':st(complete),
 'complete_radius':st(complete.rad(),180),'source_increment_sha256':sha(HERE/'source_increment.json'),
 'dependency_sha256':{f'r{n}/refined_source.json':sha(ROOT/f'r{n}/refined_source.json') for n in d},
 'physical_realization_verified':False,'Lean_acceptance_claimed':False})
 (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n');return out

def separate(src):
 ctx.prec=60000
 inp,sm,native,phy=[read(p) for p in ['r519/input.json','r519/smooth.json','r611/native_child.json','r558/joint_supplier.json']]
 c=native['centers'][-1];q,q0=int(c['q']),int(c['qprev']);U=int(Q(*map(int,c['r']))*q);V=(U*q0+1)//q
 B,P,Q0=5*q+q0,5*U+V,4*q+q0;alpha=Q(P,B);theta=Q(q,B);yc=Q(int(inp['y_num']),int(inp['y_den']))
 ck(V*q-U*q0==1,'same_unimodular_physical_chart')
 k=7;D=34*q+7*q0;p=34*U+7*V;x=Q(p,D);tk=Q(B,D)
 ck(x==alpha+tk/(B*B) and theta+1/tk==7,'actual_x7_same_reciprocal_parent')
 ck(len(str(D))==1457 and len(str(((1000*x+1)/(2001*x+2)).denominator))==4092,'full_physical_H_denominators')
 Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);scale=arb(10)**sm['smooth_floor_places']
 ck(sm['smooth_floor_places']==4037,'unchanged_4037_place_smooth_floor')
 smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
 source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
 def level(xx):
  dd=ab(xx-yc);dist=abs(dd);tr=dist*(arb(31)/2-dist.log());coord=arb(sm['original_window_coordinate'])+Y*dd
  ck(-1<coord<1,'same_original_physical_window')
  return smooth-source+arb(0,green)+Y*dd+arb(0,tr.upper()),tr
 f7,tr=level(x);fa,_=level(alpha)
 ck(not f7.contains(0),'same_fixed_T0_x7_sign_separated')
 E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
 ck(abs(f7)>2*E2,'signed_parent_margin_exceeds_complete_native_envelope')
 lam0=B*(Y-2-arb(B).log());window=(lam0-2)/ab(tk)+3*arb(B).log()-3*ab(tk).log()
 if f7<0:
  ck(-(-f7).log()<window,'actual_negative_level_outside_exponential_straddle_window')
 tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
 w=lambda t:(arb(B)+q*t)/(5*arb(B)-q0*t)
 bl,bh=ab(theta)+1/thi,ab(theta)+1/tlo
 oldenv=read('r629/fixed_integer_level.json');ck(tlo>0 and 5*arb(B)-q0*thi>0,'inverse_chart_positive_domain')
 ck(w(tlo)>arb(oldenv['native_w_strip'][0]) and w(thi)<arb(oldenv['native_w_strip'][1]),'new_root_band_inside_old_band')
 candidates=[j for j in [6,7,8] if bl.lower()<j<bh.upper()]
 out={'scope':'conditional same-fixed-T0 x7 separation; no general original-pair exclusion',
 'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
 'supplier_sha256':{s:sha(ROOT/s) for s in ['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r628/integer_cell_return.json']},
 'x7':[str(p),str(D)],'physical_denominator_digits':1457,'original_H_denominator_digits':4092,
 'level_bounds':[st(f7.lower(),180),st(f7.upper(),180)],'same_fixed_T0_level':st(f7,180),'x7_sign':('negative' if f7<0 else 'positive'),
 'same_alpha_level':st(fa,180),'transport_error':st(tr,100),'complete_Green_allowance':st(green,100),'native_error_2E2':st(2*E2,100),
 'straddle_log_window_lower':st(window.lower(),100),'actual_negative_log_inverse_upper':st(-(-f7).log().lower(),100) if f7<0 else None,
 'native_w_strip':[st(w(tlo).lower(),100),st(w(thi).upper(),100)],'reciprocal_beta_strip':[st(bl.lower(),100),st(bh.upper(),100)],
 'remaining_integer_parents_in_strip':candidates,'same_cell_cases_unresolved':True,
 'x7_strict_straddles_conditionally_excluded':True,'x7_endpoint_roots_conditionally_excluded':True,
 'literal_N_changed':False,'fixed_T0_changed':False,'all_fourteen_allowances_retained':True,
 'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
 'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'fixed_seventh_level.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ['level_bounds','x7_sign','reciprocal_beta_strip','remaining_integer_parents_in_strip','total_assertions']},indent=2))

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['acquire','finish']);args=p.parse_args()
 if args.mode=='acquire':acquire()
 else:separate(assemble())
