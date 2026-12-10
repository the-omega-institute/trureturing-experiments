"""Independent directed scalar source repair and acquisition; no owner output read.

Python >=3.12, python-flint 0.8.0. Infinite source and physical suppliers
remain conditional; no Lean statement is verified here.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from functools import cache
import hashlib,importlib.util,json,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=550):return v.str(n,more=True)
def ob(v):return [st(v.lower(),120),st(v.upper(),120)]
def pair(q):return [str(q.numerator),str(q.denominator)]
def exact(v):return Q(str(v.fmpq()))
STAGES=[('repair368_400',368,400,-22804,-22300),
 ('new_left',None,456,-28258,-27859),('new_cutoff',448,456,-27858,-27690),
 ('new_right',None,448,581,582),('recover400_408',400,408,-24555,-24551),
 ('recover408_416',408,416,-25067,-25063),('recover416_424',416,424,-25582,-25576),
 ('recover424_432',424,432,-26101,-26093),('recover432_440',432,440,-26625,-26614),
 ('recover440_448',440,448,-27169,-27144)]
TAILS=[('omitted_r588_cutoff_increment',400,408,-24556,-24551),
 ('omitted_new_cutoff_increment',408,416,-25068,-25063),
 ('omitted_r593_cutoff_increment',416,424,-25583,-25576),
 ('omitted_r596_cutoff_increment',424,432,-26102,-26093),
 ('omitted_r602_cutoff_increment',432,440,-26626,-26614),
 ('omitted_r605_cutoff_increment',440,448,-27170,-27144)]
def main():
 ctx.prec=1664;start=time.perf_counter()
 old=read(ROOT/'r605/refined_source.json');inp=read(ROOT/'r519/input.json')
 plan=read(ROOT/'r605/next_plan.json')
 sc=load('r606_independent_scalar',ROOT/'r501/review/scalar_flatten.py');sc.levels=cache(sc.levels)
 base=load('r606_independent_discrepancy',ROOT/'r590/review/independent_checks.py')
 ck(old['program_sha256']==sha(ROOT/'r605/refine_source.py'),'previous_source_producer')
 ck(plan['program_sha256']==sha(ROOT/'r605/next_plan.py') and plan['source_sha256']==sha(ROOT/'r605/refined_source.json'),'prescribed_plan_identity')
 ck(old['input_sha256']==sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_input')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(448,464,27858,580,'1/90'),'same_previous_grid')
 A,S=int(inp['A']),int(inp['S']);aQ=Q(int(inp['a_num']),int(inp['a_den']));aa=b(aQ)
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 ck(aQ==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aQ)<=1,'literal_coefficient')
 rows=[];sums={};h=arb(1)/90
 def at(K,t):return sc.scalar(A,S,K+1,aa,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
 checkpoint=HERE/'partial.json';saved=read(checkpoint) if checkpoint.exists() else {}
 if saved:ck(saved['program_sha256']==sha(Path(__file__)) and saved['old_source_sha256']==sha(ROOT/'r605/refined_source.json'),'checkpoint_identity')
 cached={(r['stage'],r['j']):r for r in saved.get('rows',[])}
 for key,obits,nbits,j0,j1 in STAGES:
  part=arb(0)
  for j in range(j0,j1+1):
   if (key,j) in cached:
    row=cached[key,j];val=arb(row['value']);ck(val.is_finite() and val.rad()<arb('1e-300'),'resumed_scalar_node_radius')
   else:
    t=(arb(j)/90).exp();val=t**3*(at(2**nbits,t)-(at(2**obits,t) if obits else 0))/2
    ck(val.is_finite() and val.rad()<arb('1e-300'),'finite_scalar_node_radius')
    row={'stage':key,'j':j,'value':st(val)};ck(arb(row['value']).contains(val),'outward_node_serialization')
   part+=val;rows.append(row)
   if (j-j0+1)%100==0:
    checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),'old_source_sha256':sha(ROOT/'r605/refined_source.json'),'rows':rows},indent=2)+'\n')
    print(json.dumps({'stage':key,'nodes':j-j0+1,'seconds':time.perf_counter()-start}),flush=True)
  sums[key]=st(part);ck((h*arb(sums[key])).rad()<arb('1e-300'),'weighted_component_target')
  print(json.dumps({'completed':key,'nodes':j1-j0+1,'seconds':time.perf_counter()-start}),flush=True)
 ck(len(rows)==1140 and len(set((r['stage'],r['j']) for r in rows))==1140,'exact_distinct_1140_node_partition')
 repair=h*arb(sums['repair368_400'])
 correction=sum((arb(v) for k,v in sums.items() if k!='repair368_400'),arb(0))/90
 ck(repair.rad()<arb('1e-300') and correction.rad()<arb('1e-300'),'new_weighted_component_radii')
 raw=read(ROOT/'r586/precise_grid.json');p573=read(ROOT/'r573/incremental_source.json')
 d={n:read(ROOT/f'r{n}/refined_source.json') for n in (593,594,595,596,597,601,602,603,604,605)}
 ck(raw['program_sha256']==sha(ROOT/'r586/precise_grid.py') and p573['program_sha256']==sha(ROOT/'r573/incremental_source.py'),'old_finite_producer_identities')
 ck((raw['K_bits'],raw['retained_K_bits'],raw['left'],raw['new_difference_nodes'],p573['K_bits'],p573['split'])==(367,368,22804,505,400,-22300),'common_505_node_telescoping_domain')
 for n,v in d.items():ck(v['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'retained_component_producer')
 for v in [raw,p573]+list(d.values()):ck(v['input_sha256']==old['input_sha256'],'same_input_reconstruction')
 oldcombined=arb(raw['signed_finite_correction'])+h*arb(p573['parts']['overlap_difference'])
 ck(oldcombined.contains(repair),'actual_telescoped_repair_inside_old_components')
 retained={'K368_reference':arb(raw['retained_finite']),
  'R573_old_right':h*arb(p573['parts']['old_right']),
  'R573_new_left_replacement':arb(d[604]['repaired_r573_new_left']),
  'R587_extension_replacement':arb(d[603]['repaired_r587_extension']),
  'R591_difference_replacement':arb(d[604]['repaired_r591_correction']),
  'R588_difference_replacement':arb(d[602]['repaired_r588_correction']),
  'baseline_reverse_conversion_allowance':arb(0,arb(raw['omitted_grid_difference_radius']).upper())}
 for n in (593,594,595,596,601,602,603,604,605):retained[f'R{n}_correction']=arb(d[n]['correction'])
 for k,v in d[597]['replacement_corrections'].items():retained[f'R597_{k}']=arb(v)
 repaired=sum(retained.values(),arb(0))+repair
 ck(repaired.rad()<arb('5e-282'),'repaired_baseline_radius')
 ck(arb(old['finite_grid']).contains(repaired),'reconstructed_old_finite_nested')
 finite=repaired+correction
 @cache
 def budget(bits):return base.discrepancy(A,S,2**bits)
 mu=arb(1)/(6*arb(S)**2)
 def frequency(kbits,bbits):
  C2,C3=budget(bbits);G2,G3=base.discrepancy(A,S,S-1);K=arb(2**kbits);B=arb(2**bbits)
  return mu/K+b(C2)/(K+1)**2+b(G2)/(B+1)**2+abs(aa)/3*(b(C3)/(K+1)**3+b(G3)/(B+1)**3)
 def left(M,kbits):
  C2,C3=budget(kbits);t=(-arb(M)/90).exp()
  return mu*t/2+b(C2)*t*t/(2*arb(1).exp())+abs(aa)*b(C3)*t**3/18
 def omission(J,oldbits,newbits):
  C2,C3=budget(newbits);n0=arb(2**oldbits+1);t=(arb(J)/90).exp();ck(n0*t>3,'Abel_monotone_domain')
  return (b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
 def right(J):
  tr=(arb(J)/90).exp();return arb(5)/48*(-tr).exp()/(-(-tr).expm1())*(tr**2+2*tr+2)
 errs=dict(old['error_components']);targets={'left','source','right'}|{t[0] for t in TAILS}
 ck(left(27858,448).overlaps(arb(errs['left'])),'old_left_reproduced')
 ck(frequency(448,464).overlaps(arb(errs['source'])),'old_frequency_reproduced')
 ck(arb(errs['right']).contains(right(580)),'old_right_reproduced')
 disc=24/((2*arb.pi()*(3*arb.pi()/8)/h).exp()-1)
 ck(arb(errs['discretization']).contains(disc),'old_strip_reproduced')
 t=(-arb(22300)/90).exp();n0=arb(2**367+1)
 omitted=arb(5)/48*(-n0*t).exp()/(-(-t).expm1())*(t*t+2*t/n0+2/n0**2)
 ck(arb(errs['omitted_increment']).contains(omitted),'original_omission_reproduced')
 ck(arb(old['reverse_conversion_debit_already_in_baseline']).contains(omitted),'baseline_reverse_conversion_reproduced')
 ck(arb(raw['omitted_grid_difference_radius']).contains(omitted),'retained_reverse_conversion_not_dropped')
 errs['left']=st(left(28258,456),180);errs['source']=st(frequency(456,472),180);errs['right']=st(right(582),180)
 ck(right(582)<arb('1e-274')<right(581),'minimal_new_right_endpoint')
 for key,obits,nbits,prev,last in TAILS:
  ck(omission(prev,obits,nbits).overlaps(arb(old['error_components'][key])),'old_historical_tail_reproduced')
  ck(omission(last,obits,nbits)<arb('1e-273')<omission(last-1,obits,nbits),'minimal_historical_tail_endpoint')
  errs[key]=st(omission(last,obits,nbits),180)
 ck(omission(-27690,448,456)<arb('1e-273')<omission(-27691,448,456),'minimal_new_cutoff_endpoint')
 errs['omitted_r606_cutoff_increment']=st(omission(-27690,448,456),180)
 for key,val in old['error_components'].items():
  if key not in targets:ck(errs[key]==val,'untargeted_debit_string_preserved')
 ck(len(errs)==12,'all_twelve_debits_present')
 for k,v in errs.items():ck(arb(v).overlaps(arb(plan['prospective_error_components'][k])),'prescribed_forecast_component')
 radius=sum((arb(v).upper() for v in errs.values()),arb(0));complete=finite+arb(0,radius.upper())
 ck(radius<arb('2.641e-272'),'complete_analytic_radius_target')
 ck(arb(old['complete_source']).contains(complete),'complete_source_nested')
 ck(complete.rad()<arb('2.641e-272'),'raw_complete_radius_target')
 out={'scope':'independent conditional finite precision repair and acquisition; no Lean','program_sha256':sha(Path(__file__)),
 'input_sha256':sha(ROOT/'r519/input.json'),'old_source_sha256':sha(ROOT/'r605/refined_source.json'),
 'scalar_program_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),'discrepancy_program_sha256':sha(ROOT/'r590/review/independent_checks.py'),
 'bits':1664,'h':'1/90','K_bits':456,'B_bits':472,'left':28258,'right':582,'strip_half_width':old['strip_half_width'],
 'rows':rows,'parts':sums,'repaired_overlap':st(repair),'correction':st(correction),'new_correction_radius':st(correction.rad(),150),
 'retained_radius_components':{k:st(v.rad(),150) for k,v in retained.items()},'reconstructed_old_finite_grid':st(repaired),
 'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),150),'error_components':errs,'analytic_radius':st(radius,150),
 'complete_source':st(complete),'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
 'owner_r606_read':False}
 ck(arb(out['finite_grid']).contains(finite) and arb(out['complete_source']).contains(complete),'outward_final_source_serialization')
 out['source_assertions']=dict(COUNT);out['source_total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
 (HERE/'independent_source.json').write_text(json.dumps(out,indent=2)+'\n');checkpoint.unlink(missing_ok=True)
 print(json.dumps({'source_saved':True,'source_assertions':out['source_total_assertions'],'analytic_radius':out['analytic_radius'],'complete_radius':ob(arb(out['complete_source']).rad()),'seconds':time.perf_counter()-start}),flush=True)
if __name__=='__main__':main()
