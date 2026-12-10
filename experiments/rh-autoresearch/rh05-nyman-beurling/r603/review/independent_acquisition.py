"""Independent scalar repair and same-original-pair transport.

Python >=3.12, python-flint 0.8.0. Directed finite computations remain
conditional on the written infinite source and physical suppliers.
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

STAGES=[('replacement_r587_extension',None,400,-25000,-24601),
        ('recovery_r588',400,408,-24586,-24570),
        ('recovery_r591',408,416,-25104,-25085),
        ('recovery_r593',416,424,-25629,-25604),
        ('recovery_r596',424,432,-26165,-26128)]
DEBITS={'recovery_r588':'omitted_r588_cutoff_increment',
        'recovery_r591':'omitted_new_cutoff_increment',
        'recovery_r593':'omitted_r593_cutoff_increment',
        'recovery_r596':'omitted_r596_cutoff_increment'}

def main():
 ctx.prec=1664;start=time.perf_counter()
 old=read(ROOT/'r602/refined_source.json');inp=read(ROOT/'r519/input.json')
 sc=load('r603_independent_scalar',ROOT/'r501/review/scalar_flatten.py');sc.levels=cache(sc.levels)
 base=load('r603_independent_previous',ROOT/'r590/review/independent_checks.py')
 ck(old['program_sha256']==sha(ROOT/'r602/refine_source.py'),'previous_source_producer')
 ck(old['input_sha256']==sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_input')
 ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(440,456,27300,580,'1/90'),'same_current_grid')
 A,S=int(inp['A']),int(inp['S']);aQ=Q(int(inp['a_num']),int(inp['a_den']));aa=b(aQ)
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 ck(aQ==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aQ)<=1,'literal_coefficient')
 rows=[];sums={};h=arb(1)/90
 def at(K,t):return sc.scalar(A,S,K+1,aa,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
 for key,obits,nbits,j0,j1 in STAGES:
  part=arb(0)
  for j in range(j0,j1+1):
   t=(arb(j)/90).exp();val=t**3*(at(2**nbits,t)-(at(2**obits,t) if obits else 0))/2
   ck(val.is_finite() and val.rad()<arb('1e-300'),'finite_scalar_node_radius')
   valstr=st(val);ck(arb(valstr).contains(val),'outward_node_serialization')
   part+=val;rows.append({'stage':key,'j':j,'value':valstr})
   if (j-j0+1)%100==0:print(json.dumps({'stage':key,'nodes':j-j0+1,'seconds':time.perf_counter()-start}),flush=True)
  sums[key]=st(part)
  print(json.dumps({'completed':key,'nodes':j1-j0+1,'seconds':time.perf_counter()-start}),flush=True)
 ck(len(rows)==501 and len(set((r['stage'],r['j']) for r in rows))==501,'exact_distinct_501_node_partition')
 replacement=h*arb(sums['replacement_r587_extension'])
 prior587=read(ROOT/'r587/extended_source.json')
 ck(prior587['program_sha256']==sha(ROOT/'r587/extend_grid.py'),'old_R587_producer')
 ck(arb(prior587['extension']).contains(replacement),'replacement_R587_inside_old_ball')
 ck(replacement.rad()<arb('1e-300'),'replacement_R587_radius')
 precise=read(ROOT/'r586/precise_grid.json');parts573=read(ROOT/'r573/incremental_source.json')
 ck(precise['program_sha256']==sha(ROOT/'r586/precise_grid.py'),'precise_baseline_producer')
 ck(parts573['program_sha256']==sha(ROOT/'r573/incremental_source.py'),'R573_correction_producer')
 finite=arb(precise['finite_grid_enclosure'])+h*sum((arb(v) for v in parts573['parts'].values()),arb(0))+replacement
 finite+=arb(old['repaired_r588_correction'])
 dependencies={f'r{n}/{f}':sha(ROOT/f'r{n}/{f}') for n,f in [(586,'precise_grid.json'),(573,'incremental_source.json'),(602,'refined_source.json')]}
 for n in (591,593,594,595,596,601):
  p=ROOT/f'r{n}/refined_source.json';data=read(p)
  ck(data['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'retained_producer')
  finite+=arb(data['correction']);dependencies[f'r{n}/refined_source.json']=sha(p)
 repair=read(ROOT/'r597/refined_source.json')
 ck(repair['program_sha256']==sha(ROOT/'r597/refine_source.py'),'R597_producer')
 for v in repair['replacement_corrections'].values():finite+=arb(v)
 finite+=arb(old['correction']);repaired_finite=finite
 ck(arb(old['finite_grid']).contains(repaired_finite),'repaired_old_finite_nested')
 ck(repaired_finite.rad()<arb('8.93e-263'),'retained_finite_radius_target')
 correction=h*sum((arb(sums[k]) for k in DEBITS),arb(0));finite+=correction
 errs=dict(old['error_components'])
 for key,obits,nbits,j0,j1 in STAGES[1:]:
  C2,C3=base.discrepancy(A,S,2**nbits);n0=arb(2**obits+1);ts=(arb(j1)/90).exp()
  ck(n0*ts>3,'Abel_envelope_monotone_domain')
  omission=(b(C2)+abs(aa)*b(C3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
  ck(omission<arb('1e-266'),'recovered_tail_target')
  errs[DEBITS[key]]=st(omission,180)
 for k,v in old['error_components'].items():
  if k not in DEBITS.values():ck(errs[k]==v,'all_untargeted_debit_strings_preserved')
 ck(len(errs)==10,'all_ten_debits_present')
 radius=sum((arb(v).upper() for v in errs.values()),arb(0));raw=finite+arb(0,radius.upper())
 ck(radius<arb('5.599e-263'),'complete_analytic_radius_target')
 ck(arb(old['complete_source']).contains(raw),'complete_source_nested')
 ck(raw.rad()<arb('1.453e-262'),'raw_complete_radius_target')
 out={'scope':'independent conditional finite acquisition; no Lean','program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),'old_source_sha256':sha(ROOT/'r602/refined_source.json'),'scalar_program_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),'discrepancy_program_sha256':sha(ROOT/'r590/review/independent_checks.py'),'retained_dependency_sha256':dependencies,'bits':1664,'h':'1/90','K_bits':440,'B_bits':456,'left':27300,'right':580,'strip_half_width':old['strip_half_width'],'rows':rows,'parts':sums,'replacement_r587_extension':st(replacement),'replacement_r587_radius':st(replacement.rad(),150),'repaired_r602_finite':st(repaired_finite),'correction':st(correction),'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),150),'error_components':errs,'analytic_radius':st(radius,150),'complete_source':st(raw),'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],'owner_r603_read':False}
 ck(arb(out['finite_grid']).contains(finite) and arb(out['complete_source']).contains(raw),'outward_final_source_serialization')
 out['source_assertions']=dict(COUNT);out['source_total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
 (HERE/'independent_source.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({'source_saved':True,'analytic_radius':out['analytic_radius'],'complete_radius':ob(arb(out['complete_source']).rad()),'seconds':time.perf_counter()-start}),flush=True)
 ctx.prec=22000
 source=(arb(out['finite_grid'])+arb(0,sum((arb(v).upper() for v in errs.values()),arb(0)).upper())).union(arb(out['complete_source']))
 sm=read(ROOT/'r519/smooth.json');geo=read(ROOT/'r519/anchor_exclusion.json');prev=read(ROOT/'r602/native_child.json')
 ck(sm['input_sha256']==sha(ROOT/'r519/input.json'),'smooth_identity')
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 fanchor=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1
 def value(x):
  ck(domain(x),'physical_point_in_supplier_domain');hh=b(abs(x-yc))
  er=arb(0) if hh==0 else hh*(14-hh.log()+arb(3)/2)
  return fanchor+Y*b(x-yc)+arb(0,er.upper())
 cp,cr,pp,pr,integer=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
 p,pm,q,qm=map(int,geo['surviving_root_candidate_odd_chart']['matrix']);z=(1+Q(253213163,1337468359))/(2+Q(253213163,1337468359));chart=(p+pm*z)/(q+qm*z);star=integer+(pp+pr*chart)/(cp+cr*chart)
 rad=Q(1,2*star.denominator**2);BB=14-b(6*rad).log()+arb(3)/2;fs=value(star)
 ck(Y.lower()>BB,'positive_root_localization_denominators')
 l=(-fs.upper()/(Y.upper()+BB)/b(rad)).lower();r=(-fs.lower()/(Y.lower()-BB)/b(rad)).upper()
 ck(6<l<r<14,'inherited_star_window')
 lo,hi=star+exact(l)*rad,star+exact(r)*rad;oldlo,oldhi=(Q(*map(int,v)) for v in prev['original_root_band'])
 ck(oldlo<lo<hi<oldhi and domain(lo) and domain(hi),'strict_nested_original_pair_tube')
 ds,nxt=base.common_cf(lo-integer,hi-integer);oldds,_=base.common_cf(oldlo-integer,oldhi-integer)
 ck(ds[:len(oldds)]==oldds and len(oldds)==2808,'all_2808_digits_preserved')
 pm,p,qm,q=1,0,0,1;centers=[];fixed=None
 C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
 for stage,digit in enumerate(ds,1):
  pm,p,qm,q=p,digit*p+pm,q,digit*q+qm
  if stage<2808:continue
  eps=(-1)**stage;center=integer+Q(p,q);alpha=Q(qm,q)
  ck(center.denominator==q and pm*q-p*qm==eps,'full_denominator_orientation')
  u0,u1=sorted((eps*q*q*(lo-center),eps*q*q*(hi-center)))
  ck(0<u0<u1<1/(1+alpha),'whole_pair_in_actual_cylinder')
  FF=value(center);DD=arb(q)**3*FF;slope=eps*q*(Y+arb(0,(14+arb(q).log()+2).upper()))-C
  centers.append({'stage':stage,'digit':digit,'epsilon':eps,'r':pair(center),'q':str(q),'qprev':str(qm),'denominator_bits':q.bit_length(),'F':ob(FF),'D':ob(DD),'p':ob(slope),'u_root':ob(b(u0).union(b(u1))),'tail_phase':ob(b(1/u1-alpha).union(b(1/u0-alpha)))})
  if stage==2808:fixed=(center,q,qm,alpha)
 latest=q;Pj=(2*arb(latest)).log()+4*(C+1)+4+44*M;gap=arb(latest)*(Y-14-Pj)-arb(3)/2-3*M
 oldgap=arb(prev['complete_source_gap_barrier'][0]).union(arb(prev['complete_source_gap_barrier'][1]));ck(gap.lower()>=oldgap.lower(),'prior_gap_preserved')
 center,q,qm,alpha=fixed;samples={}
 for n in range(1,8):
  qc=n*q+qm;child=center+Q(1,q*qc);ck(child.denominator==qc,'stage2808_child_full_denominator')
  FF=value(child);sign=1 if FF>0 else -1 if FF<0 else 0
  samples[str(n)]={'center':pair(child),'q':str(qc),'F':ob(FF),'sign':sign,'root_side':'both_below' if hi<child else 'both_above' if lo>child else 'straddles'}
 phy={'scope':'independent conditional original-pair localization; no existence or exclusion proof; not Lean','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'input_sha256':sha(ROOT/'r519/input.json'),'previous_physical_sha256':sha(ROOT/'r602/native_child.json'),'original_root_band':[pair(lo),pair(hi)],'band_width':ob(b(hi-lo)),'contraction':ob(b((oldhi-oldlo)/(hi-lo))),'common_cf_length':len(ds),'new_common_digits_after2808':ds[2808:],'next_digit_range':nxt,'source_radius':ob(source.rad()),'F_anchor':ob(fanchor),'centers':centers,'stage2808_children':samples,'complete_source_gap_barrier':ob(gap),'gap_barrier_full_denominator':str(latest),'gap_barrier_common_stage':len(ds),'original_pair_exclusion_claimed':False,'both_original_equations_fixed_T0_literal_N_preserved':True,'owner_r603_read':False,'counts':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
 (HERE/'independent_physical.json').write_text(json.dumps(phy,indent=2)+'\n')
 print(json.dumps({k:phy[k] for k in ('common_cf_length','new_common_digits_after2808','next_digit_range','band_width','contraction','source_radius','complete_source_gap_barrier','total_assertions','seconds')},indent=2),flush=True)
 print(json.dumps({'children':{n:{k:v for k,v in d.items() if k not in ('center','q')} for n,d in samples.items()}},indent=2),flush=True)
if __name__=='__main__':main()
