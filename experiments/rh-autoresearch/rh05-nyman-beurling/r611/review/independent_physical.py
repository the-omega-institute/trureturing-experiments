"""Independent complete-source physical localization; all supplier hypotheses retained.

Python >=3.12, python-flint 0.8.0. This computes no root existence or exclusion
and supplies no Lean/kernel evidence.
"""
from independent_acquisition import *
def main():
 ctx.prec=22000;start=time.perf_counter()
 out=read(HERE/'independent_source.json');errs=out['error_components']
 ck(out['program_sha256']==sha(HERE/'independent_acquisition.py') and not out['owner_r611_read'],'independent_source_identity')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json');geo=read(ROOT/'r519/anchor_exclusion.json');prev=read(ROOT/'r610/review/independent_physical.json')
 ck(sha(ROOT/'r519/input.json')==out['input_sha256']==sm['input_sha256'],'fixed_input_identity')
 ck(prev['source_sha256']==sha(ROOT/'r610/review/independent_source.json'),'previous_consumer_identity')
 source=(arb(out['finite_grid'])+arb(0,sum((arb(v).upper() for v in errs.values()),arb(0)).upper())).union(arb(out['complete_source']))
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 fanchor=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1
 def value(x):
  ck(domain(x),'physical_point_in_supplier_domain');hh=b(abs(x-yc));er=arb(0) if hh==0 else hh*(14-hh.log()+arb(3)/2)
  return fanchor+Y*b(x-yc)+arb(0,er.upper())
 cp,cr,pp,pr,integer=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
 p,pm,q,qm=map(int,geo['surviving_root_candidate_odd_chart']['matrix']);z=(1+Q(253213163,1337468359))/(2+Q(253213163,1337468359));chart=(p+pm*z)/(q+qm*z);star=integer+(pp+pr*chart)/(cp+cr*chart)
 rad=Q(1,2*star.denominator**2);BB=14-b(6*rad).log()+arb(3)/2;fs=value(star)
 ck(Y.lower()>BB,'positive_root_localization_denominators')
 l=(-fs.upper()/(Y.upper()+BB)/b(rad)).lower();r=(-fs.lower()/(Y.lower()-BB)/b(rad)).upper();ck(6<l<r<14,'inherited_star_window')
 lo,hi=star+exact(l)*rad,star+exact(r)*rad;oldlo,oldhi=(Q(*map(int,v)) for v in prev['original_root_band'])
 ck(oldlo<lo<hi<oldhi and domain(lo) and domain(hi),'strict_nested_original_pair_tube')
 base=load('r611_independent_cf',ROOT/'r590/review/independent_checks.py')
 ds,nxt=base.common_cf(lo-integer,hi-integer);oldds,_=base.common_cf(oldlo-integer,oldhi-integer)
 ck(ds[:len(oldds)]==oldds and len(oldds)==2826,'all_2826_digits_preserved')
 pm,p,qm,q=1,0,0,1;centers=[];fixed=None
 C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
 for stage,digit in enumerate(ds,1):
  pm,p,qm,q=p,digit*p+pm,q,digit*q+qm
  if stage<2826:continue
  eps=(-1)**stage;center=integer+Q(p,q);alpha=Q(qm,q)
  ck(center.denominator==q and pm*q-p*qm==eps,'full_denominator_orientation')
  u0,u1=sorted((eps*q*q*(lo-center),eps*q*q*(hi-center)))
  ck(0<u0<u1<1/(1+alpha),'whole_pair_in_actual_cylinder')
  FF=value(center);DD=arb(q)**3*FF;slope=eps*q*(Y+arb(0,(14+arb(q).log()+2).upper()))-C
  centers.append({'stage':stage,'digit':digit,'epsilon':eps,'r':pair(center),'q':str(q),'qprev':str(qm),'denominator_bits':q.bit_length(),'F':ob(FF),'D':ob(DD),'p':ob(slope),'u_root':ob(b(u0).union(b(u1))),'tail_phase':ob(b(1/u1-alpha).union(b(1/u0-alpha)))})
  if stage==2826:fixed=(center,q,qm,alpha)
 latest=q;Pj=(2*arb(latest)).log()+4*(C+1)+4+44*M;gap=arb(latest)*(Y-14-Pj)-arb(3)/2-3*M
 oldgap=arb(prev['complete_source_gap_barrier'][0]).union(arb(prev['complete_source_gap_barrier'][1]));ck(gap.lower()>=oldgap.lower(),'prior_gap_preserved')
 center,q,qm,alpha=fixed;samples={}
 ck(pair(center)==prev['centers'][-1]['r'] and int(prev['centers'][-1]['epsilon'])==1,'unchanged_actual_stage2826')
 for n in range(1,19):
  qc=n*q+qm;child=center+Q(1,q*qc);ck(child.denominator==qc,'stage2826_child_full_denominator')
  FF=value(child);sign=1 if FF>0 else -1 if FF<0 else 0
  samples[str(n)]={'center':pair(child),'q':str(qc),'F':ob(FF),'sign':sign,'root_side':'both_below' if hi<child else 'both_above' if lo>child else 'straddles'}
 phy={'scope':'independent conditional original-pair localization; no existence or exclusion proof; not Lean','program_sha256':sha(Path(__file__)),'source_program_sha256':sha(HERE/'independent_acquisition.py'),'source_sha256':sha(HERE/'independent_source.json'),'input_sha256':sha(ROOT/'r519/input.json'),'previous_physical_sha256':sha(ROOT/'r610/review/independent_physical.json'),'original_root_band':[pair(lo),pair(hi)],'band_width':ob(b(hi-lo)),'contraction':ob(b((oldhi-oldlo)/(hi-lo))),'common_cf_length':len(ds),'new_common_digits_after2826':ds[2826:],'next_digit_range':nxt,'source_radius':ob(source.rad()),'F_anchor':ob(fanchor),'centers':centers,'stage2826_children':samples,'complete_source_gap_barrier':ob(gap),'gap_barrier_full_denominator':str(latest),'gap_barrier_common_stage':len(ds),'original_pair_exclusion_claimed':False,'both_original_equations_fixed_T0_literal_N_preserved':True,'owner_r611_read':False,'counts':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
 (HERE/'independent_physical.json').write_text(json.dumps(phy,indent=2)+'\n')
 print(json.dumps({k:phy[k] for k in ('common_cf_length','new_common_digits_after2826','next_digit_range','band_width','contraction','source_radius','complete_source_gap_barrier','total_assertions','seconds')},indent=2),flush=True)
 print(json.dumps({'children':{n:{k:v for k,v in d.items() if k not in ('center','q')} for n,d in samples.items()}},indent=2),flush=True)
if __name__=='__main__':main()
