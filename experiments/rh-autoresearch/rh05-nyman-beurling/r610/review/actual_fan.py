"""Independent uniform physical-interval envelopes for the original even fan.

Conditional on the retained literal physical supplier; not Lean acceptance.
"""
from independent_acquisition import *
def main():
 ctx.prec=22000;start=time.perf_counter();src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json')
 ck(not src['owner_r610_read'] and not phy['owner_r610_read'],'independent_inputs')
 ck(src['program_sha256']==sha(HERE/'independent_acquisition.py') and phy['program_sha256']==sha(HERE/'independent_physical.py') and phy['source_sha256']==sha(HERE/'independent_source.json'),'independent_input_identity')
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json');yc=Q(int(inp['y_num']),int(inp['y_den']))
 source=(arb(src['finite_grid'])+arb(0,sum((arb(v).upper() for v in src['error_components'].values()),arb(0)).upper())).union(arb(src['complete_source']))
 sc=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*sc)+arb(0,(1/(2*sc)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 Fa=smooth-source+arb(0,green);Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 ck(Y>0,'positive_affine_slope')
 c=phy['centers'][0];ck((c['stage'],c['epsilon'])==(2825,-1),'unchanged_odd_stage')
 r=Q(*map(int,c['r']));q,qp=int(c['q']),int(c['qprev']);child=lambda n:r-Q(1,q*(n*q+qp))
 lo,hi=[Q(*map(int,v)) for v in phy['original_root_band']]
 ck(child(3)<lo<hi<child(4),'both_original_roots_in_actual_child3_tube')
 def envelope(a,z):
  ck(a<z,'oriented_interval')
  ck(max(abs(arb(sm['original_window_coordinate'])+Y*b(a-yc)),abs(arb(sm['original_window_coordinate'])+Y*b(z-yc)))<1,'whole_interval_supplier_domain')
  h=b(max(abs(a-yc),abs(z-yc)));ck(0<h<1,'modulus_monotonicity_domain')
  m=h*(14-h.log()+arb(3)/2)
  return (Fa+Y*b(a-yc)-m).lower(),(Fa+Y*b(z-yc)+m).upper()
 neg=envelope(child(1),child(3));pos=envelope(child(4),r)
 ck(neg[1]<0 and pos[0]>0,'complete_oriented_fan_sign_exclusion')
 for n in range(4,1005):
  ck(child(4)<=child(n)<child(n+1)<r,'finite_full_denominator_orientation_check')
  ck(child(n).denominator==n*q+qp,'full_child_denominator')
 out={'scope':'conditional independent uniform physical interval fan; no pair exclusion or root existence; not Lean','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),'negative_segment':[pair(child(1)),pair(child(3))],'negative_envelope':[st(v,150) for v in neg],'positive_segment':[pair(child(4)),pair(r)],'positive_envelope':[st(v,150) for v in pos],'all_children_n_ge4_positive_by_monotone_geometry':True,'children1_through2_negative':True,'only_child3_contains_original_pair_tube':True,'original_pair_exclusion_claimed':False,'root_existence_claimed':False,'Lean_verification_claimed':False,'owner_r610_read':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
 (HERE/'actual_fan.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k.endswith('envelope') or k in ('scope','total_assertions','seconds')},indent=2))
if __name__=='__main__':main()
