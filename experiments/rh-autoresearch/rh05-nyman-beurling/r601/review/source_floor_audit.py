"""Retained error-box obstruction at the stage-2804 twenty-fourth child.

This rules out sign certification by left/omission recovery alone under the
retained symmetric bounds. It makes no physical endpoint-realizability claim.
"""
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def b(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=150):return v.str(n,more=True)
def ob(v):return [st(v.lower()),st(v.upper())]
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

def main():
 ctx.prec=22000
 src=read(HERE/'independent_source.json');phy=read(HERE/'independent_physical.json');inp=read(ROOT/'r519/input.json')
 ck(src['program_sha256']==phy['program_sha256']==sha(HERE/'independent_acquisition.py'),'acquisition_program_identity')
 ck(phy['source_sha256']==sha(HERE/'independent_source.json'),'source_consumer_identity')
 ck(src['input_sha256']==phy['input_sha256']==sha(ROOT/'r519/input.json'),'one_original_input')
 ck(phy['common_cf_length']==2804 and phy['next_digit_range']==[23,24],'fixed_surviving_child24_case')
 sm=read(ROOT/'r519/smooth.json');phys=read(ROOT/'r558/joint_supplier.json')['physical']
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
 finite=arb(src['finite_grid']);Y=arb(phys['fresh_Y_ball_absolute_precision_retained']);yc=Q(int(inp['y_num']),int(inp['y_den']))
 child=Q(*map(int,phy['stage2804_children']['24']['center']));hh=b(abs(child-yc))
 nominal=smooth-finite.mid()+Y*b(child-yc)
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 physical_other=1/(2*scale)+green+hh*(14-hh.log()+arb(3)/2)
 errors={k:arb(v) for k,v in src['error_components'].items()}
 # The strongest possible recovery drops EVERY analytic debit but frequency.
 # It may move the ideal finite-grid center by at most this same-source sum.
 removable=sum((v.upper() for k,v in errors.items() if k!='source'),arb(0))
 maximum_shift=removable+physical_other.upper()
 retained=finite.rad()+errors['source'].lower()
 reachable_abs_upper=abs(nominal).upper()+maximum_shift.upper()
 ck(nominal<0 and retained.lower()>reachable_abs_upper.upper(),'zero_inside_retained_box_for_every_permitted_recovery_shift')
 margin=retained.lower()-reachable_abs_upper.upper()
 ck(margin>arb('1.75e-259'),'quantified_strict_method_obstruction')
 ck(phy['stage2804_children']['23']['sign']==1 and phy['stage2804_children']['24']['sign']==0 and phy['stage2804_children']['25']['sign']==-1,'original_child_signs_preserved')
 # Prospective replacement of the frequency cutoff; no new node is evaluated.
 ctx.prec=1664
 previous=load('r601_floor_discrepancy',ROOT/'r590/review/independent_checks.py')
 A,S=int(inp['A']),int(inp['S']);a=b(Q(int(inp['a_num']),int(inp['a_den'])))
 K,B=2**440,2**456;C2,C3=previous.discrepancy(A,S,K);D2,D3=previous.discrepancy(A,S,B);G2,G3=previous.discrepancy(A,S,S-1)
 mu=arb(1)/(6*arb(S)**2);tl=(-arb(27300)/90).exp();ts=(-arb(26701)/90).exp();n0=arb(2**432+1)
 newleft=mu*tl/2+b(C2)*tl**2/(2*arb(1).exp())+abs(a)*b(C3)*tl**3/18
 newfrequency=mu/K+b(D2)/(K+1)**2+b(G2)/(B+1)**2+abs(a)/3*(b(D3)/(K+1)**3+b(G3)/(B+1)**3)
 ck(n0*ts>3,'prospective_Abel_envelope_domain')
 newomission=(b(C2)+abs(a)*b(C3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
 forecast={k:arb(v) for k,v in src['error_components'].items()};forecast.update(left=newleft,source=newfrequency,omitted_r601_cutoff_increment=newomission)
 prospective_analytic=sum((v.upper() for v in forecast.values()),arb(0));prospective_total=finite.rad()+prospective_analytic
 ck(newfrequency<arb('7e-264') and newleft<arb('3.3e-263'),'prospective_cutoff_and_left_targets')
 out={'scope':'finite directed retained-box obstruction and prospective cost forecast only; no new acquisition or physical counterexample; not Lean','program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'independent_source.json'),'physical_sha256':sha(HERE/'independent_physical.json'),'input_sha256':sha(ROOT/'r519/input.json'),'nominal_child24_height':ob(nominal),'retained_finite_uncertainty':ob(finite.rad()),'retained_frequency_uncertainty':ob(errors['source']),'removable_analytic_debits':{k:st(v) for k,v in errors.items() if k!='source'},'maximum_removable_physical_uncertainty':ob(physical_other),'maximum_same_source_center_shift':ob(maximum_shift),'retained_radius_lower_bound':ob(retained),'maximum_reachable_center_magnitude':ob(reachable_abs_upper),'strict_obstruction_margin':ob(margin),'left_and_omission_recovery_alone_cannot_certify_child24_sign_under_retained_box':True,'actual_child24_sign_claimed':False,'box_endpoint_physical_realizability_claimed':False,'original_pair_exclusion_claimed':False,'prospective':{'K_bits':440,'B_bits':456,'h':'1/90','right':580,'left':27300,'new_left':{'first':-27300,'last':-26901,'nodes':400},'new_same_phase_cutoff_difference':{'first':-26900,'last':-26701,'old_bits':432,'new_bits':440,'nodes':200},'new_nodes_total':600,'new_frequency_debit':ob(newfrequency),'new_left_debit':ob(newleft),'new_omission_debit':ob(newomission),'prospective_analytic_radius':ob(prospective_analytic),'retained_finite_radius_plus_prospective_analytic':ob(prospective_total),'new_arithmetic_serialization_not_yet_charged':True,'future_signed_correction_uncomputed':True,'child24_sign_forecast_claimed':False},'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'source_floor_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('nominal_child24_height','maximum_same_source_center_shift','retained_radius_lower_bound','maximum_reachable_center_magnitude','strict_obstruction_margin','prospective','total_assertions')},indent=2))
if __name__=='__main__':main()
