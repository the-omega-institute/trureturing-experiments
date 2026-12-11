"""Acquire a literal finite K488-to-K496 increment and its complete residual.

Directed numerical evidence is conditional on the infinite physical source
and original absolutely continuous suppliers, without Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys, time
from flint import arb, ctx
assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
COUNT=Counter()
FIXED='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
OLD='3eca17192a1c7904d3b2c378fb1be8ff8a118794e33f9f58d3ff15337ae820a7'
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def st(x,n=900):return x.str(n,more=True)
def load(n,p):
    s=spec_from_file_location(n,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m

def main():
    start=time.perf_counter();ctx.prec=3072
    inp,old=read('r519/input.json'),read('r655/refined_source.json')
    ck(sha(ROOT/'r519/input.json')==FIXED==old['input_sha256'],'fixed_original_input')
    ck(sha(ROOT/'r655/refined_source.json')==OLD,'fixed_complete_predecessor')
    A,S=int(inp['A']),int(inp['S']);phase=Q(A,S)
    yc=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']))
    ck(phase==yc%1,'literal_original_phase')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'both_original_moving_denominators')
    pair=load('r657_paired','r630/recover_carrier.py')
    # Direct finite sums independently check the reused paired recurrence.
    for den in range(2,10):
        for num in (1,den-1):
            for cutoff in (3,9,25):
                e=pair.Paired(num,den,cutoff+1,ab(Q(-2,7)))
                t=arb(2)/3;want=arb(0)
                for n in range(1,cutoff+1):
                    u=ab(Q((n*num)%den,den));b2=u*u-u+ab(Q(1,6));b3=u**3-ab(Q(3,2))*u*u+u/2
                    want+=(-n*t).exp()*(n*b2-ab(Q(-2,7))*b3/3)
                ck(e.value(t).overlaps(want) and abs(e.value(t)-want)<arb('1e-800'),'literal_small_finite_B2_B3_recurrence')
    K,Knew,Bnew=2**488,2**496,2**512
    ev={b:pair.Paired(A,S,2**b+1,ab(aq)) for b in (488,496)}
    rows=[];added=arb(0)
    for j in range(-123236,-120805):
        t=(arb(j)/360).exp()
        v=(ev[496].value(t)-ev[488].value(t))*t**3/720
        ck(v.is_finite() and v.rad()<arb('1e-650'),'directed_actual_weighted_increment')
        encoded=st(v)
        ck(arb(encoded).contains(v),'outward_weighted_node_serialization')
        rows.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','weighted_increment':encoded})
        added+=v
        if len(rows)%500==0:print(json.dumps({'nodes':len(rows),'seconds':time.perf_counter()-start}),flush=True)
    ck(len(rows)==2431 and [r['j'] for r in rows]==list(range(-123236,-120805)),'exact_requested_complete_bank')
    ck(added.rad()<arb('1e-650'),'complete_signed_increment_arithmetic_precision')
    dep=['r519/input.json','r655/refined_source.json','r630/recover_carrier.py','r501/review/scalar_flatten.py','r563/denominator_discrepancy.py']
    budget=load('r657_budget','r563/denominator_discrepancy.py')
    bo,bn,ba,bg=[budget.budget(phase,b) for b in (K,Knew,Bnew,S-1)]
    c2o,c3o,c2n,c3n,c2a,c3a,g2,g3=[ab(x) for x in (bo['C2'],bo['C3'],bn['C2'],bn['C3'],ba['C2'],ba['C3'],bg['C2'],bg['C3'])]
    mu=1/(6*arb(S)**2);aa=abs(ab(aq));h=arb(1)/360;n0=arb(K+1)
    source=mu/Knew+2*c2a/arb(Knew+1)**2+2*g2/arb(Bnew+1)**2+aa/3*(2*c3a/arb(Knew+1)**3+2*g3/arb(Bnew+1)**3)
    def left(M):
        t=(-arb(M)*h).exp()
        return mu*t+(c2o+c2n)*t*t/(2*arb(1).exp())+aa*(c3o+c3n)*t**3/18
    def right(J):
        t=(arb(J)*h).exp()
        return (c2n+mu*(Knew-K)/2+aa*c3n/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
    l,r=left(123236),right(-120806)
    ck(l<arb('1e-296')<left(123235),'left_endpoint_minimal_at_target')
    ck(n0*(-arb(120806)*h).exp()>3 and r<arb('1e-296')<right(-120807),'complete_right_endpoint_minimal_at_target')
    b=3*arb.pi()/8;co=b.cos()
    stripM=1/(6*co**3*K)+aa/(72*co**3*arb(K)**2)
    disc=2*stripM/((2*arb.pi()*b/h).exp()-1)
    composite=source+l+r+disc
    ck(composite<arb('2.285469e-296'),'complete_source_plus_increment_residual')
    for k,v in old['error_components'].items():ck(arb(v)>0,'twenty_original_positive_allowances')
    errors=dict(old['error_components']);errors['source']=st(composite,180)
    ck(len(errors)==20 and all(v==old['error_components'][k] for k,v in errors.items() if k!='source'),'nineteen_other_strings_byte_unchanged')
    finite=arb(old['finite_grid'])+added
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    complete=finite+arb(0,analytic.upper())
    ck(finite.rad()>=arb(old['finite_grid']).rad(),'inherited_finite_radius_preserved')
    ck(complete.rad()<arb(old['complete_source']).rad(),'complete_current_source_refined')
    ck(arb(old['complete_source']).contains(complete),'same_complete_source_nested')
    out={'scope':'conditional finite increment acquisition; physical infinite realization unverified',
         'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,'previous_source_sha256':OLD,
         'dependency_sha256':{p:sha(ROOT/p) for p in dep},'bits':3072,'K_bits':496,'old_K_bits':488,'B_bits':512,
         'h':'1/360','strip_half_width':'3*pi/8','first_j':-123236,'last_j':-120806,'new_signed_nodes':2431,'nodes':rows,
         'signed_added_block':st(added),'increment_arithmetic_radius':st(added.rad(),180),
         'full_infinite_source_tail':st(source,180),'complete_left_increment_residual':st(l,180),
         'complete_right_increment_residual':st(r,180),'increment_strip_discretization':st(disc,180),
         'composite_source_debit':st(composite,180),'old_source_debit':old['error_components']['source'],
         'old_finite_radius':st(arb(old['finite_grid']).rad(),180),'raw_finite_radius':st(finite.rad(),180),
         'finite_grid':st(finite),'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),
         'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
         'old_coarse_complete_source_unioned_into_fine':False,'full_infinite_source_tail_retained':True,
         'fixed_T0_changed':False,'literal_N_changed':False,'physical_realization_verified':False,
         'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0}
    for k,v in [('finite_grid',finite),('complete_source',complete),('signed_added_block',added)]:ck(arb(out[k]).contains(v),'complete_carrier_serialized_outward')
    out['assertions'],out['total_assertions']=dict(COUNT),sum(COUNT.values())
    out['seconds']=time.perf_counter()-start
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    consume(out)
    print(json.dumps({k:out[k] for k in ('new_signed_nodes','signed_added_block','full_infinite_source_tail','composite_source_debit','raw_finite_radius','analytic_radius','total_assertions','seconds')},indent=2),flush=True)

def consume(src):
    ctx.prec=60000
    paths=('r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r656/twenty_four_integral_return.json')
    inp,sm,phy,native,prev=[read(p) for p in paths]
    qc=native['centers'][-1];q,q0=int(qc['q']),int(qc['qprev'])
    U0=int(Q(*map(int,qc['r']))*q);U1=(U0*q0+1)//q
    ck(U1*q-U0*q0==1,'original_positive_unimodular_chart')
    D9,P9=39554*q+8131*q0,39554*U0+8131*U1
    D10,P10=372871*q+76650*q0,372871*U0+76650*U1
    D11,P11=D10+D9,P10+P9
    parent=Q(4*P11+3*P10,4*D11+3*D10);DD=4*D11+3*D10
    ck(parent==(U0+U1*Q(569074,2768313))/(q+q0*Q(569074,2768313)),'literal_original_X_parent')
    ck((4*P11+3*P10)*(D11+D10)%DD==1,'complete_physical_parent_inverse')
    yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'unchanged_4037_place_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    d=ab(parent-yc)
    ck(-1<arb(sm['original_window_coordinate'])+Y*d<1,'actual_original_physical_transport_window')
    transport=abs(d)*(arb(31)/2-abs(d).log())
    value=smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    c=1-(2*arb.pi()).log()+arb.const_euler();dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    sign=1 if value>0 else -1 if value<0 else 0
    straddle=None
    if sign:
        straddle=-(abs(value)/2).log()
        ck(straddle<window,'conditional_parent_straddle_excluded')
    threshold=(value.rad().upper()-abs(value.mid()))/2
    ordered=sorted(((arb(v).upper(),k) for k,v in src['error_components'].items()),reverse=True)
    out={'scope':'conditional original physical parent; two-root exclusion not proved','program_sha256':sha(Path(__file__)),
         'source_sha256':sha(HERE/'refined_source.json'),'input_sha256':FIXED,'supplier_sha256':{p:sha(ROOT/p) for p in paths},
         'native_w':'569074/2768313','V12_parent':'4/3','original_parent':str(parent),'parent_denominator':str(DD),
         'parent_modular_inverse':str(D11+D10),'parent_physical_denominator_digits':len(str(DD)),
         'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'parent_level_bounds':[st(value.lower(),180),st(value.upper(),180)],'parent_level_contains_zero':value.contains(0),
         'parent_sign':sign,'parent_straddle_log_window_lower':st(window.lower(),180),
         'parent_straddle_log_magnitude_upper':st(straddle.upper(),180) if straddle is not None else None,
         'necessary_gap_log_lower':prev['necessary_gap_log_lower'],'single_radius_separation_threshold':st(threshold,180),
         'largest_analytic_components':[[k,st(v,180)] for v,k in ordered],
         'actual_finite_radius':st(arb(src['finite_grid']).rad(),180),'complete_analytic_radius':st(analytic,180),
         'all_twenty_allowances_retained':True,'other_nineteen_strings_unchanged':True,'both_original_equations_retained':True,
         'fixed_T0_changed':False,'literal_N_changed':False,'all_original_denominators_retained':True,
         'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('parent_level_bounds','parent_level_contains_zero','parent_sign','parent_straddle_log_magnitude_upper','parent_straddle_log_window_lower','single_radius_separation_threshold','total_assertions')},indent=2),flush=True)

if __name__=='__main__':main()
