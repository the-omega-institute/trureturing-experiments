"""Independent directed finite K488-to-K496 source acquisition.

The literal infinite physical reconstruction is still a premise. No Lean or
physical-pair exclusion is certified by these finite numerical checks.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys,time,math
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x,n=1000):return x.str(n,more=True)
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def load(name,p):
    s=spec_from_file_location(name,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m

def main():
    start=time.perf_counter();ctx.prec=4096
    inp,old=read('r519/input.json'),read('r655/refined_source.json')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','original_input')
    A,S=int(inp['A']),int(inp['S']);phase=Q(A,S);yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']));aa=ab(aq)
    ck(phase==yc%1,'literal_phase')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'both_full_moving_denominators')
    scalar=load('ind657_scalar','r501/review/scalar_flatten.py')
    jet=load('ind657_jet','r501/flattened_laplace.py')
    # Exact rational checks exercise the scalar Euclidean identity rather than
    # trusting a shared numerical approximation.
    for den in range(3,11):
      for num in (1,den-1):
       for ko,kn in ((1,4),(3,9),(7,18)):
        for a in (Q(-1),Q(-1,7)):
         direct=Q(0)
         for k in range(ko+1,kn+1):
          r=Q((num*k)%den,den);b2=r*r-r+Q(1,6);b3=r**3-Q(3,2)*r*r+r/2
          direct+=(k*b2-a*b3/3)*Q(2,3)**k
         got=scalar.scalar(num,den,kn+1,a,lambda c:Q(2,3)**c,Q)-scalar.scalar(num,den,ko+1,a,lambda c:Q(2,3)**c,Q)
         ck(direct==got,'small_literal_finite_difference')
    ko,kn=2**488,2**496
    ev={n:jet.Evaluator(n+1,A,S) for n in (ko,kn)}
    rows=[];acc=arb(0)
    reused='--reuse-acquisition' in sys.argv
    acquisition_program_sha256=None
    if reused:
        cached=read('r657/review/independent_increment.json')
        acquisition_program_sha256=cached.get('acquisition_program_sha256') or cached['program_sha256']
        ck(not cached['owner_r657_outputs_read'],'cached_independence_boundary')
        for path,digest in cached['dependency_sha256'].items():
            ck(sha(ROOT/path)==digest,'cached_fixed_dependency_identity')
        for i,row in enumerate(cached['nodes']):
            j=-123236+i
            ck(row['j']==j and row['coordinate']==str(Q(j,360)) and row['weight']=='1/360','cached_actual_geometry')
            value=arb(row['weighted_value'])
            ck(value.is_finite() and value.rad()<arb('1e-950'),'cached_outward_precision')
            rows.append(row);acc+=value
        ck(acc.overlaps(arb(cached['signed_added_block'])),'cached_whole_bank_enclosure_agreement')
    else:
        for j in range(-123236,-120805):
            T=(arb(j)/360).exp()
            def val(n):return scalar.scalar(A,S,n+1,aa,lambda c:(-c*T).exp(),arb,lambda c:(-c*T).expm1())
            value=T**3*(val(kn)-val(ko))/720
            ck(value.is_finite() and value.rad()<arb('1e-950'),'finite_node_precision')
            encoded=st(value)
            ck(arb(encoded).contains(value),'outward_saved_node')
            if (j+123236)%200==0 or j==-120806:
                other=T**3*(jet.extract(ev[kn].nested(T),aa)-jet.extract(ev[ko].nested(T),aa))/720
                ck(value.overlaps(other) and abs(value-other)<arb('1e-900'),'separate_nested_jet_comparison')
            rows.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','weighted_value':encoded})
            acc+=value
            if len(rows)%400==0:print(json.dumps({'nodes':len(rows),'seconds':time.perf_counter()-start}),flush=True)
    ck(len(rows)==2431==len({r['j'] for r in rows}),'exact_complete_2431_bank')
    prefix=load('ind657_prefix','r632/review/independent_source.py')
    reference=load('ind657_reference','r563/denominator_discrepancy.py')
    budgets={}
    for n in (ko,kn,2**512,S-1):
        bb=prefix.budget(phase,n);rr=reference.budget(phase,n)
        ck(bb==(rr['C2'],rr['C3']),'independent_exact_prefix_budget')
        budgets[n]=tuple(map(ab,bb))
    c2o,c3o=budgets[ko];c2n,c3n=budgets[kn];c2b,c3b=budgets[2**512];g2,g3=budgets[S-1]
    mu=1/(6*arb(S)**2);n0=arb(ko+1);h=arb(1)/360
    tail=mu/kn+2*c2b/arb(kn+1)**2+2*g2/arb(2**512+1)**2+abs(aa)/3*(2*c3b/arb(kn+1)**3+2*g3/arb(2**512+1)**3)
    T=(-arb(123236)/360).exp()
    left=mu*T+(c2o+c2n)*T*T/(2*arb(1).exp())+abs(aa)*(c3o+c3n)*T**3/18
    T=(-arb(120806)/360).exp()
    right=(c2n+mu*(kn-ko)/2+abs(aa)*c3n/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
    ck(n0*T>3,'complete_following_right_halfline_monotone')
    co=(3*arb.pi()/8).cos()
    stripM=1/(6*co**3*ko)+abs(aa)/(72*co**3*arb(ko)**2)
    disc=2*stripM/((2*arb.pi()*(3*arb.pi()/8)/h).exp()-1)
    residual=sum((x.upper() for x in (tail,left,right,disc)),arb(0))
    ck(residual<arb('2.285469e-296'),'complete_composite_source_residual')
    ck(abs(acc)+residual<arb(old['error_components']['source']),'signed_acquisition_nested_in_old_source_debit')
    ctx.prec=60000
    correction=arb(st(acc));errors=dict(old['error_components']);errors['source']=st(residual,180)
    for key,value in old['error_components'].items():
        ck(arb(errors[key])>0,'all_twenty_positive')
        if key!='source':ck(errors[key]==value,'nineteen_other_strings_byte_exact')
    finite=arb(old['finite_grid'])+correction
    encoded=st(finite);fin=arb(encoded)
    ck(fin.contains(finite) and fin.rad()>=arb(old['finite_grid']).rad(),'full_inherited_finite_radius_retained')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    complete=fin+arb(0,analytic.upper())
    ck(arb(old['complete_source']).contains(complete),'full_refined_source_nested_no_coarse_union')
    src={'input_sha256':old['input_sha256'],'previous_source_sha256':sha(ROOT/'r655/refined_source.json'),
      'K_bits':496,'B_bits':512,'h':'1/360','strip_half_width':'3*pi/8','signed_added_block':st(correction),
      'finite_grid':encoded,'serialized_finite_radius':st(fin.rad(),180),'error_components':errors,
      'analytic_radius':st(analytic,180),'complete_source':st(complete),
      'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
      'full_infinite_source_tail_retained':True,'old_coarse_complete_source_unioned_into_fine':False,
      'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False}
    # Reconstruct the literal positive-orientation physical parent directly.
    sm,phy,native=[read(p) for p in ('r519/smooth.json','r558/joint_supplier.json','r611/native_child.json')]
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
    u0=int(Q(*map(int,cc['r']))*q);u1=(u0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    d9,p9=39554*q+8131*q0,39554*u0+8131*u1
    d10,p10=372871*q+76650*q0,372871*u0+76650*u1
    d11,p11=d10+d9,p10+p9
    ck(u1*q-u0*q0==1 and p11*d10-p10*d11==1,'literal_positive_physical_determinants')
    phys=lambda s:(p11*s+p10)/(d11*s+d10)
    w=Q(569074,2768313);parent=phys(Q(4,3));D=4*d11+3*d10;p=4*p11+3*p10;inv=d11+d10
    ck(parent==Q(p,D)==(u0+u1*w)/(q+q0*w),'same_original_parent')
    ck(D==2768313*q+569074*q0 and p*inv%D==1,'full_denominator_and_actual_inverse')
    ck(len(str(D))==1462 and len(str(((1000*parent+1)/(2001*parent+2)).denominator))==4097,'full_original_H_denominator_sizes')
    for i in range(1,21):
      for sign in (-1,1):
        eps=sign*Q(i,10000);disp=D*D*(phys(Q(4,3)+eps)-parent)
        ck(disp==9*eps/(1+Q(3*d11,D)*eps),'both_physical_parent_orientations')
        ck(Q(inv,D)+1/disp==Q(1,3)+1/(9*eps),'both_parent_reciprocal_phases')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);scale=arb(10)**4037
    ck(sm['smooth_floor_places']==4037,'actual_smooth_floor')
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    # Preserve both finite-plus-errors and saved complete carrier.
    physical_source=(fin+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx=ab(x-yc);ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'same_original_fixed_T0_window')
        return smooth-physical_source+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    value=level(parent);delta=5*arb(D)/Y;c=1-(2*arb.pi()).log()+arb.const_euler()
    up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp=-2*arb(D).log()+c+arb(2).log()+delta+1
    window=up+(2*arb(D)).log()-(up+kp).log()
    ck(delta<arb(1)/4 and up+kp>1,'full_parent_straddle_window_domain')
    excluded=bool((value>0 or value<0) and -(abs(value)/2).log()<window)
    # Same-root t band follows the unchanged full source consumer.
    fa=level(Q(5*u0+u1,B));qs=4*q+q0
    E2=2*(2+arb(qs).log()+5/Y)/arb(qs)**2+8/arb(qs)**3+2/arb(qs)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    inverse=lambda t:(10379-ab(3997+10379*H)*t)/(ab(4421+11480*H)*t-11480)
    sl,su=inverse(tlo),inverse(thi)
    ck(arb('1.30021645567910')<sl<su<arb('1.36383406229735'),'same_original_pair_band_preserved')
    if value>0:ck(su<arb(4)/3,'positive_parent_places_both_original_roots_left')
    if value<0:ck(sl>arb(4)/3,'negative_parent_places_both_original_roots_right')
    out={'scope':'independent finite signed acquisition and conditional unchanged physical consumer',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{s:sha(ROOT/s) for s in ('r519/input.json','r655/refined_source.json','r501/review/scalar_flatten.py','r501/flattened_laplace.py','r632/review/independent_source.py','r563/denominator_discrepancy.py')},
      'owner_r657_outputs_read':False,'nodes_reused_from_saved_outward_acquisition':reused,
      'acquisition_program_sha256':acquisition_program_sha256 or sha(Path(__file__)),
      'node_count':len(rows),'nodes':rows,'signed_added_block':st(correction),
      'correction_radius':st(correction.rad(),180),'new_infinite_tail':st(tail,180),'complete_left_grid':st(left,180),
      'complete_right_grid':st(right,180),'complete_strip_discretization':st(disc,180),
      'composite_source_debit':st(residual,180),'source':src,
      'consumer':{'parent_native_w':str(w),'parent_s':'4/3','parent_level_bounds':[st(value.lower(),180),st(value.upper(),180)],
        'parent_contains_zero':value.contains(0),'parent_straddle_excluded':excluded,
        'parent_straddle_log_window_lower':st(window.lower(),180),'actual_s_band':[st(sl.lower(),180),st(su.upper(),180)],
        'literal_N_gap_barrier_retained':True,
        'inherited_necessary_gap_log_lower':read('r656/review/independent_twelfth.json')['necessary_gap_log_lower'],
        'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False},
      'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
    (HERE/'independent_increment.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('node_count','signed_added_block','composite_source_debit','consumer','total_assertions','seconds')},indent=2),flush=True)
if __name__=='__main__':main()
