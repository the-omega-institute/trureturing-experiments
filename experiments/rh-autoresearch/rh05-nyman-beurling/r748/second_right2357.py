"""One native full-K488 node and its complete strict second-right tail.

Conditional directed evidence; universal suppliers and Lean remain unverified.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()
def ck(p, key):
    assert p, key
    C[key] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def aa(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v, n=180): return v.str(n, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

def main():
    ctx.prec = 4096
    inp, prior, bank, old, src = map(rd, ['r519/input.json',
        'r747/signed_odd_tail.json','r665/acquired_node.json',
        'r742/second_right_discrete.json','r696/refined_source.json'])
    ck(sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'literal_input')
    for p, result in [('r747/signed_odd_tail.py',prior),('r742/second_right_discrete.py',old)]:
        ck(sha(ROOT/p)==result['program_sha256'], 'inherited_program_identity')
        for d,h in result['dependency_sha256'].items(): ck(sha(ROOT/d)==h, 'inherited_direct_dependency_identity')
    ck(bank['j']==old['last_acquired_j']==2355 and bank['remaining_indices']=='2357,2359,...'
       and old['first_strict_omitted_j']==2357 and old['index_step']==2
       and Q(bank['coordinate'])==Q(2355,360) and Q(bank['weight'])==Q(1,360)
       and bank['K_bits']==488, 'existing_bank_and_first_unacquired_node')
    ck(sha(ROOT/'r665/acquire_one_node.py')==bank['program_sha256'], 'bank_program_identity')
    ck(2357%2==1 and (2357-2354)%4!=0 and (2357-2356)%4!=0,
       'distinct_from_odd_right_and_native_RIGHT_banks')
    A,S,K=int(inp['A']),int(inp['S']),2**488
    yc,a=Q(int(inp['y_num']),int(inp['y_den'])),Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==Q(A,S) and a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,
       'literal_phase_and_physical_coefficient')
    t=(arb(2357)/360).exp()
    pair=load('pair748','r630/recover_carrier.py')
    jet=load('jet748','r501/flattened_laplace.py')
    node=pair.Paired(A,S,K+1,aa(a)).value(t)*t**3/720
    other=jet.extract(jet.Evaluator(K+1,A,S).flattened(t),aa(a))*t**3/720
    ck(node.overlaps(other) and abs(node-other)<arb('1e-1100'), 'paired_sevenjet_full_finite_source_agree')
    ck(node.rad()<arb('1e-1100') and node<0, 'signed_new_node_precision')
    h,w,T=arb(1)/180,arb(1)/360,(arb(2359)/360).exp()
    def envelope(t): return 5*w/48*t**3*(-t).exp()/(-(-t).expm1())**2
    ratio=(3*h-T*h.expm1()).exp()
    rawcap=envelope(T)/(1-ratio)
    radius=rawcap.upper()
    oldradius=arb(old['selected_complete_discrete_remainder']).upper()
    oldkey='selected_complete_discrete_remainder'
    ck(prior['retained_two_other_coset_remainders'][oldkey]==old['selected_complete_discrete_remainder'], 'literal_current_supplier_identity')
    ck(T>3 and 0<ratio<1 and 0<radius<oldradius and abs(node)<envelope(t), 'complete_tail_and_node_envelope_domain')
    ck(arb(0,oldradius).contains(node+arb(0,radius)), 'signed_head_plus_complete_strict_tail_nests')
    for k in [0,1,2,3,8,32,64,128]:
        tk=T*(k*h).exp()
        ck(envelope(tk*h.exp())/envelope(tk)<ratio, 'uniform_ratio_controls')
        ck(envelope(tk)<=envelope(T)*ratio**k if k else envelope(tk).overlaps(envelope(T)), 'geometric_majorant_controls')
        partial=envelope(T)*(1-ratio**(k+1))/(1-ratio)
        ck((partial+rawcap*ratio**(k+1)).overlaps(rawcap), 'finite_partition_plus_complete_remaining_majorant')
    # Small independent coefficient checks supplement the uniform polynomial proof.
    for den in range(2,21):
        for num in range(den+1):
            u=Q(num,den); b2=u*u-u+Q(1,6); b3=u*(u-Q(1,2))*(u-1)
            ck(abs(b2)<=Q(1,6) and abs(b3)<=Q(1,8), 'Bernoulli_coefficient_controls')
            for n in [1,2,7]:
                ck(abs((n*b2-a*b3/3)/2)<=Q(5,48)*n, 'literal_half_cubic_coefficient_controls')
    ctx.prec=60000
    errors,twelve,two=prior['all_twenty_original_components'],prior['retained_twelve_signed_occurrences'],prior['retained_two_whole_components']
    ck(len(errors)==20 and len(twelve)==12 and len(two)==2 and
       set(twelve)|set(two)|{'right','source','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors), 'all_twenty_original_occurrences')
    # The R747 odd-left signed center and radius supplement its retained lists.
    heads=prior['all_retained_centers']+[prior['signed_complete_tail_center']]
    oldcaps=prior['all_retained_radii']+[prior['complete_fourth_order_error']]
    ck(oldcaps.count(old['selected_complete_discrete_remainder'])==1, 'exactly_one_selected_remainder_replaced')
    caps=oldcaps.copy(); caps.remove(old['selected_complete_discrete_remainder'])
    center=sum(map(arb,heads),arb(0))
    complement=sum((arb(v).upper() for v in caps),arb(0))
    oldsource=center+arb(0,(complement+oldradius).upper())
    source=center+node+arb(0,(complement+radius).upper())
    ck(oldsource.contains(source), 'whole_twenty_occurrence_source_nests')
    ck(src['serialized_finite_radius']==prior['finite_serialization_retained'] and src['reverse_conversion_explicit_radius']==prior['reverse_conversion_retained'], 'serialization_and_reverse_conversion_retained')
    sm,phy,native=map(rd,['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
    cc=native['centers'][-1]; q,q0=int(cc['q']),int(cc['qprev'])
    U0=Q(*map(int,cc['r']))*q; ck(U0.denominator==1,'integer_chart_numerator')
    U0=int(U0); U1,rem=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0,'literal_decreasing_chart')
    x=lambda v:(P*Q(v)+R)/(D*Q(v)+E)
    x0=x(1); Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d,sc=aa(x0-yc),arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_same_W_and_Y_precision')
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda z:smooth-z+Y*d+arb(0,green)+arb(0,transport.upper())
    before,val=level(oldsource),level(source)
    for got,saved in zip([before.lower(),before.upper()],prior['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'whole_R747_parent_reproduced')
    ck(before.contains(val) and val<0,'whole_physical_subtraction_nests')
    m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-m<eps.log(),'full_uniform_propagation_cost')
    B0=aa(Q(int(sm['smooth_floor'])+1,scale))-sum((arb(v).lower() for v in heads),arb(0))+(Y*d).upper()+green+transport.upper()+complement.upper()
    rows=[]
    for v in map(Q,['101/200','253/500','507/1000','19/37','58/113','39/76','20/39','21/41','22/43','1/2']):
        point,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_displacement')
        ds,coord=aa(delta),sc+Y*aa(point-yc)
        ck(0<ds<arb(1)/2 and -1<coord<1,'tested_anchor_same_W')
        omega=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+m*ds-omega-eps,val.upper()+M*ds+omega+eps
        ck(abs(before.upper()+M*ds+omega+eps-hi-(oldradius+node-radius))<arb('1e-305'),'physical_source_subtraction_direction')
        anchor=(M*ds).upper()+omega.upper()+eps
        current=B0-node.lower()+radius+anchor
        best=B0-node.upper()-radius+anchor
        ck(current<hi and abs(current-hi)<arb('3e-305'),'individual_endpoint_upper_inside_ball')
        if v==Q(101,200): ck(lo>0,'requested_uniform_positive_sign')
        if v==Q(58,113): ck(hi<0,'requested_uniform_negative_sign')
        arg=(1000*point+1)/(2001*point+2)
        ck(point.denominator==D*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),'individual_endpoint_current_upper':st(current.upper()),'second_right_only_best_upper':st(best.lower()),'window_coordinate':st(coord),'physical_displacement':st(ds),'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator)})
    deps=['r747/signed_odd_tail.py','r747/signed_odd_tail.json','r742/second_right_discrete.py','r742/second_right_discrete.json','r665/acquire_one_node.py','r665/acquired_node.json','r519/input.json','r696/refined_source.json','r630/recover_carrier.py','r501/review/scalar_flatten.py','r501/flattened_laplace.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional one native full-K488 second_odd_right node and complete strict remainder','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'K_bits':488,'global_integrand_K_bits':496,'new_node_count':1,'nodes':[{'j':2357,'coordinate':'2357/360','weight':'1/360','value':st(node,650)}],'signed_new_head':st(node,650),'last_acquired_j':2357,'first_strict_omitted_j':2359,'index_step':2,'spacing':'1/180','weight':'1/360','T':st(T),'strict_ratio':st(ratio),'complete_strict_remainder':st(radius),'old_complete_second_right_radius':st(oldradius),'signed_head_plus_tail_interval':[st((node-radius).lower()),st((node+radius).upper())],'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,'all_twenty_original_components':errors,'all_retained_centers':heads,'all_retained_radii':caps,'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,'literal_N':'ceil(1/(2Delta))','anchored_errors_retained':True,'gap_barrier_retained':prior['gap_barrier_retained'],'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'second_right2357.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'NODE',st(node,35),'RADIUS',st(radius,35),'OLD',st(oldradius,35))
    print('PARENT',*[arb(v).str(35) for v in out['complete_parent_level_bounds']])
    for r in rows: print(r['v'],arb(r['uniform_right_lower']).str(26),arb(r['uniform_left_upper']).str(26),'FLOOR',arb(r['second_right_only_best_upper']).str(26))

if __name__=='__main__': main()
