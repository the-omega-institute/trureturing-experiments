"""Complete RIGHT128 increment and conditional twenty-occurrence physical consumer.

Original universal-prefix and infinite physical suppliers remain assumptions.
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
def st(v, n=220): return v.str(n, more=True)
def outward(v, n=650):
    text = st(v,n)
    if arb(text).contains(v): return text
    allowance = max(v.rad(), abs(v.mid())*arb(10)**(2-n)).upper()
    for _ in range(8):
        text = st(v+arb(0,allowance),n)
        if arb(text).contains(v): return text
        allowance *= 2
    raise ArithmeticError('outward uncertain-head serialization failed')
def load(name,p):
    spec=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(spec);spec.loader.exec_module(m)
    return m

def main():
    ctx.prec=4096
    inp, old, right, src = map(rd,[
        'r519/input.json','r750/left1088.json',
        'r735/signed_composite_right.json','r696/refined_source.json'])
    ck(sha(ROOT/'r519/input.json') ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'literal_original_input')
    for doc,p in [(old,'r750/left1088.py'),(right,'r735/signed_composite_right.py')]:
        ck(sha(ROOT/p)==doc['program_sha256'],'inherited_program_identity')
        for d,hsh in doc['dependency_sha256'].items():
            ck(sha(ROOT/d)==hsh,'inherited_direct_mathematical_inputs')
    inherited=[]
    for p in ['r734/signed_composite_right.json','r735/signed_composite_right.json']:
        for z in rd(p)['nodes']:
            ck(z['coordinate']==str(Q(z['j'],360)) and z['weight']=='1/360',
               'actual_inherited_RIGHT96_coordinate_weight')
            inherited.append(z['j'])
    ck(inherited==list(range(-120805,-120709)) and right['last_head_j']==-120710
       and right['first_strict_remaining_j']==-120709 and right['total_head_terms']==96,
       'complete_actual_RIGHT96_bank_endpoint')
    left=[]
    for p in ['r736/signed_composite_left.json','r737/signed_composite_left.json',
              'r743/left384.json','r744/left448.json','r749/left512.json','r750/left1088.json']:
        left += [z['j'] for z in rd(p)['nodes']]
    ck(left==list(range(-123237,-124325,-1)) and len(left)==1088,
       'complete_LEFT1088_retained')
    ck([z['j'] for z in rd('r657/refined_source.json')['nodes']]
       ==list(range(-123236,-120805)),'complete_original_composite_bank')
    fresh=list(range(-120709,-120677))
    ck(len(fresh)==32 and not set(fresh)&(set(inherited)|set(left)|set(range(-123236,-120805))),
       'exact32_fresh_nodes_disjoint_from_every_increment_bank')
    ck(old['RIGHT96_head_retained']==right['signed_head']
       and old['RIGHT96_remainder_retained']==right['selected_complete_remainder'],
       'literal_RIGHT96_occurrence')
    A,S,K,L=int(inp['A']),int(inp['S']),2**488,2**496
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==Q(A,S) and aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001)))
       and abs(aq)<1,'original_phase_full_physical_coefficient')
    disc=load('disc751','r563/denominator_discrepancy.py')
    b=disc.budget(Q(A,S),L)
    mu=Q(1,6*S*S);n0=K+1
    Dq=b['C2']+mu*(L-K)/2+abs(aq)*b['C3']/(3*n0)
    ck(str(b['C2'])==right['prefix_C2'] and str(b['C3'])==right['prefix_C3']
       and str(mu)==right['mean'] and str(Dq)==right['D'],
       'original_prefix_budget_values_not_universal_proof')
    D,a,h,w=aa(Dq),aa(aq),aa(Q(1,360)),aa(Q(1,360))
    def cap(j):
        T=(j*h).exp();first=T*h.exp()
        ck(n0*T>3,'complete_following_halfline_decreasing')
        ratio=(3*h-n0*first*h.expm1()).exp()
        ck(0<ratio<1,'complete_strict_ratio_absolute_summability')
        integral=w/h*D*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)
        geometric=w*D*n0*first**3*(-n0*first).exp()/(1-ratio)
        ck(0<geometric and 0<integral,'both_complete_caps_positive')
        return min(integral.upper(),geometric.upper()),integral,geometric,ratio
    oldradius,*_=cap(-120710)
    ck(arb(right['selected_complete_remainder']).contains(oldradius),
       'entire_inherited_RIGHT96_radius_reproduced')
    pair=load('pair751','r630/recover_carrier.py')
    evaluators={n:pair.Paired(A,S,n+1,a) for n in [K,L]}
    nodes=[];freshhead=arb(0)
    for j in fresh:
        t=(j*h).exp()
        value=(evaluators[L].value(t)-evaluators[K].value(t))*w*t**3/2
        ck(value.rad()<arb('1e-900'),'directed_paired_node_precision')
        envelope=w*D*n0*t**3*(-n0*t).exp()
        ck(abs(value)<envelope,'actual_node_original_prefix_full_envelope')
        text=st(value,650)
        ck(arb(text).contains(value),'outward_serialized_node')
        nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':text})
        freshhead+=value
    radius,integral,geometric,ratio=cap(fresh[-1])
    ck(arb(0,oldradius).contains(freshhead+arb(0,radius)),
       'fresh_head_plus_complete_strict_tail_nested')
    T=(fresh[-1]*h).exp();first=T*h.exp()
    # Every partition keeps an infinite geometric continuation.
    for count in [0,1,2,8,32,128]:
        finite=arb(0)
        for k in range(1,count+1):
            t=T*(k*h).exp()
            finite+=w*D*n0*t**3*(-n0*t).exp()
            if k<count:
                next_ratio=(3*h-n0*t*h.expm1()).exp()
                ck(next_ratio.overlaps(ratio) if k==1 else next_ratio<ratio,
                   'complete_tail_ratios_nonincreasing')
        continuation=cap(fresh[-1]+count)[0]
        ck(finite+continuation<=geometric or abs(finite+continuation-geometric)<arb('1e-1200'),
           'complete_envelope_partition_bound')
    righthead=arb(right['signed_head'])+freshhead
    headtext=outward(righthead)
    ck(arb(headtext).contains(righthead),'outward_cumulative_RIGHT128_head')
    ctx.prec=60000
    two=old['retained_two_suppliers']
    fixed_composite=[*two.values(),old['selected_complete_remainder'],
                     old['serialization_surcharge_retained']]
    fixedcomp=sum((arb(v).upper() for v in fixed_composite),arb(0))
    ck(abs(fixedcomp+arb(old['RIGHT96_remainder_retained']).upper()
           -arb(old['new_composite_radius']))<arb('1e-470'),
       'complete_old_composite_rebuilt_from_individual_suppliers')
    newcomp=(fixedcomp+radius).upper()
    heads=old['all_retained_centers'];radii=old['all_retained_radii']
    ck(len(heads)==len(radii)==20 and old['all_twenty_original_components']==src['error_components']
       and len(src['error_components'])==20,'all_twenty_original_occurrences')
    ck(heads.count(old['RIGHT96_head_retained'])==1
       and radii.count(old['new_composite_radius'])==1,'replace_exactly_one_right_head_and_composite_radius')
    newheads=heads.copy();newradii=radii.copy()
    newheads.remove(old['RIGHT96_head_retained']);newheads.append(headtext)
    newradii.remove(old['new_composite_radius']);newradii.append(st(newcomp))
    second=rd('r748/second_right2357.json')
    ck(second['signed_new_head'] in newheads and second['complete_strict_remainder'] in newradii,
       'second_right2357_head_and_complete2359_tail_retained')
    ck(old['signed_head'] in newheads,'LEFT1088_head_retained')
    unchanged_heads=heads.copy();unchanged_heads.remove(old['RIGHT96_head_retained'])
    unchanged_radii=radii.copy();unchanged_radii.remove(old['new_composite_radius'])
    ck(all(newheads.count(v)==heads.count(v) for v in unchanged_heads)
       and all(newradii.count(v)==radii.count(v) for v in unchanged_radii),
       'every_other_center_and_radius_retained_with_multiplicity')
    before_source=sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in radii),arb(0)).upper())
    totalrad=sum((arb(v).upper() for v in newradii),arb(0))
    source=sum(map(arb,newheads),arb(0))+arb(0,totalrad.upper())
    ck(before_source.contains(source),'complete_twenty_occurrence_source_nests')
    sm,phy,cc=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q
    ck(U0.denominator==1,'integer_original_chart_numerator')
    U0=int(U0);U1,rem=divmod(U0*q0+1,q)
    D60,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R0*D60==-1 and D60>0 and E>0,
       'literal_decreasing_original_chart_with_full_denominators')
    def x(v):
        v=Q(v);return (P*v+R0)/(D60*v+E)
    x0=x(1);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d=aa(x0-yc);sc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_in_same_original_W')
    ck(sm['smooth_floor_places']==4037,'full4037_place_smooth_floor_retained')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    def level(z): return smooth-z+Y*d+arb(0,green)+arb(0,transport.upper())
    before,val=level(before_source),level(source)
    for got,saved in zip([before.lower(),before.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'complete_R750_physical_endpoints_reproduced')
    ck(before.contains(val) and val<0,'complete_physical_subtraction_nested')
    fixedradii=radii.copy();fixedradii.remove(old['new_composite_radius'])
    fixedradii+=fixed_composite
    fixedrad=sum((arb(v).upper() for v in fixedradii),arb(0))
    B0=aa(Q(int(sm['smooth_floor'])+1,scale))-sum((arb(v).lower() for v in newheads),arb(0))
    B0+=(Y*d).upper()+green+transport.upper()+fixedrad
    m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-m<eps.log(),'entire_uniform_exterior_transport_cost')
    rows=[]
    for v in map(Q,['81/160','2531/5000','1013/2000','507/1000','127/250',
                    '20/39','101/197','81/158','61/119','21/41','1/2']):
        point=x(v);delta=point-x0;ds=aa(delta);coord=sc+Y*aa(point-yc)
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0,'exact_full_denominator_displacement')
        ck(0<ds<arb(1)/2 and -1<coord<1,'tested_anchor_in_same_original_W')
        omega=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+m*ds-omega-eps,val.upper()+M*ds+omega+eps
        anchor=(M*ds).upper()+omega.upper()+eps
        current,best=B0+radius+anchor,B0-radius+anchor
        ck(current<hi and abs(current-hi)<arb('3e-305'),'direct_individual_upper_enclosed_by_ball')
        ck(abs(before.upper()+M*ds+omega+eps-hi
               -(oldradius+freshhead-radius))<arb('3e-305'),'physical_source_subtraction_direction')
        if v==Q(81,160): ck(lo>0,'requested_positive_uniform_exterior_sign')
        if v==Q(81,158): ck(hi<0,'requested_negative_uniform_exterior_sign')
        arg=(1000*point+1)/(2001*point+2)
        ck(point.denominator==D60*v.numerator+E*v.denominator,'literal_reduced_physical_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
                     'individual_current_upper':st(current.upper()),'RIGHT128_only_best_upper':st(best.lower()),
                     'LEFT1088_only_best_upper':st((current-2*arb(old['selected_complete_remainder']).upper()).lower()),
                     'window_coordinate':st(coord),'physical_displacement':st(ds),
                     'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator)})
    deps=['r519/input.json','r750/left1088.py','r750/left1088.json','r735/signed_composite_right.py',
          'r735/signed_composite_right.json','r734/signed_composite_right.json','r657/refined_source.json',
          'r696/refined_source.json','r563/denominator_discrepancy.py','r630/recover_carrier.py',
          'r501/review/scalar_flatten.py','r519/smooth.json','r558/joint_supplier.json',
          'r611/native_child.json','r748/second_right2357.json']
    out={'scope':'conditional RIGHT128 with complete twenty-occurrence physical consumer',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
         'trureturing_input_commit':'805cb53efdb89830c4c8da05fb24ea4c6c5f0551',
         'K_bits':488,'L_bits':496,'new_node_count':32,'prior_endpoint':-120710,
         'first_head_j':fresh[0],'last_head_j':fresh[-1],'first_strict_remaining_j':fresh[-1]+1,
         'total_head_terms':128,'index_step':1,'spacing':'1/360','weight':'1/360','nodes':nodes,
         'fresh_signed_head':st(freshhead,650),'signed_head':headtext,
         'D':str(Dq),'prefix_C2':str(b['C2']),'prefix_C3':str(b['C3']),'mean':str(mu),
         'integral_cap':st(integral),'geometric_cap':st(geometric),'strict_next_ratio':st(ratio),
         'selected_complete_remainder':st(radius),
         'selected_method':'geometric' if geometric<integral else 'integral',
         'new_composite_radius':st(newcomp),'retained_two_suppliers':two,
         'LEFT1088_head_retained':old['signed_head'],'LEFT1088_remainder_retained':old['selected_complete_remainder'],
         'serialization_surcharge_retained':old['serialization_surcharge_retained'],
         'all_twenty_original_components':old['all_twenty_original_components'],
         'all_retained_centers':newheads,'all_retained_radii':newradii,
         'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,
         'literal_N':'ceil(1/(2Delta))','gap_barrier_retained':old['gap_barrier_retained'],
         'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,
         'both_anchored_errors_retained':True,'universal_prefix_validity_verified':False,
         'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,
         'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
         'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'right128.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'FRESH',st(freshhead,32),'RADIUS',st(radius,32),flush=True)
    print('PARENT',*[arb(v).str(32) for v in out['complete_parent_level_bounds']],flush=True)
    for row in rows:
        print(row['v'],arb(row['uniform_right_lower']).str(25),arb(row['uniform_left_upper']).str(25),
              'RIGHT_FLOOR',arb(row['RIGHT128_only_best_upper']).str(25),flush=True)

if __name__=='__main__': main()
