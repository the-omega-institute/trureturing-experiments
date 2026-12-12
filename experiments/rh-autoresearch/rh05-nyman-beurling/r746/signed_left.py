"""Signed complete second-left tail from exact degree-three floor moments.

Python 3.12+, python-flint; conditional directed evidence, not Lean proof.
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
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def bern(q, d):
    q = q % 1
    return q*q-q+Q(1,6) if d == 2 else q*(q-Q(1,2))*(q-1)

def leading(A, S, K, a, moment):
    """Use n=0,...,K; its n=0 summand vanishes in both moments."""
    mm = lambda p,r: moment(p,r,K+1,A,0,S)
    x = Q(A,S)
    v1,v2,v3 = mm(1,0),mm(2,0),mm(3,0)
    m11,m21,m12 = mm(1,1),mm(2,1),mm(1,2)
    b2 = x*x*v3-2*x*m21+m12-x*v2+m11+v1/6
    b3 = x**3*v3-3*x*x*m21+3*x*m12-mm(0,3)
    b3 -= Q(3,2)*(x*x*v2-2*x*m11+mm(0,2))
    b3 += (x*v1-mm(0,1))/2
    return b2-a*b3/3, b2, b3

def main():
    ctx.prec = 4096
    sys.path.insert(0,str(ROOT/'r535/review'))
    fm = load('stack746','r535/review/floor_moment_stack.py')
    for S in range(2,10):
        for A in [1,S-1]:
            for K in [1,2,7,13]:
                a = Q(-3,7)
                got,b2,b3 = leading(A,S,K,a,fm.moment_stack)
                ck(b2 == sum((n*bern(Q(n*A,S),2) for n in range(1,K+1)),Q()), 'exact_weighted_B2_small')
                ck(b3 == sum((bern(Q(n*A,S),3) for n in range(1,K+1)),Q()), 'exact_B3_small')
                ck(got == b2-a*b3/3, 'exact_combined_moment_small')
                mu = Q(1,6*S*S)
                xx=zz=Q(); c2=c3=Q()
                for n in range(1,K+1):
                    xx += bern(Q(n*A,S),2)-mu
                    zz += bern(Q(n*A,S),3)
                    c2,c3=max(c2,abs(xx)),max(c3,abs(zz))
                d4 = mu*K*(K+1)*(2*K+1)/12+c2*K*K+abs(a)*c3*K/3
                for t in [Q(1,10000),Q(1,7),Q(3)]:
                    tt=aa(t)
                    f=tt**3/2*sum((aa(n*bern(Q(n*A,S),2)-a*bern(Q(n*A,S),3)/3)*(-n*tt).exp() for n in range(1,K+1)),arb(0))
                    ck(abs(f-aa(got)*tt**3/2) < aa(d4)*tt**4, 'original_prefix_fourth_order_small')
    inp, prior, left, src, oldcap, bank = map(rd,[
        'r519/input.json','r745/native_right.json','r744/left448.json',
        'r696/refined_source.json','r740/second_cubic.json','r659/refined_source.json'])
    ck(sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_input')
    ck(sha(ROOT/'r745/native_right.py') == prior['program_sha256'],'prior_program')
    for p,h in prior['dependency_sha256'].items(): ck(sha(ROOT/p) == h,'prior_dependencies')
    for program,result in [('r740/second_cubic.py',oldcap),('r659/acquire_joint_cosets.py',bank)]:
        ck(sha(ROOT/program)==result['program_sha256'],'historical_supplier_program_identity')
        for p,h in result['dependency_sha256'].items(): ck(sha(ROOT/p)==h,'historical_supplier_direct_input_identity')
    A,S,K = int(inp['A']),int(inp['S']),2**488
    yc,a = Q(int(inp['y_num']),int(inp['y_den'])),Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1 == Q(A,S) and a == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'exact_phase_and_coefficient')
    nodebank=[n for n in bank['nodes'] if n['bank']=='second_odd_left']
    ck([n['j'] for n in nodebank] == list(range(-122985,-121836,2)),'575_existing_nodes_not_readded')
    for n in nodebank:
        ck(Q(n['coordinate']) == Q(n['j'],360) and Q(n['weight']) == Q(1,360),'actual_existing_coordinates_and_weight')
    ck(oldcap['actual_integrand_K_bits'] == 488 and oldcap['last_acquired_left_j'] == -122985
       and oldcap['first_strict_remaining_j'] == -122987 and oldcap['index_step'] == -2,'actual_strict_left_grid')
    budget=load('budget746','r563/denominator_discrepancy.py').budget(Q(A,S),K)
    mu,c2,c3=Q(1,6*S*S),budget['C2'],budget['C3']
    ck((mu,c2,c3)==tuple(map(Q,[oldcap['mu'],oldcap['C2_K'],oldcap['C3_K']])),'same_original_prefix_budgets')
    M0,B2sum,B3sum=leading(A,S,K,a,fm.moment_stack)
    d4=mu*K*(K+1)*(2*K+1)/12+c2*K*K+abs(a)*c3*K/3
    T,h,w=(arb(-122985)/360).exp(),arb(1)/180,arb(1)/360
    signed=w*aa(M0)*T**3/(2*(3*h).expm1())
    radius=(w*aa(d4)*T**4/(4*h).expm1()).upper()
    remkey='second_odd_left_cubic_remainder_retained'
    oldradius=arb(prior['retained_four_other_remainders'][remkey]).upper()
    ck(arb(oldcap['selected_complete_cubic_remainder']).contains(oldradius),'current_second_left_cap_identity')
    ck(radius>0 and arb(0,oldradius).contains(signed+arb(0,radius)),'complete_signed_tail_nests')
    for n in [1,2,10,64,575]:
        p=sum((w*aa(M0)*(T*(-k*h).exp())**3/2 for k in range(1,n+1)),arb(0))
        ck((p+signed*(-3*n*h).exp()).overlaps(signed),'strict_signed_grid_complete_partition')
        e=sum((w*aa(d4)*(T*(-k*h).exp())**4 for k in range(1,n+1)),arb(0))
        ck(abs(e+w*aa(d4)*T**4/(4*h).expm1()*(-4*n*h).exp()-w*aa(d4)*T**4/(4*h).expm1())<radius*arb('1e-1000'),'strict_error_grid_complete_partition')
    # Rebuild all twenty original occurrences before transporting physical signs.
    ctx.prec=60000
    errors=prior['all_twenty_original_components']
    twelve=prior['retained_twelve_signed_occurrences']
    two=prior['retained_two_whole_components']
    four=prior['retained_four_other_remainders']
    ck(len(errors)==20 and len(twelve)==12 and len(two)==2 and len(four)==4
       and set(twelve)|set(two)|{'odd_left','second_odd_left','odd_right','second_odd_right','source','right'}==set(errors),'all_twenty_partition')
    ck(set(four)=={'odd_left_cubic_remainder_retained',remkey,'odd_right_discrete_remainder_retained','selected_complete_discrete_remainder'},'four_literal_supplier_keys')
    old32=rd('r742/second_right_discrete.json')['signed32_head_retained']
    center=arb(src['finite_grid'])+sum((arb(v[0]) for v in twelve.values()),arb(0))
    center+=arb(prior['RIGHT96_head_retained'])+arb(old32)+arb(prior['LEFT448_head_retained'])+arb(prior['signed_new_head'])
    complement=sum((arb(v[1]).upper() for v in twelve.values()),arb(0))
    complement+=sum((arb(v).upper() for v in two.values()),arb(0))
    complement+=sum((arb(v).upper() for k,v in four.items() if k!=remkey),arb(0))
    complement+=arb(prior['retained_composite_radius']).upper()+arb(prior['complete_strict_remainder']).upper()
    oldsource=center+arb(0,(complement+oldradius).upper())
    source=center+signed+arb(0,(complement+radius).upper())
    ck(oldsource.contains(source),'entire_twenty_source_nests')
    ck(left['cumulative_head_terms']==448 and left['last_head_j']==-123684 and left['first_strict_remaining_j']==-123685,'LEFT448_retained')
    ck(prior['last_acquired_j']==2356 and prior['first_strict_omitted_j']==2360 and prior['index_step']==4,'native_RIGHT2356_retained')
    sm,phy,native=map(rd,['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0=Q(*map(int,cc['r']))*q
    ck(U0.denominator==1,'chart_integer_numerator')
    U0=int(U0); U1,rem=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0,'literal_decreasing_chart')
    x=lambda v:(P*Q(v)+R)/(D*Q(v)+E)
    x0=x(1); Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d,sc=aa(x0-yc),arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'same_W_reference')
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda z:smooth-z+Y*d+arb(0,green)+arb(0,transport.upper())
    before,val=level(oldsource),level(source)
    for got,saved in zip([before.lower(),before.upper()],prior['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'full_R745_parent_reproduced')
    ck(before.contains(val) and val<0,'complete_physical_level_nests')
    m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-m<eps.log(),'uniform_propagation_full_cost')
    # Reconstruct the best certificate from individual directed suppliers.
    # Do not subtract radii from a rounded enclosing ball to define a floor.
    center_lo=arb(src['finite_grid']).lower()+sum((arb(v[0]).lower() for v in twelve.values()),arb(0))
    for c in [prior['RIGHT96_head_retained'],old32,prior['LEFT448_head_retained'],prior['signed_new_head']]:
        center_lo+=arb(c).lower()
    B0=aa(Q(int(sm['smooth_floor'])+1,scale))-center_lo+(Y*d).upper()+green+transport.upper()+complement.upper()
    rows=[]
    for v in map(Q,['63/125','101/200','253/500','507/1000','18/35','37/72','19/37','20/39','21/41','1/2']):
        point,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_anchor_displacement')
        ds,coord=aa(delta),sc+Y*aa(point-yc)
        ck(0<ds<arb(1)/2 and -1<coord<1,'anchor_same_W_and_modulus_domain')
        omega=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+m*ds-omega-eps,val.upper()+M*ds+omega+eps
        oldhi=before.upper()+M*ds+omega+eps
        ck(abs((oldhi-hi)-(oldradius+signed-radius))<arb('1e-305'),'physical_subtraction_direction')
        best=B0-signed.upper()-radius+(M*ds).upper()+omega.upper()+eps
        current=B0-signed.lower()+radius+(M*ds).upper()+omega.upper()+eps
        ck(abs(current-hi)<arb('3e-305') and current<hi,'individual_endpoint_upper_inside_conservative_Arb_ball')
        if v==Q(101,200): ck(lo>0,'adopted_positive_uniform_sign')
        if v==Q(37,72): ck(hi<0,'adopted_negative_uniform_sign')
        if v==Q(19,37): ck(hi>0 and best>0,'requested19_37_and_entire_residual_stopping_floor')
        Harg=(1000*point+1)/(2001*point+2)
        ck(point.denominator==D*v.numerator+E*v.denominator,'full_reduced_denominators')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
          'window_coordinate':st(coord),'physical_displacement':st(ds),
          'individual_endpoint_current_upper':st(current.upper()),
          'direct_upper_minus_Arb_upper':st(current-hi),
          'second_left_only_best_upper':st(best.lower()),
          'denominator_digits':[len(str(point.denominator)),len(str(Harg.denominator))]})
    deps=['r519/input.json','r745/native_right.json','r745/native_right.py','r744/left448.json',
      'r696/refined_source.json','r740/second_cubic.json','r740/second_cubic.py','r659/refined_source.json','r659/acquire_joint_cosets.py',
      'r535/review/euler_review.py','r535/review/floor_moment_stack.py','r563/denominator_discrepancy.py',
      'r742/second_right_discrete.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional signed complete historical fullK488 second_odd_left tail, no new nodes',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
      'M0_exact':str(M0),'weighted_B2_exact':str(B2sum),'B3_exact':str(B3sum),'M0_ball':st(aa(M0)),
      'D4_exact':str(d4),'D4_ball':st(aa(d4)),'mu':str(mu),'C2_K':str(c2),'C3_K':str(c3),
      'actual_integrand_K_bits':488,'last_acquired_j':-122985,'first_strict_remaining_j':-122987,
      'index_step':-2,'weight':'1/360','spacing':'1/180','new_node_count':0,'existing_bank_terms':575,
      'signed_complete_tail_center':st(signed,650),'complete_fourth_order_error':st(radius),
      'old_complete_second_left_radius':st(oldradius),'complete_signed_source_interval':[st((signed-radius).lower()),st((signed+radius).upper())],
      'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,
      'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':twelve,
      'retained_two_whole_components':two,'retained_three_other_remainders':{k:v for k,v in four.items() if k!=remkey},
      'LEFT448_head_retained':prior['LEFT448_head_retained'],'LEFT448_remainder_retained':prior['LEFT448_remainder_retained'],
      'RIGHT96_head_retained':prior['RIGHT96_head_retained'],'RIGHT96_remainder_retained':prior['RIGHT96_remainder_retained'],
      'native_RIGHT2356_head_retained':prior['signed_new_head'],'native_RIGHT_remainder_retained':prior['complete_strict_remainder'],
      'complete_composite_radius_retained':prior['retained_composite_radius'],
      'finite_serialization_retained':src['serialized_finite_radius'],'reverse_conversion_retained':src['reverse_conversion_explicit_radius'],
      'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,'literal_N':'ceil(1/(2Delta))',
      'anchored_errors_retained':True,'gap_barrier_retained':prior['retained_gap_barrier'],
      'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,
      'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
      'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'signed_left.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'M0',st(aa(M0),32),'D4',st(aa(d4),32))
    print('TAIL',st(signed,32),st(radius,32),'OLD',st(oldradius,32))
    print('PARENT',*[arb(v).str(32) for v in out['complete_parent_level_bounds']])
    for r in rows: print(r['v'],arb(r['uniform_right_lower']).str(25),arb(r['uniform_left_upper']).str(25))

if __name__=='__main__': main()
