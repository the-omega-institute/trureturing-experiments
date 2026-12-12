"""Signed complete full-K488 odd-left tail, conditional on original suppliers.

Directed Arb diagnostics, no new source nodes and no Lean acceptance.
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
    prior, old, bank, src, inp = map(rd, ['r746/signed_left.json',
        'r739/cubic_tail.json','r738/signed_odd_left.json',
        'r696/refined_source.json','r519/input.json'])
    ck(sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'literal_input')
    for p,result in [('r746/signed_left.py',prior),('r739/cubic_tail.py',old),('r738/signed_odd_left.py',bank)]:
        ck(sha(ROOT/p)==result['program_sha256'],'historical_program_identity')
        for d,h in result['dependency_sha256'].items(): ck(sha(ROOT/d)==h,'direct_dependency_identity')
    ck((old['last_acquired_j'],old['first_strict_remaining_j'],old['index_step'])==(-122990,-122994,-4), 'actual_strict_grid')
    ck(bank['old_endpoint_j']==-122862 and [n['j'] for n in bank['nodes']]==list(range(-122866,-122991,-4)), 'acquired32_not_readded')
    for n in bank['nodes']:
        ck(Q(n['coordinate'])==Q(n['j'],360) and Q(n['weight'])==Q(1,360), 'existing_node_weight_and_coordinate')
    ck(sum((arb(n['value']) for n in bank['nodes']),arb(0)).overlaps(arb(bank['signed_head'])), 'acquired_head_reproduced')
    original_bank=rd('r658/refined_source.json')
    ck(original_bank['program_sha256']==sha(ROOT/'r658/acquire_odd_coset.py'),'original_bank_program_identity')
    ck([n['j'] for n in original_bank['nodes']]==list(range(-122862,-121345,4)),'380_original_bank_nodes_not_readded')
    for n in original_bank['nodes']:
        ck(Q(n['coordinate'])==Q(n['j'],360) and Q(n['weight'])==Q(1,360),'original_bank_coordinates_and_weight')
    ck(set(n['j'] for n in original_bank['nodes']).isdisjoint(n['j'] for n in bank['nodes']),'412_distinct_acquired_nodes')
    A,S,K=int(inp['A']),int(inp['S']),2**488
    yc,a=Q(int(inp['y_num']),int(inp['y_den'])),Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==Q(A,S) and a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'literal_phase_and_coefficient')
    sys.path.insert(0,str(ROOT/'r535/review'))
    fm=load('floor747','r535/review/floor_moment_stack.py')
    leading=load('leading747','r746/signed_left.py').leading
    M0,b2,b3=leading(A,S,K,a,fm.moment_stack)
    budget=load('budget747','r563/denominator_discrepancy.py').budget(Q(A,S),K)
    mu,c2,c3=Q(1,6*S*S),budget['C2'],budget['C3']
    d4=mu*K*(K+1)*(2*K+1)/12+c2*K*K+abs(a)*c3*K/3
    ck((M0,b2,b3,d4)==tuple(map(Q,[prior['M0_exact'],prior['weighted_B2_exact'],prior['B3_exact'],prior['D4_exact']])), 'same_uncentered_exact_moment_and_D4')
    ck((mu,c2,c3)==tuple(map(Q,[old['mu'],old['C2_K'],old['C3_K']])), 'same_original_prefix_budgets')
    T,h,w=(arb(-122990)/360).exp(),arb(1)/90,arb(1)/360
    signed=w*aa(M0)*T**3/(2*(3*h).expm1())
    radius=(w*aa(d4)*T**4/(4*h).expm1()).upper()
    key='odd_left_cubic_remainder_retained'
    oldradius=arb(prior['retained_three_other_remainders'][key]).upper()
    ck(arb(old['selected_complete_cubic_remainder']).contains(oldradius), 'current_odd_left_radius_identity')
    ck(radius>0 and arb(0,oldradius).contains(signed+arb(0,radius)), 'complete_new_tail_nests')
    for n in [1,2,32,64,575]:
        s=sum((w*aa(M0)*(T*(-k*h).exp())**3/2 for k in range(1,n+1)),arb(0))
        e=sum((w*aa(d4)*(T*(-k*h).exp())**4 for k in range(1,n+1)),arb(0))
        ck((s+signed*(-3*n*h).exp()).overlaps(signed),'strict_signed_series_partition')
        exactrad=w*aa(d4)*T**4/(4*h).expm1()
        ck((e+exactrad*(-4*n*h).exp()).overlaps(exactrad),'strict_complete_unsigned_series_partition')
    # Exact finite Abel checks include terminal K, nonzero mean, both signs of a.
    ctx.prec=512
    for k in range(1,16):
        X=[Q(0)]+[Q((-1)**j*(j%4+1),7) for j in range(1,k+1)]
        Z=[Q(0)]+[Q((j%5)-2,3) for j in range(1,k+1)]
        for aq in [Q(-7,5),Q(0),Q(9,4)]:
            mean=Q(2,17); C2,C3=max(map(abs,X)),max(map(abs,Z))
            b=[j*(mean+X[j]-X[j-1])-aq*(Z[j]-Z[j-1])/3 for j in range(1,k+1)]
            D=mean*k*(k+1)*(2*k+1)/12+C2*k*k+abs(aq)*C3*k/3
            for tq in [Q(1,10000),Q(1,k),Q(3)]:
                t=aa(tq)
                f=t**3/2*sum((aa(v)*(-(j+1)*t).exp() for j,v in enumerate(b)),arb(0))
                ck(abs(f-aa(sum(b,Q()))*t**3/2)<aa(D)*t**4,'finite_original_prefix_fourth_order_controls')
    ctx.prec=60000
    errors,twelve,two,four=prior['all_twenty_original_components'],prior['retained_twelve_signed_occurrences'],prior['retained_two_whole_components'],prior['retained_three_other_remainders']
    ck(len(errors)==20 and len(twelve)==12 and len(two)==2 and len(four)==3 and set(twelve)|set(two)|{'right','source','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors),'all_twenty_occurrences')
    heads=[src['finite_grid']]+[v[0] for v in twelve.values()]
    heads += [prior[k] for k in ['RIGHT96_head_retained','LEFT448_head_retained','native_RIGHT2356_head_retained','signed_complete_tail_center']]
    heads += [rd('r742/second_right_discrete.json')['signed32_head_retained']]
    center=sum(map(arb,heads),arb(0))
    caps=[v[1] for v in twelve.values()]+list(two.values())+[v for k,v in four.items() if k!=key]
    caps += [prior[k] for k in ['complete_composite_radius_retained','native_RIGHT_remainder_retained','complete_fourth_order_error']]
    complement=sum((arb(v).upper() for v in caps),arb(0))
    oldsource=center+arb(0,(complement+oldradius).upper())
    source=center+signed+arb(0,(complement+radius).upper())
    ck(oldsource.contains(source),'entire_source_nests')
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
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_window_and_Y_precision')
    ck(sm['smooth_floor_places']==4037,'complete_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda z:smooth-z+Y*d+arb(0,green)+arb(0,transport.upper())
    before,val=level(oldsource),level(source)
    for got,saved in zip([before.lower(),before.upper()],prior['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'complete_R746_parent_reproduced')
    ck(before.contains(val) and val<0,'complete_physical_subtraction_nests')
    m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-m<eps.log(),'uniform_propagation_full_cost')
    B0=aa(Q(int(sm['smooth_floor'])+1,scale))-sum((arb(v).lower() for v in heads),arb(0))+(Y*d).upper()+green+transport.upper()+complement.upper()
    rows=[]
    for v in map(Q,['101/200','253/500','507/1000','37/72','19/37','20/39','21/41','22/43','1/2']):
        point,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_displacement')
        ds,coord=aa(delta),sc+Y*aa(point-yc)
        ck(0<ds<arb(1)/2 and -1<coord<1,'anchor_same_W_modulus_domain')
        omega=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+m*ds-omega-eps,val.upper()+M*ds+omega+eps
        oldhi=before.upper()+M*ds+omega+eps
        ck(abs(oldhi-hi-(oldradius+signed-radius))<arb('1e-305'),'physical_subtraction_direction')
        best=B0-signed.upper()-radius+(M*ds).upper()+omega.upper()+eps
        current=B0-signed.lower()+radius+(M*ds).upper()+omega.upper()+eps
        ck(abs(current-hi)<arb('3e-305') and current<hi,'direct_individual_endpoint_inside_ball')
        if v==Q(101,200):ck(lo>0,'requested_lower_sign')
        if v==Q(19,37):ck(hi<0,'requested_upper_sign')
        Harg=(1000*point+1)/(2001*point+2)
        ck(point.denominator==D*v.numerator+E*v.denominator,'complete_reduced_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),'window_coordinate':st(coord),'physical_displacement':st(ds),'individual_endpoint_current_upper':st(current.upper()),'odd_left_only_best_upper':st(best.lower()),'physical_denominator':str(point.denominator),'Hphys_denominator':str(Harg.denominator)})
    deps=['r746/signed_left.json','r746/signed_left.py','r739/cubic_tail.json','r739/cubic_tail.py','r738/signed_odd_left.json','r738/signed_odd_left.py','r658/refined_source.json','r658/acquire_odd_coset.py','r696/refined_source.json','r519/input.json','r563/denominator_discrepancy.py','r535/review/floor_moment_stack.py','r535/review/euler_review.py','r742/second_right_discrete.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional signed complete odd_left tail with no new nodes','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'M0_exact':str(M0),'D4_exact':str(d4),'M0_ball':st(aa(M0)),'D4_ball':st(aa(d4)),'last_acquired_j':-122990,'first_strict_remaining_j':-122994,'index_step':-4,'spacing':'1/90','weight':'1/360','new_node_count':0,'signed_complete_tail_center':st(signed,650),'complete_fourth_order_error':st(radius),'old_complete_odd_left_radius':st(oldradius),'complete_tail_interval':[st((signed-radius).lower()),st((signed+radius).upper())],'source_center_without_new_tail':st(center,650),'complementary_radius':st(complement),'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':twelve,'retained_two_whole_components':two,'retained_two_other_coset_remainders':{k:v for k,v in four.items() if k!=key},'all_retained_centers':heads,'all_retained_radii':caps,'LEFT448_head_retained':prior['LEFT448_head_retained'],'RIGHT96_head_retained':prior['RIGHT96_head_retained'],'native_RIGHT2356_head_retained':prior['native_RIGHT2356_head_retained'],'second_left_center_retained':prior['signed_complete_tail_center'],'second_left_radius_retained':prior['complete_fourth_order_error'],'finite_serialization_retained':src['serialized_finite_radius'],'reverse_conversion_retained':src['reverse_conversion_explicit_radius'],'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,'literal_N':'ceil(1/(2Delta))','anchored_errors_retained':True,'gap_barrier_retained':prior['gap_barrier_retained'],'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'signed_odd_tail.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'TAIL',st(signed,32),st(radius,32),'OLD',st(oldradius,32))
    print('PARENT',*[arb(v).str(32) for v in out['complete_parent_level_bounds']])
    for r in rows: print(r['v'],arb(r['uniform_right_lower']).str(25),arb(r['uniform_left_upper']).str(25),'FLOOR',arb(r['odd_left_only_best_upper']).str(25))

if __name__=='__main__':main()
