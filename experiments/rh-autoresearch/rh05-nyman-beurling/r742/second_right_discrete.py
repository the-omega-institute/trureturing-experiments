"""Complete strict historical second-right-coset envelope and physical consumer.

Directed finite supporting evidence; no infinite-source or Lean certificate.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CHECKS = Counter()
def ck(p, key):
    assert p, key
    CHECKS[key] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def aa(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v): return v.str(180, more=True)
def B2(u): return u*u-u+Q(1,6)
def B3(u): return u**3-Q(3,2)*u*u+u/2

def main():
    ctx.prec = 60000
    old, bank, inp, src, sm, phy, native = map(rd, ['r741/right_discrete.json',
       'r665/acquired_node.json','r519/input.json','r696/refined_source.json',
       'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
    for doc, path in [(old,'r741/right_discrete.py')]:
        ck(sha(ROOT/path)==doc['program_sha256'], 'unchanged_inherited_program')
        for p,h in doc['dependency_sha256'].items():
            ck(sha(ROOT/p)==h, 'unchanged_inherited_direct_input')
    ck(sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'fixed_original_input')
    a=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(yc%1==Q(int(inp['A']),int(inp['S'])) and
       a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,
       'actual_source_phase_and_full_denominators_in_envelope_domain')
    ck(bank['j']==2355 and Q(bank['coordinate'])==Q(2355,360)
       and Q(bank['weight'])==Q(1,360) and bank['K_bits']==488
       and bank['remaining_indices']=='2357,2359,...', 'actual_acquired_second_right_bank_and_strict_coset')
    ck(sha(ROOT/'r665/acquire_one_node.py')==bank['program_sha256'], 'unchanged_acquired_node_program')
    errors, signed, four = (old[k] for k in ['all_twenty_original_components',
       'retained_twelve_signed_occurrences','four_untouched_components'])
    ck(errors==src['error_components'] and len(errors)==20, 'same_twenty_original_occurrences')
    ck(four['second_odd_right']==errors['second_odd_right']==bank['new_complete_half_line'],
       'exact_current_complete_supplier_identity')
    three={k:v for k,v in four.items() if k!='second_odd_right'}
    ck(len(signed)==12 and len(three)==3 and set(signed)|set(three)|{
       'source','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors),
       'complete_twenty_partition')
    # Exact coefficient controls supplement, but do not replace, the proof for all u.
    for den in range(2,33):
        for num in range(den+1):
            u=Q(num,den)
            ck(abs(B2(u))<=Q(1,6) and abs(B3(u))<=Q(1,8), 'exact_Bernoulli_finite_controls')
            for av in [Q(-1),Q(0),Q(1)]:
                for n in [1,2,7]:
                    ck(abs((n*B2(u)-av*B3(u)/3)/2)<=Q(5,48)*n,
                       'half_cubic_coefficient_envelope_controls')
    T,s,w=(arb(2355)/360).exp(),arb(1)/180,arb(1)/360
    C=arb(5)/48
    g=lambda t:t**3*(-t).exp()/(-(-t).expm1())**2
    q=(3*s-T*s.expm1()).exp()
    cap=w*C*g(T)*q/(1-q)
    radius=cap.upper()
    oldrad=arb(four['second_odd_right']).upper()
    integral=w*C/s*(-T).exp()*(T*T+2*T+2)/(1-(-T).exp())**2
    ck(T>3 and 0<q<1 and 0<cap<oldrad and arb(four['second_odd_right']).contains(integral),
       'actual_complete_strict_cap_improves_integral_supplier')
    t1=T*s.exp()
    q1=(3*s-t1*s.expm1()).exp()
    tighter=w*C*g(t1)/(1-q1)
    ck(0<tighter<cap, 'first_omitted_envelope_cap_diagnostic_only')
    # Strict indices start at k=1 (j=2357), not at the acquired k=0 node.
    for k in [1,2,3,8,32,64]:
        t=T*(k*s).exp()
        ck(2355+2*k>2355 and (2355+2*k)%2==1, 'strict_original_right_coset_indices')
        ck(g(t)<=g(T)*q**k, 'literal_envelope_point_geometric_majorant')
        partial=w*C*g(T)*q*(1-q**k)/(1-q)
        remainder=cap*q**k
        ck((partial+remainder).overlaps(cap) and 0<partial<cap,
           'finite_geometric_partition_with_complete_remainder')
    center=arb(src['finite_grid'])+sum((arb(v[0]) for v in signed.values()),arb(0))
    for key in ['LEFT224_head_retained','RIGHT96_head_retained','signed32_head_retained']:
        center+=arb(old[key])
    complement=sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    complement+=sum((arb(v).upper() for v in three.values()),arb(0))
    for key in ['complete_composite_radius_retained','odd_left_cubic_remainder_retained',
                'second_odd_left_cubic_remainder_retained','selected_complete_discrete_remainder']:
        complement+=arb(old[key]).upper()
    source=lambda rad:center+arb(0,(complement+rad).upper())
    oldsource,newsource=source(oldrad),source(radius)
    ck(oldsource.contains(newsource),'complete_source_nested_with_all_complements')
    chart=native['centers'][-1]
    qden,qprev=int(chart['q']),int(chart['qprev'])
    U0=Q(*map(int,chart['r']))*qden
    ck(U0.denominator==1,'literal_chart_numerator')
    U0=int(U0);U1,rem=divmod(U0*qprev+1,qden)
    D60,E=166884076*qden+34305871*qprev,2768313*qden+569074*qprev
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*qden-U0*qprev==1 and P*E-R*D60==-1 and D60>0 and E>0,
       'exact_original_decreasing_chart')
    x=lambda v:(P*Q(v)+R)/(D60*Q(v)+E)
    x0,Y=x(1),arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d,sc=aa(x0-yc),arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_same_convex_original_window')
    scale=10**4037
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor_precision')
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
       sum((arb(e).upper() for e in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda z:smooth-z+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval,val=level(oldsource),level(newsource)
    for got,saved in zip([oldval.lower(),oldval.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'complete_R741_parent_reproduced')
    ck(oldval.contains(val) and val<0,'whole_rebuilt_parent_nested_physical_subtraction_preserved')
    m,M=Y-1-5/Y,Y+1+5/Y
    ck(arb(1)/2-m<arb('1e-300').log(),'uniform_left_transport_cost_below_1e_minus300')
    center_lower=arb(src['finite_grid']).lower()+sum((arb(v[0]).lower() for v in signed.values()),arb(0))
    for key in ['LEFT224_head_retained','RIGHT96_head_retained','signed32_head_retained']:
        center_lower+=arb(old[key]).lower()
    B0=aa(Q(int(sm['smooth_floor'])+1,scale))-center_lower+(Y*d).upper()+green+transport.upper()+complement.upper()
    rows=[]
    for v in map(Q,['1/2','501/1000','251/500','201/400','13/25','14/27','15/29','16/31','17/33','18/35']):
        r,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0,'exact_full_denominator_displacement')
        ds=aa(delta)
        ck(0<ds<arb(1)/2 and -1<sc+Y*aa(r-yc)<1,'tested_anchor_same_original_window')
        omega=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+m*ds-omega,val.upper()+M*ds+omega
        uniform=hi+arb('1e-300')
        floor=B0+(M*ds).upper()+omega.upper()-radius
        if v in [Q(14,27),Q(15,29),Q(16,31)]:ck(uniform<0,'complete_uniform_negative_anchor')
        if v in [Q(1,2),Q(501,1000),Q(251,500)]:ck(lo-arb('1e-300')>0 and floor>0,'complete_uniform_positive_anchor_and_stopping_floor')
        Harg=(1000*r+1)/(2001*r+2)
        ck(r.denominator==D60*v.numerator+E*v.denominator,'physical_denominator_reduced_without_loss')
        rows.append({'v':str(v),'displacement':st(ds),'window_coordinate':st(sc+Y*aa(r-yc)),
          'level_lower':st(lo.lower()),'level_upper':st(hi.upper()),'uniform_left_upper':st(uniform.upper()),
          'uniform_right_lower':st((lo-arb('1e-300')).lower()),
          'fixed_second_odd_right_only_certificate_floor':st(floor.lower()),
          'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    ck(src['serialized_finite_radius']==old['finite_radius_retained'] and
       src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],
       'all_finite_and_reverse_conversion_allowances_retained')
    deps=['r741/right_discrete.json','r741/right_discrete.py','r665/acquired_node.json',
          'r665/acquire_one_node.py','r519/input.json','r696/refined_source.json',
          'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional complete strict historical second_odd_right discrete tail replacement',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
      'K_bits':488,'global_integrand_K_bits':496,'a':str(a),'C':'5/48',
      'last_acquired_j':2355,'first_strict_omitted_j':2357,'index_step':2,
      'weight':'1/360','effective_log_spacing':'1/180','new_node_count':0,
      'existing_signed_bank_not_readded':True,'T':st(T),'q':st(q),
      'old_complete_remainder':four['second_odd_right'],'selected_complete_discrete_remainder':st(cap),
      'first_omitted_cap_diagnostic_only':st(tighter),'right_radius_ratio':st(cap/oldrad),
      'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':signed,
      'three_untouched_components':three,
      'odd_right_discrete_remainder_retained':old['selected_complete_discrete_remainder'],
      'odd_left_cubic_remainder_retained':old['odd_left_cubic_remainder_retained'],
      'second_odd_left_cubic_remainder_retained':old['second_odd_left_cubic_remainder_retained'],
      **{k:old[k] for k in ['LEFT224_head_retained','LEFT224_remainder_retained','RIGHT96_head_retained',
       'RIGHT96_remainder_retained','signed32_head_retained','complete_composite_radius_retained',
       'finite_radius_retained','reverse_conversion_explicit_radius_retained','retained_gap_barrier']},
      'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],
      'point_width_ratio':st((val.upper()-val.lower())/(oldval.upper()-oldval.lower())),
      'anchor_rows':rows,'same_window_required_for_both_roots':True,'both_original_equations_retained':True,
      'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,
      'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,
      'Lean_acceptance_claimed':False,'original_pair_excluded':False,'verified_milestone_delta':0,
      'shift61_used':False,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values())}
    (HERE/'second_right_discrete.json').write_text(json.dumps(out,indent=2)+'\n')
    print('total_checks',out['total_checks'])
    print('cap',cap.str(35),'ratio',(cap/oldrad).str(25),'width_ratio',out['point_width_ratio'][:45])
    for row in rows:
        print(row['v'], 'lower',arb(row['uniform_right_lower']).str(25),
              'upper',arb(row['uniform_left_upper']).str(25))

if __name__=='__main__':main()
