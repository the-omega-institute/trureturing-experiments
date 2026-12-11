"""Strict next160 LEFT nodes with retained LEFT64, RIGHT96 and full consumer.

Directed finite support for a conditional written argument; no Lean acceptance.
Requires Python >=3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from math import gcd
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()

def ck(p, key):
    assert p, key
    C[key] += 1

def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator

def st(v, digits=180): return v.str(digits, more=True)
def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

def small_controls():
    ctx.prec = 384
    def bern(x, degree):
        x %= 1
        return x*x-x+Q(1,6) if degree==2 else x**3-Q(3,2)*x*x+x/2
    for den in range(3,14):
        for num in range(1,den):
            if gcd(num,den)!=1: continue
            phase, mu = Q(num,den), Q(1,6*den*den)
            K,L = max(1,(den-1)//3),den-1
            b = [Q(0)]+[bern(n*phase,2) for n in range(1,L+1)]
            c = [Q(0)]+[bern(n*phase,3) for n in range(1,L+1)]
            p2,p3 = [Q(0)],[Q(0)]
            for n in range(1,L+1):
                p2.append(p2[-1]+b[n]-mu)
                p3.append(p3[-1]+c[n])
            C2L = max(map(abs,p2))
            C2K = max(map(abs,p2[:K+1]))
            C2 = C2K+C2L
            C3 = max(map(abs,p3[:K+1]))+max(map(abs,p3))
            a = ab(Q(-7,3))
            for tq in map(Q,['1/10','1/2','1','3','10']):
                t = ab(tq)
                f = t**3/2*sum(((n*ab(b[n])-a*ab(c[n])/3)*(-n*t).exp()
                                for n in range(K+1,L+1)),arb(0))
                envelope = ab(mu)*t+ab(C2)*t*t/arb(1).exp()+abs(a)*ab(C3)*t**3/6
                ck(abs(f)<envelope,'literal_small_source_under_original_prefix_envelope')
                direct = ab(mu)*t/2+ab(C2L)*t*t/arb(1).exp()+abs(a)*ab(C3)*t**3/6
                mixed = ab(mu)*t+ab(C2L)*t*t/arb(1).exp()+(ab(C2K)*K+abs(a)*ab(C3)/6)*t**3
                ck(abs(f)<direct and abs(f)<mixed,'literal_small_source_under_direct_interval_and_finite_K_bounds')
                for n in range(K+1,L+1):
                    ts = arb(n)*(-arb(n)*t).exp()
                    ck(n*tq==1 or ts<arb(1)/(arb(1).exp()*t),'unimodal_continuous_peak_control')
                for hq in map(Q,['1/360','1/3','1']):
                    h = ab(hq)
                    terms = [ab(mu)*t/h.expm1(),ab(C2)*t*t/(arb(1).exp()*(2*h).expm1()),
                             abs(a)*ab(C3)*t**3/(6*(3*h).expm1())]
                    exact = h*sum(terms,arb(0))
                    integral = ab(mu)*t+ab(C2)*t*t/(2*arb(1).exp())+abs(a)*ab(C3)*t**3/18
                    ck(0<exact<integral,'strict_polynomial_geometric_cap_below_integral')
                    partial = arb(0)
                    for k in range(1,17):
                        s = t*(-k*h).exp()
                        partial += h*(ab(mu)*s+ab(C2)*s*s/arb(1).exp()+abs(a)*ab(C3)*s**3/6)
                    ck(partial<exact,'complete_geometric_cap_contains_strict_partial_grid')

def main():
    ctx.prec = 4096
    inp,src,old,composite = (rd(p) for p in ['r519/input.json','r696/refined_source.json',
                                         'r735/signed_composite_right.json','r657/refined_source.json'])
    ck(sha(ROOT/'r519/input.json')==src['input_sha256']==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_phase')
    ck(sha(ROOT/'r657/refined_source.json')==
       '940d4aa177d0bcecc32f72e4c6697d54257e857a329b8470cf7ddd5e16e1b087','fixed_composite')
    for p,digest in old['dependency_sha256'].items():
        ck(sha(ROOT/p)==digest,'R735_supplier_closure_unchanged')
    previous = rd('r736/signed_composite_left.json')
    J0 = -123236
    K,L,J,H = 2**488,2**496,-123300,160
    ck(previous['last_head_j']==J and previous['first_strict_remaining_j']==J-1 and
       previous['head_terms']==64,'prior_LEFT64_strict_endpoint')
    for rel,digest in previous['dependency_sha256'].items():
        ck(sha(ROOT/rel)==digest,'R736_supplier_closure_unchanged')
    ck([r['j'] for r in previous['nodes']]==list(range(J0-1,J-1,-1)),
       'prior_LEFT64_all_indices_retained')
    h,w = arb(1)/360,arb(1)/360
    ck((composite['old_K_bits'],composite['K_bits'],composite['first_j'],composite['last_j'],
        composite['new_signed_nodes'],composite['h'])==(488,496,J0,-120806,2431,'1/360'),
       'literal_old_bank_and_left_endpoint')
    ck([r['j'] for r in composite['nodes']]==list(range(J0,-120805)),'entire_original_bank_contiguous')
    for row in composite['nodes']:
        ck(row['coordinate']==str(Q(row['j'],360)) and row['weight']=='1/360','literal_spacing_and_weight')
    ck((old['total_head_terms'],old['last_head_j'],old['first_strict_remaining_j'])==(96,-120710,-120709),
       'RIGHT96_head_and_complete_remainder_retained')
    acquired = set(range(J0,-120709)) | {r['j'] for r in previous['nodes']}
    ck(not acquired.intersection(range(J-H,J)),'strictly_fresh_left_samples')
    A,S = int(inp['A']),int(inp['S'])
    yc,aq = Q(int(inp['y_num']),int(inp['y_den'])),Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==Q(A,S),'literal_rational_phase')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'full_physical_coefficient')
    disc = load('r737_budget','r563/denominator_discrepancy.py')
    budgets = {N:disc.budget(Q(A,S),N) for N in [K,L]}
    C2q,C3q = (sum((budgets[N][key] for N in [K,L]),Q(0)) for key in ['C2','C3'])
    muq = Q(1,6*S*S)
    mu,c2,c3,a = ab(muq),ab(C2q),ab(C3q),ab(aq)
    c2K,c2L = ab(budgets[K]['C2']),ab(budgets[L]['C2'])
    def envelope(t): return mu*t+c2*t*t/arb(1).exp()+abs(a)*c3*t**3/6
    def caps(t):
        integral = w/h*(mu*t+c2*t*t/(2*arb(1).exp())+abs(a)*c3*t**3/18)
        exact = w*(mu*t/h.expm1()+c2*t*t/(arb(1).exp()*(2*h).expm1())+
                   abs(a)*c3*t**3/(6*(3*h).expm1()))
        ck(0<exact<integral,'exact_strict_polynomial_grid_below_complete_integral')
        direct_integral = w/h*(mu*t/2+c2L*t*t/(2*arb(1).exp())+abs(a)*c3*t**3/18)
        direct_exact = w*(mu*t/(2*h.expm1())+c2L*t*t/(arb(1).exp()*(2*h).expm1())+
                         abs(a)*c3*t**3/(6*(3*h).expm1()))
        mixed_exact = w*(mu*t/h.expm1()+c2L*t*t/(arb(1).exp()*(2*h).expm1())+
                        (c2K*K+abs(a)*c3/6)*t**3/(3*h).expm1())
        ck(0<direct_exact<direct_integral and direct_exact<exact and direct_exact<mixed_exact,
           'direct_interval_uses_L_prefix_for_both_endpoints_and_stronger_mean')
        return integral,exact,direct_integral,direct_exact,mixed_exact
    oldintegral,*_ = caps((J0*h).exp())
    ck(arb(composite['complete_left_increment_residual']).contains(oldintegral),'original_left_supplier_reproduced')
    pair,jet = load('r737_pair','r630/recover_carrier.py'),load('r737_jet','r501/flattened_laplace.py')
    pe = {N:pair.Paired(A,S,N+1,a) for N in [K,L]}
    je = {N:jet.Evaluator(N+1,A,S) for N in [K,L]}
    head,nodes,diagnostics = arb(0),[],{}
    for k in range(1,H+1):
        j,t = J-k,((J-k)*h).exp()
        value = (pe[L].value(t)-pe[K].value(t))*w*t**3/2
        control = (jet.extract(je[L].flattened(t),a)-jet.extract(je[K].flattened(t),a))*w*t**3/2
        ck(value.overlaps(control) and abs(value-control)<arb('1e-550'),'every_left_node_paired_seven_jet_agreement')
        ck(value.rad()<arb('1e-900'),'directed_node_precision')
        ck(abs(value)<w*envelope(t),'literal_node_inside_left_envelope')
        ck(abs(value)<w*(mu*t/2+c2L*t*t/arb(1).exp()+abs(a)*c3*t**3/6),
           'literal_node_inside_stronger_direct_interval_envelope')
        txt = st(value,600)
        ck(arb(txt).contains(value),'outward_node_encoding')
        nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':txt})
        head += value
        integral,exact,direct_integral,direct_exact,mixed_exact = caps(t)
        if k in [1,32,64,96,128,160]: diagnostics[str(k)]={'head':st(head),'integral':st(integral),
                  'exact_grid':st(exact),'direct_integral':st(direct_integral),'direct_exact':st(direct_exact),
                  'finite_K_exact':st(mixed_exact)}
    radius = min(v.upper() for v in [integral,exact,direct_integral,direct_exact,mixed_exact])
    freshhead=head
    priorhead=arb(previous['signed_head'])
    head=priorhead+freshhead
    tail = head+arb(0,radius)
    ck(arb(0,arb(previous['selected_complete_remainder']).upper()).contains(freshhead+arb(0,radius)),
       'new160_plus_complete_remainder_nested_in_R736_left_remainder')
    ck(abs(tail)<oldintegral,'complete_signed_left_tail_nested_in_original_cap')
    small_controls()

    ctx.prec = 60000
    keys = ['full_infinite_source_tail','complete_left_increment_residual',
            'complete_right_increment_residual','increment_strip_discretization']
    components = {key:composite[key] for key in keys}
    rebuilt = sum((arb(v) for v in components.values()),arb(0))
    saved = arb(src['error_components']['source'])
    surplus = (max(saved.upper(),rebuilt.upper())-rebuilt.lower()).upper()
    ck(0<surplus<arb('2e-476'),'full_serialization_hull_surcharge')
    ck(arb(old['serialization_surcharge']).contains(surplus),'R735_serialization_surcharge_reproduced')
    retained2 = {key:components[key] for key in ['full_infinite_source_tail','increment_strip_discretization']}
    righthead,rightradius = arb(old['signed_head']),arb(old['selected_complete_remainder']).upper()
    newradius = (sum((arb(v).upper() for v in retained2.values()),arb(0))+rightradius+radius+surplus).upper()
    errors,signed = src['error_components'],old['retained_twelve_signed_occurrences']
    ck(len(errors)==20 and errors==old['all_twenty_original_components'],'all_twenty_occurrences_unchanged')
    ck(len(signed)==12 and 'source' not in signed,'twelve_preceding_signed_occurrences_unchanged')
    remaining = {key:v for key,v in errors.items() if key not in signed and key!='source'}
    ck(remaining==old['seven_untouched_components'] and len(remaining)==7,'seven_whole_occurrences_byte_identical')
    sumc = sum((arb(v[0]) for v in signed.values()),arb(0))
    sumr = sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    other = sum((arb(v).upper() for v in remaining.values()),arb(0))
    finite = arb(src['finite_grid'])
    oldsrc = finite+sumc+righthead+priorhead+arb(0,(sumr+other+arb(previous['new_composite_radius']).upper()).upper())
    newsrc = finite+sumc+righthead+head+arb(0,(sumr+other+newradius).upper())
    ck(oldsrc.contains(newsrc),'complete_source_nested')
    sm,phy,native = rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')
    cc = native['centers'][-1]
    q,q0 = int(cc['q']),int(cc['qprev'])
    U0q = Q(*map(int,cc['r']))*q
    ck(U0q.denominator==1,'original_chart_numerator_integral')
    U0 = int(U0q)
    U1,rem = divmod(U0*q0+1,q)
    D60,E = 166884076*q+34305871*q0,2768313*q+569074*q0
    P,R = 166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D60==-1 and D60>0 and E>0,'full_chart_orientation')
    x = lambda v:(P*Q(v)+R)/(D60*Q(v)+E)
    x0,Y = x(1),arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d,sc = ab(x0-yc),arb(sm['original_window_coordinate'])
    ck(-1<sc+Y*d<1 and Y.rad()<1,'reference_in_original_W_absolute_precision')
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport = abs(d)*(arb(31)/2-abs(d).log())
    level = lambda source:smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval,value = level(oldsrc),level(newsrc)
    for endpoint,encoded in zip([oldval.lower(),oldval.upper()],previous['complete_parent_level_bounds']):
        ck(abs(endpoint-arb(encoded))<arb('1e-470'),'complete_R736_physical_level_reproduced')
    ck(oldval.contains(value) and value<0,'nested_negative_parent_level')
    m,M = Y-1-5/Y,Y+1+5/Y
    rows = []
    for v in map(Q,['11/20','6/11','13/24','7/13','1/2']):
        r,delta = x(v),x(v)-x0
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0,'full_denominator_displacement')
        ds = ab(delta)
        ck(0<ds<arb(1)/2,'complete_modulus_domain')
        omega = ds*(arb(3)/2-ds.log())
        lower,upper = value.lower()+m*ds-omega,value.upper()+M*ds+omega
        coord = sc+Y*ab(r-yc)
        ck(-1<coord<1,'actual_anchor_in_same_original_W')
        ck(arb(1)/2-m<arb('1e-300').log(),'entire_uniform_left_cost')
        Harg = (1000*r+1)/(2001*r+2)
        ck(r.denominator==D60*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
        rows.append({'v':str(v),'physical_displacement':st(ds),'window_coordinate':st(coord),
                     'level_lower':st(lower.lower()),'level_upper':st(upper.upper()),
                     'uniform_left_upper':st((upper+arb('1e-300')).upper()),
                     'sign':-1 if upper<0 else 0 if lower<0 else 1,
                     'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    ck(src['serialized_finite_radius']==old['finite_radius_retained'] and
       src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],'all_finite_and_reverse_conversion_radii')
    deps = ['r519/input.json','r696/refined_source.json','r657/refined_source.json',
            'r735/signed_composite_right.json','r736/signed_composite_left.json','r563/denominator_discrepancy.py','r630/recover_carrier.py',
            'r501/flattened_laplace.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out = {'scope':'conditional complete composite LEFT224: original LEFT64 plus fresh160 and retained RIGHT96',
           'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
           'K_bits':488,'L_bits':496,'already_acquired_j':J,'head_terms':H,'cumulative_head_terms':224,
           'prior_LEFT64_sha256':sha(ROOT/'r736/signed_composite_left.json'),
           'prior_LEFT64_head_retained':previous['signed_head'],'fresh_signed_head':st(freshhead,600),
           'first_head_j':J-1,'last_head_j':J-H,'first_strict_remaining_j':J-H-1,
           'spacing':'1/360','weight':'1/360','prefix_budgets':{str(N):{k:str(v) for k,v in b.items()} for N,b in budgets.items()},
           'mu':str(muq),'C2sum':str(C2q),'C3sum':str(C3q),'nodes':nodes,'signed_head':st(head,600),
           'head_diagnostics':diagnostics,'integral_remainder':st(integral),'exact_grid_remainder':st(exact),
           'direct_integral_remainder':st(direct_integral),'direct_exact_remainder':st(direct_exact),
           'finite_K_exact_remainder':st(mixed_exact),'selected_remainder_method':'direct_interval_exact_grid',
           'selected_complete_remainder':st(radius),'complete_left_tail_bounds':[st(tail.lower()),st(tail.upper())],
           'right96_head_retained':old['signed_head'],'right96_remainder_retained':old['selected_complete_remainder'],
           'two_untouched_composite_suppliers':retained2,'serialization_surcharge':st(surplus),
           'new_composite_radius':st(newradius),'all_twenty_original_components':errors,
           'retained_twelve_signed_occurrences':signed,'seven_untouched_components':remaining,
           'finite_grid_sha256':hashlib.sha256(src['finite_grid'].encode()).hexdigest(),
           'finite_radius_retained':src['serialized_finite_radius'],
           'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],
           'complete_parent_level_bounds':[st(value.lower()),st(value.upper())],
           'point_width_ratio':st((value.upper()-value.lower())/(oldval.upper()-oldval.lower())),
           'anchor_rows':rows,'both_original_equations_retained':True,'actual_roots_in_W_required':True,
           'literal_N':'ceil(1/(2Delta))','retained_gap_barrier':old['retained_gap_barrier'],
           'both_anchored_errors_retained':True,'physical_source_realization_verified':False,
           'Lean_acceptance_claimed':False,'verified_milestone_delta':0,'shift61_used':False,
           'original_pair_excluded':False,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'signed_composite_left.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['signed_head','integral_remainder','exact_grid_remainder',
          'direct_integral_remainder','direct_exact_remainder','finite_K_exact_remainder',
          'complete_left_tail_bounds','new_composite_radius','complete_parent_level_bounds','point_width_ratio',
          'anchor_rows','total_checks']},indent=2))

if __name__=='__main__': main()
