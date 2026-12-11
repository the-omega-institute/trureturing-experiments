"""Independent complete signed R588 historical cutoff tail and same-source transport.

Conditional on the stated ORIGINAL all-prefix Bernoulli estimates and physical
supplier data.  No Lean/kernel acceptance or source realization is claimed.

Write n0=K+1, b_n=B2({nA/S}), c_n=B3({nA/S}), mu=1/(6S^2).
The premises for EVERY original prefix m<=L are
 |sum_(n=1)^m (b_n-mu)|<=C2 and |sum_(n=1)^m c_n|<=C3.
For K<m<=L the original-prefix bounds imply
 |sum_{K<n<=m} b_n| <= 2*C2+mu*(L-K) = D2,
 |sum_{K<n<=m} c_n| <= 2*C3 = D3.
Terminal-inclusive Abel is
 sum_{n=n0}^L b_n f_n = P_L*f_L
                   + sum_{n=n0}^{L-1} P_n*(f_n-f_{n+1}).
When n0*t>3, both f_n=n*exp(-nt) and exp(-nt) decrease.  Thus
 |(t^3/2) sum (n*b_n-a*c_n/3) exp(-nt)|
 <= Q*n0*t^3*exp(-n0*t),
 Q=C2+mu*(L-K)/2+abs(a)*C3/(3*n0).
At h=1/90,w=1/360, all strict nodes j>E have integral cap
 I(E)=Q/4 * exp(-n0*T)*(T^2+2*T/n0+2/n0^2), T=exp(E*h).
Using the first STRICT next node T1=exp((E+1)*h), the ratio is bounded by
 rho=exp(3*h-n0*T1*(exp(h)-1))<1 and the complete discrete cap is
 G(E)=w*Q*n0*T1^3*exp(-n0*T1)/(1-rho).
Both formulas include the entire remaining infinite j half-line.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from math import gcd
from pathlib import Path
import hashlib, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CHECKS = Counter()

def ck(value, name):
    assert value, name
    CHECKS[name] += 1

def rd(path):
    return json.loads((ROOT/path).read_text())

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def ab(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator

def st(value, digits=180):
    return value.str(digits, more=True)

def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    result = module_from_spec(spec)
    spec.loader.exec_module(result)
    return result

def prefix_budget(A, S, B):
    """Exact original-prefix CF-midpoint budget; each term rounded upward."""
    aa, ss = A, S
    digits, denominators = [], [1]
    oldq, q = 0, 1
    while aa:
        digit, rem = divmod(ss, aa)
        digits.append(digit)
        oldq, q = q, digit*q+oldq
        denominators.append(q)
        ss, aa = aa, rem
    depth = next(i for i in range(1, len(denominators)) if denominators[i] > B)
    scale = 2**160
    def ceil_scaled(x):
        return Q((x.numerator*scale+x.denominator-1)//x.denominator, scale)
    C2, C3 = ceil_scaled(Q(B, 6*S*S)), Q(0)
    for i in range(depth):
        q, qn = denominators[i:i+2]
        multiplicity = min(digits[i]-(i == 0), B//q)
        C2 += multiplicity*ceil_scaled(Q(1, 6*q)+Q(q*q//4, q*qn))
        C3 += multiplicity*ceil_scaled(Q(1, 8*q*q)+Q(q*q//4, 2*q*qn))
    return C2, C3

def bern2(z):
    return z*z-z+Q(1, 6)

def bern3(z):
    return z**3-Q(3, 2)*z*z+z/2

def independent_controls(scalar):
    ctx.prec = 384
    for S in range(3, 14):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            C2, C3 = prefix_budget(A, S, S-1)
            mu = Q(1, 6*S*S)
            p2 = p3 = Q(0)
            for n in range(1, S):
                z = Q(n*A % S, S)
                p2 += bern2(z)-mu
                p3 += bern3(z)
                ck(abs(p2) <= C2 and abs(p3) <= C3, 'original_centered_prefix_budget_literal')
            for K, L in [(1, S-1), (S//2, S-1)]:
                if L <= K:
                    continue
                n0, r, aa = K+1, Q(2, 7), Q(-3, 8)
                bs = [bern2(Q(n*A % S, S)) for n in range(n0, L+1)]
                cs = [bern3(Q(n*A % S, S)) for n in range(n0, L+1)]
                P2 = [sum(bs[:i+1], Q(0)) for i in range(len(bs))]
                P3 = [sum(cs[:i+1], Q(0)) for i in range(len(cs))]
                fs = [n*r**n for n in range(n0, L+1)]
                gs = [r**n for n in range(n0, L+1)]
                lhs = sum((b*f for b, f in zip(bs, fs)), Q(0))
                rhs = P2[-1]*fs[-1]+sum((P2[i]*(fs[i]-fs[i+1]) for i in range(len(bs)-1)), Q(0))
                ck(lhs == rhs, 'exact_finite_Abel_terminal_identity')
                D2, D3 = 2*C2+mu*(L-K), 2*C3
                ck(max(map(abs, P2)) <= D2 and max(map(abs, P3)) <= D3, 'two_original_prefixes_and_nonzero_mean_control_range')
                expected = sum(((n*bern2(Q(n*A % S, S))-aa*bern3(Q(n*A % S, S))/3)*r**n for n in range(n0, L+1)), Q(0))
                observed = scalar.scalar(A, S, L+1, aa, lambda n:r**n, Q)-scalar.scalar(A, S, K+1, aa, lambda n:r**n, Q)
                ck(observed == expected, 'independent_scalar_range_matches_both_literal_endpoints')
                ck(abs(expected) <= (D2*n0+abs(aa)*D3/3)*r**n0, 'terminal_inclusive_Abel_majorant_literal')
    h = arb(1)/90
    for nt in [arb(4), arb(9), arb(100)]:
        rho = (3*h-nt*h.expm1()).exp()
        ck(0 < rho < 1, 'strict_next_node_geometric_ratio_domain')
        total = arb(0)
        for k in range(30):
            # Scale out the fixed Q*n0*T1^3 factor.
            g = (3*k*h-nt*(k*h).exp()).exp()
            total += g
            ck(g <= (-nt).exp()*rho**k if k > 1 else g.overlaps((-nt).exp()*rho**k), 'all_later_node_ratios_bounded')
        nextnt = nt*(30*h).exp()
        tail = (90*h-nextnt).exp()/(1-(3*h-nextnt*h.expm1()).exp())
        ck(total+tail < (-nt).exp()/(1-rho), 'geometric_cap_includes_complete_uncomputed_remainder')

def main():
    started=time.perf_counter()
    scalar=load('r729_independent_scalar','r501/review/scalar_flatten.py')
    independent_controls(scalar)
    ctx.prec=4096
    inp,src=rd('r519/input.json'),rd('r696/refined_source.json')
    key='omitted_r588_cutoff_increment'
    history=rd('r694/acquired_nodes.json')
    stage=next(z for z in history['stages'] if z['component']==key)
    A,S=int(inp['A']),int(inp['S'])
    aa=Q(int(inp['a_num']),int(inp['a_den']))
    K,L,J,H=2**400,2**408,-24509,32
    n0,E=K+1,J+H
    ck((stage['old_bits'],stage['new_bits'],stage['old_last_j'],stage['j'],stage['remaining_indices'])==(400,408,-24510,J,'j>-24509'),'R694_current_actual_endpoint')
    ck([z['j'] for z in stage['nodes']]==[-24509],'R694_previous_one_node_already_acquired')
    ck(stage['new_complete_tail']==src['error_components'][key],'R694_current_allowance_matches_R696_byte_exact')
    ck(rd('r728/review/cutoff_review.json')['other_thirteen_exact_strings'][key]==stage['new_complete_tail'],'allowance_still_untouched_through_R728')
    C2,C3=prefix_budget(A,S,L)
    ck((str(C2),str(C3))==(stage['C2'],stage['C3']),'independent_exact_original_prefix_budget')
    mu=Q(1,6*S*S)
    coef=C2+mu*(L-K)/2+abs(aa)*C3/(3*n0)
    ck(mu*(L-K)>0,'complete_nonzero_rational_mean')
    h,w=arb(1)/90,arb(1)/360
    def integral(j):
        t=(j*h).exp()
        ck(n0*t>3,'monotone_envelope_from_acquired_endpoint')
        return w/h*ab(coef)*(-n0*t).exp()*(t*t+2*t/n0+arb(2)/n0**2)
    def geometric(j):
        first=((j+1)*h).exp()
        rho=(3*h-n0*first*h.expm1()).exp()
        ck(0<rho<1,'strict_next_node_ratio')
        return w*ab(coef)*n0*first**3*(-n0*first).exp()/(1-rho),rho
    ck(arb(stage['new_complete_tail']).contains(integral(J)),'reproduce_current_full_integral_cap')
    rows,signed=[],arb(0)
    for j in range(J+1,E+1):
        t=(j*h).exp()
        large=scalar.scalar(A,S,L+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())
        small=scalar.scalar(A,S,K+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())
        value=(large-small)*t**3/720
        ck(value.is_finite() and value.rad()<arb('1e-700'),'independent_scalar_directed_signed_node')
        ck(abs(value)<w*ab(coef)*n0*t**3*(-n0*t).exp(),'node_within_Abel_complete_envelope')
        enc=st(value,400)
        ck(arb(enc).contains(value),'outward_node_serialization')
        rows.append({'j':j,'weighted_value':enc})
        signed+=value
    capI,(capG,rho)=integral(E),geometric(E)
    ck(capG<capI,'strict_geometric_better_than_integral')
    radius=capG.upper()
    complete=signed+arb(0,radius)
    ck(abs(complete)<arb(src['error_components'][key]),'complete_signed_tail_inside_original_allowance')
    ck(len(rows)==32 and rows[0]['j']==-24508 and rows[-1]['j']==-24477 and E+1==-24476,'exact_new_head_and_strict_remainder_indices')
    ctx.prec=60000
    supplier_paths=['r718/review/signed_tail_review.json','r719/review/cutoff_review.json','r720/review/cutoff_review.json','r721/review/cutoff_review.json','r726/review/cutoff_review.json','r727/review/cutoff_review.json','r728/review/cutoff_review.json']
    previous=[rd(p) for p in supplier_paths]
    keys=['left','omitted_r632_cutoff_increment','omitted_r608_cutoff_increment','omitted_r602_cutoff_increment','omitted_r641_cutoff_increment','omitted_r593_cutoff_increment','omitted_r611_cutoff_increment']
    errors=src['error_components']
    retained={k:v for k,v in errors.items() if k not in keys and k!=key}
    ck(len(errors)==20 and len(retained)==12,'twenty_occurrences_eight_signed_twelve_other')
    ck(set(retained)|set(keys)|{key}==set(errors) and not set(retained)&(set(keys)|{key}),'every_original_error_occurrence_used_once')
    for k,v in retained.items():
        ck(v==previous[-1]['other_thirteen_exact_strings'][k],'each_other_allowance_byte_identical')
    centers_s=[previous[0]['polynomial_center']]+[z['signed_head'] for z in previous[1:]]
    radii_s=[previous[0]['complete_remainder']]+[z['complete_geometric_remainder'] for z in previous[1:]]
    centers=[arb(z) for z in centers_s]
    radii=[arb(z).upper() for z in radii_s]
    finite=arb(src['finite_grid'])
    ck(src['serialized_finite_radius']==previous[-1]['finite_serialized_radius_retained'] and src['reverse_conversion_explicit_radius']==previous[-1]['reverse_conversion_explicit_radius_retained'],'finite_and_reverse_conversion_radii_retained')
    ck(finite.rad()>=arb(src['raw_finite_radius']).upper(),'full_finite_radius_not_shrunk')
    oldremaining=sum((arb(v).upper() for v in previous[-1]['other_thirteen_exact_strings'].values()),arb(0))
    inherited=sum((arb(v).upper() for v in retained.values()),arb(0))+sum(radii,arb(0))
    oldsource=finite+sum(centers,arb(0))+arb(0,(oldremaining+sum(radii,arb(0))).upper())
    newsource=finite+sum(centers,arb(0))+signed+arb(0,(inherited+radius).upper())
    ck(oldsource.contains(newsource),'complete_source_nested_in_R728')
    sm,phy,native=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,qp=int(native['q']),int(native['qprev'])
    uq=Q(*map(int,native['r']))*q
    ck(uq.denominator==1,'exact_chart_numerator_integrality')
    U0=int(uq)
    U1,rem=divmod(U0*qp+1,q)
    ck(rem==0 and U1*q-U0*qp==1,'native_unimodular_parameters')
    D,E0=166884076*q+34305871*qp,2768313*q+569074*qp
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(D>0 and E0>0 and P*E0-R*D==-1,'full_chart_negative_orientation')
    x=lambda u:(P*Q(u)+R)/(D*Q(u)+E0)
    point,yc=x(1),Q(int(inp['y_num']),int(inp['y_den']))
    ck(yc%1==Q(A,S) and aa==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'actual_phase_and_two_full_source_denominators')
    ck(point==(U0+U1*Q(34874945,169652389))/(q+qp*Q(34874945,169652389)),'literal_shift60_u1_point')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(Y.rad()<1,'absolute_Y_precision_retained')
    delta=ab(point-yc)
    ck(-1<arb(sm['original_window_coordinate'])+Y*delta<1,'u1_inside_same_original_window')
    ck(sm['smooth_floor_places']==4037,'complete_4037_place_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    terr=abs(delta)*(arb(31)/2-abs(delta).log())
    level=lambda s:smooth-s+Y*delta+arb(0,green)+arb(0,terr.upper())
    oldvalue,value=level(oldsource),level(newsource)
    for v,s in zip([oldvalue.lower(),oldvalue.upper()],previous[-1]['parent_bounds']):
        ck(abs(v-arb(s))<arb('1e-450'),'complete_previous_R728_point_reproduced')
    ck(oldvalue.contains(value) and value<0,'complete_negative_u1_interval_nested')
    m,M=Y-1-5/Y,Y+1+5/Y
    ck(arb(1)/2-m<arb('1e-300').log(),'entire_unsigned_scalar_screen_cost_below_1e_minus_300')
    anchors=[]
    for v in [Q(13,20),Q(5,8),Q(3,5),Q(1,2)]:
        anchor=x(v)
        displacement=anchor-point
        ck(displacement==(1-v)/((D*v+E0)*(D+E0))>0,'exact_full_denominator_anchor_displacement')
        d=ab(displacement)
        omega=d*(arb(3)/2-d.log())
        low,high=value.lower()+m*d-omega,value.upper()+M*d+omega
        coord=arb(sm['original_window_coordinate'])+Y*ab(anchor-yc)
        ck(-1<coord<1,'actual_anchor_covered_by_original_window')
        ck(d<arb(1)/2,'complete_modulus_domain')
        for u in [Q(1,10),Q(13,20),Q(2,3),Q(3,4),Q(1),Q(2)]:
            ck(x(u)-anchor==-(u-v)/((D*u+E0)*(D*v+E0)),'exact_all_positive_chart_root_side_identity')
        uhi=high+arb('1e-300')
        ck(bool(high<0)==bool(uhi<0),'screen_cost_preserves_sign')
        ck(anchor.denominator==D*v.numerator+E0*v.denominator,'literal_reduced_physical_denominator')
        anchors.append({'v':str(v),'distance':st(d),'window_coordinate':st(coord),'bounds':[st(low.lower()),st(high.upper())],'uniform_left_upper':st(uhi.upper()),'negative':bool(uhi<0),'denominator_digits':[len(str(anchor.denominator)),len(str(((1000*anchor+1)/(2001*anchor+2)).denominator))]})
    ck(anchors[0]['negative'],'previous_13_over_20_screen_still_negative')
    deps=['r519/input.json','r694/acquired_nodes.json','r696/refined_source.json','r501/review/scalar_flatten.py']+supplier_paths+['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional complete R588 current-tail refinement with full-denominator 5-over-8 transport','independent_derivation_sealed_before_r729_producer_read':True,'r729_producer_read':False,'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'old_K_bits':400,'new_K_bits':408,'last_already_acquired_j':J,'first_strict_omitted_j':J+1,'last_head_j':J+H,'first_uncomputed_j':J+H+1,'heads':H,'C2':str(C2),'C3':str(C3),'mu':str(mu),'coefficient':str(coef),'actual_coordinate_spacing':'1/90','actual_weight':'1/360','rows':rows,'signed_head':st(signed,400),'complete_integral_remainder':st(capI),'complete_geometric_remainder':st(capG),'complete_after_head_ratio':st(rho),'complete_tail_bounds':[st(complete.lower()),st(complete.upper())],'complete_tail_sign':1 if complete>0 else -1 if complete<0 else 0,'old_complete_cap':errors[key],'all_twenty_original_components':errors,'other_twelve_exact_strings':retained,'retained_seven_signed_keys':keys,'retained_seven_signed_centers':centers_s,'retained_seven_signed_radii':radii_s,'complete_source_bounds':[st(newsource.lower(),400),st(newsource.upper(),400)],'parent_bounds':[st(value.lower()),st(value.upper())],'previous_parent_bounds':[st(oldvalue.lower()),st(oldvalue.upper())],'width_ratio':st((value.upper()-value.lower())/(oldvalue.upper()-oldvalue.lower())),'anchors':anchors,'selected_original_root_band':'0<l<h<5/8' if anchors[1]['negative'] else '0<l<h<13/20','finite_serialized_radius_retained':src['serialized_finite_radius'],'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],'smooth_floor_places':4037,'Green_max_used':st(green),'both_original_equations_retained':True,'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,'retained_gap_barrier':previous[-1]['retained_gap_barrier'],'shift61_used':False,'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values()),'seconds':time.perf_counter()-started}
    (HERE/'cutoff_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['signed_head','complete_geometric_remainder','complete_tail_bounds','parent_bounds','anchors','width_ratio','total_checks','seconds']},indent=2))
    canon=dict(out)
    canon.pop('seconds',None)
    print('SEALED',sha(Path(__file__)),sha(HERE/'cutoff_review.json'),hashlib.sha256(json.dumps(canon,sort_keys=True,separators=(',',':')).encode()).hexdigest())
if __name__=='__main__':main()
