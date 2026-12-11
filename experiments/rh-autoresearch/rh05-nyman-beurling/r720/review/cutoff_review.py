"""Independent complete signed R608 historical cutoff tail and parent interval.

Conditional on the stated ORIGINAL all-prefix Bernoulli estimates and physical
supplier data.  No Lean/kernel acceptance or source realization is claimed.

Write n0=K+1, b_n=B2({nA/S}), c_n=B3({nA/S}), mu=1/(6S^2).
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
    started = time.perf_counter()
    scalar = load('r720_independent_scalar', 'r501/review/scalar_flatten.py')
    independent_controls(scalar)
    ctx.prec = 4096
    inp, src = rd('r519/input.json'), rd('r696/refined_source.json')
    historical = rd('r654/refined_source.json')['stages']['omitted_r608_cutoff_increment']
    key, earlier_key = 'omitted_r608_cutoff_increment', 'omitted_r632_cutoff_increment'
    A, S = int(inp['A']), int(inp['S'])
    aa = Q(int(inp['a_num']), int(inp['a_den']))
    K, L, J, heads = 2**456, 2**464, -28081, 32
    n0, E = K+1, J+heads
    ck((historical['old_bits'], historical['new_bits'], historical['last_j'], historical['remaining_indices']) == (456, 464, J, 'j>-28081'), 'latest_acquired_R608_endpoint')
    ck(historical['complete_residual'] == src['error_components'][key], 'historical_allowance_unchanged_in_current_source')
    C2, C3 = prefix_budget(A, S, L)
    ck((str(C2), str(C3)) == (historical['C2'], historical['C3']), 'independent_exact_original_prefix_budgets_match')
    mu = Q(1, 6*S*S)
    coef = C2+mu*(L-K)/2+abs(aa)*C3/(3*n0)
    ck(mu*(L-K) > 0, 'nonzero_rational_mean_preserved')
    h, w = arb(1)/90, arb(1)/360
    def integral_cap(j):
        t = (j*h).exp()
        ck(n0*t > 3, 'entire_integral_envelope_strictly_decreasing')
        return ab(coef)*(-n0*t).exp()*(t*t+2*t/n0+arb(2)/n0**2)/4
    def geometric_cap(last_j):
        t1 = ((last_j+1)*h).exp()
        rho = (3*h-n0*t1*h.expm1()).exp()
        ck(0 < rho < 1, 'complete_geometric_ratio_at_strict_next_node')
        return w*ab(coef)*n0*t1**3*(-n0*t1).exp()/(1-rho), rho
    ck(arb(src['error_components'][key]).contains(integral_cap(J)), 'original_complete_integral_allowance_reproduced')
    rows, signed = [], arb(0)
    for j in range(J+1, E+1):
        t = (j*h).exp()
        large = scalar.scalar(A, S, L+1, ab(aa), lambda n:(-n*t).exp(), arb, lambda n:(-n*t).expm1())
        small = scalar.scalar(A, S, K+1, ab(aa), lambda n:(-n*t).exp(), arb, lambda n:(-n*t).expm1())
        value = (large-small)*t**3/720
        ck(value.is_finite() and value.rad() < arb('1e-700'), 'directed_signed_node_radius')
        encoded = st(value, 400)
        ck(arb(encoded).contains(value), 'directed_signed_node_serialization')
        rows.append({'j':j, 'weighted_value':encoded})
        signed += value
    capI, (capG, rho) = integral_cap(E), geometric_cap(E)
    ck(capG < capI, 'complete_discrete_cap_sharper_than_integral')
    remainder = capG.upper()
    complete = signed+arb(0, remainder)
    ck(abs(complete) < arb(src['error_components'][key]), 'whole_signed_R608_tail_inside_original_allowance')
    out = {
        'scope':'conditional complete signed historical K456-to-K464 cutoff tail',
        'program_sha256':sha(Path(__file__)),
        'independent_derivation_sealed_before_r720_producer_read':True,
        'r720_producer_read':False,
        'dependency_sha256':{p:sha(ROOT/p) for p in ['r519/input.json','r654/refined_source.json','r696/refined_source.json','r501/review/scalar_flatten.py','r718/review/signed_tail_review.json','r719/review/cutoff_review.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']},
        'old_K_bits':456,'new_K_bits':464,'global_K_bits':src['K_bits'],'global_B_bits':src['B_bits'],
        'last_already_acquired_j':J,'first_strict_omitted_j':J+1,'last_head_j':E,
        'first_uncomputed_j':E+1,'heads':heads,'actual_coordinate_spacing':'1/90','actual_weight':'1/360',
        'C2':str(C2),'C3':str(C3),'mu':str(mu),'coefficient':str(coef),
        'first_n0T':st(n0*((J+1)*h).exp()),
        'old_complete_cap':src['error_components'][key],'rows':rows,'signed_head':st(signed,400),
        'complete_integral_remainder':st(capI),'complete_geometric_remainder':st(capG),
        'complete_after_head_ratio':st(rho),
        'complete_tail_bounds':[st(complete.lower()),st(complete.upper())],
        'complete_tail_sign':1 if complete > 0 else -1 if complete < 0 else 0,
        'proof_formulas':{
            'range_prefixes':'D2=2*C2+mu*(L-K), D3=2*C3; both follow from differences of original prefixes',
            'terminal_Abel':'sum b_n*f_n=P_L*f_L+sum_(n=n0)^(L-1) P_n*(f_n-f_(n+1))',
            'pointwise':'abs(kernel(t))<=Q*n0*t^3*exp(-n0*t), Q=C2+mu*(L-K)/2+abs(a)*C3/(3*n0)',
            'integral':'I(E)=Q/4*exp(-n0*T)*(T^2+2*T/n0+2/n0^2), T=exp(E/90)',
            'strict_geometric':'G(E)=Q*n0*T1^3*exp(-n0*T1)/(360*(1-rho)), T1=exp((E+1)/90), rho=exp(3/90-n0*T1*(exp(1/90)-1))'
        }
    }
    # This consumption is rebuilt from the original physical chart and the
    # independent previous two signed reviews, retaining all other 17 strings.
    ctx.prec = 60000
    left, prior = rd('r718/review/signed_tail_review.json'), rd('r719/review/cutoff_review.json')
    sm, phy = rd('r519/smooth.json'), rd('r558/joint_supplier.json')
    cc = rd('r611/native_child.json')['centers'][-1]
    q, qp = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int,cc['r']))*q)
    U1 = (U0*qp+1)//q
    D13, P13 = 2768313*q+569074*qp, 2768313*U0+569074*U1
    D60, P60 = 166884076*q+34305871*qp, 166884076*U0+34305871*U1
    point, yc = Q(P60+P13,D60+D13), Q(int(inp['y_num']),int(inp['y_den']))
    ck(U1*q-U0*qp == 1 and P60*D13-P13*D60 == -1, 'literal_physical_unimodular_chart')
    ck(point == (U0+U1*Q(34874945,169652389))/(q+qp*Q(34874945,169652389)), 'unchanged_shift60_u1_original_parent')
    ck(yc % 1 == Q(A,S) and aa == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'original_source_and_literal_both_denominator_a')
    delta = ab(point-yc)
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(-1 < arb(sm['original_window_coordinate'])+Y*delta < 1, 'same_original_physical_window')
    scale = arb(10)**int(sm['smooth_floor_places'])
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport = abs(delta)*(arb(31)/2-abs(delta).log())
    finite, errors = arb(src['finite_grid']), src['error_components']
    ck(len(errors) == 20, 'all_twenty_original_allowance_occurrences')
    ck(finite.rad() >= arb(src['raw_finite_radius']).upper(), 'full_serialized_finite_radius_retained')
    ck(arb(src['serialized_finite_radius']).contains(finite.rad()), 'finite_radius_matches_current_source_metadata')
    revleaf = arb(src['reconstructed_R630_parts']['baseline_reverse_conversion_allowance'])
    ck(revleaf.contains(arb(0,arb(src['reverse_conversion_explicit_radius']).upper())), 'explicit_reverse_conversion_already_present_in_finite_leaf')
    retained = {k:v for k,v in errors.items() if k not in ('left', earlier_key, key)}
    ck(len(retained) == 17, 'every_other_seventeen_allowances_exact_strings_retained')
    leftcenter, leftradius = arb(left['polynomial_center']), arb(left['complete_remainder']).upper()
    priorcenter, priorradius = arb(prior['signed_head']), arb(prior['complete_geometric_remainder']).upper()
    inherited_radius = sum((arb(v).upper() for v in retained.values()),arb(0))+leftradius+priorradius
    newsource = finite+leftcenter+priorcenter+signed+arb(0,(inherited_radius+remainder).upper())
    oldsource = finite+leftcenter+priorcenter+arb(0,(inherited_radius+arb(errors[key]).upper()).upper())
    ck(oldsource.contains(newsource), 'complete_source_nested_in_previous_signed_R632_source')
    def level(z):
        return smooth-z+Y*delta+arb(0,green)+arb(0,transport.upper())
    previous, value = level(oldsource), level(newsource)
    ck(previous.contains(value), 'original_parent_interval_strictly_nested')
    ck(value.contains(0), 'original_parent_remains_unresolved')
    ck(previous.lower().overlaps(arb(prior['parent_bounds'][0])) and previous.upper().overlaps(arb(prior['parent_bounds'][1])), 'previous_parent_independently_reproduces_R719_review')
    out.update({
        'complete_source_bounds':[st(newsource.lower(),400),st(newsource.upper(),400)],
        'parent_bounds':[st(value.lower()),st(value.upper())],
        'previous_parent_bounds':[st(previous.lower()),st(previous.upper())],
        'width_ratio':st((value.upper()-value.lower())/(previous.upper()-previous.lower())),
        'parent_sign':0,'original_parent_unresolved':True,
        'other_seventeen_exact_strings':retained,
        'retained_R718_signed_left':{'center':left['polynomial_center'],'remainder':left['complete_remainder']},
        'retained_R719_signed_R632':{'center':prior['signed_head'],'remainder':prior['complete_geometric_remainder']},
        'finite_grid_retained':src['finite_grid'],
        'finite_serialized_radius_retained':src['serialized_finite_radius'],
        'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],
        'smooth_floor_retained':sm['smooth_floor'],'smooth_floor_places':sm['smooth_floor_places'],
        'complete_Green_error_used':st(green),'transport_error_used':st(transport),
        'physical_denominator_digits':len(str(point.denominator)),
        'H_reduced_denominator_digits':len(str(((1000*point+1)/(2001*point+2)).denominator)),
        'both_original_equations_retained':True,'literal_N_changed':False,'fixed_T0_changed':False,
        'shift61_used':False,'Lean_acceptance_claimed':False,'physical_realization_verified':False,
        'checks':dict(CHECKS),'total_checks':sum(CHECKS.values()),'seconds':time.perf_counter()-started
    })
    for keytext in ['signed_head','complete_geometric_remainder']:
        ck(arb(out[keytext]).contains(signed if keytext == 'signed_head' else capG), 'sealed_result_serialization_contains_directed_value')
    out['checks'], out['total_checks'] = dict(CHECKS), sum(CHECKS.values())
    (HERE/'cutoff_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['complete_tail_bounds','complete_tail_sign','signed_head','complete_integral_remainder','complete_geometric_remainder','parent_bounds','width_ratio','total_checks','seconds']},indent=2))

if __name__ == '__main__':
    main()
