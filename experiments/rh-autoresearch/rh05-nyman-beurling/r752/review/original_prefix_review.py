"""Independent rh05 r752 executable mathematics review.

No r752 producer source or output is read.  The only floor-moment engine is
r535/review/floor_moment_stack.py, never r535/centered_tail.py.

Write x_n=B2({n A/S})-mu, z_n=B3({n A/S}), X_n=sum_{j<=n}x_j,
Z_n=sum_{j<=n}z_j, w_p(n)=n^-p, d_p(n)=w_p(n)-w_p(n+1).
For H=X or Z, retain BOTH finite original-prefix Abel endpoints:

 sum_{K<n<=B}(H_n-H_{n-1})w_p(n)
 = -H_K w_p(K+1)+H_B w_p(B+1)+sum_{K<n<=B}H_n d_p(n)
 = -H_K w_p(K+1)+H_B w_p(B)+sum_{K<n<B}H_n d_p(n).

The first identity plus the infinite continuation
 -H_B w_p(B+1)+sum_{n>B}H_n d_p(n)
cancels H_B exactly.  If |H_n|<=C for 0<=n<=B and |H_n|<=g
for all n>=0, the remaining radius is
 C*(w_p(K+1)-w_p(B+1))+g*w_p(B+1).
The second finite identity bounds its residual by C*w_p(K+1),
while the entire continuation is <=2*g*w_p(B+1), giving the
requested looser safe radius.  These are ORIGINAL, not shifted, prefixes.

For T=sum_{n>K}(B2({n A/S})/n^2-a*B3({n A/S})/(3*n^3)),
the signed center is -X_K/(K+1)^2+a*Z_K/(3*(K+1)^3).
The nonnegative mean contribution is <=mu/K.  Apply the p=2 and
|a|/3 times p=3 radii above.  Bounded original prefixes make the
infinite boundary zero.  The budget values alone do not establish those
universal hypotheses; finite tests and exact endpoints are not a proof of them.

The physical consumer is reconstructed from r751 JSON, with exactly one
composite subradius and one existing composite center replaced.  All original
physical, quadrature, Green, common-window slope and modulus suppliers remain
hypotheses, as do BOTH actual roots' membership in that same convex window.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, gcd
from pathlib import Path
import hashlib
import json
import sys
import time

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'r535/review'))
from floor_moment_stack import moment_stack, memo

C = Counter()
READS = set()
def ck(v, label):
    assert v, label
    C[label] += 1
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):
    READS.add(p)
    return json.loads((ROOT/p).read_text())
def load(name, p):
    READS.add(p)
    spec = spec_from_file_location(name, ROOT/p)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def aa(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v, n=220):
    return v.str(n, more=True)
def out(v, n=650):
    """Outward serialization, including arithmetic and inherited ball radii."""
    for j in range(9):
        t = st(v, n)
        if arb(t).contains(v):
            return t
        v += arb(0, max(v.rad(), abs(v.mid())*arb(10)**(3-n)).upper()*2**j)
    raise ArithmeticError('outward serialization')
def b2(r):
    return r*r-r+Q(1, 6)
def b3(r):
    return r**3-Q(3, 2)*r*r+r/2
def prefixes(A, S, N):
    """Exact moments of r_i=A*i+A-S*floor((A*i+A)/S), 0<=i<N.

    Every floor moment has total degree <=3.  No enumeration of the original
    enormous prefix and no producer floor-moment implementation is used.
    """
    powers = []
    for degree in range(4):
        value = Q(0)
        for nf in range(degree+1):
            for ni in range(degree-nf+1):
                nc = degree-nf-ni
                coef = comb(degree, nf)*comb(degree-nf, ni)*(-S)**nf*A**(ni+nc)
                value += coef*moment_stack(ni, nf, N, A, A, S)
        ck(value.denominator == 1, 'integer_remainder_power_sum')
        powers.append(value)
    ck(powers[0] == N, 'degree_zero_sum')
    mu = Q(1, 6*S*S)
    X = powers[2]/S**2-powers[1]/S+Q(N, 6)-N*mu
    Z = powers[3]/S**3-Q(3, 2)*powers[2]/S**2+powers[1]/(2*S)
    return X, Z, powers

def finite_abel(H, K, B, p):
    early = -H[K]*Q(1, (K+1)**p)
    last = H[B]*Q(1, (B+1)**p)
    differences = sum((H[n]*(Q(1, n**p)-Q(1, (n+1)**p))
                       for n in range(K+1, B+1)), Q(0))
    other = early+H[B]*Q(1, B**p)+sum(
        (H[n]*(Q(1, n**p)-Q(1, (n+1)**p)) for n in range(K+1, B)), Q(0))
    direct = sum(((H[n]-H[n-1])/n**p for n in range(K+1, B+1)), Q(0))
    ck(direct == early+last+differences == other, 'both_finite_original_Abel_endpoints')
    return {'p': p, 'left_endpoint': str(early), 'right_endpoint': str(last),
            'difference_sum': str(differences), 'direct_sum': str(direct)}

def fixtures(budget):
    # Direct enumeration of all degree<=3 moments, allowing signed slopes/shifts.
    for N in range(8):
        for S in range(1, 10):
            for A in (-3, 0, 1, 4, 17):
                for shift in (-2, 0, 3, S+1):
                    for p in range(4):
                        for r in range(4-p):
                            direct = sum((Q(i**p)*((A*i+shift)//S)**r for i in range(N)), Q(0))
                            ck(moment_stack(p, r, N, A, shift, S) == direct,
                               'degree3_stack_vs_literal_bruteforce')
    examples = []
    ctx.prec = 512
    for A, S in [(1, 3), (2, 5), (3, 7), (5, 11), (7, 16), (13, 31)]:
        mu = Q(1, 6*S*S)
        X, Z = [Q(0)], [Q(0)]
        for n in range(1, 3*S+1):
            r = Q((n*A) % S, S)
            X.append(X[-1]+b2(r)-mu)
            Z.append(Z[-1]+b3(r))
        for N in (0, 1, 2, S-1, S, S+1, 2*S, 3*S):
            gotX, gotZ, powers = prefixes(A, S, N)
            rs = [Q((n*A) % S) for n in range(1, N+1)]
            ck(powers == [sum((r**p for r in rs), Q(0)) for p in range(4)],
               'remainder_powers_vs_direct')
            ck(gotX == X[N] and gotZ == Z[N], 'prefixes_vs_literal_Bernoulli')
        ck(X[S] == Z[S] == X[2*S] == Z[2*S] == 0, 'exact_period_means')
        B, K = S-1, max(1, (S-1)//3)
        local, glob = budget(Q(A, S), B), budget(Q(A, S), S-1)
        for n in range(len(X)):
            ck(abs(X[n]) <= glob['C2'] and abs(Z[n]) <= glob['C3'],
               'small_fixture_global_prefix_budget')
        identities = [finite_abel(X, K, B, 2), finite_abel(Z, K, B, 3)]
        for coeff in (Q(-2, 3), Q(0), Q(5, 7)):
            center = -X[K]/(K+1)**2+coeff*Z[K]/(3*(K+1)**3)
            safe = mu/K+local['C2']/(K+1)**2+2*glob['C2']/(B+1)**2
            safe += abs(coeff)/3*(local['C3']/(K+1)**3+2*glob['C3']/(B+1)**3)
            tight = mu/K+local['C2']*(Q(1, (K+1)**2)-Q(1, (B+1)**2))+glob['C2']/(B+1)**2
            tight += abs(coeff)/3*(local['C3']*(Q(1, (K+1)**3)-Q(1, (B+1)**3))+glob['C3']/(B+1)**3)
            true_tail = arb(0)
            # Directed exact periodic decomposition of the infinite tail.
            for j in range(1, S+1):
                n = K+j
                r = Q((n*A) % S, S)
                true_tail += aa(b2(r))*arb(2).zeta(aa(Q(n, S)))/S**2
                true_tail -= aa(coeff*b3(r)/3)*arb(3).zeta(aa(Q(n, S)))/S**3
            ck(aa(center-tight) < true_tail < aa(center+tight), 'directed_infinite_rational_fixture_tight')
            ck(aa(center-safe) < true_tail < aa(center+safe), 'directed_infinite_rational_fixture_safe')
            ck(0 < tight < safe, 'strictly_tighter_radius_fixture')
            for H, p, cap in [(X, 2, local['C2']), (Z, 3, local['C3'])]:
                centered = sum(((H[n]-H[n-1])/n**p for n in range(K+1, B+1)), Q(0))
                ck(abs(centered+H[K]/(K+1)**p) <= cap/(K+1)**p,
                   'finite_original_segment_safe_bound')
            examples.append({'A': A, 'S': S, 'K': K, 'B': B, 'a': str(coeff),
                             'center_exact': str(center), 'safe_radius_exact': str(safe),
                             'tight_radius_exact': str(tight), 'directed_infinite_tail': out(true_tail),
                             'finite_original_Abel': identities})
    return examples

def main():
    start = time.monotonic()
    budget = load('independent_discrepancy752', 'r563/denominator_discrepancy.py').budget
    fixture_results = fixtures(budget)
    print('FIXTURES_PASS', sum(C.values()), flush=True)
    inp = rd('r519/input.json')
    ck(sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'original_input_identity')
    A, S = int(inp['A']), int(inp['S'])
    yc, a = Q(int(inp['y_num']), int(inp['y_den'])), Q(int(inp['a_num']), int(inp['a_den']))
    K, B = 2**496, 2**512
    ck(gcd(A, S) == 1 and yc % 1 == Q(A, S), 'original_reduced_phase')
    ck(a == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))) and abs(a) < 1,
       'full_original_physical_coefficient')
    mu = Q(1, 6*S*S)
    local, glob = budget(Q(A, S), B), budget(Q(A, S), S-1)
    endpoints = {}
    for name, N in [('K', K), ('B', B)]:
        xx, zz, powers = prefixes(A, S, N)
        nx, nz, _ = prefixes(A, S, N+1)
        r = Q(((N+1)*A) % S, S)
        ck(nx-xx == b2(r)-mu and nz-zz == b3(r), 'huge_endpoint_one_step_exact')
        ck(abs(xx) <= local['C2'] and abs(zz) <= local['C3'], 'computed_original_endpoints_within_budget')
        endpoints[name] = {'N': str(N), 'X': str(xx), 'Z': str(zz),
                           'remainder_powers': list(map(str, powers))}
        print('EXACT_PREFIX', name, 'memo_entries', len(memo), flush=True)
    X, Z = Q(endpoints['K']['X']), Q(endpoints['K']['Z'])
    XB, ZB = Q(endpoints['B']['X']), Q(endpoints['B']['Z'])
    original_finite_controls = []
    for first, last in [(K, K+16), (B-16, B)]:
        fx, fz, _ = prefixes(A, S, first)
        H2, H3 = {first: fx}, {first: fz}
        for n in range(first+1, last+1):
            r = Q((n*A) % S, S)
            H2[n], H3[n] = H2[n-1]+b2(r)-mu, H3[n-1]+b3(r)
        lx, lz, _ = prefixes(A, S, last)
        ck(lx == H2[last] and lz == H3[last], 'literal_original_endpoint_block_sums')
        original_finite_controls.append({'first': str(first), 'last': str(last),
                                         'p2': finite_abel(H2, first, last, 2),
                                         'p3': finite_abel(H3, first, last, 3)})
    center = -X/(K+1)**2+a*Z/(3*(K+1)**3)
    safe_parts = [mu/K, local['C2']/(K+1)**2, 2*glob['C2']/(B+1)**2,
                  abs(a)*local['C3']/(3*(K+1)**3), 2*abs(a)*glob['C3']/(3*(B+1)**3)]
    tight_parts = [mu/K, local['C2']*(Q(1, (K+1)**2)-Q(1, (B+1)**2)), glob['C2']/(B+1)**2,
                   abs(a)*local['C3']/3*(Q(1, (K+1)**3)-Q(1, (B+1)**3)), abs(a)*glob['C3']/(3*(B+1)**3)]
    safe, tight = sum(safe_parts, Q(0)), sum(tight_parts, Q(0))
    ck(0 < tight < safe, 'original_tight_radius_strictly_smaller')
    ck(safe-tight == (local['C2']+glob['C2'])/(B+1)**2+abs(a)*(local['C3']+glob['C3'])/(3*(B+1)**3),
       'exact_safe_minus_tight')
    ctx.prec = 60000
    taildata = {'K': str(K), 'B': str(B), 'mu_exact': str(mu), 'a_exact': str(a),
                'local_budget': {k: str(v) for k, v in local.items()},
                'global_budget': {k: str(v) for k, v in glob.items()},
                'exact_original_prefixes': endpoints, 'center_exact': str(center),
                'center': out(aa(center)), 'safe_radius_exact': str(safe), 'tight_radius_exact': str(tight),
                'safe_radius': out(aa(safe)), 'tight_radius': out(aa(tight)),
                'safe_parts_exact': list(map(str, safe_parts)), 'tight_parts_exact': list(map(str, tight_parts)),
                'literal_original_finite_Abel_controls': original_finite_controls,
                'finite_Abel_original_endpoints': {
                    'p2_left': str(-X/(K+1)**2), 'p2_right': str(XB/(B+1)**2),
                    'p3_left': str(-Z/(K+1)**3), 'p3_right': str(ZB/(B+1)**3),
                    'global_p2_start': str(-XB/(B+1)**2), 'global_p3_start': str(-ZB/(B+1)**3)},
                'universal_original_prefix_validity_proved': False}
    parent = rd('r751/right128.json')
    ck(parent['trureturing_input_commit'] == '805cb53efdb89830c4c8da05fb24ea4c6c5f0551', 'pinned_shared_source_commit')
    for p, digest in parent['dependency_sha256'].items():
        READS.add(p)
        ck(sha(ROOT/p) == digest, 'inherited_dependency_identity')
    heads, caps = parent['all_retained_centers'], parent['all_retained_radii']
    source0 = rd('r696/refined_source.json')
    ck(len(heads) == len(caps) == len(parent['all_twenty_original_components']) == 20
       and parent['all_twenty_original_components'] == source0['error_components'], 'all20_original_occurrences')
    two = parent['retained_two_suppliers']
    ck(set(two) == {'full_infinite_source_tail', 'increment_strip_discretization'}, 'literal_two_composite_suppliers')
    oldtail = arb(two['full_infinite_source_tail']).upper()
    ck(abs(aa(center))+aa(safe) < oldtail, 'entire_signed_safe_tail_inside_old_tail')
    ck(abs(aa(center))+aa(tight) < oldtail, 'entire_signed_tight_tail_inside_old_tail')
    composite_slot = caps.index(parent['new_composite_radius'])
    head_slot = heads.index(parent['signed_head'])
    ck(caps.count(parent['new_composite_radius']) == heads.count(parent['signed_head']) == 1,
       'unique_existing_composite_and_center_slots')
    fixed = [two['increment_strip_discretization'], parent['serialization_surcharge_retained'],
             parent['LEFT1088_remainder_retained'], parent['selected_complete_remainder']]
    fixedrad = sum((arb(z).upper() for z in fixed), arb(0))
    ck(abs(fixedrad+oldtail-arb(parent['new_composite_radius'])) < arb('1e-470'), 'old_composite_reproduced_from_every_subsupplier')
    newheads = heads.copy()
    newheads[head_slot] = out(arb(heads[head_slot])+aa(center))
    # Serialization adds an actual ball radius to the center; it is never discarded.
    ck(arb(newheads[head_slot]).contains(arb(heads[head_slot])+aa(center)), 'shifted_composite_center_outward')
    ck(all(newheads[i] == heads[i] for i in range(20) if i != head_slot), 'all_other_centers_literal_multiplicity')
    priorcosets = rd('r747/signed_odd_tail.json')
    secondright = rd('r748/second_right2357.json')
    retained = {'RIGHT128_head_before_global_shift': parent['signed_head'],
                'RIGHT128_complete_remainder': parent['selected_complete_remainder'],
                'LEFT1088_head': parent['LEFT1088_head_retained'],
                'LEFT1088_complete_remainder': parent['LEFT1088_remainder_retained'],
                'second_right2357_head': secondright['signed_new_head'],
                'second_right2359_complete_tail': secondright['complete_strict_remainder'],
                'odd_left_signed_center': priorcosets['signed_complete_tail_center'],
                'odd_left_complete_error': priorcosets['complete_fourth_order_error'],
                'second_left_signed_center': priorcosets['second_left_center_retained'],
                'second_left_complete_error': priorcosets['second_left_radius_retained'],
                'RIGHT2356_head': priorcosets['native_RIGHT2356_head_retained'],
                'RIGHT2356_complete_tail': priorcosets['retained_two_other_coset_remainders']['odd_right_discrete_remainder_retained'],
                'finite_serialization': priorcosets['finite_serialization_retained'],
                'reverse_conversion': priorcosets['reverse_conversion_retained'],
                'composite_serialization_surcharge': parent['serialization_surcharge_retained']}
    for k in ['LEFT1088_head', 'second_right2357_head', 'odd_left_signed_center', 'second_left_signed_center', 'RIGHT2356_head']:
        ck(heads.count(retained[k]) == newheads.count(retained[k]) > 0, 'literal_retained_named_signed_supplier')
    for k in ['second_right2359_complete_tail', 'odd_left_complete_error', 'second_left_complete_error', 'RIGHT2356_complete_tail']:
        ck(retained[k] in caps, 'literal_retained_named_complete_coset_error')
    ck(source0['serialized_finite_radius'] == retained['finite_serialization']
       and source0['reverse_conversion_explicit_radius'] == retained['reverse_conversion'], 'original_serialization_and_reverse_conversion_identity')
    def interval(hs, rs):
        r = sum((arb(z).upper() for z in rs), arb(0)).upper()
        return (sum((arb(z).lower() for z in hs), arb(0))-r,
                sum((arb(z).upper() for z in hs), arb(0))+r)
    osl, osu = interval(heads, caps)
    sm, phy = rd('r519/smooth.json'), rd('r558/joint_supplier.json')
    cc = rd('r611/native_child.json')['centers'][-1]
    q, qp = int(cc['q']), int(cc['qprev'])
    uq = Q(*map(int, cc['r']))*q
    ck(uq.denominator == 1, 'integer_original_chart_numerator')
    U0 = uq.numerator
    U1, rem = divmod(U0*qp+1, q)
    DD, E = 166884076*q+34305871*qp, 2768313*q+569074*qp
    P, R = 166884076*U0+34305871*U1, 2768313*U0+569074*U1
    ck(rem == 0 and U1*q-U0*qp == 1 and P*E-R*DD == -1 and DD > 0 and E > 0,
       'literal_original_decreasing_chart_full_denominators')
    def x(v):
        v = Q(v)
        return (P*v+R)/(DD*v+E)
    x0, Y = x(1), arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d, sc = aa(x0-yc), arb(sm['original_window_coordinate'])
    ck(Y.rad() < 1 and -1 < sc+Y*d < 1 and 2/Y < arb(1)/2, 'reference_and_anchor_same_original_W')
    ck(sm['smooth_floor_places'] == 4037, 'full4037_digit_smooth_floor')
    scale = 10**4037
    slo, shi = aa(Q(int(sm['smooth_floor']), scale)), aa(Q(int(sm['smooth_floor'])+1, scale))
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(z).upper() for z in sm['Green_error_components']), arb(0)).upper())
    transport = (abs(d)*(arb(31)/2-abs(d).log())).upper()
    def level(sl, su):
        return slo-su+(Y*d).lower()-green-transport, shi-sl+(Y*d).upper()+green+transport
    olo, ohi = level(osl, osu)
    # Reproduce the inherited aggregation convention separately.  arb(0,r)
    # stores an outward magnitude radius with fewer bits than ctx.prec.
    inherited_source_ball = sum(map(arb, heads), arb(0))+arb(0, sum((arb(z).upper() for z in caps), arb(0)).upper())
    inherited_smooth_ball = aa(Q(2*int(sm['smooth_floor'])+1, 2*scale))+arb(0, (arb(1)/(2*scale)).upper())
    inherited_F_ball = inherited_smooth_ball-inherited_source_ball+Y*d+arb(0, green)+arb(0, transport)
    for got, saved in zip([inherited_F_ball.lower(), inherited_F_ball.upper()], parent['complete_parent_level_bounds'], strict=True):
        ck(abs(got-arb(saved)) < arb('1e-470'), 'full_r751_aggregate_ball_endpoints_reproduced')
    ck(inherited_F_ball.lower() <= olo and ohi <= inherited_F_ball.upper(), 'direct_original_endpoints_inside_inherited_ball')
    ck(abs(olo-inherited_F_ball.lower()) < arb('3e-305')
       and abs(ohi-inherited_F_ball.upper()) < arb('3e-305'), 'inherited_ball_radius_rounding_accounted_for')
    m, M, eps = Y-1-5/Y, Y+1+5/Y, arb('1e-300')
    ck(arb(1)/2-m < eps.log(), 'entire_exterior_uniform_transport_cost')
    variants = {}
    anchors = list(dict.fromkeys(map(Q, ['81/160', '2531/5000', '1013/2000', '2533/5000',
        '507/1000', '127/250', '509/1000', '51/100', '511/1000', '20/39', '81/158',
        '61/119', '101/197', '21/41', '1/2'])))
    for name, radius in [('safe', safe), ('tight_telescoping', tight)]:
        newcaps = caps.copy()
        newcaps[composite_slot] = out((fixedrad+aa(radius)).upper())
        ck(all(newcaps[i] == caps[i] for i in range(20) if i != composite_slot), 'all_other_radii_literal_multiplicity')
        sl, su = interval(newheads, newcaps)
        lo, hi = level(sl, su)
        ck(osl < sl < su < osu and olo < lo < hi < ohi < 0, 'whole_original_source_and_physical_intervals_nest')
        delta_rad = oldtail-aa(radius)
        ck(abs((lo-olo)-(-aa(center)+delta_rad)) < arb('1e-470')
           and abs((hi-ohi)-(-aa(center)-delta_rad)) < arb('1e-470'), 'physical_F_subtracts_signed_source')
        rows = []
        positive_v, negative_v = [], []
        for v in anchors:
            point = x(v)
            dsq = point-x0
            ds, wc = aa(dsq), sc+Y*aa(point-yc)
            ck(dsq == (1-v)/((DD*v+E)*(DD+E)) > 0, 'exact_full_denominator_displacement')
            ck(0 < ds < arb(1)/2 and -1 < wc < 1, 'test_anchor_same_original_convex_W')
            omega = ds*(arb(3)/2-ds.log())
            lower, upper = lo+m*ds-omega-eps, hi+M*ds+omega+eps
            if v == Q(1013, 2000): ck(lower > 0, 'requested1013over2000_uniform_positive')
            if v == Q(21, 41): ck(upper < 0, 'requested21over41_uniform_negative')
            if lower > 0: positive_v.append(v)
            if upper < 0: negative_v.append(v)
            arg = (1000*point+1)/(2001*point+2)
            ck(point.denominator == DD*v.numerator+E*v.denominator, 'literal_reduced_original_chart_denominator')
            stopping = {'global_tail': st((upper-2*aa(radius)).lower()),
                        'RIGHT128': st((upper-2*arb(parent['selected_complete_remainder']).upper()).lower()),
                        'LEFT1088': st((upper-2*arb(parent['LEFT1088_remainder_retained']).upper()).lower())}
            rows.append({'v': str(v), 'uniform_right_lower': out(lower.lower()), 'uniform_left_upper': out(upper.upper()),
                         'same_residual_only_best_uppers': stopping, 'window_coordinate': out(wc),
                         'physical_displacement_exact': str(dsq), 'physical_displacement': out(ds),
                         'physical_denominator': str(point.denominator), 'Hphys_denominator': str(arg.denominator)})
        variants[name] = {'complete_composite_radius': newcaps[composite_slot],
                          'complete_source_bounds': [out(sl.lower()), out(su.upper())],
                          'complete_reference_F_bounds': [out(lo.lower()), out(hi.upper())],
                          'all_retained_centers': newheads, 'all_retained_radii': newcaps,
                          'anchor_rows': rows,
                          'conditional_coordinate_root_interval': ['1013/2000', '21/41'],
                          'conditional_coordinate_gap_upper': str(Q(21, 41)-Q(1013, 2000)),
                          'strongest_tested_conditional_root_interval': [str(max(positive_v)), str(min(negative_v))]}
    contract = {
        'hypotheses': ['all original universal-prefix bounds, physical infinite source and quadrature realization',
                       'full smooth and Green suppliers; slope and Bernoulli modulus on one convex original W',
                       'reference, both anchors and BOTH actual original roots lie in that same W',
                       'both roots satisfy BOTH original physical equations and have positive original chart coordinates'],
        'Aphys': 'integral_0^infinity fract(t)*fract(u*t) dt/t^2',
        'Hphys': 'Aphys(u)/sqrt(u)', 'fixed_T0': 'Hphys(1000/2001)',
        'physical_F': '2*((1000*x+1)*(2001*x+2))^(3/2)*(T0-Hphys((1000*x+1)/(2001*x+2)))',
        'both_original_equations': ['y=x60(h), F(y)=0', 'z=x60(l), F(z)=0'],
        'gap': 'Delta=z-y, y<z, 0<Delta<1/2', 'literal_N': 'ceil(1/(2Delta))',
        'cutoff_bounds': '1/2<=N*Delta<1',
        'original_logarithmic_gap_barrier': parent['gap_barrier_retained'],
        'both_anchored_errors': 'F_lower(x0)+m*d-omega(d)<=F(x60(v))<=F_upper(x0)+M*d+omega(d)',
        'both_exterior_errors': 'full eps=1e-300 charged to each exterior sign',
        'full_original_gap_identity': 'h-l=Delta*(DD*l+E)*(DD*h+E)',
        'tail14_identity': 'tail14*(DD*l+E)*(DD*h+E)=1/(4*N*Delta)',
        'other_retained_suppliers': 'e_actual(0)=0; all30 Volterra terms; 14 raw offsets; order39 residual; complete Green; Q262144/V524288/third-Abel',
        'common_window_root_membership_proved_by_anchor_tests': False,
        'arbitrarily_small_positive_gaps_remain': True,
        'original_pair_excluded': False, 'Lean_acceptance_claimed': False,
        'universal_prefix_validity_proved': False, 'physical_source_realization_proved': False,
        'shift61_used': False, 'new_log_grid_nodes': 0}
    for flag in ['both_original_equations_retained', 'both_actual_roots_same_W_required', 'both_anchored_errors_retained']:
        ck(parent[flag], 'original_parent_contract_retained')
    ck(parent['literal_N'] == contract['literal_N'], 'literal_actual_gap_cutoff_unchanged')
    READS.update(['r535/review/floor_moment_stack.py', 'r535/review/euler_review.py', 'r751/review/right128_review.py'])
    result = {'scope': 'independent sealed exact ORIGINAL-prefix signed global tail and conditional complete physical consumer',
              'program_sha256': sha(Path(__file__)),
              'dependency_sha256': {p: sha(ROOT/p) for p in sorted(READS)},
              'independence': {'r752_producer_source_or_results_read': False,
                               'producer_floor_moments_used': False, 'no_Lean_build': True, 'no_trureturing_edits': True},
              'derivation': __doc__, 'small_rational_fixtures': fixture_results,
              'original_global_tail': taildata, 'all_twenty_original_components': parent['all_twenty_original_components'],
              'retained_named_suppliers': retained,
              'replacement': {'subradius': 'full_infinite_source_tail', 'composite_radius_slot': composite_slot,
                              'single_existing_center_slot': head_slot, 'source_center_increment_exact': str(center)},
              'full_original_chart': {'P': str(P), 'R': str(R), 'DD': str(DD), 'E': str(E),
                                      'orientation_determinant': '-1', 'x0_exact': str(x0)},
              'smooth_floor_input_sha256': sha(ROOT/'r519/smooth.json'),
              'complete_Green_radius': out(green), 'full_reference_transport_radius': out(transport),
              'r751_reference_F_reproduced': [out(olo.lower()), out(ohi.upper())],
              'r751_aggregate_ball_F_reproduced': [out(inherited_F_ball.lower()), out(inherited_F_ball.upper())],
              'inherited_ball_rounding_gaps': [out(olo-inherited_F_ball.lower()), out(inherited_F_ball.upper()-ohi)],
              'physical_variants': variants, 'original_contract': contract,
              'checks': dict(C), 'total_checks': sum(C.values()), 'elapsed_seconds': time.monotonic()-start}
    target = HERE/'original_prefix_review.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print('CHECKS', result['total_checks'], flush=True)
    print('X_K', st(aa(X), 35), 'Z_K', st(aa(Z), 35), flush=True)
    print('SIGNED_CENTER', st(aa(center), 35), flush=True)
    print('SAFE_RADIUS', st(aa(safe), 35), 'TIGHT_RADIUS', st(aa(tight), 35), flush=True)
    for name, variant in variants.items():
        print('PHYSICAL', name, *[arb(z).str(30) for z in variant['complete_reference_F_bounds']], flush=True)
        for row in variant['anchor_rows']:
            print(name, row['v'], arb(row['uniform_right_lower']).str(25), arb(row['uniform_left_upper']).str(25), flush=True)
    print('SOURCE_SHA256', sha(Path(__file__)), flush=True)
    print('RESULT_SHA256', sha(target), flush=True)

if __name__ == '__main__':
    main()
