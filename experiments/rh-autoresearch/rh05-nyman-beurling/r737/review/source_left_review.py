"""Independent scalar controls for a complete finite-source LEFT tail.

Finite support for conditional mathematics. Original-prefix validity,
quadrature, physical reconstruction and smooth suppliers remain uncompiled.
Python >=3.12 and python-flint are required.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import gcd
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CHECKS = Counter()


def ck(p, name):
    assert p, name
    CHECKS[name] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def ab(x):
    x = F(x)
    return arb(x.numerator)/x.denominator
def st(x, n=180): return x.str(n, more=True)
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def discrepancy(A, S, B):
    qm, q, qs, ds = 0, 1, [1], []
    a, s = A, S
    while a:
        d, r = divmod(s, a)
        ds.append(d)
        qm, q = q, d*q+qm
        qs.append(q)
        s, a = a, r
    stop = next(j for j, q in enumerate(qs) if j and q > B)
    scale = 1 << 160
    def up(x): return F((x.numerator*scale+x.denominator-1)//x.denominator, scale)
    c2, c3 = up(F(B, 6*S*S)), F(0)
    for i in range(stop):
        q, qn = qs[i:i+2]
        mult = min(ds[i]-(i == 0), B//q)
        c2 += mult*up(F(1, 6*q)+F(q*q//4, q*qn))
        c3 += mult*up(F(1, 8*q*q)+F(q*q//4, 2*q*qn))
    return c2, c3


def fixtures(scalar):
    ctx.prec = 512
    for S in range(3, 13):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            mu = F(1, 6*S*S)
            for K, L in [(1, S-1), (S//2, S-1)]:
                if K >= L:
                    continue
                c2k, c3k = discrepancy(A, S, K)
                c2l, c3l = discrepancy(A, S, L)
                c2, c3 = c2k+c2l, c3k+c3l
                aa = F(-2, 9)
                b = []
                for n in range(1, L+1):
                    u = F(n*A % S, S)
                    b.append((n, u*u-u+F(1, 6), u**3-F(3, 2)*u*u+u/2))
                p2, p3 = F(0), F(0)
                for n, b2, b3 in b:
                    p2 += b2-mu
                    p3 += b3
                    ck(abs(p2) <= c2l and abs(p3) <= c3l, 'small_original_prefix_fixture')
                for qexp in [F(1, 4), F(3, 4)]:
                    weights = {n:n*qexp**n for n in range(K+1, L+1)}
                    variation = weights[K+1]+weights[L]+sum((abs(weights[n]-weights[n+1]) for n in range(K+1,L)),F(0))
                    ck(variation == 2*max(weights.values()), 'exact_unimodal_original_interval_BV_identity')
                    X = {0:F(0)}
                    for n,b2,b3 in b:
                        X[n] = X[n-1]+b2-mu
                    left = sum(((b2-mu)*weights[n] for n,b2,b3 in b if n>K),F(0))
                    right = X[L]*weights[L]-X[K]*weights[K+1]+sum((X[n]*(weights[n]-weights[n+1]) for n in range(K+1,L)),F(0))
                    ck(left == right, 'exact_Abel_both_original_interval_endpoints')
                    ck(abs(left) <= 2*c2l*max(weights.values()), 'direct_single_prefix_BV_bound_fixture')
                for t in [arb(1)/20, arb(1)/3, arb(2), arb(10)]:
                    direct = sum((ab(n*b2-aa*b3/3)*(-n*t).exp() for n, b2, b3 in b if n > K), arb(0))*t**3/2
                    val = scalar.scalar(A, S, L+1, ab(aa), lambda n: (-n*t).exp(), arb, lambda n: (-n*t).expm1())
                    val -= scalar.scalar(A, S, K+1, ab(aa), lambda n: (-n*t).exp(), arb, lambda n: (-n*t).expm1())
                    ck((val*t**3/2).overlaps(direct), 'independent_scalar_literal_finite_fixture')
                    env = ab(mu)*t+ab(c2)*t*t/arb(1).exp()+ab(abs(aa)*c3)*t**3/6
                    ck(abs(direct) < env, 'whole_integrand_LEFT_envelope_fixture')
                    mixed = ab(mu)*t+ab(c2l)*t*t/arb(1).exp()+ab(c2k*K+abs(aa)*c3/6)*t**3
                    ck(abs(direct) < mixed, 'whole_integrand_finite_K_mixed_envelope_fixture')
                    directenv = ab(mu)*t/2+ab(c2l)*t*t/arb(1).exp()+ab(abs(aa)*c3)*t**3/6
                    ck(abs(direct) < directenv, 'whole_integrand_direct_interval_envelope_fixture')
                for hf in [F(1, 4), F(1)]:
                    h = ab(hf)
                    T = (-7*h).exp()
                    cap = ab(mu)*T+ab(c2)*T*T/(2*arb(1).exp())+ab(abs(aa)*c3)*T**3/18
                    geometric = h*(ab(mu)*T/h.expm1()+ab(c2)*T*T/(arb(1).exp()*(2*h).expm1())+ab(abs(aa)*c3)*T**3/(6*(3*h).expm1()))
                    ck(0 < geometric < cap, 'complete_polynomial_grid_below_integral_fixture')
                    total = arb(0)
                    for j in range(-8, -88, -1):
                        t = (j*h).exp()
                        total += h*t**3/2*sum((ab(n*b2-aa*b3/3)*(-n*t).exp() for n, b2, b3 in b if n > K), arb(0))
                    M = (-87*h).exp()
                    literal = sum((abs(n*b2-aa*b3/3) for n, b2, b3 in b if n > K), F(0))
                    rest = h*ab(literal)*M**3/(2*(3*h).expm1())
                    ck(abs(total)+rest < cap, 'complete_strict_LEFT_grid_fixture')


def main():
    scalar = load('r737_review_scalar', 'r501/review/scalar_flatten.py')
    fixtures(scalar)
    ctx.prec = 4096
    inp, source, original, prior = (rd(p) for p in ['r519/input.json', 'r696/refined_source.json', 'r657/refined_source.json', 'r735/signed_composite_right.json'])
    previous_left = rd('r736/review/source_left_review.json')
    ck(sha(ROOT/'r736/review/source_left_review.json') == '53fd5783d4916a56ad15eb0b11b8d509fc5a85467660ce067c73c85b96a701f6', 'sealed_previous_LEFT64_result')
    ck(sha(ROOT/'r736/review/source_left_review.py') == 'b31d98b2c41ef68c925cf451e80490544f27eb593c032c354b8bcbc04a4215fb', 'sealed_previous_LEFT64_program')
    for p, digest in previous_left['dependency_sha256'].items():
        ck(sha(ROOT/p) == digest, 'previous_LEFT64_input_closure_unchanged')
    ck(sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'fixed_original_phase')
    ck(sha(ROOT/'r657/refined_source.json') == '940d4aa177d0bcecc32f72e4c6697d54257e857a329b8470cf7ddd5e16e1b087', 'fixed_original_composite')
    for p, digest in prior['dependency_sha256'].items():
        ck(sha(ROOT/p) == digest, 'prior_input_closure_unchanged')
    ck([n['j'] for n in original['nodes']] == list(range(-123236, -120805)), 'all_original2431_indices_exact')
    for n in original['nodes']:
        ck(F(n['coordinate']) == F(n['j'], 360) and n['weight'] == '1/360', 'original_actual_spacing_and_weight')
    ck(prior['last_head_j'] == -120710 and prior['total_head_terms'] == 96, 'RIGHT96_retained')
    ck(source['error_components'] == prior['all_twenty_original_components'], 'all_twenty_original_occurrences_unchanged')
    A, S = int(inp['A']), int(inp['S'])
    aa = F(int(inp['a_num']), int(inp['a_den']))
    yc = F(int(inp['y_num']), int(inp['y_den']))
    ck(yc % 1 == F(A, S) and aa == -2*(1/(yc+F(1, 1000))+1/(yc+F(2, 2001))), 'full_physical_phase_and_coefficient')
    K, L, J, count = 2**488, 2**496, -123300, 160
    c2k, c3k = discrepancy(A, S, K)
    c2l, c3l = discrepancy(A, S, L)
    budget = load('r737_review_budget', 'r563/denominator_discrepancy.py')
    for N, c2, c3 in [(K, c2k, c3k), (L, c2l, c3l)]:
        expected = budget.budget(F(A, S), N)
        ck((c2, c3) == (expected['C2'], expected['C3']), 'two_independent_CF_budget_implementations')
    c2, c3, mu = c2k+c2l, c3k+c3l, F(1, 6*S*S)
    h = w = arb(1)/360
    def caps(j):
        T = (j*h).exp()
        I = ab(mu)*T+ab(c2)*T*T/(2*arb(1).exp())+ab(abs(aa)*c3)*T**3/18
        G = w*(ab(mu)*T/h.expm1()+ab(c2)*T*T/(arb(1).exp()*(2*h).expm1())+ab(abs(aa)*c3)*T**3/(6*(3*h).expm1()))
        Im = ab(mu)*T+ab(c2l)*T*T/(2*arb(1).exp())+ab(c2k*K+abs(aa)*c3/6)*T**3/3
        Gm = w*(ab(mu)*T/h.expm1()+ab(c2l)*T*T/(arb(1).exp()*(2*h).expm1())+ab(c2k*K+abs(aa)*c3/6)*T**3/(3*h).expm1())
        Id = ab(mu)*T/2+ab(c2l)*T*T/(2*arb(1).exp())+ab(abs(aa)*c3)*T**3/18
        Gd = w*(ab(mu)*T/(2*h.expm1())+ab(c2l)*T*T/(arb(1).exp()*(2*h).expm1())+ab(abs(aa)*c3)*T**3/(6*(3*h).expm1()))
        ck(0 < G < I, 'complete_discrete_envelope_below_integral')
        ck(0 < Gm < Im, 'complete_mixed_discrete_envelope_below_integral')
        ck(0 < Gd < Id and Id < Im and Gd < Gm, 'complete_direct_interval_caps_stronger_than_mixed')
        return I, G, Im, Gm, Id, Gd
    original_cap, _, _, _, _, _ = caps(-123236)
    ck(abs(original_cap-arb(original['complete_left_increment_residual'])) < arb('1e-470'), 'original_complete_LEFT_cap_reproduced')
    acquired = {n['j'] for n in original['nodes']}
    acquired |= set(range(-120805, -120709))
    ck([n['j'] for n in previous_left['nodes']] == list(range(-123237,-123301,-1)), 'complete_previous_LEFT64_retained')
    for n in previous_left['nodes']:
        ck(F(n['coordinate']) == F(n['j'],360) and n['weight'] == '1/360', 'previous_LEFT64_actual_spacing_and_weight')
    acquired |= {n['j'] for n in previous_left['nodes']}
    old_left_head = arb(previous_left['signed_head'])
    ck(abs(sum((arb(n['value']) for n in previous_left['nodes']),arb(0))-old_left_head)<arb('1e-790'), 'previous_LEFT64_signed_sum_retained')
    newindices = list(range(J-1, J-count-1, -1))
    ck(not set(newindices) & acquired, 'all160_new_indices_disjoint')
    ck(newindices[0] == -123301 and newindices[-1] == -123460, 'strict_LEFT_head_endpoints')
    head, nodes = arb(0), []
    diagnostics = {}
    for i, j in enumerate(newindices, 1):
        t = (j*h).exp()
        a = ab(aa)
        big = scalar.scalar(A, S, L+1, a, lambda n: (-n*t).exp(), arb, lambda n: (-n*t).expm1())
        small = scalar.scalar(A, S, K+1, a, lambda n: (-n*t).exp(), arb, lambda n: (-n*t).expm1())
        value = (big-small)*w*t**3/2
        ck(value.is_finite() and value.rad() < arb('1e-900'), 'directed_scalar_new_node')
        env = ab(mu)*t+ab(c2)*t*t/arb(1).exp()+ab(abs(aa)*c3)*t**3/6
        ck(abs(value) < w*env, 'literal_node_in_complete_LEFT_envelope')
        mixed = ab(mu)*t+ab(c2l)*t*t/arb(1).exp()+ab(c2k*K+abs(aa)*c3/6)*t**3
        ck(abs(value) < w*mixed, 'literal_node_in_mixed_finite_K_LEFT_envelope')
        directenv = ab(mu)*t/2+ab(c2l)*t*t/arb(1).exp()+ab(abs(aa)*c3)*t**3/6
        ck(abs(value) < w*directenv, 'literal_node_in_direct_interval_LEFT_envelope')
        txt = st(value, 500)
        ck(arb(txt).contains(value), 'outward_node_serialization')
        nodes.append({'j':j, 'coordinate':str(F(j, 360)), 'weight':'1/360', 'value':txt})
        head += value
        I, G, Im, Gm, Id, Gd = caps(j)
        if i in [1,32,64,96,128,160]:
            diagnostics[str(i)] = {'head':st(head), 'integral':st(I), 'discrete_envelope':st(G), 'mixed_integral':st(Im), 'mixed_discrete':st(Gm), 'direct_interval_integral':st(Id), 'direct_interval_discrete':st(Gd)}
    I, G, Im, Gm, Id, Gd = caps(J-count)
    methods = {'integral':I, 'discrete_polynomial':G, 'mixed_integral':Im, 'mixed_discrete_polynomial':Gm, 'direct_interval_integral':Id, 'direct_interval_discrete_polynomial':Gd}
    selected = min(methods, key=lambda k: methods[k].upper())
    radius = methods[selected].upper()
    fresh_head = head
    head = old_left_head+fresh_head
    tail = head+arb(0, radius)
    ck(abs(fresh_head)+radius<arb(previous_left['selected_complete_remainder']), 'complete_new_remainder_nested_in_previous_LEFT64_cap')
    ck(abs(tail) < original_cap, 'complete_LEFT_tail_nested_in_original_radius')
    ctx.prec = 60000
    compnames = ['full_infinite_source_tail', 'complete_left_increment_residual', 'complete_right_increment_residual', 'increment_strip_discretization']
    comp = {k:arb(original[k]) for k in compnames}
    rebuilt = sum(comp.values(), arb(0))
    oldserialized = arb(source['error_components']['source'])
    sigma = max(arb(0), max(oldserialized.upper(), rebuilt.upper())-rebuilt.lower()).upper()
    ck(sigma > 0 and sigma < arb('2e-476'), 'entire_serialization_hull_charge')
    Rhead, Rcap = arb(prior['signed_head']), arb(prior['selected_complete_remainder']).upper()
    newradius = (comp['full_infinite_source_tail'].upper()+comp['increment_strip_discretization'].upper()+Rcap+radius+sigma).upper()
    signed, other = prior['retained_twelve_signed_occurrences'], prior['seven_untouched_components']
    ck(len(signed) == 12 and len(other) == 7 and set(signed) | set(other) | {'source'} == set(source['error_components']), 'complete_twenty_occurrence_partition')
    c = sum((arb(v[0]) for v in signed.values()), arb(0))
    r = sum((arb(v[1]).upper() for v in signed.values()), arb(0))
    u = sum((arb(v).upper() for v in other.values()), arb(0))
    finite = arb(source['finite_grid'])
    oldsource = finite+c+Rhead+old_left_head+arb(0, (r+u+arb(previous_left['new_composite_radius']).upper()).upper())
    newsource = finite+c+Rhead+head+arb(0, (r+u+newradius).upper())
    ck(oldsource.contains(newsource), 'entire_source_enclosure_nests')
    ck(source['serialized_finite_radius'] == prior['finite_radius_retained'] and source['reverse_conversion_explicit_radius'] == prior['reverse_conversion_explicit_radius_retained'], 'finite_and_reverse_conversion_radii_retained')
    sm, physical, native = rd('r519/smooth.json'), rd('r558/joint_supplier.json'), rd('r611/native_child.json')['centers'][-1]
    q, q0 = int(native['q']), int(native['qprev'])
    U0frac = F(*map(int, native['r']))*q
    ck(U0frac.denominator == 1, 'chart_integral_numerator')
    U0 = int(U0frac)
    U1, rem = divmod(U0*q0+1, q)
    Dc, E = 166884076*q+34305871*q0, 2768313*q+569074*q0
    P, R = 166884076*U0+34305871*U1, 2768313*U0+569074*U1
    ck(rem == 0 and U1*q-U0*q0 == 1 and P*E-R*Dc == -1 and Dc > 0 and E > 0, 'full_unimodular_decreasing_chart')
    x = lambda v: (P*F(v)+R)/(Dc*F(v)+E)
    reference = x(1)
    Y = arb(physical['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(Y.rad() < 1 and sm['smooth_floor_places'] == 4037, 'absolute_Y_precision_and_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(), sum((arb(z).upper() for z in sm['Green_error_components']), arb(0)).upper())
    d = ab(reference-yc)
    transport = abs(d)*(arb(31)/2-abs(d).log())
    level = lambda source: smooth-source+Y*d+arb(0, green)+arb(0, transport.upper())
    oldvalue, value = level(oldsource), level(newsource)
    for ep, enc in zip([oldvalue.lower(), oldvalue.upper()], previous_left['complete_parent_level_bounds']):
        ck(abs(ep-arb(enc)) < arb('1e-470'), 'R736_complete_physical_level_reproduced')
    ck(oldvalue.contains(value) and value < 0, 'physical_interval_nested_negative')
    sc = arb(sm['original_window_coordinate'])
    ck(-1 < sc+Y*d < 1, 'reference_in_original_window')
    m, M = Y-1-5/Y, Y+1+5/Y
    anchor_rows = []
    for v in map(F, ['11/20','6/11','13/24','1/2']):
        anchor, ds = x(v), ab(x(v)-reference)
        ck(x(v)-reference == (1-v)/((Dc*v+E)*(Dc+E)) > 0, 'full_denominator_displacement_identity')
        ck(0 < ds < arb(1)/2, 'complete_modulus_domain')
        wc = sc+Y*ab(anchor-yc)
        ck(-1 < wc < 1, 'anchor_inside_original_window')
        omega = ds*(arb(3)/2-ds.log())
        lo, hi = value.lower()+m*ds-omega, value.upper()+M*ds+omega
        ck(arb(1)/2-m < arb('1e-300').log(), 'whole_uniform_LEFT_cost_under_one_e_minus300')
        anchor_rows.append({'v':str(v), 'displacement':st(ds), 'window_coordinate':st(wc), 'level_lower':st(lo.lower()), 'level_upper':st(hi.upper()), 'uniform_left_upper':st((hi+arb('1e-300')).upper()), 'LEFT_only_favorable_certificate_lower':st((hi-2*radius).lower()), 'denominator_digits':[len(str(anchor.denominator)),len(str(((1000*anchor+1)/(2001*anchor+2)).denominator))]})
    out = {'scope':'independent conditional complete LEFT224 refinement with160 fresh nodes, scalar Euclidean evaluator', 'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(ROOT/p) for p in ['r519/input.json', 'r696/refined_source.json', 'r657/refined_source.json', 'r735/signed_composite_right.json','r736/review/source_left_review.py','r736/review/source_left_review.json', 'r563/denominator_discrepancy.py', 'r501/review/scalar_flatten.py', 'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json']}, 'old_bits':488, 'new_bits':496, 'already_acquired_j':J, 'head_terms':count, 'total_head_terms':224, 'fresh_signed_head':st(fresh_head,600), 'retained_left64_signed_head':previous_left['signed_head'], 'retained_left64_nodes':previous_left['nodes'], 'first_head_j':newindices[0], 'last_head_j':newindices[-1], 'first_strict_remaining_j':newindices[-1]-1, 'nodes':nodes, 'C2_K':str(c2k), 'C2_L':str(c2l), 'C3_K':str(c3k), 'C3_L':str(c3l), 'mu':str(mu), 'signed_head':st(head,600), 'integral_complete_remainder':st(I), 'discrete_envelope_complete_remainder':st(G), 'complete_LEFT_tail_bounds':[st(tail.lower()),st(tail.upper())], 'complete_LEFT_tail_sign':1 if tail > 0 else -1 if tail < 0 else 0, 'serialization_surcharge':st(sigma), 'new_composite_radius':st(newradius), 'complete_parent_level_bounds':[st(value.lower()),st(value.upper())], 'point_width_ratio':st((value.upper()-value.lower())/(oldvalue.upper()-oldvalue.lower())), 'anchor_rows':anchor_rows, 'diagnostics':diagnostics, 'RIGHT96_retained':True, 'all_twenty_occurrences_retained':True, 'actual_roots_in_W_required':True, 'both_original_equations_retained':True, 'literal_N':'ceil(1/(2Delta))', 'retained_gap_barrier':prior['retained_gap_barrier'], 'shift61_used':False, 'original_pair_excluded':False, 'physical_source_realization_verified':False, 'Lean_acceptance_claimed':False, 'checks':dict(CHECKS), 'total_checks':sum(CHECKS.values())}
    rows = {r['v']:r for r in anchor_rows}
    ck(arb(rows['6/11']['uniform_left_upper'])<0, 'six_elevenths_complete_uniform_screen_negative')
    ck(arb(rows['13/24']['level_lower'])<0<arb(rows['13/24']['level_upper']), 'thirteen_twentyfourths_current_certificate_crosses_zero')
    ck(arb(rows['1/2']['LEFT_only_favorable_certificate_lower'])>0, 'even_perfect_remaining_LEFT_cannot_certify_half')
    out['checks']=dict(CHECKS)
    out['total_checks']=sum(CHECKS.values())
    out['selected_complete_remainder'] = st(radius)
    out['selected_remainder_method'] = selected
    out['mixed_integral_complete_remainder'] = st(Im)
    out['mixed_discrete_complete_remainder'] = st(Gm)
    out['direct_interval_integral_complete_remainder'] = st(Id)
    out['direct_interval_discrete_complete_remainder'] = st(Gd)
    (HERE/'source_left_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['signed_head','direct_interval_integral_complete_remainder','direct_interval_discrete_complete_remainder','selected_remainder_method','complete_LEFT_tail_bounds','new_composite_radius','complete_parent_level_bounds','point_width_ratio','anchor_rows','total_checks']},indent=2))


if __name__ == '__main__':
    main()
