"""Independent strict RIGHT source bound and full physical endpoint check.

Directed diagnostics retain unresolved infinite physical and prefix suppliers.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
checks = Counter()
def check(p, label):
    assert p, label
    checks[label] += 1
def read(p): return json.loads((ROOT / p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator
def enc(x): return x.str(190, more=True)

# Exact rational controls of the universal coefficient inequalities.
for den in range(1, 31):
    for num in range(den+1):
        u = F(num, den)
        b2 = u*u-u+F(1, 6)
        b3 = u*(u-F(1, 2))*(u-1)
        check(abs(b2) <= F(1, 6) and u*(1-u) <= F(1, 4), 'Bernoulli_rational_controls')
        check(abs(b3) <= F(1, 8), 'B3_factor_bound_controls')
        for n in [1, 2, 7]:
            for a in [F(-1), F(-1, 9), F(0), F(1)]:
                check(abs(n*b2-a*b3/3)/2 <= F(5, 48)*n,
                      'half_cubic_coefficient_with_abs_a_le_one')

ctx.prec = 60000
prior = read('r740/second_cubic.json')
bank = read('r659/refined_source.json')
src = read('r696/refined_source.json')
inp = read('r519/input.json')
sm = read('r519/smooth.json')
physical = read('r558/joint_supplier.json')
native = read('r611/native_child.json')
for p, h in prior['dependency_sha256'].items():
    check(sha(ROOT/p) == h, 'prior_direct_input_hash')
check(sha(ROOT/'r740/second_cubic.py') == prior['program_sha256'], 'prior_program_hash')
for p, h in bank['dependency_sha256'].items():
    check(sha(ROOT/p) == h, 'bank_direct_input_hash')
check(sha(ROOT/'r659/acquire_joint_cosets.py') == bank['program_sha256'], 'bank_program_hash')
rows = [x for x in bank['nodes'] if x['bank'] == 'odd_right']
check(len(rows) == 1 and rows[0]['j'] == 2354 and
      F(rows[0]['coordinate']) == F(2354, 360) and rows[0]['weight'] == '1/360',
      'actual_existing_odd_right_endpoint_coordinate_weight')
check(arb(rows[0]['weighted_value']).overlaps(arb(bank['signed_added_blocks']['odd_right'])),
      'existing_signed_node_not_added_again')
check(bank['actual_integrand_K_bits'] == 488 and bank['K_bits'] == 496,
      'historical_K488_not_global_K496')
original = prior['all_twenty_original_components']
check(original == src['error_components'] and len(original) == 20, 'same_twenty_original_occurrences')
check(prior['five_untouched_components']['odd_right'] ==
      bank['complete_remaining_tails']['odd_right'] == original['odd_right'],
      'exact_original_current_odd_right_supplier')
yc = F(int(inp['y_num']), int(inp['y_den']))
a = F(int(inp['a_num']), int(inp['a_den']))
check(a == -2*(1/(yc+F(1, 1000))+1/(yc+F(2, 2001))) and abs(a) < 1,
      'actual_envelope_a_domain_with_both_denominators')
check(yc % 1 == F(int(inp['A']), int(inp['S'])), 'actual_original_phase')
T = (arb(2354)/360).exp()
s, w, C = arb(1)/90, arb(1)/360, arb(5)/48
q = (3*s-T*s.expm1()).exp()
def g(t): return t**3*(-t).exp()/(1-(-t).exp())**2
rho = w*C*g(T)*q/(1-q)
old_radius = arb(original['odd_right']).upper()
check(T > 3 and 0 < q < 1 and 0 < rho < old_radius,
      'strict_complete_discrete_RIGHT_cap_improvement')
for k in [1, 2, 3, 10, 32, 100]:
    x = T*(k*s).exp()
    ratio = g(x)/g(T)
    check((k*s).expm1() >= k*s.expm1() if k > 1 else
          (k*s).expm1().overlaps(k*s.expm1()), 'exponential_geometric_majorant_controls')
    check(ratio < q**k if k > 1 else ratio < q,
          'complete_strict_k_ge_one_g_ratio_controls')
for n in [1, 2, 32, 100]:
    part = sum((w*C*g(T)*q**k for k in range(1, n+1)), arb(0))
    rest = w*C*g(T)*q**(n+1)/(1-q)
    check((part+rest).overlaps(rho), 'strict_geometric_complete_partition')

# Direct endpoint accounting, independent of an enclosing-ball radius update.
external = prior['retained_twelve_signed_occurrences']
four = {k: v for k, v in prior['five_untouched_components'].items() if k != 'odd_right'}
check(len(external) == 12 and len(four) == 4 and
      set(external) | set(four) | {'source', 'odd_left', 'second_odd_left', 'odd_right'} == set(original),
      'all_twenty_occurrences_disjoint_complete_partition')
centers = [arb(src['finite_grid'])] + [arb(v[0]) for v in external.values()]
centers += [arb(prior[k]) for k in ['LEFT224_head_retained', 'RIGHT96_head_retained', 'signed32_head_retained']]
complement = sum((arb(v[1]).upper() for v in external.values()), arb(0))
complement += sum((arb(v).upper() for v in four.values()), arb(0))
complement += arb(prior['complete_composite_radius_retained']).upper()
complement += arb(prior['odd_left_cubic_remainder_retained']).upper()
complement += arb(prior['selected_complete_cubic_remainder']).upper()
center_lo = sum((z.lower() for z in centers), arb(0))
center_hi = sum((z.upper() for z in centers), arb(0))
source_lo = center_lo-complement-rho.upper()
source_hi = center_hi+complement+rho.upper()

chart = native['centers'][-1]
q0, qprev = int(chart['q']), int(chart['qprev'])
u0 = F(*map(int, chart['r']))*q0
check(u0.denominator == 1, 'integral_chart_numerator')
u0 = int(u0)
u1, rem = divmod(u0*qprev+1, q0)
D = 166884076*q0+34305871*qprev
E = 2768313*q0+569074*qprev
P = 166884076*u0+34305871*u1
R = 2768313*u0+569074*u1
check(rem == 0 and P*E-R*D == -1 and D > 0 and E > 0,
      'exact_negative_chart_orientation')
def chartx(v):
    v = F(v)
    return (P*v+R)/(D*v+E)
Y = arb(physical['physical']['fresh_Y_ball_absolute_precision_retained'])
x0 = chartx(1)
d0 = ball(x0-yc)
coord = arb(sm['original_window_coordinate'])
check(Y.rad() < 1 and -1 < coord+Y*d0 < 1 and 2/Y < arb(1)/2,
      'same_original_convex_window_reference')
check(sm['smooth_floor_places'] == 4037, 'full_smooth_floor')
smooth_lo = ball(F(int(sm['smooth_floor']), 10**4037))
smooth_hi = ball(F(int(sm['smooth_floor'])+1, 10**4037))
green = max(arb(sm['complete_Green_error']).upper(),
            sum((arb(z).upper() for z in sm['Green_error_components']), arb(0)).upper())
transport = (abs(d0)*(arb(31)/2-abs(d0).log())).upper()
level_lo = smooth_lo-source_hi+(Y*d0).lower()-green-transport
level_hi = smooth_hi-source_lo+(Y*d0).upper()+green+transport
# Reproduce the prior physical interval using its actual original radius.
prior_lo = smooth_lo-(center_hi+complement+old_radius)+(Y*d0).lower()-green-transport
prior_hi = smooth_hi-(center_lo-complement-old_radius)+(Y*d0).upper()+green+transport
for got, saved in zip([prior_lo, prior_hi], prior['complete_parent_level_bounds'], strict=True):
    check(abs(got-arb(saved)) < arb('2e-302'), 'prior_full_physical_level_reproduced')
check(prior_lo < level_lo < level_hi < prior_hi < 0,
      'full_source_subtraction_shrinks_interval')
minimum, maximum = Y-1-5/Y, Y+1+5/Y
check(arb(1)/2-minimum < arb('1e-300').log(), 'global_left_transport_cost')
anchors = []
for v in map(F, ['9/17', '11/21', '12/23', '13/25', '1/2']):
    x = chartx(v)
    displacement = x-x0
    check(displacement == (1-v)/((D*v+E)*(D+E)) > 0,
          'literal_full_denominator_displacement')
    d = ball(displacement)
    coordinate = coord+Y*ball(x-yc)
    check(-1 < coordinate < 1 and 0 < d < arb(1)/2,
          'tested_anchor_same_original_window_and_modulus_domain')
    omega = d*(arb(3)/2-d.log())
    lo = level_lo+minimum*d-omega
    hi = level_hi+maximum*d+omega
    uniform = hi+arb('1e-300')
    if v == F(11, 21): check(uniform < 0, 'target_eleven_twentyfirsts_uniform_negative')
    floor = smooth_hi-center_lo+(Y*d0).upper()+green+transport+complement+(maximum*d).upper()+omega.upper()-rho.upper()
    if v == F(1, 2):
        print('HALF_DIAGNOSTIC', enc(lo), enc(hi), enc(floor))
        check(hi > 0 and floor > 0, 'half_not_certified_odd_right_only_floor')
    arg = (1000*x+1)/(2001*x+2)
    check(x.denominator == D*v.numerator+E*v.denominator, 'full_reduced_chart_denominator')
    anchors.append({'v': str(v), 'distance': enc(d), 'window_coordinate': enc(coordinate),
                    'lower': enc(lo.lower()), 'upper': enc(hi.upper()),
                    'uniform_left_upper': enc(uniform.upper()),
                    'odd_right_only_floor': enc(floor.lower()),
                    'denominator_digits': [len(str(x.denominator)), len(str(arg.denominator))]})
paths = ['r740/second_cubic.json', 'r740/second_cubic.py', 'r659/refined_source.json',
         'r659/acquire_joint_cosets.py', 'r696/refined_source.json', 'r519/input.json',
         'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json']
out = {'scope': 'independent complete strict historical odd_right discrete majorant',
       'program_sha256': sha(Path(__file__)), 'dependency_sha256': {p: sha(ROOT/p) for p in paths},
       'last_acquired_j': 2354, 'first_strict_remaining_j': 2358, 'weight': '1/360',
       'effective_log_spacing': '1/90', 'actual_historical_K_bits': 488,
       'new_node_count': 0, 'signed_existing_node_not_readded': True,
       'T': enc(T), 'q': enc(q), 'new_odd_right_cap': enc(rho), 'old_odd_right_cap': enc(old_radius),
       'complete_source_bounds': [enc(source_lo.lower()), enc(source_hi.upper())],
       'complete_parent_level_bounds': [enc(level_lo.lower()), enc(level_hi.upper())],
       'anchor_rows': anchors, 'all_twenty_occurrences_retained': True,
       'both_actual_roots_same_original_window_required': True,
       'both_original_equations_required': True, 'literal_N': 'ceil(1/(2Delta))',
       'both_anchored_errors_retained': True, 'gap_barrier_retained': prior['retained_gap_barrier'],
       'universal_prefix_validity_verified': False, 'physical_source_realization_verified': False,
       'Lean_acceptance_claimed': False, 'original_pair_excluded': False,
       'checks': dict(checks), 'total_checks': sum(checks.values())}
(HERE/'right_discrete_review.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps({k: out[k] for k in ['T', 'q', 'new_odd_right_cap', 'complete_parent_level_bounds', 'anchor_rows', 'total_checks']}, indent=2))
print('SOURCE_SHA256', sha(Path(__file__)))
print('RESULT_SHA256', sha(HERE/'right_discrete_review.json'))
