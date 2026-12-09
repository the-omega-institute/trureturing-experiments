"""Complete common-anchor acquisition at the shortest secondary rational cusp.

Analytic reconstruction, |S'-Y|<14 and the complete Bernoulli modulus are
explicit premises. Directed arithmetic is not Lean/kernel acceptance.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 22000
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def check(ok, label):
    assert ok, label
    COUNTS[label] += 1


def read(p):
    return json.loads(p.read_text())


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ball(a):
    a = F(a)
    return arb(a.numerator) / a.denominator


def outer(a):
    return [a.lower().str(75), a.upper().str(75)]


def rational(a):
    return f"{a.numerator}/{a.denominator}"


def omega(h):
    return h * ((1/h).log() + arb(3)/2)


folder = ROOT/'r519'
inp, sm, src, old = [read(folder/f) for f in
    ('input.json', 'smooth.json', 'source704.json', 'anchor_exclusion.json')]
check(sm['input_sha256'] == src['input_sha256'] == digest(folder/'input.json'),
      'same_unfitted_input_digest')
check(old['source_sha256'] == digest(folder/'source704.json'),
      'same_original_complete_source_digest')
check((inp['b'], inp['d'], inp['sigma']) == (1000, 2001, 1),
      'original_physical_parameters')
check(len(src['error_components']) == 4, 'all_four_analytic_debits')
finite = arb(src['approximation'])
check(finite.rad() >= arb(src['arithmetic_radius']).upper(),
      'serialized_arithmetic_radius_retained')
analytic = max(arb(src['analytic_radius']).upper(),
    sum((arb(v).upper() for v in src['error_components'].values()), arb(0)).upper())
source = finite + arb(0, analytic)
scale = arb(10)**sm['smooth_floor_places']
smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)
smooth += arb(0, (1/(2*scale)).upper())
check(smooth.overlaps(arb(sm['Csm'])), 'entire_original_smooth_floor')
green = max(arb(sm['complete_Green_error']).upper(),
    sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
F0 = smooth-source+arb(0, green)
check(F0 < 0 and F0.overlaps(arb(old['F'])), 'original_negative_anchor')
Y = (arb(sm['log10_Y'])*arb(10).log()).exp()
m, M = Y.lower()-14, Y.upper()+14
check(m > 2, 'all_point_smooth_slope_hypothesis_applicable')
qc, rc, pn, pv, integer = (int(inp[k]) for k in
    ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
p, pp, q, r = map(int, old['surviving_root_candidate_odd_chart']['matrix'])
check(pv*qc-pn*rc == 1, 'original_parent_determinant')
check(pp*q-p*r == -1, 'original_odd_chart_determinant')
S0, S1 = qc*q+rc*p, qc*r+rc*pp
check(S0 == int(old['surviving_root_candidate_odd_chart']['physical_denominator']),
      'unchanged_full_odd_denominator')
check(S1 == int(old['surviving_root_candidate_odd_chart']['physical_affine_slope']),
      'unchanged_full_odd_affine_coefficient')
A0, A1 = 2*S0+S1, S0+S1


def coordinate(s):
    z = (1+s)/(2+s)
    t = (p+pp*z)/(q+r*z)
    return integer+(pn+pv*t)/(qc+rc*t)


# This exact fractional-linear physical map has derivative -1/(A0+A1*s)^2.
# Its integer part is preserved. No reduction of a physical coefficient modulo 1.
n0, n1 = integer*A0+pn*(2*q+r)+pv*(2*p+pp), integer*A1+pn*(q+r)+pv*(p+pp)
check(n1*A0-n0*A1 == -1, 'full_terminal_matrix_unimodular_negative')
for den in range(2, 31):
    t = F(1, den)
    u, v = t-F(1, 10**22), t+F(1, 10**22)
    check(coordinate(t) == F(n0+n1*t, A0+A1*t), 'two_maps_identical_exactly')
    check(coordinate(v)-coordinate(u) == -(v-u)/((A0+A1*u)*(A0+A1*v)),
          'full_ordered_physical_gap')
    check(coordinate(t).denominator == A0*t.denominator+A1*t.numerator,
          'no_hidden_denominator_cancellation')

lo, hi = map(F, read(ROOT/'r521'/'complete_two_step.json')['terminal_s_box'])
rstar = F(253213163, 1337468359)
check(lo < rstar < hi, 'same_terminal_box_shortest_cusp')
ystar = coordinate(rstar)
yc = F(int(inp['y_num']), int(inp['y_den']))
full_q = ystar.denominator
check(full_q == A0*rstar.denominator+A1*rstar.numerator,
      'full_physical_cusp_denominator')
check(full_q > rstar.denominator, 'terminal_and_physical_denominators_differ')
R = F(1, 2*full_q**2)
Rball = ball(R)
gap = ystar-yc
check(0 < gap < 1, 'positive_same_anchor_transport_distance')
h = ball(gap)
transport = 14*h+omega(h)
Fstar = F0+Y*h+arb(0, transport.upper())
check(Fstar < 0, 'signed_complete_secondary_residual_negative')
Amin, Amax = -Fstar.upper(), -Fstar.lower()
check(0 < Amin < Amax, 'strict_residual_margin')
window = arb(sm['original_window_coordinate'])+Y*h
check(abs(window) < 1, 'same_original_physical_window')
left_distance = ystar-coordinate(hi)
right_distance = coordinate(lo)-ystar
check(left_distance > R and right_distance > R,
      'neither_original_box_endpoint_is_in_cusp_disk')
C = 2*arb(full_q).log()+arb(17)/4
check(m > C, 'cusp_slope_margin')
check(Amin*full_q > 1, 'negative_anchor_left_cusp_exclusion')
# On 0<h<=R, h*(M+C+log(1/h)/Q) is increasing, since M+C>1/Q.
right_cusp_gain = Rball*(M+C+(1/Rball).log()/full_q)
check(right_cusp_gain < Amin, 'entire_right_cusp_disk_is_negative')
# Complete global modulus extends the negative LEFT branch across this whole
# physical window: max_h h*(log(1/h)+3/2-m)=exp(1/2-m)<1/m.
check(Amin*m > 1, 'complete_left_branch_excluded_without_cusp_extension')
check(max(left_distance, right_distance) < 1, 'global_modulus_domain')
# A strict six-radius exclusion on the RIGHT uses the global complete modulus,
# not the rational-cusp theorem outside its valid radius.
rho = 6*R
check(M*ball(rho)+omega(ball(rho)) < Amin,
      'six_cusp_radii_excluded_by_complete_global_modulus')
L = (1/ball(rho)).log()+arb(3)/2
check(m > L, 'positive_right_root_denominator')
a, b = Amin/(M+L), Amax/(m-L)
check(a > ball(rho), 'all_remaining_roots_beyond_six_cusp_radii')
check(b < ball(right_distance), 'remaining_band_inside_original_right_branch')
check(a < b, 'remaining_band_nonempty_not_excluded')
check(a/Rball > arb(68)/10 and b/Rball < arb(132)/10,
      'root_band_strictly_outside_rational_cusp_domain')
# Exact inverse of y(rstar)-y(s)=(s-rstar)/(Sstar*S(s)). We evaluate
# only small offsets from ystar, never subtract two nearly equal y~Y values.
Sstar = ball(A0+A1*rstar)

def inverse_positive_offset(offset):
    return ball(rstar)-offset*Sstar*Sstar/(1+offset*Sstar*A1)

slo = inverse_positive_offset(b)
shi = inverse_positive_offset(a)
check(slo > ball(lo) and shi < ball(hi) and slo < shi,
      'all_actual_roots_restricted_to_unchanged_terminal_subinterval')
check(shi < ball(rstar), 'shortest_secondary_cusp_is_outside_remaining_root_box')
# Outward decimal rational box for reusable subsequent exact CF work.
grid = 10**100
safe_lo = F(int((slo.lower()*grid).floor().unique_fmpz()), grid)
safe_hi = F(int((shi.upper()*grid).ceil().unique_fmpz()), grid)
check(ball(safe_lo) <= slo and ball(safe_hi) >= shi,
      'printed_rational_box_is_outward')
check(lo < safe_lo < safe_hi < rstar, 'exact_remaining_box_orientation')

# Primary-source boundary control: the exact q=1 functional equation has
# (kappa-1)*t, not (kappa-1)*t**2. Complete rational evaluation uses Hurwitz
# zeta and includes every periodic residue and the entire infinite tail.
ctx.prec = 320
kappa = (2*arb.pi()).log()-arb.const_euler()
def rational_phi(t):
    t = F(t) % 1
    q = t.denominator
    value = arb(0)
    for j in range(1, q+1):
        u = (j*t) % 1
        value += ball(u*u-u+F(1,6))*arb(2).zeta(ball(F(j,q)))/(q*q)
    return value

source_controls = []
for denominator in (16, 32, 64):
    t = ball(F(1, denominator))
    actual = rational_phi(F(1, denominator))-arb.pi()**2/36
    correct = t*t.log()+(kappa-1)*t-t*t/2
    printed_extra_t = t*t.log()+(kappa-1)*t*t-t*t/2
    remainder = 7*arb.pi()**2*t**3/81
    check(abs(actual-correct) < remainder, 'q_one_exact_reciprocity_cubic_control')
    check(abs(actual-printed_extra_t) > 10*remainder,
          'extra_t_printed_expansion_fails_complete_source_control')
    source_controls.append({'t':f'1/{denominator}',
        'correct_remainder':outer(actual-correct),
        'complete_cubic_bound':outer(remainder),
        'extra_t_error':outer(actual-printed_extra_t)})
ctx.prec = 22000

result = {
    'scope':'conditional written mathematics and directed arithmetic; not Lean/kernel acceptance',
    'fixed_trureturing_input':'535a61d9363636db5c5fc9d172ae6101e76f057a',
    'input_sha256':digest(folder/'input.json'),
    'smooth_sha256':digest(folder/'smooth.json'),
    'complete_source_sha256':digest(folder/'source704.json'),
    'r521_result_sha256':digest(ROOT/'r521'/'complete_two_step.json'),
    'all_four_source_errors':src['error_components'],
    'analytic_radius_used':outer(analytic),
    'serialized_source_arithmetic_radius':outer(finite.rad()),
    'complete_anchor_Green_radius':outer(green),
    'original_F_anchor':outer(F0),
    'Y':outer(Y),
    'terminal_cusp':rational(rstar),
    'physical_cusp_numerator':str(ystar.numerator),
    'physical_cusp_denominator':str(full_q),
    'physical_cusp_denominator_display':outer(arb(full_q)),
    'physical_cusp_radius':outer(Rball),
    'same_anchor_physical_displacement':outer(h),
    'complete_anchor_to_cusp_transport_radius':outer(transport),
    'same_window_coordinate':outer(window),
    'signed_F_at_secondary_cusp':outer(Fstar),
    'signed_F_over_Y_times_cusp_radius':outer(Fstar/(Y*Rball)),
    'cusp_constant_Cq':outer(C),
    'left_box_distance_over_cusp_radius':outer(ball(left_distance/R)),
    'right_box_distance_over_cusp_radius':outer(ball(right_distance/R)),
    'right_cusp_gain_upper':outer(right_cusp_gain),
    'six_radius_global_gain_upper':outer(M*ball(rho)+omega(ball(rho))),
    'all_left_candidate_branch_excluded':True,
    'whole_rational_cusp_disk_excluded':True,
    'six_cusp_radii_excluded_on_right':True,
    'remaining_positive_physical_root_offsets':[a.lower().str(75), b.upper().str(75)],
    'remaining_root_offset_over_cusp_radius':[ (a/Rball).lower().str(75), (b/Rball).upper().str(75)],
    'remaining_terminal_box':[rational(safe_lo),rational(safe_hi)],
    'remaining_terminal_box_display':[slo.lower().str(75),shi.upper().str(75)],
    'actual_root_existence_proved':False,
    'actual_root_uniqueness_proved':False,
    'rational_cusp_theorem_extended_beyond_domain':False,
    'new_source_grid_used':False,
    'analytic_suppliers_compiled':False,
    'original_pair_cutoff_and_all_budgets_unchanged':True,
    'primary_BBLS_PDF_sha256':'4c786619a6d2a81b1de6808f489a8a4f8c85de42d4a50d5c20f58f4a518fd9f9',
    'q_one_source_fidelity_controls':source_controls,
    'assertions':dict(COUNTS),
    'total_assertions':sum(COUNTS.values())
}
(HERE/'signed_secondary_cusp.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in (
    'signed_F_at_secondary_cusp','physical_cusp_radius',
    'remaining_root_offset_over_cusp_radius','remaining_terminal_box_display',
    'total_assertions')}))
