"""Complete determinant transport with an additive common physical anchor.

Directed finite controls for written mathematics; no original roots, Baker
lower bound, quantitative uniqueness or Lean/kernel acceptance is certified.
The original height is fixed throughout. Large cotangent sums are not run.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import json
import math
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
counts = Counter()


def check(ok, label):
    assert ok, label
    counts[label] += 1


def ball(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


def out(x):
    return [x.lower().str(65), x.upper().str(65)]


def omega(h):
    return h * ((1 / h).log() + arb(3) / 2)


w = F(1000, 2001)
cw = (ball(w) + 1) / (2 * ball(w).sqrt())


def source_data(y):
    """Stable s=c(w)-c(v), without tiny subtraction at huge y."""
    y = F(y)
    aa, bb = 1000 * y + 1, 2001 * y + 2
    v = aa / bb
    cv = (ball(v) + 1) / (2 * ball(v).sqrt())
    square_gap = (v - w) * (1 / (v * w) - 1) / 4
    ss = ball(square_gap) / (cw + cv)
    kk = 2 * (ball(aa * bb) ** 3).sqrt()
    return ss, kk, cv, v


# Exact original map, rationalized difference and finite derivative controls.
small = [F(1, 100), F(1, 3), F(1), F(10), F(10**8)]
for r1 in small:
    s, k1, c1, v1 = source_data(r1)
    A, B = 1000 * r1 + 1, 2001 * r1 + 2
    check(math.gcd(v1.numerator, v1.denominator) == 1,
          'transformed_rational_is_reduced')
    check(v1.numerator == 1000*r1.numerator+r1.denominator and
          v1.denominator == 2001*r1.numerator+2*r1.denominator,
          'unimodular_full_denominator')
    check(B - 2*A == r1 and 2001*A - 1000*B == 1,
          'exact_inverse_physical_coordinates')
    check((s - (cw-c1)).contains(0), 'stable_s_equals_literal_s')
    z = ball(v1)
    g = (1-z)/(4*z**arb('1.5'))
    slope = arb(3)/2*(1000/ball(A)+2001/ball(B))-g/(ball(B)**2*s)
    check(slope > 2/(ball(r1)+arb(1)/1000),
          'positive_logarithmic_derivative_lower')
    check(slope < 3/ball(r1), 'logarithmic_derivative_upper')
    for delta in (r1/F(1000), r1/F(10), r1):
        r2 = r1+delta
        u, k2, c2, v2 = source_data(r2)
        R = u*k2/(s*k1)-1
        lower = ball((r2+F(1,1000))/(r1+F(1,1000)))**2-1
        upper = ball(r2/r1)**3-1
        check(R > 0 and R > lower and R < upper,
              'integrated_ratio_bounds')
        check(R < ball(7*delta/r1), 'gap_over_height_coefficient_cap')
        check((R/(2+R)) < ball(7*delta/(2*r1)),
              'shared_anchor_vs_independent_interval_ratio')
        beta = s/k2
        for f1, f2, T in ((F(-2,3),F(1,7),F(5)),
                           (F(0),F(-1),F(3,4)),
                           (F(1,13),F(0),F(-1))):
            H1, H2 = ball(T)-ball(f1)/k1, ball(T)-ball(f2)/k2
            lhs = s*H2-u*H1-(s-u)*ball(T)
            rhs = beta*(R*ball(f1)-ball(f2-f1))
            check((lhs-rhs).contains(0), 'complete_signed_determinant_identity')


# Literal finite cotangent source fixtures, including the prescribed height.
# These are small rationals only, never physical 5483-digit denominator sums.
pi = arb.pi()
kappa = (2*pi).log()-arb.const_euler()


def V(a, b):
    return sum((arb((a*j) % b)/b*(pi*j/b).cot()
                for j in range(1,b)), arb(0))


def height(v):
    a,b = v.numerator,v.denominator
    z = ball(v)
    c = (1+z)/(2*z.sqrt())
    d = (1-z)/(2*z.sqrt())
    e = -(V(a,b)+V(b,a))/(2*arb(a*b).sqrt())
    return c*kappa+d*z.log()+pi*e


T0 = height(w)
for r1,r2 in ((F(1,5),F(2,5)), (F(1),F(2)), (F(1,2),F(3,2))):
    s,k1,c1,v1 = source_data(r1)
    u,k2,c2,v2 = source_data(r2)
    h1,h2 = height(v1),height(v2)
    f1,f2 = k1*(T0-h1),k2*(T0-h2)
    R = u*k2/(s*k1)-1
    direct = s*h2-u*h1-(s-u)*T0
    reconstructed = s/k2*(R*f1-(f2-f1))
    check((direct-reconstructed).contains(0),
          'literal_BBLS_full_source_same_height_identity')
    check(not direct.contains(0), 'small_full_determinant_is_separated')


# Parameter-free interval algebra: one additive anchor, complete pair term.
for R in (F(1,100),F(1,2),F(2)):
    for radius in (F(1,1000),F(1,10),F(3)):
        for anchor in (-radius,F(0),radius):
            for e1 in (F(-1,3),F(0),F(1,3)):
                for e12 in (F(-1,7),F(0),F(1,7)):
                    center = R*F(2,5)-F(3,7)
                    actual = R*(anchor+F(2,5)+e1)-(F(3,7)+e12)
                    total = R*(radius+F(1,3))+F(1,7)
                    check(abs(actual-center)<=total,
                          'common_anchor_complete_interval_inclusion')


# Original saved physical fixture; neither rational point is an acquired root.
old_path = ROOT/'r541'/'signed_secondary_cusp.json'
old = json.loads(old_path.read_text())
Q, P = int(old['physical_cusp_denominator']), int(old['physical_cusp_numerator'])
cusp = F(P,Q)
r1, r2 = cusp+F(4,Q*Q), cusp+F(6,Q*Q)
lower_band = arb(old['remaining_root_offset_over_cusp_radius'][0])
upper_band = arb(old['remaining_root_offset_over_cusp_radius'][1])
check(lower_band < 8 < 12 < upper_band, 'both_fixture_points_inside_saved_necessary_band')

ctx.prec = 22000
cw = (ball(w)+1)/(2*ball(w).sqrt())
parent_path = ROOT/'r503'/'transport.py'
spec = importlib.util.spec_from_file_location('r545_original_height',parent_path)
parent = importlib.util.module_from_spec(spec)
spec.loader.exec_module(parent)
_, _, Y, _ = parent.original_parent()
check(Y.rad() < arb('1e-3000'), 'original_Y_reacquired_not_serialized_log_reused')
s,k1,c1,v1 = source_data(r1)
u,k2,c2,v2 = source_data(r2)
delta, h1 = ball(r2-r1), ball(r1-cusp)
R = u*k2/(s*k1)-1
beta = s/k2
check(0 < R < 7*delta/ball(r1), 'physical_shared_anchor_coefficient_cap')
check(arb('1.99')*delta/ball(r1) < R,
      'physical_shared_anchor_coefficient_lower_with_finite_slack')
check(ball(r1)>Y.upper()-1 and ball(r2)<Y.lower()+1,
      'both_fixtures_in_original_absolute_domain')
check(len(str(v1.denominator))==5483 and len(str(v2.denominator))==5483,
      'literal_autocorrelation_denominators_have_5483_digits')

# Every original anchor debit is already present in this complete interval.
alo = arb(old['signed_F_at_secondary_cusp'][0]).lower()
ahi = arb(old['signed_F_at_secondary_cusp'][1]).upper()
anchor = (alo+ahi)/2
anchor_radius = (ahi-alo)/2
transport1 = 14*h1+omega(h1)
pair_radius = 14*delta+omega(delta)
center = R*anchor+Y*(R*h1-delta)
radius = R*(anchor_radius+transport1)+pair_radius
normalized_enclosure = center+arb(0,radius.upper())
check(normalized_enclosure < 0, 'complete_physical_fixture_determinant_negative')
check(-Y*delta*arb('1.001') < normalized_enclosure.lower() and
      normalized_enclosure.upper() < -Y*delta*arb('0.999'),
      'physical_fixture_sign_has_point_one_percent_margin')
check(R*anchor_radius < arb('1e-5694'),
      'compressed_anchor_debit_below_1e_minus_5694')

# The existing gap restriction is an INPUT, not a new pair-exclusion theorem.
minimum_pair_log = arb(166)*arb(10)**4053
envelope_ratio = (minimum_pair_log+arb(3)/2)/Y
check(envelope_ratio > arb('3.62e1423'),
      'inherited_actual_gap_modulus_budget_dominates_smooth_center')
check(omega(delta)/(Y*delta)<arb('1e-2627'),
      'large_fixture_gap_is_far_above_actual_pair_regime')

# Explicit common field and CRUDE UPPER height inventory, not lower bounds.
m = math.lcm(4,1000,2001,v1.numerator,v1.denominator,v2.numerator,v2.denominator)
m8 = math.lcm(8,1000,2001,v1.numerator,v1.denominator,v2.numerator,v2.denominator)
check(m8 in (m,2*m), 'radicals_absorbed_by_only_one_extra_cyclotomic_two_factor')
for a in range(1,21):
    for b in range(1,21):
        if math.gcd(a,b) != 1:
            continue
        d = a*b
        for j in range(2,21):
            while d % (j*j) == 0:
                d //= j*j
        discriminant = d if d % 4 == 1 else 4*d
        check(math.lcm(8,a,b) % discriminant == 0,
              'quadratic_conductor_divides_tightened_modulus')
Bmax = max(2001,v1.numerator,v1.denominator,v2.numerator,v2.denominator)
logB = arb(Bmax).log()
height_E_upper = 6*Bmax*(4*arb(Bmax)).log()+21*logB+21*arb(2).log()+arb(3).log()
term_count = sum(v.numerator+v.denominator-2 for v in (w,v1,v2))
check(m % 4 == 0 and all(m % a == 0 for a in
      (1000,2001,v1.numerator,v1.denominator,v2.numerator,v2.denominator)),
      'explicit_common_cyclotomic_modulus_contains_every_cotangent')
check(height_E_upper>0 and term_count>10**5482,
      'finite_literal_sum_inventory_not_executed_at_physical_scale')

result = {
    'scope':'directed finite supporting checks; universal analytic suppliers remain written premises',
    'fixed_trureturing_input':'da702e3292db9370337cea2639f12658c36df7d2',
    'saved_physical_data_sha256':hashlib.sha256(old_path.read_bytes()).hexdigest(),
    'original_parent_source_sha256':hashlib.sha256(parent_path.read_bytes()).hexdigest(),
    'physical_Y':out(Y),
    'fixture':'r1=P/Q+4/Q^2, r2=P/Q+6/Q^2; neither is a certified root approximant',
    'physical_gap':out(delta),
    'positive_compression_R':out(R),
    'anchor_radius':out(anchor_radius),
    'compressed_anchor_radius_in_L_over_beta':out(R*anchor_radius),
    'complete_pair_radius_in_L_over_beta':out(pair_radius),
    'normalized_complete_determinant_enclosure':out(normalized_enclosure),
    'complete_determinant_enclosure':out(beta*normalized_enclosure),
    'anchor_shared_to_independent_radius_ratio':out(R/(2+R)),
    'inherited_actual_pair_modulus_over_smooth_center_lower':out(envelope_ratio),
    'transformed_denominator_digits':[len(str(v.denominator)) for v in (v1,v2)],
    'common_cyclotomic_modulus_digits':len(str(m)),
    'tightened_cyclotomic_modulus_digits':len(str(m8)),
    'tightened_to_original_modulus_ratio':m8//m,
    'coefficient_field_degree_bound':'phi(m8) <= 2 phi(m4); phi not evaluated',
    'literal_cotangent_term_count_digits':len(str(term_count)),
    'log10_crude_Weil_height_E_upper':out(height_E_upper.log()/arb(10).log()),
    'intrinsic_degree_lower_bound_or_required_cost_claimed':False,
    'original_root_existence_uniqueness_or_actual_endpoint_separation_claimed':False,
    'effective_Baker_lower_bound_acquired':False,
    'original_height_and_all_budgets_preserved':True,
    'counts':dict(counts),
    'total_assertions':sum(counts.values()),
}
(HERE/'correlated_determinant.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
