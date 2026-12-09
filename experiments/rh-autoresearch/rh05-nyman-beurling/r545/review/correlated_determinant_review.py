"""Independent directed controls for common-anchor determinant transport.

Reuses r503's original finite-cotangent normalization and r541's complete
saved anchor interval. The analytic suppliers and inherited very-small-gap
restriction are premises; no original root, Baker bound or Lean is verified.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 22000
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / 'r541' / 'signed_secondary_cusp.json'
PARENT = ROOT / 'r503' / 'transport.py'
d = json.loads(SOURCE.read_text())
counts = Counter()
def check(ok, label):
    assert ok, label
    counts[label] += 1
def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator
def out(x):
    return [x.lower().str(85), x.upper().str(85)]
def omega(x):
    return x * ((1/x).log() + arb(3)/2)

spec = importlib.util.spec_from_file_location('r545_independent_original', PARENT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
T0, lam, Y, alpha = module.original_parent()
check(Y > 0, 'original_normalization_positive')
check(Y.upper()-Y.lower() < arb('1e-3000'), 'fresh_original_Y_precision')
check(Y.lower() > arb(d['Y'][0]).lower() and Y.upper() < arb(d['Y'][1]).upper(),
      'fresh_original_Y_inside_saved_interval')
Q = int(d['physical_cusp_denominator'])
c = F(int(d['physical_cusp_numerator']), Q)
r1, r2 = c + F(4, Q*Q), c + F(6, Q*Q)
h1, delta = ball(r1-c), ball(r2-r1)
check(0 < h1 < 1 and 0 < delta < 1, 'complete_modulus_domains')
check(h1 > arb(d['remaining_positive_physical_root_offsets'][0]).upper(),
      'first_fixture_above_saved_necessary_lower_endpoint')
check(ball(r2-c) < arb(d['remaining_positive_physical_root_offsets'][1]).lower(),
      'second_fixture_below_saved_necessary_upper_endpoint')
check(r1 > 0 and r2-r1 < r1, 'positive_ratio_bound_domain')
check(ball(r1) > Y.upper()-1 and ball(r2) < Y.lower()+1,
      'fixtures_in_original_smooth_domain')

w = F(1000, 2001)
cw = (1+ball(w))/(2*ball(w).sqrt())
def parameters(r):
    a = 1000*r.numerator + r.denominator
    b = 2001*r.numerator + 2*r.denominator
    v = F(a, b)
    check(v.numerator == a and v.denominator == b, 'physical_denominator_unimodular')
    check(b-2*a == r.numerator and 2001*a-1000*b == r.denominator,
          'inverse_unimodular_coordinates')
    cv = (1+ball(v))/(2*ball(v).sqrt())
    # Rational difference before conversion avoids losing v-w.
    s = ball(v-w)*(1/ball(v*w)-1)/(4*(cw+cv))
    A, B = 1000*ball(r)+1, 2001*ball(r)+2
    K = 2*(A*B)**(arb(3)/2)
    check(s > 0 and K > 0, 'positive_stable_weight_and_multiplier')
    return s, K, v, cv
s, K1, v1, cv1 = parameters(r1)
u, K2, v2, cv2 = parameters(r2)
beta = s/K2
direct_R = u*K2/(s*K1)-1
# Obtain R with full relative precision. Direct division-minus-one loses
# about 5479 decimal places for these fixtures, although it resolves sign.
M1 = 3004001*ball(r1)+3002
A1, B1 = 1000*ball(r1)+1, 2001*ball(r1)+2
t = ball((v2-v1)*(1-1/(v1*v2))/4)/(cv2+cv1)
log_ratio = (3004001*delta/M1).log1p()
log_ratio += (1000*delta/A1).log1p()/2+(2001*delta/B1).log1p()/2
log_ratio -= (t/(cw+cv1)).log1p()
R = log_ratio.expm1()
check(R.overlaps(direct_R), 'stable_and_direct_ratio_agree')
check(beta > 0 and R > 0, 'positive_shared_anchor_coefficient')
check(R < 7*delta/ball(r1), 'analytic_gap_over_height_upper_bound')
# Evaluate the sharp integrated comparison without subtracting close squares.
x = delta/(ball(r1)+arb(1)/1000)
lower = 2*x+x*x
z = delta/ball(r1)
upper = 3*z+3*z*z+z*z*z
check(lower < R < upper, 'integrated_log_derivative_comparison')
check((R*Y/delta) > arb('1.999') and (R*Y/delta) < arb('2.001'),
      'fixture_common_anchor_scale_near_two')

Alo = arb(d['signed_F_at_secondary_cusp'][0]).lower()
Ahi = arb(d['signed_F_at_secondary_cusp'][1]).upper()
Fcenter = (Alo+Ahi)/2
Fradius = (Ahi-Alo)/2
check(Fradius > 0 and Fcenter < 0, 'complete_saved_anchor_interval_retained')
center = R*Fcenter+Y*(R*h1-delta)
radius = R*(Fradius+14*h1+omega(h1))+14*delta+omega(delta)
C = center + arb(0, radius.upper())
check(center < 0 and radius > 0 and C < 0, 'complete_normalized_fixture_determinant_negative')
shared_radius = R*Fradius
independent_radius = (2+R)*Fradius
check(0 < shared_radius < independent_radius, 'shared_anchor_compression')
check(shared_radius/independent_radius < 4*delta/ball(r1),
      'common_anchor_relative_compression_bound')
check(radius < -center/10, 'fixture_total_error_has_strict_sign_margin')

# Check exact interval coefficients using independent rational fixtures.
for si,ui in [(F(5,3),F(7,6)), (F(9,4),F(2))]:
    for k1,k2 in [(F(3),F(7)),(F(5),F(11))]:
        be = si/k2
        rr = ui*k2/(si*k1)-1
        for f1,f2 in [(F(-2,7),F(3,5)),(F(1,17),F(-4,11))]:
            check(ui*f1/k1-si*f2/k2 == be*(rr*f1-(f2-f1)),
                  'exact_eliminant_rearrangement_controls')

# No doubly-exponential value is constructed. This is an ERROR-envelope
# comparison conditional on the inherited physical gap upper bound.
log_inverse_gap_lower = arb(166)*(arb(10)**4053)
envelope_ratio_lower = (log_inverse_gap_lower+arb(3)/2)/Y.upper()
check(envelope_ratio_lower > arb('3.62e1423'),
      'inherited_tiny_gap_error_envelope_exceeds_smooth_signal')

result = {
    'scope': 'independent directed conditional finite controls; no actual-root approximant, universal analytic proof, Baker bound or Lean acceptance',
    'precision_bits': ctx.prec,
    'sources_sha256': {
        'r541_complete_saved_anchor': hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        'r503_original_finite_cotangent_normalization': hashlib.sha256(PARENT.read_bytes()).hexdigest()},
    'original_Y': out(Y), 'full_physical_cusp_denominator_decimal_digits': len(str(Q)),
    'first_fixture_offset': out(h1), 'fixture_pair_gap': out(delta),
    'positive_R': out(R), 'R_Y_over_delta': out(R*Y/delta),
    'normalized_determinant_center': out(center), 'complete_normalized_determinant_radius': out(radius),
    'complete_normalized_determinant': out(C), 'shared_anchor_radius': out(shared_radius),
    'independent_anchor_radius': out(independent_radius),
    'anchor_radius_ratio': out(shared_radius/independent_radius),
    'inherited_small_gap_error_envelope_ratio_lower': out(envelope_ratio_lower),
    'counts': dict(counts), 'total_assertions': sum(counts.values())}
(HERE/'correlated_determinant_review.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({k: result[k] for k in ['counts','total_assertions','normalized_determinant_center','complete_normalized_determinant_radius','positive_R','anchor_radius_ratio','inherited_small_gap_error_envelope_ratio_lower']}, indent=2))
