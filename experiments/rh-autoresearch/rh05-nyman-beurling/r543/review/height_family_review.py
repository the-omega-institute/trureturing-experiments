"""Independent directed checks of the exact-height-family cusp construction.

Changing T preserves the autocorrelation integral family, but explicitly
changes its original physical member. Analytic suppliers remain premises.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1]/'r541'/'signed_secondary_cusp.json'
d = json.loads(OLD.read_text())
CNT = Counter()

def check(ok, key):
    assert ok, key
    CNT[key] += 1

def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator

def enc(x):
    return [x.lower().str(65), x.upper().str(65)]

Q = int(d['physical_cusp_denominator'])
P = int(d['physical_cusp_numerator'])
c = F(P, Q)
r = c+F(5, Q*Q)
q = r.denominator
check(q == Q*Q, 'full_interior_physical_denominator')
Ylo = arb(d['Y'][0]).lower()
Yhi = arb(d['Y'][1]).upper()
Alo = arb(d['signed_F_at_secondary_cusp'][0]).lower()
Ahi = arb(d['signed_F_at_secondary_cusp'][1]).upper()
A = Alo.union(Ahi)
h = ball(r-c)
omega = h*((1/h).log()+arb(3)/2)
F0r = A + (Ylo*h).union(Yhi*h) + arb(0, 14*h+omega)
check(abs(F0r) < arb('3e-216'), 'original_full_residual_at_interior_rational')

# K(y)=2[((1000y+1)(2001y+2))]^(3/2).
# If y,r in [Y-1,Y+1], Y>=64, the ratio estimate reduces to:
check(F(3)*F(64,63)*F(22,21)**3 < 4,
      'uniform_K_derivative_over_K_at_r_coefficient')
eps_cap = ball(F(1, 2*q*q))
check(4*(abs(F0r)+eps_cap)/Ylo < 1,
      'height_tuning_changes_smooth_slope_by_less_than_one')

# Compute 1-k stably, because k differs from one on a 10^-5480 scale.
alpha, beta = F(1,1000), F(2,2001)
log_ratio = arb(3)/2*((h/ball(c+alpha)).log1p()+(h/ball(c+beta)).log1p())
one_minus_k = -(-log_ratio).expm1()
k = (-log_ratio).exp()
check(one_minus_k > 0, 'same_anchor_weight_difference_positive')
DS = ((Ylo-14)*h).union((Yhi+14)*h)
DPhi = arb(0, omega)
anchor = one_minus_k*A-k*DS+k*DPhi-k*arb(0).union(eps_cap)
check(Alo < anchor.lower() and anchor.upper() < Ahi,
      'exact_height_family_preserves_saved_common_anchor_interval')

m, M = Ylo-15, Yhi+15
Cq = 2*arb(q).log()+arb(17)/4
Lt = q*(M+Cq+2)
Lu = q*(m-Cq-2)
check(Lt > Lu, 'inner_scale_less_than_outer_scale')
check(Lu > arb(2*q*q).log(), 'both_scales_in_complete_cusp_domain')
vl = arb(d['remaining_root_offset_over_cusp_radius'][0])/2
vu = arb(d['remaining_root_offset_over_cusp_radius'][1])/2
margin = (5-vl).min(vu-5)/(arb(Q)**2)
check(Lu > -(margin/2).log(), 'all_three_roots_inside_saved_physical_band')
check(Lu > arb('1.4e5479'), 'full_physical_outer_scale_log_lower')

# Independently reduce all four complete-cusp sign envelopes. Their common
# epsilon is positive and <=t; the two positive signs are uniformly strict.
for mm in range(5, 18):
    for width in range(0, 6):
        MM = mm+width
        for cc in range(1, mm-2):
            check(-1-MM+(MM+cc+2)-cc == 1,
                  'inner_left_sign_in_units_of_t')
            check(-1+mm+(MM+cc+2)-cc >= 1,
                  'inner_right_sign_in_units_of_t')
            check(-mm+(mm-cc-2)+cc == -2,
                  'outer_left_sign_in_units_of_u')

# At a left root of the ORIGINAL member, h*(log(1/h)/q+Cq-m0)
# has unrestricted maximum exp(-q(m0-Cq)-1)/q. The maximizing point
# is in the cusp domain here; compare only logarithms.
m0 = Ylo-14
depth_log_inv = q*(m0-Cq)+1+arb(q).log()
check(q*(m0-Cq)+1 > arb(2*q*q).log(),
      'unrestricted_envelope_maximum_inside_physical_cusp_domain')
check(depth_log_inv > arb('1.4e5479'),
      'original_left_root_requires_extreme_negative_residual_depth')

result = {
    'scope':'independent directed diagnostics, conditional on analytic suppliers, not Lean/kernel acceptance',
    'original_F_at_interior_rational_enclosure':enc(F0r),
    'same_common_anchor_enclosure_for_tuned_exact_family':enc(anchor),
    'one_minus_K_anchor_over_K_interior':enc(one_minus_k),
    'outer_scale_log_inverse_lower':enc(Lu),
    'original_left_root_depth_log_inverse_lower':enc(depth_log_inv),
    'tuned_height_is_original_T0':False,
    'original_root_uniqueness_or_existence_proved':False,
    'depth_condition_requires_prelocalized_cusp_root':True,
    'assertions':dict(CNT),
    'total_assertions':sum(CNT.values()),
}
(HERE/'height_family_review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
