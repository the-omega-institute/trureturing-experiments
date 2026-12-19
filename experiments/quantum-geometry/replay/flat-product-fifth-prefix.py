"""Exact scalar replay for the fifth spectral prefix bounds."""

from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")

# Basic exact constants for the universal cap.
assert F(3,4) > F(36,49)
margin_sqrt_3_4 = F(3,4) - F(36,49)
assert F(14,13) == F(2) / (F(1) + F(6,7))

# The low-lambda_1 branch maximizes r - (25/13)r^2 at r=13/50.
r_vertex = F(13,50)
low_branch_gain = r_vertex - F(25,13)*r_vertex*r_vertex
assert low_branch_gain == F(13,100)
assert F(0) <= r_vertex <= F(1,2)

# Remaining-region interval majorants.
intervals = [
    (F(0), F(1,8), F(22,25), F(101,100), F(56,25)),
    (F(1,8), F(1,4), F(53,60), F(61,60), F(43,20)),
    (F(1,4), F(1,2), F(91,100), F(14,13), F(19,10)),
]
interval_margins = []
quadratic_gains = []
for lo, hi, k, c, q0 in intervals:
    majorant_margin = k*k - (F(13) + 4*hi*hi)/17
    support_margin = (1-hi*hi) - (F(2)/c - 1)**2
    q_margin = F(3) - c/2 - k*k/4 - k*c*hi/2 - c*c*hi*hi/4 - q0
    assert majorant_margin >= 0
    assert support_margin >= 0
    assert q_margin >= 0
    interval_margins.append((majorant_margin, support_margin, q_margin))
    vertex = k/(4*q0)
    argmax = max(lo, min(hi, vertex))
    gain = k*argmax/2 - q0*argmax*argmax
    quadratic_gains.append(gain)
assert quadratic_gains == [F(121,5600), F(83,3840), F(-1,200)]
assert max(quadratic_gains) == F(83,3840)
universal_cap = F(19) + F(1,4) + max(quadratic_gains)
assert universal_cap == F(74003,3840)
assert universal_cap/F(25) == F(74003,96000)
assert (universal_cap-F(10))/F(25) == F(35603,96000)

# The crossing is admissible throughout r <= 1/2.
h_upper = F(1,2) + F(14,13)*F(1,4)
assert h_upper < 1
crossing_margin = 1 - h_upper

# Repeat the interval calculation with the squared-trace fifth eigenvalue bound.
tangent_point = F(21,50)
alpha = F(4,5) + tangent_point**2 / 5
beta = F(8,5) + 2*tangent_point / 5
gamma = 1 - 2*alpha / beta**2
split = F(9,20)
assert (alpha, beta) == (F(10441,12500), F(221,125))
assert gamma >= 0 and max(split, alpha / beta) <= beta / 2
squared_trace_bounds = []
for lo, hi, k, c, _ in intervals:
    assert k*hi + c*hi**2 <= alpha
    q = 3 - gamma*c - (k + c*hi)**2 / beta**2
    assert q > 0
    vertex = gamma*k / (2*q)
    argmax = max(lo, min(hi, vertex))
    squared_trace_bounds.append(19 + alpha**2 / beta**2 + gamma*k*argmax - q*argmax**2)

outer_bounds = (19 + low_branch_gain, 19 + F(4,5)*(1 - split)**2, 19 + split**2)
squared_trace_cap = max(*squared_trace_bounds, *outer_bounds)
assert squared_trace_cap == F(1524728518555351367,79238676490870000)
assert squared_trace_cap < F(19243,1000) < universal_cap

# Top-tied branch.  The first interval uses a <= (16/21) r^2 and c=81/80.
tie_small_a_margin = F(20,21) - (F(79,81))**2
assert tie_small_a_margin >= 0
assert F(16,21)*F(1,16) == F(1,21)
tie_gain = F(16,21) / (4*(4-F(81,80)))
assert tie_gain == F(320,5019)
assert F(320,5019) < F(13,152)

# Middle tie interval uses sqrt(15/19) <= 8/9 and c=21/20.
tie_sqrt_margin = F(64,81) - F(15,19)
tie_support_margin = F(16,19) - (F(2)/F(21,20)-1)**2
assert tie_sqrt_margin >= 0
assert tie_support_margin >= 0
tie_quad = F(8,9)*F(1,4) - F(59,20)*F(1,4)**2
assert tie_quad < F(320,5019)
tie_derivative_at_quarter = F(8,9) - F(59,10)*F(1,4)
assert tie_derivative_at_quarter < 0

# Exact leading-eigenslice residual for d=sqrt(63)/8 and r=1/8.
d2, r2 = F(63,64), F(1,64)
assert d2+r2 == 1
m = 3+d2
assert m == F(255,64)
residual_sq = d2*r2
assert residual_sq == F(63,4096) > 0
# The normalized residual squared is divided by 25^2.
assert residual_sq/F(25)**2 == F(63,2560000)

# Exact trace and p5 of the three-slice relaxation witness.
relaxed = [F(255,64), F(255,64), F(254,64), F(254,64), F(200,64)] + [F(191,640)]*20
assert sum(relaxed) == 25
assert sum(relaxed[:5]) == F(609,32)
assert F(609,32) > 19

print('sqrt(3/4)-bound margin =', margin_sqrt_3_4)
for i, margins in enumerate(interval_margins, 1):
    print('interval', i, 'margins =', margins)
print('quadratic gains =', quadratic_gains)
print('universal cap =', universal_cap, 'trace-one =', universal_cap/F(25))
print('squared-trace cap =', squared_trace_cap, '<', F(19243,1000))
print('crossing h<1 margin at r=1/2 =', crossing_margin)
print('tie small support margin =', tie_small_a_margin)
print('tie gain =', tie_gain)
print('tie sqrt/support margins =', tie_sqrt_margin, tie_support_margin)
print('tie endpoint gain =', tie_quad, 'derivative =', tie_derivative_at_quarter)
print('residual squared =', residual_sq, 'trace-one residual squared =', residual_sq/F(25)**2)
print('relaxed witness p5 =', sum(relaxed[:5]))

assert F(19) + tie_gain == F(95681,5019)
assert (F(19) + tie_gain) / 25 == F(95681,125475)
