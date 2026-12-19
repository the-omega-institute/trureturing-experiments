from fractions import Fraction as Q
import json

low, C = Q(16257, 20000), Q(203233, 250000)
E, T, D = Q(21, 200), Q(2, 125), Q(3, 200)
e_of = lambda c: (1 - c) / (1 + c)
e0 = e_of(C)
k0 = 1 - e0
assert 0 < e0 < e_of(low) < E

lam, h, m, alpha = Q(307, 5000), Q(53, 10000), Q(3, 12500), Q(5, 7)
j, a0 = 1 + e0**2, 1 + 2 * E * T**2
g3, g1 = C**-2 - 1, k0**-2 - 1
H, I = lam / a0 - 2 * h, h - 2 * m
den = H * I - m * m
assert H > 0 and den > 0
R = (I * h * h + 2 * h * m * m + H * m * m) / den
A, G = k0*k0 + lam + m*g1, j + lam + h*g3
assert A > 0 and G > 0
w, v = alpha*k0 / A, alpha / G
mu = j - lam - A*w*w - G*v*v - R

small, large = Q(89, 100), Q(4529, 5000)
assert small*w < v < large*w
lower_gap = mu + (small*w-v)**2 / (small**2/A + 1/G)
upper_gap = mu + (large*w-v)**2 / (large**2/A + 1/G)
assert lower_gap > Q(3, 10**6)
assert upper_gap > Q(4, 10**7)

factor_min = (1 + C) * (1 - E*T*D) / 2
factor_max = low * k0 / (1 - e_of(low))**2 * (1 + E*D)
sign_min = e0 * (e0-D) / (1-e0*D)
assert D < e0 and 0 < sign_min < e0**2
bounds = (
    ('all histories', factor_min * (1 - E*D), Q(10009,10000)),
    ('preceding side agrees with suffix entry', factor_min * (1 + e0*sign_min), Q(9984,10000)),
    ('preceding row is 3', factor_min * (1 - E*T*D), Q(9994,10000)),
)
assert small/factor_max > Q(979,1000)
for name, factor, cap in bounds:
    assert large/factor < cap, name

print(json.dumps({
    'retention': [str(low),str(C)],
    'final_pinch_slope': [str(small),str(large)],
    'gap_lower_comparisons': [str(Q(3,10**6)),str(Q(4,10**7))],
    'pre_suffix_ratio_lower': '979/1000',
    'pre_suffix_ratio_uppers': {name:str(cap) for name, _, cap in bounds},
}, indent=2))
