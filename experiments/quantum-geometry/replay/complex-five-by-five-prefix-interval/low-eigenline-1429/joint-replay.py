from fractions import Fraction as Q
from itertools import combinations
from math import factorial, isqrt, prod
import json

def elementary(x, k):
    return sum(prod(z) for z in combinations(x, k))

def defect(x):
    return 2*elementary(x, 2)-4*sum(x)+6

def ordered(x, T):
    assert 1 >= x[0] >= x[1] >= x[2] >= x[3] >= x[4] >= 0
    assert sum(x) == T

def roots(x):
    grid = 10**9
    v = x*grid**2
    lo = Q(isqrt(v.numerator//v.denominator), grid)
    hi = lo if lo**2 == x else lo + Q(1, grid)
    assert lo**2 <= x <= hi**2
    return lo, hi

def cap(p, q):
    lo = roots(p*q)[0]
    hi = roots((1-p)*(1-q))[1]
    return 2-2*max(0, lo-hi)

m, A = Q(1429,500), Q(71,500)
ym, yp = Q(299971,10**6), Q(300029,10**6)
zm, zp = Q(59642,10**6), Q(59700,10**6)
tm, tp = m-yp+zm, m-ym+zp
assert (tm,tp) == (Q(2617613,10**6), Q(2617729,10**6))
budget = Q(25,24)*((4*A)**2-ym**2)
b = Q(201,1000)
cube = [defect([1]*j+[b]*(5-j))-budget for j in range(6)]
assert min(cube) > 0
gamma = 2-4*b/(1+4*b)
k, beta = gamma/54, 5*gamma/216
assert (gamma,k,beta) == (Q(701,451),Q(701,24354),Q(3505,97416))
t = Q(1,6)
pure = [24*t**(4-j)*(1-t)**j*Q(factorial(3)*factorial(j),factorial(3+j)) for j in range(5)]
assert pure == [Q(1,54),Q(5,216),Q(5,108),Q(25,216),Q(125,378)]

def score(x):
    return defect(x)+k*elementary(x,4)

def slope(others):
    return 2*sum(others)-4+k*elementary(others,3)

d,r = Q(69,500),Q(1981,2000)
v = (tm-2)/3
def guard(T):
    return (1,r,T-1-r-2*d,d,d)

def packed(T):
    return (1,1,T-2-2*d,d,d)

for T in (tm,tp):
    ordered(guard(T),T)
    ordered(packed(T),T)
assert min(slope((1,r,d,d)),slope((1,1,d,d))) > 0
guard_reserve = score(guard(tm))-budget
assert guard_reserve > 0

weight = r*r*d
cheap = (d**3,r*d*d,r*v*d)
assert weight > max(cheap)
caps = (4*(1-r),2*cap(r,v),4*cap(r,d))
derivative_floor = weight*(5*m-5)-sum((weight-w)*c for w,c in zip(cheap,caps))
joint_reserve = score(packed(tm))+beta*derivative_floor-budget
assert derivative_floor > 0 and joint_reserve > 0

# A scalar control for charging only the four pairs that touch index 5.
center = Q(2617671,10**6)
x = packed(center)
ordered(x,center)
mass = (Q(5,4), Q(5,4), Q(77,125), Q(0))
assert sum(mass) == 2*(m-1-Q(3,10))
assert d < Q(3,8)**2
assert mass[0] <= 2-2*Q(3,8) and x[2]+x[4] < 1
assert max(mass[2:]) <= 2 and x[3]+x[4] < 1
star_derivative = sum(mass[s]*prod(x[j] for j in range(4) if j!=s) for s in range(4))
center_budget = Q(25,24)*((4*A)**2-Q(3,10)**2)
star_reserve = score(x)+beta*star_derivative-center_budget
assert star_reserve < 0

# The actual-mark comparison controls all admissible fifth squares.
u,L,U = Q(65441,200000),Q(5347,2000),Q(27,10)
r0,d0 = Q(99,100),Q(1,1000)
assert b < u < Q(1,2)
assert L > 1+4*u and U < 2+3*u
assert 3+yp < 3+u
assert 2*u*(U-2-u) > budget
def residual(T):
    return T-2-u

def third(T):
    return (1,1,u,u,residual(T)-u)

def fourth(T,floor=0):
    return (1,1,residual(T)-floor,u,floor)

def mark_guard(T):
    return (1,r0,T-1-r0-u,u,0)

for T in (L,U):
    for x in (third(T),fourth(T),fourth(T,d0),mark_guard(T)):
        ordered(x,T)
assert min(slope(x) for x in ((1,1,u,u),(1,1,u,0),(1,1,u,d0),(1,r0,u,0))) > 0
side_floor = 2*(m-1-yp)
assert beta*Q(2,5)/ym < Q(5,6)
mark_reserves = (
    score(third(L))-budget,
    score(mark_guard(L))-budget,
    score(fourth(L))+beta*r0*u*(residual(L)-d0)*side_floor-budget,
    score(fourth(L,d0))+beta*r0*u*u*side_floor-budget,
)
assert min(mark_reserves) > 0

ell = Q(1337,500)
assert m > ell > L
assert (m-ell)**2 > Q(3,8)*yp**2
mark_overlap = (ell-L)/(ell-(m-yp))
assert mark_overlap > Q(1,250)
alpha_min = m-tp
two_witness_trace = 2*m+alpha_min/2-roots(Q(5,4)*(yp**2-alpha_min**2))[1]
assert two_witness_trace > Q(1127,200)

# R410 rank-three direction and a conservative rational cross-block ceiling.
r3 = Q(93,100)
c = Q(9999,10000)
T3 = Q(2933,1000)
x3 = (c,c,T3-2*c,0,0)
ordered(x3,T3)
assert x3[2] == Q(2333,2500) and x3[2] >= r3
cross = Q(24,5)
assert cross-4 > (6-cross)**2/2
assert 0 < 7-cross and (7-cross)**2 < 5
bottom_floor = 5*m-T3-2*cross-15*(1-r3)
rank_three_derivative_floor = prod(x3[:3])*bottom_floor
assert bottom_floor == Q(707,1000)
assert rank_three_derivative_floor > Q(13,20)
top_mass_ceiling = sum(1-z for z in x3[:3])+sum(cap(p,q) for p,q in combinations(x3[:3],2))
refined_bottom_floor = 5*m-T3-2*cross-top_mass_ceiling
refined_derivative_floor = prod(x3[:3])*refined_bottom_floor
assert top_mass_ceiling < Q(11,50)
assert refined_derivative_floor > Q(143,100)
# R410 uses a1 = W(1)^2/2 in the quartic exterior norm.
model_alpha = c*c*(Q(1279,500)-2*c)**2/4
assert model_alpha == Q(778812314169681,10**16)

results = {
    'fifth_square_floor': d,
    'cube_minimum_reserve': min(cube),
    'top_pair_guard_reserve': guard_reserve,
    'rectangle_cap_ceilings': caps,
    'off_diagonal_derivative_floor': derivative_floor,
    'joint_reserve': joint_reserve,
    'fifth_star_control_spectrum': packed(center),
    'fifth_star_control_reserve': star_reserve,
    'mark_trace_cutoff': L,
    'mark_reserves_third_guard_small_f_large_f': mark_reserves,
    'second_eigenvalue_floor': ell,
    'squared_mark_overlap_floor': mark_overlap,
    'orthogonal_witness_pair_trace_floor': two_witness_trace,
    'pure_Haar_coefficients_before_gamma': pure,
    'R410_rank_three_spectrum': x3,
    'R410_bottom_block_mass_floor': bottom_floor,
    'R410_rank_three_derivative_floor': rank_three_derivative_floor,
    'R410_top_block_mass_ceiling': top_mass_ceiling,
    'R410_refined_derivative_floor': refined_derivative_floor,
    'R410_homogeneous_e4_coefficient': model_alpha,
}
print(json.dumps(results, default=str, indent=2))
