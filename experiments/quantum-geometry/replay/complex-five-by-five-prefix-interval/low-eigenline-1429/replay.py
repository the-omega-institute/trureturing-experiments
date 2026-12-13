from fractions import Fraction as Q
from itertools import combinations
from math import prod
import json

def e(xs, j):
    return sum(prod(s) for s in combinations(xs, j))

def F(xs):
    return 2*e(xs, 2)-4*sum(xs)+6

def ordered(xs):
    return 1 >= xs[0] and xs[-1] >= 0 and all(a >= b for a, b in zip(xs, xs[1:]))

A = Q(71, 500)
m0 = 3-A
lo, hi = Q(149, 500), 4*A
eta = Q(1531, 2500)
d, r, b = Q(49, 10000), Q(9879, 10000), Q(403, 2000)
C409 = Q(2689, 1000)
B = lambda y: Q(25, 24)*((4*A)**2-y**2)
L = lambda y: m0-eta*y
V = lambda y: L(y)-2
u = lambda y: V(y)/2-d
R = lambda y: V(y)-u(y)
M = lambda y: 2*(m0-1-y)

gamma = 2-4*b/(1+4*b)
k, beta = gamma/54, 5*gamma/216
S = lambda xs: F(xs)+k*e(xs, 4)
tmax = 3+B(lo)/2
v0, u0, mass0 = V(lo), u(lo), M(lo)
eps = 1-r+2*d

for j in range(6):
    vertex = (1,)*j + (0,)*(5-j)
    assert F(vertex) >= 0
    assert F(vertex)-2*e(vertex, 4)+4*e(vertex, 5) >= 0
cube = min(F((1,)*j+(b,)*(5-j)) for j in range(6))-B(lo)

assert 0 < lo < Q(299971, 10**6) < Q(300029, 10**6) < hi
assert 2 < L(hi) <= L(lo) < C409 < m0
assert 0 < u(hi) <= u0 < r < 1
assert 0 < eps <= u(hi) and 0 < 2*d <= u(hi)
assert V(hi) > 6*d
assert tmax < 4 and 3+hi < 4
assert tmax < min(1+2*r+u(hi), 3+u(hi))
assert r+u(hi) > 1 and M(hi) > 0
absorption = Q(5, 6)-2*beta/(5*lo)
variance = (Q(10, 3)*eta**2-Q(5, 4))*lo**2
assert variance > 0 and absorption > 0 and cube > 0
assert (Q(1, 25)+Q(24, 25)*Q(1, 6),
        Q(1, 25)+Q(24, 25)*Q(1, 6)**2) == (Q(1, 5), Q(1, 15))

def packed(y):
    p = u(y)
    return {
        "third_guard": (1, r, p, p, eps),
        "fourth_guard": (1, r, R(y)+1-r, p, 0),
        "third_score": (1, 1, p, p, 2*d),
        "fourth_score": (1, 1, R(y), p, 0),
    }

for y in (lo, hi):
    for x in packed(y).values():
        assert sum(x) == L(y) and ordered(x)

p0 = packed(lo)
endpoint_margins = {
    "third_guard": F(p0["third_guard"])-B(lo),
    "fourth_guard": F(p0["fourth_guard"])-B(lo),
    "third_score": S(p0["third_score"])+beta*M(lo)*r*V(lo)**2/9-B(lo),
    "fourth_score": S(p0["fourth_score"])+beta*M(lo)*r*u(lo)**2-B(lo),
}
debit_derivative = 25*lo/12
derivative_floors = {
    "third_guard": debit_derivative-2*eta*(r+u0+eps-1),
    "fourth_guard": debit_derivative-eta*(r+v0-1),
    "third_score": debit_derivative-2*eta*(u0+2*d)
                   -k*eta*((1+4*d)*u0+2*d)
                   -beta*r*(2*v0**2+2*eta*mass0*v0)/9,
    "fourth_score": debit_derivative-(2+k)*eta*v0/2
                    -beta*r*(2*u0**2+eta*mass0*u0),
}
assert all(v > 0 for v in endpoint_margins.values())
assert all(v > 0 for v in derivative_floors.values())
# Recover every cubic comparison in power coordinates at lo. This independently
# checks the derivative claim on the full interval in quadratic Bernstein form.
for key in endpoint_margins:
    def margin(y):
        x = packed(y)[key]
        if key.endswith("guard"):
            return F(x)-B(y)
        q = r*(V(y)**2/9 if key == "third_score" else u(y)**2)
        return S(x)+beta*M(y)*q-B(y)
    h = (hi-lo)/3
    f0, f1, f2, f3 = (margin(lo+h*j) for j in range(4))
    a3 = (f3-3*f2+3*f1-f0)/(6*h**3)
    a2 = (f2-2*f1+f0)/(2*h**2)-3*a3*h
    a1 = (f1-f0)/h-a2*h-a3*h**2
    width = hi-lo
    assert min(a1, a1+a2*width, a1+2*a2*width+3*a3*width**2) >= derivative_floors[key]

# This exact marginal control satisfies the old bottom bound and spread
# at y=3/10, while its entire trace range lies above the historical T*.
hist_T = Q(2617671, 10**6)
gap = Q(9, 50)
radicand = (Q(5, 4)*Q(3, 10)**2-Q(3, 2)*gap**2)/2
assert hist_T < m0-gap < C409 and 0 < radicand < (3*gap/2)**2
assert Q(3, 2)*gap**2+2*radicand == Q(5, 4)*Q(3, 10)**2

print(json.dumps({
    "spread": (lo, hi), "trace_cut_endpoints": (L(lo), L(hi)),
    "threshold_endpoints": (u(lo), u(hi)),
    "center_trace_cut_and_threshold": (L(Q(3, 10)), u(Q(3, 10))),
    "cube_reserve": cube, "gamma_k_beta": (gamma, k, beta),
    "trace_upper_bound": tmax, "absorption_reserve": absorption,
    "two_eigenvalue_spread_reserve": variance,
    "endpoint_margins": endpoint_margins, "derivative_floors": derivative_floors,
    "old_marginal_control": {"bottom": m0-gap, "radicand": radicand},
}, default=str, indent=2, sort_keys=True))

# Trial-normalized scalar model on all coefficient directions.
cy = Q(3, 10)
tau = 5*m0
bottom = m0-cy
top = m0+cy/4
cap2 = Q(9999, 10000)
gap2 = 1-cap2
W = lambda t: top-(top-bottom)*t-2*cap2
H = lambda t: 4*gap2*(1-W(t))+2*gap2**2
a1 = W(1)**2/2
coalesced = (top-cap2)/2
a0 = F((cap2,coalesced,coalesced,0,0))-H(0)
assert 0 < coalesced < cap2
b_cross = (a0/15+a1/15+H(Q(1, 5))-B(cy)/25)*30
A2 = lambda t, s: a0*s**2-b_cross*t*s+a1*t**2
assert bottom < hist_T < C409 < top
assert (bottom-m0)**2+4*(top-m0)**2 == Q(5, 4)*cy**2
assert 0 < W(1) < W(0) < cap2 < 1
assert 0 < a0 < a1 and 0 < b_cross and b_cross**2 < 4*a0*a1
assert a0 < W(0)**2/2
assert 4*a0*a1-b_cross**2 > Q(3,2)*a0*a1 and b_cross < Q(9,40)*a1
assert H(1)+(1+k*cap2**2/2+beta*M(cy)*cap2/2)*a1 < B(cy)
assert H(Q(1, 5))+a0/15-b_cross/30+a1/15 == B(cy)/25
assert Q(3, 25) < W(1)/2 < Q(5, 6)
for mark in (Q(3, 25),Q(5, 6)):
    assert 0 < mark < W(0) and 2*mark*(W(0)-mark)>a0
# The fixed central trace box passes below both inherited mark intervals in
# x4 and above them in x3. Convexity on the trace trapezoid bounds A2 by its vertex maximum.
ts = ((top-Q(2617729, 10**6))/(top-bottom),
      (top-Q(2617613, 10**6))/(top-bottom))
assert 0 < ts[0] <= ts[1] < 1
for mark in (Q(26137, 100000), Q(579997, 2000000),Q(580003, 2000000)):
    assert 0 < mark < W(ts[1])
    assert max(A2(t, s) for t in ts for s in (0, 1-t)) < 2*mark*(W(ts[1])-mark)
print(json.dumps({
    "old_bound_and_new_gap_scalar_model": {
        "marginal_eigenvalues": [bottom]+[top]*4,
        "trace":tau,"spread":cy,"top_two_squares":cap2,
        "a0":a0,"a1":a1,"mixed_coefficient":b_cross,
        "discriminant_reserve":4*a0*a1-b_cross**2,
        "directional_score_reserve":B(cy)-H(1)-(1+k*cap2**2/2+beta*M(cy)*cap2/2)*a1,
        "bottom_tie":W(1)/2,
    }
}, default=str, indent=2))

# Discriminant certificate for the polynomial version of the scalar model.
from math import comb
def P(x):
    return {(0, 0): Q(x)}
def add(*terms):
    out = {}
    for term in terms:
        for ij, val in term.items():
            out[ij] = out.get(ij, 0)+val
    return {ij:v for ij,v in out.items() if v}
def mul(*terms):
    out = P(1)
    for term in terms:
        pairs = {}
        for (i,j), a in out.items():
            for (k,l), b in term.items():
                ij=(i+k,j+l)
                pairs[ij]=pairs.get(ij,0)+a*b
        out = {ij:v for ij,v in pairs.items() if v}
    return out

t, v = {(1,0):Q(1)}, {(0,1):Q(1)}
s = mul(add(P(1),mul(P(-1),t)),v)
wp = add(P(W(0)),mul(P(W(1)-W(0)),t))
kp = add(mul(P(a0),s,s),mul(P(-b_cross),t,s),mul(P(a1),t,t))
up = add(P(cap2),wp)
ep = add(mul(P(cap2),wp),mul(P(Q(1,2)),kp))
pp = mul(P(cap2*a1/2),t,t,add(P(Q(1,10)),mul(P(Q(9,10)),t)))
disc = add(mul(up,up,ep,ep),mul(P(-4),ep,ep,ep),
           mul(P(-4),up,up,up,pp),mul(P(-27),pp,pp),
           mul(P(18),up,ep,pp))
# Remove the exact factor 1-t.
n=max(i for i,j in disc)
m=max(j for i,j in disc)
reduced={}
for j in range(m+1):
    partial=Q(0)
    for i in range(n):
        partial+=disc.get((i,j),0)
        if partial:
            reduced[i,j]=partial
    assert partial+disc.get((n,j),0)==0
n-=1
bern=[[sum(c*Q(comb(i,k),comb(n,k))*Q(comb(j,l),comb(m,l))
          for (k,l),c in reduced.items() if k<=i and l<=j)
       for j in range(m+1)] for i in range(n+1)]

def halves(values):
    left,right=[],[]
    while values:
        left.append(values[0])
        right.append(values[-1])
        values=[(a+b)/2 for a,b in zip(values,values[1:])]
    return left,right[::-1]

def transpose(grid):
    return list(map(list,zip(*grid)))

def split_first(grid):
    left,right=zip(*(halves(column) for column in transpose(grid)))
    return transpose(left),transpose(right)

stack=[(bern,0)]
leaves=maxdepth=0
while stack:
    grid,depth=stack.pop()
    if min(map(min,grid))>=0:
        leaves+=1
        maxdepth=max(maxdepth,depth)
        continue
    assert depth<20, (grid[0][0],grid[0][-1],grid[-1][0],grid[-1][-1])
    cuts=split_first(grid if depth%2==0 else transpose(grid))
    stack.extend((g if depth%2==0 else transpose(g),depth+1) for g in cuts)
print(json.dumps({"cubic_discriminant_bernstein":{"degree":[n,m],"leaves":leaves,"depth":maxdepth}},indent=2))

# Homogeneous elementary coefficients and exact fourth-exterior derivative.
assert cap2*(W(0)+W(1)) > b_cross/2
alpha = cap2**2*a1/2
assert 4*cap2 > M(cy)
old_gamma = Q(701,451)
old_k, old_beta = old_gamma/54, 5*old_gamma/216
assert old_gamma > gamma
assert H(1)+a1+(old_k+5*old_beta)*alpha < B(cy)
print(json.dumps({
    "fourth_exterior_sos_coefficient": str(alpha),
    "r409_full_derivative_score_reserve":str(B(cy)-H(1)-a1-(old_k+5*old_beta)*alpha)
},indent=2))
