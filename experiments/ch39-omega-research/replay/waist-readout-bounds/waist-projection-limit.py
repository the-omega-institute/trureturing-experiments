from fractions import Fraction as F
from math import factorial

scale = 10**18
pi_lo = F("3.141592653589793238462643383279502884")
pi_hi = pi_lo + F(1, 10**36)

def atan_interval(d):
    x = F(1, d)
    low = sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(30))
    return low, low + x**61/61

a, b = atan_interval(5)
c, d = atan_interval(239)
assert pi_lo < 16*a-4*d < 16*b-4*c < pi_hi
assert pi_hi**34/factorial(34) < F(1, scale)

def cosine_fixed(angle):
    term = value = scale
    for j in range(1, 17):
        term = term*angle**2//(scale**2*(2*j-1)*(2*j))
        value += (-1)**j*term
    return max(-scale, min(scale, value))

panels = 16384
grid = [cosine_fixed(int(scale*pi_lo*j/panels)) for j in range(panels+1)]
steps = [(p, q) for p in range(10) for q in range(p+1) if p+q <= 9]
L, D, H = 27765, 11782, 10156
weight_scale = 10000
W = F(L+D+H, weight_scale)
assert 9 <= 2*W < 10
total = 0
for j in range(panels+1):
    residues = [p*j % (2*panels) for p in range(10)]
    z = [grid[min(r, 2*panels-r)] for r in residues]
    score = min(2*weight_scale*scale**2*(p+q) + L*scale*(z[p]+z[q])
                + 2*D*z[p]*z[q] + 2*H*(z[p]**2+z[q]**2-scale**2)
                for p,q in steps)
    total += (1 if j in (0, panels) else 2)*score
trap = F(total, 4*panels*weight_scale*scale**2)
curvature = 81*(F(L,2)+D+2*H)/weight_scale
grid_error = F(140,scale)*F(L+2*D+4*H,weight_scale)
lower = trap - grid_error-curvature*pi_hi**2/(12*panels**2)
robust = lower-4*W*F(".0024")
assert lower > F("1.94923648") and robust > F("1.90")

actions = [(0,0), (4,0), (3,0), (2,2), (2,1), (1,1), (1,0)]
cuts = list(map(F, ("0.436663252861", "0.535649426545", "0.755875046629",
                    "0.994296428044", "1.369376181667", "2.585334753703")))
choices = (0,1,4)
width = F(1,10**6)
eps = F(1,10**27)
assert F(8)**69/factorial(69) < eps
edges = [F(0)] + [x-width if j in choices else x for j,x in enumerate(cuts)] + [None]
endpoints = edges[:-1] + [pi_lo]
assert all(a<b for a,b in zip(endpoints,endpoints[1:]))
assert all(cuts[j]+width < endpoints[j+2] for j in choices)
assert pi_hi-pi_lo < eps

def primitive(k, x):
    if x is None:
        value = F(0) if k else pi_lo
    elif k == 0:
        value = x
    else:
        z = k*x
        assert abs(z) <= 8
        value = sum((-1)**j*z**(2*j+1)/factorial(2*j+1) for j in range(34))/k
    return (value//eps)*eps

def moments(action, left, right):
    p, q = action
    return tuple(sum(primitive(k,right)-primitive(k,left) for k in frequencies)/2
                 for frequencies in ((p,q),(p+q,p-q),(2*p,2*q)))

b = tuple(map(sum, zip(*(moments(a,l,r) for a,l,r in zip(actions,edges,edges[1:])))))
columns = []
for j in choices:
    ends = cuts[j]-width, cuts[j]+width
    columns.append(tuple(x-y for x,y in zip(moments(actions[j],*ends),
                                           moments(actions[j+1],*ends))))

def cross(a,b):
    return tuple(a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

det = dot(columns[0],cross(columns[1],columns[2]))
assert det
inverse = [tuple(x/det for x in cross(columns[(j+1)%3], columns[(j+2)%3]))
           for j in range(3)]
r = [-dot(row,b) for row in inverse]
inv_norm = max(sum(map(abs,row)) for row in inverse)
eta = 24*eps*inv_norm
assert eta < 1
radius = eps*inv_norm*(28+24*max(map(abs,r)))/(1-eta)
assert all(F(".4999") < v-radius <= v+radius < F(".5001") for v in r)
base = sum(sum(action)*(right-left)
           for action,left,right in zip(actions,endpoints,endpoints[1:]))
increments = [2*width*(sum(actions[j])-sum(actions[j+1])) for j in choices]
approx = base+dot(r,increments)
margin = (pi_hi-pi_lo)*sum(actions[-1])+radius*sum(map(abs,increments))
cost_lo = (approx-margin)/pi_hi
cost_hi = (approx+margin)/pi_lo
assert F("1.94924105") < cost_lo <= cost_hi < F("1.94924106")
print("six-mode 16384-panel lower", format(float(lower), ".12f"))
print("six-mode noisy limiting lower", format(float(robust), ".12f"))
print("selector strip probabilities", " ".join(format(float(x), ".12f") for x in r))
print("six-mode selector upper", format(float(cost_hi), ".12f"))
