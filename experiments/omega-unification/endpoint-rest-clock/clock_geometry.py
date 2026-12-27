from math import asin, cos, pi, sin, sqrt

axis = (1j, 0j)
def mul(p,q):
    a,b = p
    c,d = q
    return a*c-b.conjugate()*d, b*c+a.conjugate()*d
def dot(p,q):
    return sum((a.conjugate()*b).real for a,b in zip(p,q))
def J(q):
    a,b = q
    return mul((a.conjugate(),-b),axis)
def frame(z,dz):
    L = sqrt(1+abs(z)**2)
    q = (1/L,z/L)
    dzq = (0j,dz/L)
    radial = dot(dzq,q)
    qi = mul(q,axis)
    fiber = dot(dzq,qi)
    h = tuple(v-radial*a-fiber*b for v,a,b in zip(dzq,q,qi))
    return q,h,qi
def weighted(q,p):
    return dot(p,p)+2*dot(p,mul(q,axis))**2
def speeds(frame,rate):
    q,h,qi = frame
    p = tuple(a+rate*b for a,b in zip(h,qi))
    return weighted(q,p), weighted(J(q),J(p))

def tracks(s):
    c,t = cos(s),sin(s)
    sign = 1 if s <= pi/2 else -1
    outer = complex(-c,t)
    return (frame(complex(-sign*c*c,t*c),complex(2*sign*c*t,c*c-t*t)),
            frame(outer,-1j*outer))

def controls(s,inner,outer):
    q,h,qi = inner
    D3 = (dot(h,h)-dot(outer[1],outer[1]))/3
    if s == 0 or s == pi:
        return 0,0
    c = cos(s)
    u = c*c
    free = c*(2-5*u-u*u)/(3*(1+u)*((1+u)*sqrt((2+u)/3)+2*abs(c)))
    edge = min(s,pi-s)
    if edge <= 0.2:
        cap = sqrt(max(0,edge*edge-D3))
        free = max(-cap,min(free,cap))
    return free,sqrt(max(0,free**2+D3))

def half_gap(s):
    inner,outer = tracks(s)
    w,o = controls(s,inner,outer)
    X,Y = speeds(inner,w)
    U,V = speeds(outer,o)
    assert abs(X-U) < 3e-15
    return abs(Y-V)/(26*(sqrt(169-Y)+sqrt(169-V)))

inner,outer = tracks(pi/4)
o = sqrt((dot(inner[1],inner[1])-dot(outer[1],outer[1]))/3)
X,Y = speeds(inner,0)
U,V = speeds(outer,o)
assert max(abs(X-4/9),abs(U-X),abs(Y-68/81),abs(V-22/27)) < 2e-15
s = asin(281/2500)
print(f"quaternion witness at s={s:.12f}: half-lapse gap {half_gap(s):.14g}")
assert 1.060890e-6 < half_gap(s) < 1.060901e-6
gap,s = max((half_gap(k/50000),k/50000) for k in range(10001))
print(f"quaternion grid peak at s={s:.5f}: half-lapse gap {gap:.14g}")
signs = [dot(J(h),mul(J(q),axis)) for q,h,_ in tracks(pi)]
assert max(abs(signs[0]-0.5),abs(signs[1]+0.5)) < 1e-15
print(f"terminal post-J right rates: {signs[0]:+.6f}, {signs[1]:+.6f}")
