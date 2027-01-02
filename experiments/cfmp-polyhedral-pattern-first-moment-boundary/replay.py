"""Exact finite geometry controls accompanying the polyhedral boundary theorem.
The infinite MTP/heat spectral estimate and degree-one argument remain analytic.
"""
from fractions import Fraction as F
from random import Random
from itertools import product
import sympy as S
R=Random(20270103)
# Exact compression Jacobian/area for flow towards infinity (upper half-plane).
flow=0
for _ in range(1000):
    x0=F(R.randrange(-30,30),R.randrange(1,20))
    x1=x0+F(R.randrange(1,30),R.randrange(1,20))
    y0=F(R.randrange(1,30),R.randrange(1,20))
    y1=y0+F(R.randrange(1,30),R.randrange(1,20))
    k=F(R.randrange(2,50),1)
    area=(x1-x0)*(1/y0-1/y1)
    image=(x1-x0)*(1/(k*y0)-1/(k*y1))
    inverse=(x1-x0)*(1/(y0/k)-1/(y1/k))
    assert area>0 and image==area/k and inverse==k*area
    flow+=1
print('horocyclic:',flow,'exact area-compression/inverse panels')
# Hyperbolic divergence and Poincare identity on rational polynomial controls.
x,y=S.symbols('x y',real=True)
def div(A,B): return S.expand(y*y*(S.diff(A/y**2,x)+S.diff(B/y**2,y)))
assert div(0,-y)==1
# Construct polynomial H^1_0 functions on rational rectangles, divisible by y.
# All integrals are exact rational: energy is Euclidean in dimension 2, and
# hyperbolic L2 density f²/y² is polynomial.
def pint(poly,a,b,c,d):
    p=S.Poly(S.expand(poly),x,y)
    return sum(coef*(b**(i+1)-a**(i+1))/(i+1)*(d**(j+1)-c**(j+1))/(j+1)
               for (i,j),coef in p.terms())
heat=0
for _ in range(80):
    a=S.Rational(R.randrange(-3,3),R.randrange(1,5))
    b=a+S.Rational(R.randrange(1,5),R.randrange(1,5))
    c=S.Rational(R.randrange(1,5),R.randrange(1,5))
    d=c+S.Rational(R.randrange(1,5),R.randrange(1,5))
    h=sum(S.Integer(R.randrange(-4,5))*x**i*y**j for i,j in ((0,0),(1,0),(0,1),(1,1),(2,0),(0,2)))
    f=S.expand((x-a)*(b-x)*(y-c)*(d-y)*y*h)
    if f==0:continue
    # div(f² V)=f²+2f grad(f)·V, V=−y ∂_y.
    assert S.expand(div(0,-y*f*f)-f*f+2*f*y*S.diff(f,y))==0
    l2=pint(S.cancel(f*f/y**2),a,b,c,d)
    cross=pint(S.cancel(f*(-y*S.diff(f,y))/y**2),a,b,c,d)
    energy=pint(S.diff(f,x)**2+S.diff(f,y)**2,a,b,c,d)
    assert l2>0 and l2==-2*cross and 4*energy>=l2
    heat+=1
print('heat gap:',heat,'exact product-divergence/integral polynomial panels')
# Local ideal quadrilateral star boundary ray distance, all exact squares.
ideal=0
for _ in range(1500):
    r=F(R.randrange(1,70),R.randrange(1,50))
    s=F(R.randrange(1,70),R.randrange(1,50))
    ce=F(R.randrange(1,99),100) # cos(local lower angle epsilon)∈(0,1)
    cg=F(R.randrange(-100,int(ce*100)+1),100) # cos(gamma)≤cos(epsilon)
    # ray from p=0 through w; dot(v,w)=r*s*cos(gamma), norm(w)^2=s²
    t=max(F(0),r*cg/s)
    distance2=r*r-2*t*r*s*cg+t*t*s*s
    expected=r*r if cg<=0 else r*r*(1-cg*cg)
    assert distance2==expected and distance2>=r*r*(1-ce*ce)
    ideal+=1
print('ideal star:',ideal,'exact local angular ray-distance bounds')
# Exact straightened hull signed-covering on rational polygon. Keep boundary
# fixed, deliberately move interior vertices far enough to fold some triangles.
def ori(a,b,c): return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def bary(ps):
    n=len(ps); return tuple(sum(p[k] for p in ps)/n for k in range(2))
def convex_point(boundary):
    w=[F(R.randrange(1,8)) for _ in boundary]; s=sum(w)
    return tuple(sum(a*p[k] for a,p in zip(w,boundary))/s for k in range(2))
def inside_convex(p,B):
    return all(ori(B[i],B[(i+1)%len(B)],p)>0 for i in range(len(B)))
def signed_cover(p,T):
    a,b,c=T; sg=ori(a,b,c)
    if sg==0:return 0
    q=[ori(a,b,p),ori(b,c,p),ori(c,a,p)]
    if sg>0 and all(t>0 for t in q):return 1
    if sg<0 and all(t<0 for t in q):return -1
    return 0
def on_triangle_edge_line(p,T):
    a,b,c=T; return 0 in (ori(a,b,p),ori(b,c,p),ori(c,a,p))
panels=folds=queries=0
for n in range(4,11):
    for _ in range(5):
        B=[(F(i),F(i*i)) for i in range(n)]
        pts=B+[bary(B)]; faces=[(i,(i+1)%n,n) for i in range(n)]
        for _ in range(8):
            f=faces.pop(R.randrange(len(faces))); v=len(pts)
            pts.append(bary([pts[i] for i in f])); a,b,c=f
            faces.extend([(a,b,v),(b,c,v),(c,a,v)])
        assert all(ori(*(pts[i] for i in f))>0 for f in faces)
        moved=B+[convex_point(B) for _ in range(n,len(pts))]
        T=[tuple(moved[i] for i in f) for f in faces]
        folds+=sum(ori(*t)<0 for t in T)
        for _ in range(70):
            p=convex_point(B); assert inside_convex(p,B)
            if any(on_triangle_edge_line(p,t) for t in T):continue
            cnt=sum(signed_cover(p,t) for t in T)
            assert cnt==1; queries+=1
        panels+=1
assert folds>0
print('straightening:',panels,'rational polygon panels;',folds,'orientation-reversed image triangles;',queries,'exact degree-one covering controls')
