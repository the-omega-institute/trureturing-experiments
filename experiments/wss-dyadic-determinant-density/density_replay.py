from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
T=Q(2,3); R=Q(79,6); r=Q(7,32); N=5; cap=Q(221,500)
scales=[r**j for j in range(N)]; norm=sum(scales)
def trap(f,xs):
    return sum((b-a)*(f(a)+f(b))/2 for a,b in zip(xs,xs[1:]))
def affine_cross(f,a,b):
    fa,fb=f(a),f(b)
    if fa*fb<0:return a+(b-a)*(-fa)/(fb-fa)
@lru_cache(None)
def h_b(x):
    h=[];b=[]
    for u,v,t in [(Q(1,3),Q(1,10),Q(1,15)),(Q(1,5),Q(1,6),Q(2,15))]:
        o=min(T,u*x);e=min(1-T,v*x)
        h.append(max(Q(0),2*(o+e)-1-t*x))
        b.append(max(Q(0),2*max(o,e)-1-t*x))
    return sum(h)/2,sum(b)/2
def q(x):
    h,b=h_b(x);return h-b
# Determine every direct formula crossing. q and b are zero beyond 15.
X={Q(0),Q(15)}
for u,v,t in [(Q(1,3),Q(1,10),Q(1,15)),(Q(1,5),Q(1,6),Q(2,15))]:
    o=lambda x:min(T,u*x)
    e=lambda x:min(1-T,v*x)
    base=sorted({Q(0),Q(15),T/u,(1-T)/v})
    X.update(base)
    for a,b in zip(base,base[1:]):
        for f in [lambda x:o(x)-e(x),
                  lambda x:2*(o(x)+e(x))-1-t*x,
                  lambda x:2*o(x)-1-t*x,
                  lambda x:2*e(x)-1-t*x]:
            z=affine_cross(f,a,b)
            if z is not None:X.add(z)
X=sorted(X)
def check_affine(f,xs):
    count=0
    for a,b in zip(xs,xs[1:]):
        fa,fb=f(a),f(b)
        for k in [1,2,3]:
            x=a+(b-a)*Q(k,4)
            assert f(x)==fa+(fb-fa)*Q(k,4)
            count+=1
    return count
checks=check_affine(q,X)+check_affine(lambda x:h_b(x)[1],X)
B=trap(lambda x:h_b(x)[1],X)
M=max(5*T,10*(1-T))
lines=[[(0,Q(2)*T),(Q(2,3),0),(1,-2*(1-T)),(2,-2*T),(0,0)],
       [(0,Q(2)*(1-T)),(Q(1,5),0),(1,-2*T),(0,0)],
       [(0,Q(2)*T),(Q(2,5),0),(1,-2*(1-T)),(2,-2*T),(0,0)],
       [(0,Q(2)*(1-T)),(Q(1,3),0),(1,-2*T),(0,0)]]
def g(x):
    return 2-sum(max(Q(0),min(m*x+c for m,c in ll[:-1])) for ll in lines)/2
GX={Q(0),M}
for ll in lines:
    for (a,b),(c,d) in combinations(ll,2):
        if a!=c:
            z=Q(d-b,a-c)
            if 0<z<M:GX.add(z)
GX=sorted(GX)
checks+=check_affine(g,GX)
G=trap(g,GX)
@lru_cache(None)
def mix(x):
    return sum(q(x/s) for s in scales)/norm
Z=sorted({Q(0),R}|{s*x for s in scales for x in X if 0<s*x<R})
checks+=check_affine(mix,Z)
# Running maximum on an affine piece equals max(previous maximum,current affine value).
fknots=set(Z);old=Q(0)
for a,b in zip(Z,Z[1:]):
    y,z=mix(a),mix(b)
    old=max(old,y)
    for threshold in [old,cap]:
        root=affine_cross(lambda x:mix(x)-threshold,a,b)
        if root is not None:fknots.add(root)
    old=max(old,z)
fknots=sorted(fknots)
@lru_cache(None)
def f(x):
    return min(cap,max([mix(x)]+[mix(z) for z in Z if z<=x]))
checks+=check_affine(f,fknots)
HX=set(fknots)
for a,b in zip(fknots,fknots[1:]):
    root=affine_cross(lambda x:f(x)-mix(x),a,b)
    if root is not None:HX.add(root)
HX=sorted(HX)
mn=lambda x:min(f(x),mix(x))
checks+=check_affine(mn,HX)
F=trap(f,fknots);H=trap(mn,HX)
lowerlog=sum(Q(2,(2*j+1)*3**(2*j+1)) for j in range(4))
assert lowerlog>Q(693,1000)
C2=4*(1-T)**2*Q(693,1000)
lam=(H+B-G+C2)/F
assert G==Q(89,27) and B==Q(1,6)
assert H==Q(9349587257449726788845537,2708100635659264327680000)
assert F==Q(51485538080269332999073,8850002077317857280000)
assert lam==Q(1708330263854712213290977,15754574652562415897716338)
assert lam>Q(271,2500) # 0.1084
assert all(f(a)<=f(b) for a,b in zip(fknots,fknots[1:]))
for k in range(1,12):
    L=3*32**4*k
    for s in scales:
        assert (s*L).denominator==1 and int(s*L)%3==0
full=sorted({Q(0),Q(15)}|{s*x for s in scales for x in X})
assert trap(mix,full)==trap(q,X)
print('G',G,'B',B,'C2',C2,'H',H,'F',F,'lambda',lam)
print('affine quarter checks',checks,'mixed knots',len(Z),'test knots',len(fknots),'minimum knots',len(HX),'legal scale rows',55)
