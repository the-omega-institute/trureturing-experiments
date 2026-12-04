from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
def mul(a,b):
    w,x,y,z=a; W,X,Y,Z=b
    return (w*W-x*X-y*Y-z*Z,w*X+x*W+y*Z-z*Y,w*Y-x*Z+y*W+z*X,w*Z+x*Y-y*X+z*W)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def ray(q):
    s=next(x for x in q if x)
    return tuple(F(x,s) for x in q)
def k(q,s):return F(dot(q,s)**2,dot(q,q)*dot(s,s))
axes=[tuple(int(i==j) for i in range(4)) for j in range(4)]
rotors=[(1,)+s for s in product((-1,1),repeat=3)]
rays=axes+rotors
count=Counter()
for a,b in product(rotors,repeat=2):
    raw=mul(a,(b[0],-b[1],-b[2],-b[3]))
    assert all(2*x%4==0 for x in raw)
    count[ray(tuple(2*x//4 for x in raw))]+=1
assert count==Counter({ray(s):8 if s in axes else 4 for s in rays})
checks=[(1,0,0,0),(2,1,0,0),(1,3,-2,7),(1,1,1,1),(0,-1,4,3),(0,0,0,1)]
for u,v in product(checks,repeat=2):
    squares=[(k(u,s)-k(v,s))**2 for s in rays]
    sine_squared=1-k(u,v)
    assert sum(squares)/12==sine_squared/6
    assert sum(count[ray(s)]*d for s,d in zip(rays,squares))/64==(2*sine_squared+sum(squares[:4]))/16
print("64 integral gate preparations and 36 exact squared-distance pairs verified")
