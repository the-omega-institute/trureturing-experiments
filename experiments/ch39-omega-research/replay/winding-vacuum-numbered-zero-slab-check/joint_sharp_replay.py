"""A four-row soft and four-row bare certificate for the shared Wilson action."""
from collections import Counter
from itertools import combinations,product
from math import gcd
from flint import arb, arb_mat, ctx
ctx.prec=150
def box(l,r): return arb(l).union(arb(r))
s=[-arb(523)/50000,box('.1391957638107688','.1391957638107690')]
z=[box('-.010467009612629681966','-.010467009612629681964'),
   box('.139188890304517811017','.139188890304517811020')]
mid=[(a+b)/2 for a,b in zip(s,z)]
delta=[(a-b)/2 for a,b in zip(s,z)]
length=sum(x*x for x in delta).sqrt()
assert length>0
vertices=[v for v in product(range(30),repeat=3) if sum(x*x for x in v)==867]
pole=(17,17,17);soft={(1,5,29),(5,29,1),(29,1,5)}
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(p,a,b):
    return sum(p[i]*(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]) for i in range(3))
def product_unit(p,q):return p[0]*q[0]-3*p[1]*q[1],p[0]*q[1]+p[1]*q[0]
edges={}
for a,b in combinations(vertices,2):
    d=1734-2*dot(a,b)
    if d>804:continue
    A=867+dot(pole,a)+dot(a,b)+dot(b,pole)
    u,v=51*A,-det(pole,a,b)
    if d==200:u,v=-u,-v
    f=1 if dot(pole,a)<dot(pole,b) else -1
    x,y=f*int(d==724),f*int(d==804)
    marked=(a==pole and b in soft) or (b==pole and a in soft)
    edges[a,b]=((u,v),x,y,marked)
    edges[b,a]=((u,-v),-x,-y,marked)
groups=Counter();numfaces=0
for a,b,c in combinations(vertices,3):
    ee=[(a,b),(b,c),(c,a)]
    if any(e not in edges for e in ee):continue
    numfaces+=1
    q=(1,0);x=y=m=0
    for e in ee:
        u,i,j,n=edges[e]
        q=product_unit(q,u);x+=i;y+=j;m+=n
    if not (x or y):continue
    if x<0 or (x==0 and y<0):q=(q[0],-q[1]);x=-x;y=-y
    d=gcd(*q);groups[x,y,q[0]//d,q[1]//d,m]+=1
assert numfaces==529 and len(groups)==32 and sum(groups.values())==96
