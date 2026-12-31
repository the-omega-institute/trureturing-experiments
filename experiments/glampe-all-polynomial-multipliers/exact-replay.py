from math import isqrt, gcd
from fractions import Fraction as F
from itertools import product
def seq(a,b,r,s,N):
    g=[a,b]
    for n in range(2,N+1):g.append(r*g[-1]+s*g[-2])
    return g[:N+1]
def classify(a,b,r,s,k):
    assert (a or b) and r and s and k>=1
    if k==1 or (a!=0 and b*b==r*a*b+s*a*a):return True,"geo"
    D=r*r+4*s
    if D==0:return abs(r)==2,"repeat"
    if 1-r-s==0 or 1+r-s==0:return True,"unit-root"
    if D>0 and abs(s)==1:return (2*b==r*a or (a==0 and k%2==1)),"reciprocal"
    if D<0 and r*r%(-s)==0 and r*r//(-s) in (1,2,3):
        q={1:3,2:4,3:6}[r*r//(-s)]; L=2*q
        g=seq(a,b,r,s,L*k)
        if s==-1:
            vals={}
            for n in (0,2,4):
                if g[n] in vals and vals[g[n]]!=g[k*n]:return False,"periodic"
                vals[g[n]]=g[k*n]
            return True,"periodic"
        cc=[]
        for p in (0,1):
            n0=next(n for n in range(p,L,2) if g[n])
            c=F(g[k*n0],g[n0]**k);cc.append(c)
            if any(g[k*n]!=c*g[n]**k for n in range(p,L,2)):return False,"torsion"
        return cc[0] in (cc[1],-cc[1]),"torsion"
    return False,"nondegenerate"
def rank(rows,cols):
    piv={}
    for row in rows:
        w=list(row[:cols])
        while True:
            i=next((i for i,v in enumerate(w) if v),None)
            if i is None:break
            if i not in piv:
                d=0
                for x in w:d=gcd(d,x)
                piv[i]=[x//d for x in w];break
            v=piv[i]; u=w[i]; t=v[i]
            w=[t*x-u*y for x,y in zip(w,v)]
            d=0
            for x in w:d=gcd(d,x)
            if d:w=[x//d for x in w]
    return len(piv)
def direct(a,b,r,s,k):
    # Difference is exponential-polynomial satisfying constant recurrence
    # of order <= 2*sum_{j=0}^k(j+1)+4.
    N=(k+1)*(k+2)+4
    g=seq(a,b,r,s,N*k)
    for mask in range(1<<(k+1)):
        rows=[[((-1)**(n*((mask>>i)&1)))*g[n]**i for i in range(k+1)]+[g[k*n]] for n in range(N)]
        if rank(rows,k+1)==rank(rows,k+2):return True
    return False
params=[(1,1),(2,1),(1,-1),(-1,-1),(2,-1),(-2,-1),(4,-4),(-4,-4),(2,-4),(-2,-4),(2,-2),(3,-3),(3,-9),(4,-8),(6,-12),(5,-25),(4,5),(2,3),(1,6),(3,-2),(5,-6),(-3,-2),(1,2),(-1,2),(1,-2),(-2,-3),(4,-2),(5,2)]
seeds=[(1,0),(0,1),(2,1),(1,1),(1,-1),(2,3),(3,2),(-1,2),(-2,-1)]
checks=0;cats={};yes=0
for j,(r,s) in enumerate(params):
    for a,b in seeds:
        for k in (2,3,4,5):
            v,tag=classify(a,b,r,s,k)
            if j%3!=0 and k>=4:continue # exact finite system audit sample
            d=direct(a,b,r,s,k)
            assert d==v,(a,b,r,s,k,tag,v,d)
            checks+=1;yes+=v;cats[tag]=cats.get(tag,0)+1
for t in range(-8,9):
    if abs(t)<2:continue
    for k in range(1,61):
        v,_=classify(1,0,t,-t*t,k)
        assert v==(k%6==1)
print("PASS",checks,"exact linear mask controls",yes,"admitted",cats,"protected-specialization",14*60)
