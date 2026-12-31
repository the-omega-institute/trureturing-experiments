from fractions import Fraction
from itertools import product
def seq(a,b,r,s,N):
    g=[a,b]
    for n in range(2,N+1):
        g.append(r*g[-1]+s*g[-2])
    return g
def finite(k,q,C,g):
    L=2*q
    if C==1:
        vals={}
        for n in (0,2,4):
            if g[n] in vals and vals[g[n]]!=g[k*n]:return False
            vals[g[n]]=g[k*n]
        return True
    cc=[]
    for p in (0,1):
        j=next(i for i in range(p,L,2) if g[i])
        c=Fraction(g[k*j],g[j]**k)
        cc.append(c)
        if any(g[k*i]!=c*g[i]**k for i in range(p,L,2)):return False
    return cc[0] in (cc[1],-cc[1])
def symbolic(a,b,r,C,q,k):
    if C==1:return k%3!=2 or (b!=2*r*a and b!=-r*a)
    if k==1:return True
    if q in (4,6):return a==0 and k%q==0
    assert q==3 and C==r*r
    if a==0:return k%2==1 or k%3==0
    if b==0 or b==r*a:return k%6==1
    return False
checks=0; admitted=0; counts={}
for r,C in [(1,1),(-1,1),(2,4),(-2,4),(3,9),(-3,9),(7,49),(-7,49),(2,2),(-2,2),(4,8),(-4,8),(3,3),(-3,3),(6,12),(-6,12)]:
    q={1:3,2:4,3:6}[r*r//C];L=2*q;cc=0;yy=0
    for a,b in product(range(-6,7),repeat=2):
        if not(a or b):continue
        g=seq(a,b,r,-C,60*L)
        for k in range(1,61):
            v=symbolic(a,b,r,C,q,k)
            assert v==finite(k,q,C,g),(a,b,r,C,q,k,v)
            cc+=1;yy+=v
            # On a few full blocks, check exact monomial and zero cases too.
            if v and C>1 and k>=2:
                online=lambda n:g[n]**k
                n0=next(i for i in range(0,L,2) if g[i])
                n1=next(i for i in range(1,L,2) if g[i])
                cs=[Fraction(g[k*n0],online(n0)),Fraction(g[k*n1],online(n1))]
                for j in range(L):assert g[k*j]==cs[j%2]*online(j)
        assert g[L]==C**q*a and g[L+1]==C**q*b
    counts[(r,C)]=(cc,yy);checks+=cc;admitted+=yy
print("PASS exact finite classifier vs symbolic:",checks,"admitted:",admitted)
print(counts)
