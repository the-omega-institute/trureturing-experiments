from collections import Counter,defaultdict
from fractions import Fraction as Q
from math import gcd

def mul(x,y,m):
    a,b=x;c,d=y
    return ((a*c+b*d)%m,(a*d+b*c+b*d)%m)
def pw(x,n,m):
    y=(1,0)
    while n:
        if n&1:y=mul(y,x,m)
        x=mul(x,x,m);n//=2
    return y
def fib(n):
    a,b=0,1
    for _ in range(n):a,b=b,a+b
    return a
def val(x,p):
    if x==0:return 10**6
    k=0
    while x%p==0:x//=p;k+=1
    return k
def rank(p):
    a,b=1,1;r=1
    while a%p:a,b=b,(a+b)%p;r+=1
    return r
def params(p,a):
    if p==2:return 3,3+a,2*(3+a)
    if p==5:return 1,a,1+2*a
    alpha=rank(p)
    d=val(fib(alpha),p)+a
    return alpha//gcd(alpha,2),d,2*d
def Lval(p,a,r,d,j):
    if p==5:return a+val(j,5)
    if j%r:return 0
    return d+val(j//r,p)
def P(p,n):
    if not n:return Q(1)
    if p==2:return Q(n,2**n)
    return Q(1,p**n)*(1+n*(1-Q(1,p)))
def law(p,a,r,d,e,s):
    h=max(0,s-d);n=max(0,s-e)
    if p==5:return P(5,n)
    if p==2:return (4*Q(1,2**h)+P(2,n))/9
    c=1+(r%2==0)
    return (2*(r-c)*Q(1,p**h)+c*P(p,n))/(r*r)
def orbit(p,a,r,d,s):
    m=p**s;h=max(0,s-d)
    L=r*p**h
    g=pw((2,3),p**a,m)
    Fstep=fib(2*p**a)%m;Fprev=fib(2*p**a-1)%m;Fnext=(Fstep+Fprev)%m
    F0,F1=0,1
    u=(1,0);ts=[]
    for k in range(L):
        t=(2*u[0]+u[1]-2)%m
        assert t==5*F0*F0%m
        ts.append(t);u=mul(u,g,m)
        assert (u==(1,0))==(k==L-1)
        F0,F1=(Fprev*F0+Fstep*F1)%m,(Fstep*F0+Fnext*F1)%m
    return ts

stats=Counter()
for p in [2,3,5,7,11,13,17,19,23,29,31]:
 for a in range(4):
    r,d,e=params(p,a)
    max_s=15 if p==2 else (9 if p==5 else 7)
    for s in range(1,max_s+1):
        if r*p**max(0,s+1-d)>120000:break
        low=orbit(p,a,r,d,s);high=orbit(p,a,r,d,s+1)
        m=p**s;M=p**(s+1)
        lc,hc=Counter(low),Counter(high)
        assert law(p,a,r,d,e,s)==Q(sum(c*c for c in lc.values()),len(low)**2)
        assert law(p,a,r,d,e,s+1)==Q(sum(c*c for c in hc.values()),len(high)**2)
        assert law(p,a,r,d,e,s)>=law(p,a,r,d,e,s+1)>0
        stats['literal_powers']+=len(low)+len(high);stats['law_checks']+=3
        stats['panels']+=1
        # Exact all-parent child mass rule using independent actual high histogram.
        parent=defaultdict(Counter)
        for t,c in hc.items():parent[t%m][t]=c
        assert set(parent)==set(lc)
        for t,child in parent.items():
            n0=sum(child.values())
            assert Q(n0,len(high))==Q(lc[t],len(low))
            masses=sorted(Q(c,n0) for c in child.values())
            central=None
            if p==2 and t%2==0:central=0
            if p==5:central=0
            if p not in (2,5):
                if t%p==0:central=0
                elif r%2==0 and t%p==(-4)%p:central=-4
            if central is None:
                expected=[Q(1)] if s<d else [Q(1,p)]*p
            elif t==central%m:
                n=s-e
                if n<0 or n%2:expected=[Q(1)]
                elif p==2:expected=[Q(1,2),Q(1,2)]
                else:expected=[Q(1,p)]+[Q(2,p)]*((p-1)//2)
                assert Q(child[central%M],n0)==(Q(1) if len(expected)==1 else Q(1,p))
                stats['center_checks']+=1
            else:
                v=val((t-central)%m,p);q=s-v
                assert v>=e and (v-e)%2==0
                expected=[Q(1)] if p==2 and q<=2 else [Q(1,p)]*p
                if p==2 and q<=2:stats['dyadic_delay_checks']+=1
            assert masses==expected,(p,a,s,t,masses,expected)
            stats['parent_checks']+=1
        # Exact all ordered exponent pairs up to moderate size:
        # compare saturated two-point valuations with literal trace gaps.
        if len(low)<=360:
            same=0
            for k,t in enumerate(low):
                for l,u in enumerate(low):
                    v=min(s,val((t-u)%m,p))
                    pred=min(s,Lval(p,a,r,d,k-l)+Lval(p,a,r,d,k+l)+(p==5))
                    assert v==pred,(p,a,s,k,l,v,pred)
                    same+=v==s;stats['pair_checks']+=1
            assert Q(same,len(low)**2)==law(p,a,r,d,e,s)
            stats['pair_panels']+=1
print(dict(stats))
