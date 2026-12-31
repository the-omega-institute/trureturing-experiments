from math import gcd,lcm,prod,factorial
from itertools import product
from collections import Counter

def primes_of(n):
    n=abs(n); out=[]; p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.append(n)
    return out

def seq(a,b,u,v,n,mod=None):
    # Matrix powering on (u_0,u_1) row-free, valid for singular mod p as well.
    def mm(A,B):
        C=tuple(sum(A[2*i+k]*B[2*k+j] for k in range(2)) for i in range(2) for j in range(2))
        return C if mod is None else tuple(x%mod for x in C)
    R=(1,0,0,1); A=(0,1,b,a)
    while n:
        if n%2:R=mm(R,A)
        A=mm(A,A);n//=2
    ans=R[0]*u+R[1]*v
    return ans if mod is None else ans%mod

def period(a,b,u,v,p):
    x=(u%p,v%p); seen={};n=0
    while x not in seen:
        seen[x]=n;n+=1
        x=(x[1],(a*x[1]+b*x[0])%p)
    return seen[x],n-seen[x]

def val(n,kind,c,s):
    if kind==0:return c*prod(n+s+i for i in range(2))
    if kind==1:return c*prod(n+s+i for i in range(3))//6
    if kind==2:return c*prod(n+s+i for i in range(4))//24
    if kind==3:return c*(2*n+s)*(3*n+1)
    return c*n+c*s

def content(fun,deg):
    d=0
    for m in range(deg+1):d=gcd(d,fun(m))
    return abs(d)

C=Counter(); maxM=0; maxd=0
for a,b,u,v in product(range(-2,4),[-3,-2,-1,1,2,3],range(3),range(3)):
    if u==v==0:continue
    # Skip degenerate discriminant regimes? Not needed, finite arithmetic lemma
    # holds for every order-two recurrence, including degenerate and singular mod p.
    for kind,c,s in product(range(5),[1,2,3,6],[-1,0,1]):
        degree=[2,3,4,2,1][kind]
        G=lambda n:val(n,kind,c,s)
        n0=next((n for n in range(2,13) if G(n)!=0 and gcd(seq(a,b,u,v,n),G(n))==1),None)
        if n0 is None:continue
        ps=primes_of(G(n0)); M=1
        for p in ps:
            pre,per=period(a,b,u,v,p)
            assert pre<=2 and pre<=n0
            if b%p==0:C['singular_prime_periods']+=1
            C['prime_periods']+=1
            M=lcm(M,per)
        H=lambda m:G(n0+M*m)
        d=content(H,degree)
        assert d>0 and G(n0)%d==0
        if d>1:C['nontrivial_contents']+=1
        if d>content(G,degree):C['enlarged_contents']+=1
        assert content(lambda m:H(m)//d,degree)==1
        C['anchors']+=1
        maxM=max(maxM,M);maxd=max(maxd,d)
        for m in range(16):
            assert H(m)%d==0
            assert all(seq(a,b,u,v,n0+M*m,p)!=0 for p in ps)
            g=abs(H(m)); h=g//d
            # Avoid full recurrence integers: use exactly its residue modulo g.
            if g:
                f=seq(a,b,u,v,n0+M*m,g)
                assert gcd(f,g)==gcd(f,h)
                C['gcd_equivalences']+=1
            C['content_and_period_checks']+=1
print(dict(sorted(C.items())), 'max_M',maxM,'max_content',maxd)
assert C['nontrivial_contents']>1000 and C['enlarged_contents']>100 and C['singular_prime_periods']>100
