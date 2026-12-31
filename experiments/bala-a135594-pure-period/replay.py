from math import comb,gcd,isqrt
def secants(N):
    E=[1]
    for n in range(1,N+1):
        E.append(-sum((-1)**j*comb(2*n,2*j)*E[n-j] for j in range(1,n+1)))
    return E
def source(N):
    E=secants(N);a=[]
    for n in range(N+1):
        num=sum((-1)**(n-i)*comb(n,i)*E[i] for i in range(n+1))
        assert num%2**n==0
        a.append(num//2**n)
    return a
def T_values(N,mod=None):
    p=[1];a=[1]
    for n in range(1,N+1):
        q=[0]*(len(p)+1)
        for m,x in enumerate(p):
            if m:q[m-1]+=m*(2*m-1)*x
            q[m]+=2*m*(2*m+1)*x
            q[m+1]+=(m+1)*(2*m+1)*x
        p=[x%mod for x in q] if mod else q
        a.append(p[0])
    return a
def lam(j):return -((2*j+1)**2+1)//2
def mode(n,q):return sum((-1)**j*pow(lam(j),n,q) for j in range(q))%q
def phi(q):return sum(gcd(j,q)==1 for j in range(1,q+1))
def factor(q):
    f={}
    p=2
    while p*p<=q:
        while q%p==0:f[p]=f.get(p,0)+1;q//=p
        p+=1
    if q>1:f[q]=1
    return f
def bad(q):return any(p%4==1 and r>=2 for p,r in factor(q).items())
a=source(80);assert a==T_values(80) and a[:6]==[1,0,1,6,73,1380]
assert a[21]==4795850293421766287309338534240208820 and a[21]%25==20
mchecks=0; primechecks=0; powerchecks=0; mixed=0
for q in range(3,132,2):
    for n in range(0,81):assert mode(n,q)==a[n]%q;mchecks+=1
    N=max(factor(q).values());P=phi(q)
    for n in range(N,N+20):assert mode(n+P,q)==mode(n,q);mchecks+=1
for p in range(5,300,4):
    if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
    r=next(j for j in range(p) if ((2*j+1)**2+1)%p==0)
    x=2*r+1-p;Q=p*p
    expected=((-1)**r*(-(x*x+1)))%Q
    val=sum((-1)**j*lam(j) for j in range(Q) if lam(j)%p==0)%Q
    assert 0<expected<Q and val==expected
    assert (mode(1+p*(p-1),Q)-mode(1,Q))%Q==(-expected)%Q
    primechecks+=1
for k in range(1,11):
    q=2**k;h=q//2
    v=T_values(q+40,q)
    for n in range(1,41):assert v[n+q]==v[n];powerchecks+=1
    assert (v[1+h]-v[1])%q==h
for q in range(3,161):
    if q&(q-1)==0:continue
    P=phi(q);N=max(factor(q).values());v=T_values(P+N+30,q)
    for n in range(N,N+30):assert v[n+P]==v[n];mixed+=1
    assert (v[1+P]!=v[1])==bad(q)
    if not bad(q):
        for n in range(1,31):assert v[n+P]==v[n];mixed+=1
print("PASS exact source/T",len(a),"odd modes",mchecks,"all bad prime-square families",primechecks,"power2 controls",powerchecks,"mixed controls",mixed,"a(21)",a[21])
