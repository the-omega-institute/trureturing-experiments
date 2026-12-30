from itertools import product
from math import comb
def ring(p,n):
    q=p-1
    # Phi=p*P+T^q; P constant 1. Invert formal series, then p=-T^q/P.
    P=[comb(p,i+1)//p if i<q else 0 for i in range(n)]
    J=[1]+[0]*(n-1)
    for i in range(1,n):J[i]=-sum(P[j]*J[i-j] for j in range(1,i+1))
    F=[0 if i<q else -J[i-q] for i in range(n)]
    def red(c):
      c=(list(c)+[0]*n)[:n]
      for i in range(n):
        v,c[i]=divmod(c[i],p)
        for j in range(q,n-i):c[i+j]+=v*F[j]
      return tuple(c)
    def mul(a,b):
      return red([sum(a[j]*b[i-j] for j in range(i+1)) for i in range(n)])
    def add(a,b):return red([x+y for x,y in zip(a,b)])
    def pow_(a,k):
      b=red([1])
      while k:
        if k%2:b=mul(a,b)
        a=mul(a,a);k//=2
      return b
    return red,mul,add,pow_
def vp(x,p):
    if not x:return 1000
    v=0
    while x%p==0:v+=1;x//=p
    return v
def primitive(p):
    return next(r for r in range(2,p) if len({pow(r,i,p) for i in range(p-1)})==p-1)
counts=dict(panels=0,ring_elements=0,scalar_cases=0,allowed=0,zero_seeds=0)
for p,limit in [(3,9),(5,6),(7,5)]:
  q=p-1
  # Teich mod p^2, adequate for y^r; sigma depends on r mod p.
  r=next(i for i in range(primitive(p),p*p,p) if pow(i,q,p*p)==1)
  for n in range(2,limit+1):
    L=(n+q-1)//q
    red,mul,add,pow_=ring(p,n)
    one=red([1]);zero=red([0]);pi=red([0,1])
    # sigma pi and twisted tau on C. sigma depends only r mod p.
    g=red([comb(r,i+1) if i+1<=r else 0 for i in range(n)])
    spi=mul(pi,g)
    powers=[pow_(spi,i) for i in range(n)]
    tau_cols=[mul(g,a) for a in powers]
    scalars=[red([a]) for a in range(p**L)]
    def lin(v,cols):
      return red([sum(v[j]*cols[j][i] for j in range(n)) for i in range(n)])
    fixed=[];sigmafixed=[]
    for v in product(range(p),repeat=n):
      if lin(v,tau_cols)==v:fixed.append(v)
      if lin(v,powers)==v:sigmafixed.append(v)
      counts['ring_elements']+=1
    assert set(sigmafixed)==set(scalars)
    Bmap={}
    for B in fixed:Bmap.setdefault(mul(pi,B),[]).append(B)
    # Top seeds, independently through the twisted action.
    S=[v for v in product(range(p),repeat=n) if mul(pi,v)==zero and lin(v,tau_cols)==mul(red([r]),v)]
    assert len(S)==(p if n%q==1 else 1)
    counts['zero_seeds']+=len(S)
    for s in range(1,5):
      m=p**s;H=max(1,(n+1+q-1)//q-s); total=0
      for a in range(1,p**L,p):
        A=red([a]); Aminus=red([a-1])
        # exact geometric sum in ring, repeated doubling
        def powersum(k):
          if not k:return one,zero
          P,N=powersum(k//2);Q=mul(P,P);N=add(N,mul(P,N))
          if k%2:return mul(Q,A),add(N,Q)
          return Q,N
        Am,N=powersum(m)
        rhs=red([-v for v in N])
        Bs=[B for B in Bmap.get(rhs,[]) if mul(Aminus,B)==zero and Am==one]
        expect=(p if n%q==0 else 1) if vp(a-1,p)>=H else 0
        assert len(Bs)==expect,(p,n,s,a,len(Bs),expect)
        total+=len(Bs);counts['scalar_cases']+=1;counts['allowed']+=len(Bs)
      assert total==p**max(0,L-H)*(p if n%q==0 else 1)
      counts['panels']+=1
print('PASS',counts)
