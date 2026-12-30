from math import comb
counts=dict(panels=0,carry=0,jacobi=0,nonzero=0)
for p in [7,11,13,17,19]:
 q=p-1
 for h in range(1,q-2,2):
  for t in range(1,5):
   rho=t*q+h+1;n=rho+t*q+2
   # Current class3 not assumed cyclotomic: compute ONLY previous ring length n-1.
   N=n-1
   P=[comb(p,i+1)//p if i<q else 0 for i in range(N)]
   U=[1]+[0]*(N-1)
   for i in range(1,N):U[i]=-sum(P[j]*U[i-j] for j in range(1,i+1))
   F=[0 if i<q else -U[i-q] for i in range(N)]
   def red(v):
    a=(list(v)+[0]*N)[:N]
    for i in range(N):
     d,a[i]=divmod(a[i],p)
     if d:
      for j in range(q,N-i):a[i+j]+=d*F[j]
    return tuple(a)
   def powerT(i):return red([0]*i+[1])
   def mul(x,y):return red([sum(x[j]*y[i-j] for j in range(i+1)) for i in range(N)])
   X=red([1]);PP=red(P)
   for _ in range(t):X=mul(X,PP)
   v=mul(powerT(h+1),red([(-1)**t*a for a in X]))
   assert red([p**t*a for a in v])==powerT(rho)
   assert v[h+1]==(-1)**t%p
   pW=red([p**t*a for a in powerT(rho)])
   assert pW==red([0]*(N-1)+[(-1)**t])
   assert red([p**t*a for a in powerT(rho+1)])==red([0])
   counts['carry']+=1
   for J in range(1,p):
    K=J*(h+1)*pow(2,-1,p)%p
    assert K!=0
    # Current T maps preceding final line to new top, not assumed current ring.
    outer=(-1)**t*J*(h+1)*pow(2,-1,p)*(-1)**t%p
    assert outer==K
    if h>=3:
     # [Tb,T^(h-1)b] leading -J; the other two outer arguments lie in TC.
     Jac=(-J)*outer%p
     assert Jac!=0
     counts['nonzero']+=1
    else:
     # h=1: alternating leading B(b,Tb) and outer functional on b.
     # Exact trilinear alternating product is zero in two dimensions.
     for a,b,c in [(0,1,0),(1,0,1),(0,0,1),(1,1,0)]:
      f=lambda i:int(i==0)
      B=lambda i,j:J*(int(i==0 and j==1)-int(i==1 and j==0))
      assert (f(a)*B(b,c)+f(b)*B(c,a)+f(c)*B(a,b))%p==0
    counts['jacobi']+=1
   counts['panels']+=1
print('PASS',counts)
