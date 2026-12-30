from math import comb
from itertools import combinations
count=dict(panels=0,carries=0,triples=0)
for p in [7,11,13,17]:
 q=p-1
 for t in [1,2,3]:
  rho=t*q+2;n=2*t*q+6
  P=[comb(p,i+1)//p if i<q else 0 for i in range(n)]
  inv=[1]+[0]*(n-1)
  for i in range(1,n):inv[i]=-sum(P[j]*inv[i-j] for j in range(1,i+1))
  F=[0 if i<q else -inv[i-q] for i in range(n)]
  def red(v):
   c=(list(v)+[0]*n)[:n]
   for i in range(n):
    a,c[i]=divmod(c[i],p)
    if a:
     for j in range(q,n-i):c[i+j]+=a*F[j]
   return c
  for j in range(4):
   c=red([0]*(rho+j)+[p**t])
   assert c[rho+t*q+j]==((-1)**t)%p and not any(c[:rho+t*q+j])
   count['carries']+=1
  for J in range(1,p):
   for K in range(p):
    Ks={0:J,1:J,2:K,3:(2*K-J)%p}
    def lead(i,j):
     l=i+j-1
     if l<0 or l>3:return 0
     return sum((-1)**(i-a)*comb(i,a)*Ks[l-a] for a in range(min(i,l)+1))%p
    for i,j,k in combinations(range(q),3):
     z=0
     for a,b,c in [(i,j,k),(j,k,i),(k,i,j)]:
      s=b+c-1
      # p^t divided preimage of pi^(rho+s) starts at pi^(2+s).
      if a+2+s-1==3:z+=lead(b,c)*lead(a,2+s)
     want= -2*(K-J)**2 if (i,j,k)==(0,1,2) else 0
     assert (z-want)%p==0
     count['triples']+=1
    count['panels']+=1
print('PASS',count)
