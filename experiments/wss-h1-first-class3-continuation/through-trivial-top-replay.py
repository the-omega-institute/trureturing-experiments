from itertools import combinations
from math import comb
count=dict(panels=0,odd=0,even=0,defect=0,carry=0)
for p in [7,11,13,17,19,23,31]:
 q=p-1
 for t in [1,2,3]:
  rho=t*q+2;n=(2*t+1)*q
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
  for l in range(q-2):
   c=red([0]*(rho+l)+[p**t])
   assert c[rho+t*q+l]==((-1)**t)%p and not any(c[:rho+t*q+l])
   count['carry']+=1
 for k in range(1,(q-4)//2+1):
  for J in range(1,p):
   assert (-(q-2)*J-J)%p!=0 and ((q-1)*J)%p!=0
   for K in range(p):
    row=[J]*(2*k)+[K,(k+1)*K-k*J]
    l=2*k+1
    assert (sum((-1)**(1+l-a)*comb(1+l,a)*row[l-a] for a in range(l+1))+row[l])%p==0
    def L(i,j):
     l=i+j-1
     return sum((-1)**(i-a)*comb(i,a)*row[l-a] for a in range(min(i,l)+1))%p
    def jac(i,j,k):
     return sum(L(b,c)*L(a,1+b+c) for a,b,c in [(i,j,k),(j,k,i),(k,i,j)])%p
    for i,j,k0 in combinations(range(2*k+2),3):
     if i+j+k0==2*k:
      assert jac(i,j,k0)==0
      count['odd']+=1
     if i+j+k0==2*k+1 and K==J:
      assert jac(i,j,k0)==0
      count['even']+=1
    assert jac(0,1,2*k)==(-(k+1)*(J-K)**2)%p
    assert (J*K+2*k*J*K-(2*k*J+K)*K)%p==(K*(J-K))%p
    count['defect']+=1;count['panels']+=1
print('PASS',count)
