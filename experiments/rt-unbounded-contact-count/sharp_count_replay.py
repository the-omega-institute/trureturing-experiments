#!/usr/bin/env python3
"""Exact rational Mobius-box certificate for sharp binomial contact count."""
from fractions import Fraction as F
def mm(A,B):
 return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
count=boxes=signs=0
for N in range(3,51):
 R=100*N*N;t=1-F(1,100*N*R**(N-1));W=[F(1,R**i) for i in range(N)]
 q=F(1,5*N)
 rho2=lambda i,j: W[max(i,j)]/(W[min(i,j)]*t*t)
 cycles={tuple(sorted((i,(i+1)%N))) for i in range(N)}
 assert len(cycles)==N
 d=[F(1)]*N
 for i in range(N):
  for j in range(i+1,N):
   s=rho2(i,j)
   assert 0<s<=q*q
   if (i,j) not in cycles:
    d[i]-=q;d[j]-=s/q
    assert 0<s/q<=q
    count+=1
 assert all(F(4,5)<v<=1 for v in d)
 low=[v/2 for v in d];high=d
 s=[rho2((i-1)%N,i) for i in range(N)]
 for i in range(N):
  L=low[(i-1)%N];U=high[(i-1)%N]
  assert low[i]<d[i]-s[i]/L<=d[i]-s[i]/U<high[i]
  assert s[i]/(L*L)<F(1,4*N*N)
  boxes+=1
 # Exact linear-fractional composition maps the a0 box into itself.
 P=[[F(1),F(0)],[F(0),F(1)]]
 for i in list(range(1,N))+[0]:
  P=mm([[d[i],-s[i]],[F(1),F(0)]],P)
 A,B=P[0];C,D=P[1]
 for x in [low[0],high[0]]:
  y=x
  for i in list(range(1,N))+[0]:y=d[i]-s[i]/y
  assert C*x+D>0 and y==(A*x+B)/(C*x+D)
  poly=C*x*x+(D-A)*x-B
  assert (x-y)*(C*x+D)==poly
  assert poly<0 if x==low[0] else poly>0
  signs+=1
 assert count>=0 and len(cycles)+N*(N-3)//2==N*(N-1)//2
print('PASS',N-2,'profiles',count,'noncycle factors',boxes,'fixed-point boxes',signs,'exact rational quadratic endpoint signs')
