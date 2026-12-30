from math import gcd,isqrt
from json import dumps
A=((0,1,0),(0,0,1),(1,1,1)); Ai=((-1,-1,1),(1,0,0),(0,1,0)); I=((1,0,0),(0,1,0),(0,0,1))
def mul(A,B,m):return tuple(tuple(sum(x*y for x,y in zip(a,b))%m for b in zip(*B))for a in A)
def power(A,n,m):
 r=I
 while n:
  if n&1:r=mul(r,A,m)
  A=mul(A,A,m);n//=2
 return r
def T(n,m):
 B=power(A if n>=0 else Ai,abs(n),m)
 return (B[0][1]+B[0][2])%m
def isprime(p):return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def scalar(s,m):return tuple(tuple(s*(i==j)%m for j in range(3))for i in range(3))
P=[p for p in range(5,10000) if isprime(p) and p!=11]
anchors=[0,-17,-4,-1]; oldundecided=[];oldpos=[];oldneg=[];splits=0;checks=0
expected=[103,163,757,883,907,991,1087,1123,1237,1543,1567,1609,1621,1873,2539,2797,2803,3433,3499,3613,3733,3793,3853,3877,3919,4093,4591,4621,4723,4789,4951,4999,5107,5179,5527,5839,6337,6367,6373,6637,6823,7177,7297,7351,7561,7621,7789,7951,8053,8563,8677,8737,8803,9199,9421,9619,9871]
for p in P:
 roots=[a for a in range(p) if (a*a*a-a*a-a-1)%p==0]
 if len(roots)!=3:continue
 splits+=1
 M=p*p;a,b,c=0,1,1;ts=[];N=None;q=None;sc=None
 for l in range(1,2*(p-1)+1):
  ts.append(a);a,b,c=b,c,(a+b+c)%M
  if a%p==0 and b%p==c%p!=0 and q is None:q=l;sc=b%p
  if a%p==0 and b%p==c%p==1 and N is None:N=l
  if N is not None and l==2*N:break
 assert N and q and N%q==0
 exact=power(A,q,p)
 assert exact==scalar(sc,p) and power(A,N,p)==I
 Z=[l for l in range(N) if ts[l]%p==0];Zq=[l for l in range(q) if ts[l]%p==0]; checks+=N
 chart=[]
 for l in Z:
  assert (ts[l+N]-ts[l])%p==0
  sl=((ts[l+N]-ts[l])//p)%p
  u=None if sl==0 else (l-ts[l]//p*pow(sl,-1,p)*N)%p
  chart.append((l,sl,u))
 intmods={x%p for x in anchors}
 oldnegflag=any(s and u not in intmods for l,s,u in chart)
 oldposflag=all(s and l in {a%N for a in anchors} for l,s,u in chart)
 if oldnegflag:oldneg.append(p);continue
 if oldposflag:oldpos.append(p);continue
 assert N==3*q and sc!=1 and pow(sc,3,p)==1
 sl=[T(a+q,M)//p%p for a in anchors]
 assert all(T(a,p**5)==0 for a in anchors)
 oldundecided.append(dict(p=p,N=N,q=q,scalar=sc,zeros=Zq,slopes=sl))
 if p not in (103,6367):
  assert Zq==sorted({a%q for a in anchors}) and all(sl)
assert [r['p'] for r in oldundecided]==expected
assert splits==201 and len(oldpos)==17 and len(oldneg)==127 and len(oldundecided)==57
print('cohort',dumps(oldundecided))
print('split census',splits,len(oldpos),len(oldneg),len(oldundecided),'modular period checks',checks)
# Independent exact companion computation for exceptional p6367.
p=6367;q=2122;M=p**3;s=769;C=power(A,q,M)
assert C==((178085512863,115702989531,28463730803),(28463730803,206549243666,144166720334),(144166720334,172630451137,92606131137))
D=tuple(tuple(((C[i][j]*pow(s,-1,M)-(i==j))%M)//p for j in range(3))for i in range(3))
D2=mul(D,D,p)
u=(D[0][2]-D[0][1])%p**2;v=(D2[0][2]-D2[0][1])%p
assert u==p*1620 and v==2768
poly=lambda t:(1620*t+1384*t*(t-1))%p
roots=[t for t in range(p) if poly(t)==0]
assert roots==[0,6054]
derivative=(1620+1384*(2*6054-1))%p
assert derivative!=0
center=(-4+q*6054)%p
assert center==4345 and center not in {0,(-1)%p,(-4)%p,(-17)%p,pow(3,-1,p),-5*pow(3,-1,p)%p}
def g(t,k):
 M=p**(k+2);a=T(-4+q*t,M)*pow(s,-t,M)%M
 assert a%p**2==0
 return (a//p**2)%p**k
b=6054;lifts=[b]
for k in range(1,6):
 w=g(b,k+1)
 assert w%p**k==0
 digit=-(w//p**k)*pow(derivative,-1,p)%p
 b+=digit*p**k;assert g(b,k+1)==0;lifts.append(b)
print('exceptional',dumps(dict(p=p,q=q,C=C,scalar=s,linear_after_division=1620,quadratic_difference=2768,roots=roots,derivative=derivative,center_mod_p=center,lifts=lifts)))
print('PASS')
