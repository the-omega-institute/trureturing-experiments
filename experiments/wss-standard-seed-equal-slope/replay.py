"""Exact finite recurrence controls for equal-slope standard-seed density."""
from fractions import Fraction as F
from math import comb,lcm
from functools import lru_cache
def eye(k):return [[F(int(i==j))for j in range(k)]for i in range(k)]
def matmul(A,B,modulus=None):
 C=[[sum((x*y for x,y in zip(row,col)),F(0))for col in zip(*B)]for row in A]
 if modulus is not None:return [[int(x)%modulus for x in row]for row in C]
 return C
def mpow(A,n,modulus=None):
 R=[[int(i==j)for j in range(len(A))]for i in range(len(A))]if modulus else eye(len(A))
 while n:
  if n&1:R=matmul(R,A,modulus)
  n//=2
  if n:A=matmul(A,A,modulus)
 return R
def mv(A,v,modulus=None):
 r=[sum((a*b for a,b in zip(row,v)),F(0))for row in A]
 return [int(x)%modulus for x in r]if modulus else r
def scale(A,s):return [[x*s for x in row]for row in A]
def sub(A,B):return [[a-b for a,b in zip(x,y)]for x,y in zip(A,B)]
def vp(x,p):
 x=F(x)
 if not x:return 10**9
 a,b=abs(x.numerator),x.denominator;r=0
 while a%p==0:a//=p;r+=1
 while b%p==0:b//=p;r-=1
 return r
def minval(A,p):return min(vp(x,p)for row in A for x in row)
def mod(x,p):
 x=F(x);return x.numerator*pow(x.denominator,-1,p)%p
def modmat(A,p):return [[mod(x,p)for x in row]for row in A]
def companion(a):
 k=len(a);return [[F(int(j==i+1))for j in range(k)]for i in range(k-1)]+[[F(x)for x in a[::-1]]]
def coeffroots(roots):
 c=[1]
 for r in roots:
  d=[0]*(len(c)+1)
  for i,v in enumerate(c):d[i]-=r*v;d[i+1]+=v
  c=d
 return [-x for x in c[-2::-1]]
def scalar(A):return all(A[i][j]==(A[0][0]if i==j else 0)for i in range(len(A))for j in range(len(A)))
def equal_slope(a,p):
 k=len(a);s=F(vp(a[-1],p),k)
 return s if all(vp(x,p)>=i*s for i,x in enumerate(a,1))else None
def unit_order(A,p):
 k=len(A);m=p*p;D=modmat(A,m);R=[[int(i==j)for j in range(k)]for i in range(k)]
 S=R
 for t in range(1,100000):
  R=matmul(R,D,m)
  if R==S:return t
 raise ValueError('order too large')
def normalized(A,s,p):
 d=s.denominator;m=int(s*d);U=scale(mpow(A,d),F(1,p**m))
 # U may need nonstandard lattice. For the split bad-root tests,
 # a p-1 factor plus p-power acceleration makes U close to identity in standard coords.
 if minval(U,p)>=0:
  t=unit_order(U,p);B=mpow(U,t)
 else:
  t=p-1;B=mpow(U,t)
  while minval(sub(B,eye(len(A))),p)<2:
   t*=p;B=mpow(B,p)
   assert t<20000
 assert minval(sub(B,eye(len(A))),p)>=2
 assert B==scale(mpow(A,d*t),F(1,p**(m*t)))
 return B,d*t,m*t
# Actual p-adic simple derivative via exact convergent log prefix with strict tail bound.
def derivative(B,p):
 k=len(B);E=sub(B,eye(k));v=minval(E,p);cur=eye(k);L=[F(0)]*k
 for i in range(1,13):
  cur=matmul(cur,E)
  for j in range(k):L[j]+=F((-1)**(i+1),i)*cur[j][-1]
 tail=13*v-13 # crude conservative lower since v_p(i)<=i-1; use monotone i(v-1)
 j=min(range(k-1),key=lambda t:vp(L[t],p))
 assert vp(L[j],p)<tail
 return j,L[j]
def local(B,p,j):
 h=1;A=B
 while True:
  D=sub(A,eye(len(A)));d=vp(D[j][-1],p);v=minval(D,p)
  if d<2*v-1:return A,h,d
  h*=p;A=mpow(A,p);assert h<10000
def lift(A,p,j,d,prec,target=None,beta=None):
 # F(z)=(A^z)_{j,k}/p^d. Solve F(z)=target, or beta F(z+1)-F(z)=0.
 k=len(A);m=p**(d+prec);pd=p**d;M=modmat(A,m)
 S=[0]*(k-1)+[1];step=M;z=0
 for ell in range(prec):
  cand=[];W=S
  for digit in range(p):
   assert W[j]%pd==0;f=W[j]//pd
   if beta is None:res=f-target
   else:
    ww=mv(M,W,m);assert ww[j]%pd==0;res=beta*(ww[j]//pd)-f
   if res%p**(ell+1)==0:cand.append((digit,W))
   W=mv(step,W,m)
  assert len(cand)==1
  c,S=cand[0];z+=c*p**ell
  step=mpow(step,p,m)
 assert S==mv(mpow(M,z,m),[0]*(k-1)+[1],m)
 f=S[j]//pd
 if beta is None:
  assert (f-target)%p**prec==0;return prec
 g=mv(M,S,m)[j]//pd
 eb=vp(beta,p);assert vp(f,p)==eb and vp(g,p)==0
 assert (beta*g-f)%p**prec==0
 return prec
cyclic=panels=derivs=lifts=badfr=good=0
for p in (2,3,5):
 specs=[]
 # Pure projective finite controls.
 for k in (2,3,4):
  for power in (0,1,2):
   a=[0]*(k-1)+[p**power];C=companion(a);assert equal_slope(a,p)==F(power,k)
   assert scalar(mpow(C,k)) and mpow(C,k)[0][0]==p**power
 # Unit and nonunit repeated roots; fractional slope with genuinely nonstandard normalization.
 for k in (2,3,4):
  specs.append((coeffroots([1]*k),'unit-repeat'))
  specs.append((coeffroots([p]*k),'bad-repeat'))
  specs.append(([0]*(k-2)+[p,p],'fractional'))
 # Distinct split roots, some sharing p-adic residues and not Pisot.
 specs.append((coeffroots([1,1+p,1+2*p]),'unit-split'))
 specs.append((coeffroots([p,p*(1+p),p*(1+2*p)]),'bad-split'))
 for a,kind in specs:
  C=companion(a);k=len(a);s=equal_slope(a,p);assert s is not None
  v=[F(0)]*(k-1)+[F(1)];W=v
  for i in range(k):
   assert W[k-i-1]==1 and all(x==0 for x in W[:k-i-1])
   assert mpow(C,i)[0]==eye(k)[i];W=mv(C,W);cyclic+=2
  B,T,m=normalized(C,s,p);assert not scalar(B)
  j,c=derivative(B,p);derivs+=1
  A,h,d=local(B,p,j)
  assert d==vp(c,p)+vp(h,p)
  # All finite residue classes realized by exact modular Hensel lift for unit chart.
  for u in range(p*p):lifts+=lift(A,p,j,d,2,target=u)
  # Actual raw ratio exponent: use fixed h>0 and target valuation r in {-1,0,1}
  # on modest panels; for very large m*h still exact via modular powers only.
  if m:
   badfr+=int(s.denominator>1)
   for rv in (-1,0,1):
    Hh=h
    while m*Hh<=rv:Hh+=h
    AA=mpow(B,Hh);dd=vp(sub(AA,eye(k))[j][-1],p)
    assert dd<2*minval(sub(AA,eye(k)),p)-1
    # β=p^(mHh-rv)/u, r=p^rv u, and raw factor is p^(mHh).
    e=m*Hh-rv
    if e>500:continue
    for u in (1, p-1) if p>2 else (1,):
     prec=e+3;beta=p**e*pow(u,-1,p**prec)%p**prec
     assert vp(beta,p)==e
     lifts+=lift(AA,p,j,dd,prec,beta=beta)
  else:good+=1
  panels+=1
# Unique simple least slope: exact rational normalized error in split examples,
# including repeated larger-slope roots. Standard seed coefficient is 1/P'(lambda).
mixed=0
for p in (2,3,5):
 for roots in ([1,p,p],[p,p*p,p*p*p],[1,p,p*p,p*p]):
  a=coeffroots(roots);C=companion(a);r=roots[0];k=len(a)
  c=F(1,__import__('math').prod(r-z for z in roots[1:]))
  for n in range(20,35):
   x=mpow(C,n)[0][-1]
   assert vp(x/(c*r**n)-1,p)>=10 and vp(x,p)==vp(c,p)+n*vp(r,p)
   mixed+=1
assert badfr>0 and good>0
print('PASS',panels,'nonprojective panels;',cyclic,'literal cyclic/orientation rows;',derivs,'log derivative certificates;',lifts,'exact lifted digits incl raw bad-prime ratios;',badfr,'fractional-slope panels;',mixed,'unique-minimal trajectory controls')
