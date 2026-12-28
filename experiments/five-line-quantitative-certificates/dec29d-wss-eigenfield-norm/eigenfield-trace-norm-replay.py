from fractions import Fraction as F
from itertools import product
from math import gcd
from random import Random
rng=Random(2922)
INF=10**9
counts=dict(threshold=0,tame_hist=0,field_profiles=0,wild_counterexample=0,different=0,trace_ideal=0,norm_bound=0,norm_ratio=0,finite_cutoff=0)
def ck(x,k):assert x,k;counts[k]+=1
def vp(a,p):
 if not a:return INF
 x=F(a);n=x.numerator;d=x.denominator;v=0
 while n%p==0:v+=1;n//=p
 while d%p==0:v-=1;d//=p
 return v
def mul(a,b,f):
 e=len(f)-1;c=[0]*(2*e-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 for k in range(2*e-2,e-1,-1):
  for j in range(e):c[k-e+j]-=c[k]*f[j]
 return c[:e]
def power(a,n,f):
 e=len(f)-1;z=[1]+[0]*(e-1)
 while n:
  if n&1:z=mul(z,a,f)
  a=mul(a,a,f);n//=2
 return z
def ev(f,a,g):
 e=len(g)-1;z=[0]*e
 for c in reversed(f):
  z=mul(z,a,g);z[0]+=c
 return z
def vvec(a,p,e):
 return min((e*vp(x,p)+i for i,x in enumerate(a)if x),default=INF)
def residue(a,p,e):
 # normalized coefficient residue of pi^i basis at exponent0.
 return a[0]%p
def mat(a,f):
 e=len(f)-1;b=[0,1]+[0]*(e-2);cs=[]
 for i in range(e):
  cs.append(a);a=mul(a,b,f)
 return [list(c)for c in zip(*cs)]
def det(A):
 A=[row[:]for row in A];e=len(A);sgn=1;den=1
 for k in range(e-1):
  if not A[k][k]:
   j=next((j for j in range(k+1,e)if A[j][k]),None)
   if j is None:return 0
   A[k],A[j]=A[j],A[k];sgn=-sgn
  a=A[k][k]
  for i in range(k+1,e):
   for j in range(k+1,e):
    x=a*A[i][j]-A[i][k]*A[k][j];assert x%den==0;A[i][j]=x//den
  for i in range(k+1,e):A[i][k]=0
  den=a
 return sgn*A[-1][-1]
def different(f,p):
 e=len(f)-1
 grades=[e*vp(i*f[i],p)+i-1 for i in range(1,e+1)if f[i]]
 assert len(set(grades))==len(grades)
 d=min(grades)
 assert e-1<=d<=e-1+e*vp(e,p)
 if e%p:assert d==e-1
 derivative=[(i+1)*f[i+1]for i in range(e)]
 ck(vp(det(mat(derivative,f)),p)==d,'different')
 return d
def digits_repr(digs,p,g):
 e=len(g)-1;pi=[0,1]+[0]*(e-2);a=[0]*e
 for d in reversed(digs):
  a=mul(a,pi,g);a[0]+=d
 return a
# Exact tame first threshold and full residue histograms in totally ramified pure coefficient fields.
for p,e,l in [(3,2,2),(3,3,2),(3,4,2),(7,3,3),(7,6,3),(7,4,2)]:
 for unit in [1,2]:
  if unit%p==0:continue
  g=[-p*unit]+[0]*(e-1)+[1]
  for c0 in [1,2]:
   if c0%p==0:continue
   f=[p*c0]+[p*((i%3)-1)for i in range(1,l)]+[1]
   roots=sum(pow(z,l,p)==(-c0*pow(unit,-1,p))%p for z in range(1,p)) if e%l==0 else 0
   m=e//l if e%l==0 else 1
   for h in [1,2]:
    K=m+h
    count=0
    for ds in product(range(p),repeat=K-1):
     digs=(0,)+ds;a=digits_repr(digs,p,g);v=vvec(a,p,e);z=vvec(ev(f,a,g),p,e)
     if v>=INF:assert z==e
     elif l*v!=e:assert z==min(e,l*v)
     else:assert (z>e)==(pow(digs[m],l,p)==(-c0*pow(unit,-1,p))%p)
     if z>=e+h:count+=1
     counts['threshold']+=1
    ck(count==roots*p**(K-m-h),'tame_hist')
   counts['field_profiles']+=1
# Synthetic wild insufficiency: explicit passing element but incompatible differents.
for p in [3,7,11]:
 f=[-p]+[0]*(p-1)+[1];g=[-p*(1+p)]+[0]*(p-1)+[1]
 h=[-p]+[__import__('math').comb(p,i)for i in range(1,p)]+[1]
 a=[0,1]+[0]*(p-2)
 ck(vvec(ev(f,a,g),p,p)==2*p and different(g,p)==2*p-1 and different(h,p)==p,'wild_counterexample')
# Different, exact trace ideal, actual unit-norm bounds and specialization ratio controls.
for p in [3,7]:
 for e in range(2,8):
  for _ in range(4):
   f=[p*rng.choice([u for u in range(1,7)if u%p])]+[p*rng.randrange(-3,4)for _ in range(1,e)]+[1]
   d=different(f,p)
   pi=[0,1]+[0]*(e-2);z=[1]+[0]*(e-1);tr=[]
   for j in range(4*e+4):
    A=mat(z,f);tr.append(sum(A[i][i]for i in range(e)));z=mul(z,pi,f)
   for j in range(3*e+1):
    ck(min(vp(tr[j+i],p)for i in range(e))==(j+d)//e,'trace_ideal')
    if (p-1)*j>e:
     for _ in range(3):
      u=[rng.randrange(-2,3)for i in range(e)]
      a=mul(power(pi,j,f),u,f);a[0]+=1
      norm=det(mat(a,f));ck(vp(norm-1,p)>=(j+d)//e,'norm_bound')
   for v in [1,2,3]:
    j=e*v-1
    if (p-1)*j>e:
     a=p**v;P=sum(t*a**i for i,t in enumerate(f));r=F(P,f[0])
     ck(vp(r-1,p)>=v+(d-1)//e,'norm_ratio')
   for ram in range(1,10):
    cutoff=(2*ram*(e-1+e*vp(e,p)))//e+1
    ck(e*cutoff>2*ram*d,'finite_cutoff')
print(counts)
