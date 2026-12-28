from itertools import product
from math import comb
from fractions import Fraction as Q
from random import Random
rng=Random(2921)
W=[[0,0,0,0,0],[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]]
counts=dict(moment_coeff=0,moment_rows=0,probe_panels=0,ann_rows=0,pair_rows=0,sizes=0,invariant_counts=0,scalar_formula=0,rank_one_hist=0)
def ck(x,k):assert x,k;counts[k]+=1
def mul(a,b,M):
 r=len(a);return [sum(a[i]*b[j-i]for i in range(j+1))%M for j in range(r)]
def powr(a,n,M):
 r=len(a);z=[1]+[0]*(r-1)
 while n:
  if n&1:z=mul(z,a,M)
  a=mul(a,a,M);n//=2
 return z
def evalpoly(f,a,r,M):
 out=[0]*r
 for i,c in enumerate(f):
  for j in range(min(i+1,r)):out[j]=(out[j]+c*comb(i,j)*pow(a,i-j,M))%M
 return out
def teich(a,p,k):return pow(a,p**(k-1),p**k)
def elltable(p,R):
 m=p**R;z=1;T={}
 for i in range(p**(R-1)):T[z]=i;z=z*(1+p)%m
 return T
def residues(p,R):
 M=p**R;L=elltable(p,R)
 for b in range(1,M):
  if b%p==0:continue
  o=teich(b%p,p,R);z=b*pow(o,-1,M)%M
  yield b,L[z],W[M%5][b%5]
def chooseint(n,j):
 if n>=0:return comb(n,j)if j<=n else 0
 return (-1)**j*comb(-n+j-1,j)
def prec(p,k,j):
 if not j:return k
 R=k+1
 while j>=p:j//=p;R+=1
 return R
def Acoeff(p,k,j):
 M=p**k;R=prec(p,k,j);s=0
 for b,l,m in residues(p,R):
  s+=m*pow(b,-1,M)*chooseint(l,j);counts['moment_rows']+=1
 return s%M
def fshift(p,k,r,w):
 M=p**k;u=1+p;out=[]
 for j in range(r):
  R=prec(p,k,j);z=0
  for b,l,m in residues(p,R):
   o=teich(b%p,p,k);prin=b*pow(o,-1,M)%M
   z+=m*pow(o,-1,M)*pow(prin,-w,M)*chooseint(-l,j);counts['moment_rows']+=1
  out.append(z*pow(u,-w*j,M)%M)
 return out
for p in [3,7,11]:
 for k in [1,2,3]:
  for r in [1,2,3,4]:
   for w in [-2,0,1,3]:
    M=p**k;u=1+p;uw=pow(u,w,M)
    # Substitute A(T_A) using inverse geometric expansion u/(uw+S)-1.
    a=[u*pow(-1,j,M)*pow(uw,-j-1,M)%M for j in range(r)];a[0]=(a[0]-1)%M
    v=[1]+[0]*(r-1);out=[0]*r
    for i in range(k+r-1):
     c=Acoeff(p,k,i)
     out=[(x+c*y)%M for x,y in zip(out,v)];v=mul(v,a,M)
    direct=fshift(p,k,r,w)
    ck(out==direct,'moment_coeff')
# Exact valuation arithmetic in synthetic Eisenstein quotient to get b_n independently.
def vp(x,p):
 if not x:return 10**9
 v=0
 while x%p==0:v+=1;x//=p
 return v
def emul(a,b,f):
 e=len(f)-1;c=[0]*(2*e-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 for k in range(2*e-2,e-1,-1):
  for j in range(e):c[k-e+j]-=c[k]*f[j]
 return c[:e]
def epow(a,n,f):
 e=len(f)-1;z=[1]+[0]*(e-1)
 while n:
  if n&1:z=emul(z,a,f)
  a=emul(a,a,f);n//=2
 return z
def bn(p,n,f):
 e=len(f)-1
 if e==1:return vp((1-f[0])**(p**(n-1))-1,p)
 b=epow([1,1]+[0]*(e-2),p**(n-1),f);b[0]-=1
 return min(e*vp(x,p)+i for i,x in enumerate(b)if x)
def probe(p,k,r,n,w,f):
 M=p**k;a=(pow(1+p,w,M)-1)%M;N=p**(n-1)
 ff=evalpoly(f,a,r,M)
 ww=powr([(1+a)%M]+([1]+[0]*(r-2)if r>1 else []),N,M);ww[0]=(ww[0]-1)%M
 # annihilator and orthogonality against shifted basis generators, independently.
 gens=[mul(g,[int(i==j)for i in range(r)],M)for g in [ff,ww]for j in range(r)]
 def dot(z,y):return sum(z[i]*y[r-i-1]for i in range(r))%M
 A=[]
 for z in product(range(M),repeat=r):
  ann=all(t==0 for t in mul(ff,z,M)+mul(ww,z,M))
  ortho=all(dot(z,g)==0 for g in gens)
  ck(ann==ortho,'pair_rows')
  if ann:A.append(z)
  counts['ann_rows']+=1
 # actual ideal generated over base ring, compute additive span iteratively.
 I={tuple([0]*r)}
 for g in gens:
  I={tuple((x[i]+c*g[i])%M for i in range(r))for x in I for c in range(M)}
 ck(len(A)*len(I)==M**r,'sizes')
 e=len(f)-1;b=bn(p,n,f)
 if e==1:
  # beta=-f[0]; exact w evaluation at finite precision k suffices.
  nu=min(k,vp((-f[0]-a)%M,p));m=min(k,r*nu,b);ex=[m]
 else:
  m=min(k*e,r,b);a0,s0=divmod(m,e);ex=[a0]*(e-s0)+[a0+1]*s0
 ck(len(A)==p**m,'probe_panels')
 for j in range(k+1):
  total=sum(all((p**j*x)%M==0 for x in z)for z in A)
  ck(total==p**sum(min(j,t)for t in ex),'invariant_counts')
 if r==1:
  ff0=vp(ff[0],p);ww0=vp(ww[0],p)
  ck(len(A)==p**min(k,ff0,ww0),'scalar_formula')
# Bounded exact probe enumerations. Degree one: roots of several different p-adic proximity classes.
for f in [[3,1],[-6,1],[9,1],[-12,1]]:
 if f[0]==0 or f[0]==-2:continue
 for k,r in [(1,1),(1,2),(2,1),(2,2),(2,3)]:
  for n in [1,2,3]:
   for w in [0,1,2,3,-1]:
    probe(3,k,r,n,w,f)
# Higher degree synthetic depth-one Eisenstein including resonant degree2.
for f in [[3,0,1],[6,3,1],[3,0,0,1],[3,3,0,0,1],[6,0,3,0,0,1]]:
 for k,r in [(1,1),(1,2),(1,3),(2,1),(2,2),(2,3)]:
  for n in [1,2,3]:
   for w in [0,1,2,3,-1]:probe(3,k,r,n,w,f)
# Rank-one weight histogram from direct residue valuations, without using the formula for counts.
for p in [3,7]:
 for k in [1,2,3,4]:
  N=k;M=p**(N+1)
  for w0 in [0,2,p+1]:
   beta=(pow(1+p,w0,M)-1)%M
   for r in [1,2,3]:
    for h in range(1,k+1):
     z=sum(r*vp((pow(1+p,w,M)-1-beta)%M,p)>=h for w in range(p**N))
     ck(z==p**(N-((h+r-1)//r)+1),'rank_one_hist')
print(counts)
