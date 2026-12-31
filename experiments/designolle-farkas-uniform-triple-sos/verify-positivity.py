"""Exact rational matrix positivity by Bernstein coefficients and dyadic subdivision."""
import json,gzip,sys,math,itertools as it,time
from pathlib import Path
from fractions import Fraction as F
from sympy.polys.fields import field
from sympy.polys.domains import QQ
import numpy as np, scipy.linalg as la
R,v=field('v',QQ)
def q(x):x=F(x);return R(x.numerator)/x.denominator
def decode(x):
 def p(z):return sum((q(a)*v**k for k,a in z),R.zero)
 return p(x[0])/p(x[1])
def lcm(a,b):return a.lcm(b)
def coeff(f):return {int(k[0]):F(str(x))for k,x in f.items()}
def bernstein(poly,a,b,d):
 # exact affine power-to-Bernstein conversion
 g=[sum((z*math.comb(j,k)*a**(j-k)*(b-a)**k for j,z in poly.items()if j>=k),F(0))for k in range(d+1)]
 return [sum((g[k]*F(math.comb(i,k),math.comb(d,k))for k in range(i+1)),F(0))for i in range(d+1)]
def bareiss(M):
 r=len(M);A=[list(row)for row in M];prev=1
 for k in range(r-1):
  p=A[k][k]
  if p<=0:return False
  for i in range(k+1,r):
   for j in range(i,r):
    z=p*A[i][j]-A[i][k]*A[j][k];q,rem=divmod(z,prev);assert rem==0;A[i][j]=A[j][i]=q
  prev=p
 return A[-1][-1]>0
def psd(B):
 r=len(B)
 if any(B[i,i]<=0 for i in range(r)):return False
 # Numerical prescreen only rejects/subdivides; acceptance is always exact Bareiss.
 try:
  C=np.eye(r)
  for i in range(r):
   for j in range(i+1,r):
    x=int(B[i,j]);a=int(B[i,i]);b=int(B[j,j])
    if x*x>=a*b:return False
    C[i,j]=C[j,i]=float(F(x,a))*math.sqrt(float(F(a,b)))
  if la.eigvalsh(C)[0]<-1e-8:return False
 except (OverflowError,ValueError):pass
 g=math.gcd(*(int(B[i,j])for i in range(r)for j in range(i,r)))
 if g>1:B=B//g
 return bareiss(B.tolist())
def split(B):
 d=len(B)-1;left=[];right=[];z=list(B)
 for k in range(d+1):
  scale=2**(d-k);left.append(z[0]*scale);right.append(z[-1]*scale)
  z=[a+b for a,b in zip(z,z[1:])]
 return left,right[::-1]
def certify(B,D,lo,hi,depth=0,maxdepth=18):
 okD=all(x>0 for x in D)
 if okD and all(psd(M)for M in B):
  return [(lo,hi,depth,len(B),len(D))]
 if depth>=maxdepth:raise RuntimeError(('positivity not certified',lo,hi,depth))
 L,R0=split(B);DL,DR=split(D);mid=(lo+hi)/2
 return certify(L,DL,lo,mid,depth+1,maxdepth)+certify(R0,DR,mid,hi,depth+1,maxdepth)
base=Path(__file__).resolve().parent
path=Path(sys.argv[1]) if len(sys.argv)>1 else base/'gram.json.gz'
a=F(sys.argv[2]) if len(sys.argv)>2 else F(0)
b=F(sys.argv[3]) if len(sys.argv)>3 else F(49,50)
raw=path.read_bytes();D=json.loads(gzip.decompress(raw) if path.suffix=='.gz' else raw)
X=[decode(x)for x in D['entries']]
assert D['sizes']==[27,9,14,14,25]
e=F(49,50)
assert 32/(e**4*(e*e+6))<5
print('exact parameter endpoint n(49/50)=',32/(e**4*(e*e+6)),'<5',flush=True)
off=0;start=time.time()
for bi,r in enumerate(D['sizes']):
 inds=list(it.combinations_with_replacement(range(r),2));vals=X[off:off+len(inds)];off+=len(inds)
 den=R.one.denom
 for f in vals:den=lcm(den,f.denom)
 assert den[(0,)]!=0
 if den[(0,)]<0:den=-den
 pol=[coeff(f.numer*(den.exquo(f.denom)))for f in vals];de=coeff(den)
 d=max(max(p,default=0)for p in pol+[de]);Bs=[bernstein(p,a,b,d)for p in pol];Ds=bernstein(de,a,b,d)
 # Each matrix polynomial uses common integer scale; denominators independently positive.
 L=math.lcm(*(x.denominator for B in Bs for x in B));LD=math.lcm(*(x.denominator for x in Ds))
 Bmat=[np.zeros((r,r),dtype=object)for _ in range(d+1)]
 for (i,j),bb in zip(inds,Bs):
  for k,x in enumerate(bb):Bmat[k][i,j]=Bmat[k][j,i]=int(x*L)
 Di=[int(x*LD)for x in Ds]
 leaves=certify(Bmat,Di,a,b)
 for lo,hi,dep,count,denchecks in leaves:
  print('exact positive leaf',bi,'[',lo,',',hi,']','depth',dep,'matrix checks',count,'denominator checks',denchecks,flush=True)
 print('EXACT Bernstein positive block',bi,'size',r,'degree',d,'leaves',len(leaves),'maxdepth',max(l[2]for l in leaves),'positive matrix checks',sum(l[3]for l in leaves),'sec',time.time()-start,flush=True)
print('PASS all five exact polynomial Gram blocks on',a,b,flush=True)
