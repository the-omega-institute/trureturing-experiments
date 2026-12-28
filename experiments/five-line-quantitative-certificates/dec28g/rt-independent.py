from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
rng=Random(2026122820)
counts=dict(pairdet=0,energy=0,affine=0,negative=0,contact=0,gauge=0,decomp=0,root=0)
def ck(v,k):
 assert v,k
 counts[k]+=1
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def probs(x):return [Q(t,sum(x)) for t in x]
# Independent gauge/PPT checks on exact finite instances
for trial in range(300):
 n=2+trial%6
 r=probs([rng.randint(1,30) for _ in range(n)])
 h=[Q(rng.randint(1,40),rng.randint(1,30)) for _ in range(n)]
 v=[Q(rng.randint(-8,8),8) for _ in range(n)]
 ellbase=[[r[i]*r[j]*h[i]/h[j] for j in range(n)] for i in range(n)]
 t0=min(r[j]/sum(ellbase[i][j] for i in range(n)) for j in range(n))*Q(rng.randint(4,10),10)
 ell=[[t0*ellbase[i][j] for j in range(n)]for i in range(n)]
 F=sum(max(ell[i][j],ell[j][i])*(v[i]-v[j])**2 for i,j in combinations(range(n),2))
 E=sum(r[i]*v[i]**2 for i in range(n))-dot(r,v)**2-F
 eta=min(Q(1,8),-E/(2*F)) if E<0 and F>0 else Q(1,8)
 eps=eta/8
 d=[[Q(0) for j in range(n)] for i in range(n)]
 for i,j in combinations(range(n),2):
  if ell[j][i]>ell[i][j]:i,j=j,i
  d[i][j]=(1-eta)*(v[i]-v[j])**2
 beta=[1+eps*x*x for x in v]
 L=[[r[i]*r[j]*(1+eps*v[i]*v[j]) for j in range(n)] for i in range(n)]
 N=[[r[i]*r[j]*(beta[j]-eps*d[i][j]) for j in range(n)] for i in range(n)]
 for i,j in combinations(range(n),2):
  if d[j][i]>0:i,j=j,i
  expected=(r[i]*r[j])**2*eps*(v[i]-v[j])**2*(eta-eps*(1-eta)*v[i]**2)
  ck(N[i][j]*N[j][i]-L[i][j]**2==expected>=0 and N[i][j]>0 and N[j][i]>0,'pairdet')
 assert all(N[i][i]==L[i][i] for i in range(n))
 # Candidate mass matrices above root with arbitrarily distributed extra capacity.
 slopes=[sum(ellbase[i][j] for i in range(n))+Q(rng.randint(1,8),8) for j in range(n)]
 for delta in [Q(0),Q(rng.randint(1,40),1000)]:
  A=[[(t0+delta)*ellbase[i][j] for j in range(n)] for i in range(n)]
  for j in range(n):
   spare=r[j]+slopes[j]*delta-sum(A[i][j] for i in range(n)); assert spare>=0
   alpha=probs([rng.randint(1,15) for i in range(n)])
   for i in range(n):A[i][j]+=spare*alpha[i]*Q(rng.randint(0,10),10)
  M=[[A[i][j]/ellbase[i][j] for j in range(n)]for i in range(n)]
  NP=[[h[i]/h[j]*N[i][j] for j in range(n)]for i in range(n)]
  energy=sum(M[i][j]*NP[i][j]-L[i][j] for i,j in product(range(n),repeat=2))
  ck(energy==sum(A[i][j]*(beta[j]-eps*d[i][j])-L[i][j] for i,j in product(range(n),repeat=2)),'energy')
  bound=eps*(E+eta*F)+delta*dot(beta,slopes)
  ck(energy<=bound,'affine')
  if E<0 and delta==0:ck(energy<0,'negative')
 # Unequal p,q explicit PPT contact identity with square route entries
 x=[rng.randint(1,8) for _ in range(n)];y=[rng.randint(1,8) for _ in range(n)]
 D=sum(a*a for a in x)*sum(a*a for a in y)
 z=[x[i]*y[i] for i in range(n)]
 m=[[Q(rng.randint(1,8),4) for j in range(n)] for i in range(n)]
 N2=[[Q(z[i]*z[j],D)*m[j][i]/m[i][j] for j in range(n)]for i in range(n)]
 sl=sum(m[i][j]**2*y[i]**2*x[j]**2/D for i,j in product(range(n),repeat=2))-Q(sum(z)**2,D)
 defect=sum((m[i][j]*y[i]*x[j]-m[j][i]*y[j]*x[i])**2/D for i,j in combinations(range(n),2))
 en=sum(m[i][j]**2*N2[i][j] for i,j in product(range(n),repeat=2))-Q(sum(z)**2,D)
 ck(en==sl-defect,'contact')
 # Exact W_C=P+Q^Gamma coefficient expansion with full support gauge.
 w=[Q(rng.randint(-5,5),100) for _ in range(n)];w[-1]=-dot(w[:-1],z[:-1])/z[-1]
 a=max(abs(t) for t in w)
 if a>Q(1,2):w=[t/(2*a) for t in w]
 C=[[1+w[i]*w[j] for j in range(n)]for i in range(n)]
 lam=[Q(y[i],x[i]) for i in range(n)]
 M=[[C[i][j]*lam[j]/lam[i] for j in range(n)]for i in range(n)]
 ck(all(M[i][j]*y[i]**2*x[j]**2==M[j][i]*y[j]**2*x[i]**2 for i,j in combinations(range(n),2)) and dot(w,z)==0,'gauge')
 # Build sparse Q partial transpose entry-by-entry, P. Verify every nonzero plus diagonals of W.
 op={}
 def add(a,b,c,d,val):op[a,b,c,d]=op.get((a,b,c,d),Q(0))+val
 for i,j in product(range(n),repeat=2):add(i,i,j,j,C[i][j]-1)
 for i,j in combinations(range(n),2):
  # (|ij>-|ji>)(...); transpose second ket/bra coordinates
  for a,b,sgn in [(i,j,1),(j,i,-1)]:
   for c,d,sgn2 in [(i,j,1),(j,i,-1)]:add(a,d,c,b,sgn*sgn2*C[i][j])
 for i,j in product(range(n),repeat=2):op.setdefault((i,j,i,j),Q(0))
 for a,b,c,d in op:
  expected=(C[a][b] if (a,b)==(c,d) else 0)-(1 if a==b and c==d else 0)
  ck(op[a,b,c,d]==expected,'decomp')
# New exact interval computation root; pairwise variance form avoids subtracting near equal terms.
class R:
 def __init__(self,x,y=None): self.l=Q(x);self.u=Q(x if y is None else y)
 @staticmethod
 def cast(x):return x if isinstance(x,R) else R(x)
 def __add__(a,b):
  b=R.cast(b);return R(a.l+b.l,a.u+b.u)
 __radd__=__add__
 def __neg__(a):return R(-a.u,-a.l)
 def __sub__(a,b):return a+-R.cast(b)
 def __rsub__(a,b):return R.cast(b)+-a
 def __mul__(a,b):
  b=R.cast(b);xs=[x*y for x,y in product([a.l,a.u],[b.l,b.u])];return R(min(xs),max(xs))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=R.cast(b);assert b.l>0;return a*R(1/b.u,1/b.l)
 def __rtruediv__(a,b):return R.cast(b)/a
 def __repr__(a):return f'[{a.l},{a.u}]'
lo=Q(96324233818079,10**14);hi=Q(96324233818080,10**14)
aa=[35,20,32];bb=[20,5,17];nn=[5,7,2]
rootfun=lambda t:sum(Q(n)/(a*t-b) for n,a,b in zip(nn,aa,bb))
ck(rootfun(lo)>1>rootfun(hi),'root')
T=R(lo,hi)
den=[a*T-b for a,b in zip(aa,bb)];r=[n/d for n,d in zip(nn,den)]
ck(den[1].l>den[2].u and den[2].l>den[0].u,'root')
v=[Q(-3,10),Q(1),Q(0)]
F=R(0);E=R(0)
for i,j in combinations(range(3),2):
 i,j=(i,j) if den[i].l>den[j].u else (j,i)
 RR=r[i]*r[j]*(v[i]-v[j])**2;P=T*den[i]/den[j]
 F+=RR*P;E+=RR*(1-P)
eta=eps=Q(1,50000)
S=sum((1+eps*v[j]**2)*nn[j]*aa[j]/(den[j]*den[j]) for j in range(3))
ck(E.u<-Q(3,100000),'root')
ck(F.u<Q(2,5),'root')
ck(S.u<4,'root')
G=eps*(-E-eta*F)/S
ck(G.l>Q(1,10**10),'root')
ck(G.l>Q(235134,10**15),'root')
# printable interval via integer scaled outward bounds, no float
def display(I,exp=10**15):return (I.l*exp).__floor__(), -((-I.u*exp).__floor__())
print(counts)
print('E,F,S,G on 10^-15 grid',*[display(z) for z in [E,F,S,G]])
