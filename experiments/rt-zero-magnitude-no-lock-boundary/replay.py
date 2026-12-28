"""Exact zero-magnitude boundary pair cone and actual anchored no-lock families."""
from fractions import Fraction as F
from random import Random
rng=Random(29012)
def family(n,pi,pA,pB,anchors=False):
 m=len(n);k=1;r=F(pA,pB);p=[pA,-pB]+[F(0)]*(m-2);t=1-pA*pB
 assert 0<t<1 and pA>0 and pB>0
 W=[pi[i]/n[i]for i in range(m)]
 C=[[1+p[i]*p[j]for j in range(m)]for i in range(m)]
 M=[[C[i][i]if i==j else t for j in range(m)]for i in range(m)]
 for i in range(m):
  for j in range(i+1,m):
   if i==0 and j==1:continue
   assert W[i]!=W[j]
   a,b=(i,j)if W[i]>W[j]else(j,i);M[a][b]=1/t
 for j in range(2,m):assert (W[j]>max(W[:2]) or W[j]<min(W[:2]))
 assert C[0][1]==t
 assert n[1]**2*pi[1]/n[1]==r*r*n[0]*pi[0]
 R=m-1;K=[[F(0)for j in range(R)]for i in range(R)]
 idx=[0]+list(range(2,m));scale=[F(1),r]+[F(1)]*(m-2)
 for i in range(R):
  a=idx[i];K[i][i]=n[a]*pi[a]
  for j in range(i+1,R):
   b=idx[j];x,y=(a,b)if W[a]>W[b]else(b,a);K[i][j]=K[j][i]=n[x]*pi[y]/t
 # positive comparison certificate h=sqrt(1/Kii) (literal rational here)
 from math import isqrt
 def sqrtq(a):
  u=isqrt(a.numerator);v=isqrt(a.denominator);assert u*u==a.numerator and v*v==a.denominator
  return F(u,v)
 h=[1/sqrtq(K[i][i])for i in range(R)]
 spends=[[F(0)for j in range(R)]for i in range(R)]
 for i in range(R):
  for j in range(R):
   if i!=j:spends[i][j]=K[i][j]*h[j]/h[i]
 rem=[K[i][i]-sum(spends[i])for i in range(R)];assert all(x>0 for x in rem)
 # Baseline exact pair and singleton moments and lift. Each selected
 # atom L lies on allowed pair support, mismatch N recovered exactly.
 atomN=[[F(0)for j in range(m)]for i in range(m)];mass=0;overlap=0;atom_count=0
 def add_atom(rows):
  nonlocal mass,overlap,atom_count
  comb={}
  for (a,b),val in rows.items():
   for i in range(m):
    if (0 if i<2 else i-1)!=a:continue
    for j in range(m):
     if (0 if j<2 else j-1)!=b:continue
     comb[i,j]=val*scale[i]*scale[j]
  S=sum(comb.values());T=F(0)
  for (i,j),L in comb.items():
   N=C[i][j]*L/M[i][j]
   atomN[i][j]+=N;mass+=N;T+=M[i][j]*N
  assert T==S and sum(p[i]*p[j]*v for (i,j),v in comb.items())==0
  # Pair factor exactly feasible in Gram; both h-sign mismatch ratios
  # checked on support from literal M geometric gains.
  support=sorted(i for (i,j),v in comb.items()if i==j and v>0)
  if support:
   root=support[0];gauge={i:M[root][i]/C[root][i]for i in support}
   for i in support:
    for j in support:assert gauge[j]/gauge[i]==M[i][j]/C[i][j]
  overlap+=S;atom_count+=1
 for i in range(R):
  add_atom({(i,i):rem[i]})
  for j in range(i+1,R):
   assert spends[i][j]*spends[j][i]==K[i][j]**2
   add_atom({(i,i):spends[i][j],(j,j):spends[j][i],(i,j):K[i][j],(j,i):K[i][j]})
 gamma=[F(0)]*m;route=0
 for i in range(m):
  for j in range(m):
   a=0 if i<2 else i-1;b=0 if j<2 else j-1
   L=scale[i]*scale[j]*K[a][b];N=C[i][j]*L/M[i][j]
   assert atomN[i][j]==N and M[i][j]*M[j][i]==C[i][j]**2
   cost=n[i]  # k=1, q_i=1, both own and cross
   assert N<=cost*pi[j]
   if M[i][j]>t:assert N==cost*pi[j]
   gamma[j]+=cost*(M[i][j]-t);route+=1
 assert all(0<x<1 for x in gamma)
 assert overlap==t*mass+sum(pi[i]*gamma[i]for i in range(m))
 # Hamilton cycle invariant box: complement factors fixed baseline.
 # One factor per edge at positive fixed point proved by monotonicity.
 cycle=0
 if R>=3:
  for i in range(R):
   j=(i+1)%R;prev=(i-1)%R
   DD=K[i][i]-sum(spends[i][h0]for h0 in range(R)if h0 not in (i,j,prev))
   low=spends[i][j];prevlow=spends[prev][i]
   assert DD-K[prev][i]**2/prevlow>=low>0
   assert DD>low;cycle+=1
 else:assert K[0][0]*K[1][1]>K[0][1]**2
 # Anchor chain forces the exact price ray with rational branch ratios.
 anchor_count=0;anchor_routes=0;allcaps=gamma[:];allprices=pi[:];anchor_mass=F(0)
 if anchors:
  eps=F(1,10*m);delta=1-t
  def anchor(a,b,na,nb):
   nonlocal anchor_count,anchor_routes,anchor_mass
   assert allprices[a]/na==allprices[b]/nb
   N=[[na*allprices[a],na*allprices[b]],[nb*allprices[a],nb*allprices[b]]]
   assert N[0][1]==N[1][0] and N[0][0]*N[1][1]==N[0][1]**2
   mass0=sum(map(sum,N));cap=delta*(na+nb)
   assert mass0==t*mass0+cap*(allprices[a]+allprices[b])
   allcaps[a]+=cap;allcaps[b]+=cap;anchor_mass+=mass0;anchor_count+=1;anchor_routes+=4
  anchor(0,1,1,1);last=0
  for j in range(2,m):
   idx0=len(allprices);allprices.append(allprices[last]*eps);allcaps.append(F(0))
   anchor(last,idx0,10*m,1);anchor(idx0,j,10*m,1);last=j
  assert anchor_count==2*(m-2)+1
  assert all(0<x<1 for x in allcaps)
  assert overlap+anchor_mass==t*(mass+anchor_mass)+sum(x*y for x,y in zip(allprices,allcaps))
  # Exact semiseparable nonnegative ordinary Cholesky recurrence.
  lam=1/t;a=F(0)
  for _ in range(R):
   assert 0<=a<=F(1,2) and lam-a>0 and 1-a>0
   a=eps*eps*(a+(lam-a)**2/(1-a))
  assert 0<=a<F(1,2)
 return route,atom_count,cycle,anchor_count,anchor_routes,len(allcaps),max(allcaps)
# Literal arbitrary-many-zero anchored family.
counts=[0]*6;maxcap=F(0)
for m in range(3,46):
 p=F(1,100*m);ep=F(1,10*m);n=[1]*m;pi=[F(1),F(1)]+[ep**(2*j)for j in range(1,m-1)]
 v=family(n,pi,p,p,True)
 for i in range(6):counts[i]+=v[i]
 maxcap=max(maxcap,v[-1])
print('anchored family m=3..45: target routes, baseline atoms, cycle boxes, anchors, anchor routes, caps',counts,'max cap',maxcap)
# Distinct general asymmetric signed magnitudes and integer branch ratios,
# zero price levels may be on either side of both signed labels.
asym=[0]*6
for _ in range(100):
 m=rng.randrange(3,12);n=[rng.randrange(1,6)for i in range(m)]
 ep=F(1,20*m);pB=F(1,1000*m);pA=F(n[1],n[0])*pB
 positions=list(range(1,m-1));cut=rng.randrange(len(positions)+1)
 W=[F(1),F(1)]+[ep**(-2*j)if q<cut else ep**(2*j)for q,j in enumerate(positions)]
 pi=[n[i]*W[i]for i in range(m)]
 v=family(n,pi,pA,pB)
 for i in range(6):asym[i]+=v[i]
print('100 asymmetric above/below families',asym)
print('PASS')
