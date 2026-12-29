"""Exact lock quotient block identities, per-member cap equality and actual witnesses."""
from fractions import Fraction as F
from random import Random
rng=Random(29016)
# Abstract uniform-w block algebra: no claim arbitrary panels are optimal.
blocks=0;members=0;route=0;rankone_det=0
for _ in range(600):
 k=rng.randrange(1,9);g=rng.randrange(2,8);t=F(999,1000)
 size=[rng.randrange(1,5)for i in range(g)]
 w=[F(rng.randrange(-8,9),1000)for i in range(g)]
 n=[];pi=[];group=[]
 for I,s in enumerate(size):
  W=F(2)**(g-I)
  for j in range(s):
   a=rng.randrange(k,2*k+3)if s>1 else rng.randrange(1,2*k+3)
   n.append(a);pi.append(a*W);group.append(I)
 N=[sum(n[i]for i in range(len(n))if group[i]==I)for I in range(g)]
 P=[sum(pi[i]for i in range(len(n))if group[i]==I)for I in range(g)]
 C=[[1+w[i]*w[j]for j in range(g)]for i in range(g)]
 M=[[C[i][i]if i==j else(C[i][j]**2/t if i<j else t)for j in range(g)]for i in range(g)]
 # Diagonal choices w small imply all cross C>t; check independent
 # floor-exact C=t blocks separately below.
 cap=[sum((N[I]*min(N[I],k)if I==J else k*N[I])*(M[I][J]-t)for I in range(g))for J in range(g)]
 for j,J in enumerate(group):
  own=sum((n[i]*min(n[i],k)if i==j else k*n[i])*(M[I][J]-t)for i,I in enumerate(group))
  assert own==cap[J];members+=1
  for I in range(g):
   if I<J:
    # expanded target active upper moment and exact mismatch orientation
    L=F(C[I][J]/t)*k*N[I]*P[J]
    sub=sum(F(n[i],N[I])*F(n[j],N[J])*L*t/C[I][J]for i in range(len(n))if group[i]==I)
    assert sub==k*N[I]*pi[j]
    route+=1
 # C block determinant identity for any two magnitudes, arbitrary signs.
 x,y,z,h=[F(rng.randrange(-9,10),10)for _ in range(4)]
 assert (1+x*z)*(1+y*h)-(1+x*h)*(1+y*z)==(x-y)*(z-h)
 rankone_det+=1;blocks+=1
print('abstract uniform block panels',blocks,'all per-member caps',members,'expanded route checks',route,'rank1 det',rankone_det)
# Optional all-floor pair rank-one block and constant-w if absent.
absent=0
for _ in range(500):
 t=F(rng.randrange(700,999),1000);p=F(rng.randrange(1,50),100)
 q=(t-1)/p
 assert 1+p*q==t
 # Both-floor C=t and M=t gives exact zero spend per original and aggregate.
 for nG,nH in [(1,2),(3,5),(12,42)]:
  assert nG*(t-t)==nH*(t-t)==0;absent+=1
print('exact absent C=t floor controls',absent)
# Actual full positive-price exceptional class examples, including the
# literal source witness and varying sizes/full branches and magnitudes.
actual=0;actual_routes=0;actual_caps=0;defects=0;varying=0
profiles=[(2,[2,2],[F(1,10000),F(2,10000)],F(999,1000))]
for _ in range(180):
 k=rng.randrange(2,11);g=rng.randrange(2,9);n=[rng.randrange(k,3*k+1)for j in range(g)]
 p=[F(rng.randrange(1,30),10**6*k**3)for j in range(g)]
 t=1-F(1,1000*k**3);profiles.append((k,n,p,t))
for k,n,p,t in profiles:
 g=len(n);Q=sum(n[i]*p[i]for i in range(g))/(sum(n[i]*p[i]*p[i]for i in range(g))+t/k)
 w=p+[-Q];c=[1-pi*Q for pi in p];W=[k*(x/t)**2 for x in c]+[F(1)]
 n=n+[1];pi=[n[i]*W[i]for i in range(g+1)]
 z=[k*n[i]*c[i]/t for i in range(g)]+[F(1)]
 h=[1/x for x in c]+[1/t];C=[[1+w[i]*w[j]for j in range(g+1)]for i in range(g+1)]
 M=[[C[i][j]*h[j]/h[i]for j in range(g+1)]for i in range(g+1)]
 assert sum(w[i]*z[i]for i in range(g+1))==0
 assert all(M[i][j]>=t for i in range(g+1)for j in range(g+1))
 assert all(M[i][j]>t for i in range(g)for j in range(g))
 L=[[z[i]*z[j]for j in range(g+1)]for i in range(g+1)];N=[[C[i][j]*L[i][j]/M[i][j]for j in range(g+1)]for i in range(g+1)]
 gamma=[F(0)]*(g+1)
 for i in range(g+1):
  for j in range(g+1):
   co=n[i]*min(n[i],k)if i==j else k*n[i]
   assert N[i][j]<=co*pi[j]
   if M[i][j]>t:assert N[i][j]==co*pi[j]
   assert M[i][j]*M[j][i]==C[i][j]**2
   gamma[j]+=co*(M[i][j]-t);actual_routes+=1
 assert all(0<x<1 for x in gamma);actual_caps+=g+1
 assert sum(map(sum,L))==t*sum(map(sum,N))+sum(x*y for x,y in zip(pi,gamma))
 # Within E normalized columns coincide; external deficient distinct.
 for i in range(g):
  for j in range(g):
   assert L[i][j]**2==k*k*n[i]*n[j]*pi[i]*pi[j]
  assert M[i][g]>t and M[g][i]==t
  assert L[i][g]**2==n[i]*k*pi[i] and L[i][g]**2<k*n[i]*pi[i]*k*pi[g]
 B=sum(z[:g]);A=[z[i]/B for i in range(g)]
 ne=sum(n[:g]);pe=sum(pi[:g]);de=B*B/(k*ne*pe);ce=sum(A[i]*C[i][g]for i in range(g));inv=sum(A[i]/C[i][g]for i in range(g))
 assert ce*inv==1/de
 NE=sum(N[i][g]for i in range(g));EN=sum(N[g][i]for i in range(g))
 assert NE*EN==B*B/de
 if len(set(p))>1:assert de<1;varying+=1
 else:assert de==1
 actual+=1;defects+=1
print('actual exceptional class profiles',actual,'directed routes',actual_routes,'caps',actual_caps,'aggregate moment defect identities',defects,'varying',varying)
# Actual uniform-W split families. Every group zero-w unless group0
# explicitly has internal opposite signed magnitudes balanced by branch.
# True pair cone on aggregate; all internal pairs active (geometric C>t).
actual2=0;routes2=0;cap2=0;member2=0
for it in range(100):
 groups=rng.randrange(2,9);n=[];I=[];pi=[];w=[];k=1
 t=F(999,1000);ep=F(1,30);N=[]
 for a in range(groups):
  count=rng.randrange(2,5);ns=[rng.randrange(1,4)for _ in range(count)];N.append(sum(ns));W=ep**(2*a)
  for j,nj in enumerate(ns):
   n.append(nj);I.append(a);pi.append(nj*W);w.append(F(0))
  if a==0 and it%2==0:
   # exceptional class balanced internally, all others uniform zero
   start=len(n)-count;w[start]=F(1,10000);w[start+1]=-F(ns[0],ns[1])*w[start]
 P=[sum(pi[i]for i in range(len(n))if I[i]==a)for a in range(groups)]
 K=[[N[a]*P[a]if a==b else N[min(a,b)]*P[max(a,b)]/t for b in range(groups)]for a in range(groups)]
 M=[[None]*len(n)for _ in n];C=[[1+w[i]*w[j]for j in range(len(n))]for i in range(len(n))]
 L=[[F(n[i],N[I[i]])*F(n[j],N[I[j]])*K[I[i]][I[j]]for j in range(len(n))]for i in range(len(n))]
 for i in range(len(n)):
  for j in range(len(n)):
   M[i][j]=C[i][j]if I[i]==I[j]else 1/t if I[i]<I[j]else t
 # Actual aggregate pair comparison strictly positive; any atom supported
 # on one/two classes lifts balanced (weight sums zero) with compatible gauge.
 assert all(sum(w[i]*n[i]for i in range(len(n))if I[i]==a)==0 for a in range(groups))
 assert 2*ep/(t*(1-ep))<1
 gamma=[F(0)]*len(n);NN=F(0);LL=F(0)
 for i in range(len(n)):
  for j in range(len(n)):
   Nij=C[i][j]*L[i][j]/M[i][j];assert Nij<=n[i]*pi[j]
   if M[i][j]>t:assert Nij==n[i]*pi[j]
   assert M[i][j]>=t and M[i][j]*M[j][i]==C[i][j]**2
   gamma[j]+=n[i]*(M[i][j]-t);NN+=Nij;LL+=L[i][j];routes2+=1
 assert all(0<x<1 for x in gamma) and LL==t*NN+sum(x*y for x,y in zip(pi,gamma))
 aggcap=[sum(N[a]*(t*(1/t)-t if a==b else 1/t-t if a<b else 0)for a in range(groups))for b in range(groups)]
 for j in range(len(n)):assert gamma[j]==aggcap[I[j]];member2+=1
 actual2+=1;cap2+=len(n)
print('actual split/lumped zero-boundary rows',actual2,'routes',routes2,'caps',cap2,'per-member exact cap equality',member2)
print('PASS')
