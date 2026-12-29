"""Exact one-auxiliary mixed-rank unit-cap completion and greedy square padding."""
from fractions import Fraction as F
from math import gcd,isqrt
def compress(J,k):
 assert isinstance(J,int) and J>=0
 out=[]
 if J>=k*k:
  n,J=divmod(J,k);assert n>=k;out.append((n,1))
 # Explicit greedy square singleton decomposition.
 while J:
  n=isqrt(J);assert 1<=n<k
  out.append((n,1));J-=n*n
 return out
def pad_counts(S,D,k):
 R=D-S; assert 0<R<=D
 if R.denominator==1:return [],int(R)
 f=R-int(R);a,b=f.numerator,f.denominator;x=1+f
 step=(a+b)//gcd(k,a+b);n=step*((k+step-1)//step)
 assert k<=n<=k+step-1 and (n*k)%(a+b)==0
 r=x/(n*k);p=R-n*k-x;aux=1+1/r
 assert 1<x<=k and r>0
 assert p.denominator==1 and p>=0 and aux.denominator==1 and aux<D
 return [(r,int(p),aux,n,x)],int(D-aux)
# General denominator lemma: denominators may exceed k; choose enough
# remaining budget for the exact mixed-rank one-step completion.
general=0;maxden=0;greedy_checks=0
for k in (2,3,5,10,25,100):
 for b in range(2,151):
  for a in range(1,b):
   if gcd(a,b)!=1:continue
   S=F(37)+F(a,b);D=k*(k+2*b)+100
   chain,J=pad_counts(S,D,k);assert len(chain)==1
   r,j,aux,n,x=chain[0]
   assert S+n*k+x+j==D and aux+J==D
   for R in (j,J):
    rows=compress(R,k)
    assert sum(n0*min(n0,k)*q for n0,q in rows)==R
    greedy_checks+=1
   assert b==(D-S).denominator
   general+=1;maxden=max(maxden,b)
print('general allowance one-aux denominator tests',general,'greedy compressions',greedy_checks,'max denominator',maxden)
def family(m):
 k=100*m;H=1000*m;D=k*k*H+1;delta=F(1,D);t=1-delta;ep=F(1,10*m)
 pi=[F(1),F(1)]+[ep**(2*j)for j in range(1,m-1)];S=[F(0)]*m
 C=[[F(1)for j in range(m)]for i in range(m)];C[0][0]=C[1][1]=1+delta;C[0][1]=C[1][0]=t
 M=[[C[i][i]if i==j else (1/t if i<j and (i,j)!=(0,1)else t)for j in range(m)]for i in range(m)]
 R=m-1;K=[[H*k*ep**(2*i)if i==j else H*k*ep**(2*max(i,j))/t for j in range(R)]for i in range(R)]
 h=[ep**(-i)for i in range(R)]
 spend=[[F(0)if i==j else K[i][j]*h[j]/h[i]for j in range(R)]for i in range(R)]
 rem=[K[i][i]-sum(spend[i])for i in range(R)];assert all(x>0 for x in rem)
 # Baseline true law from pair cone, not the minimum factor count.
 atom_count=0;atomN=[[F(0)for j in range(m)]for i in range(m)];mass=F(0);overlap=F(0)
 labels=[[0,1]]+[[i]for i in range(2,m)]
 def atom(rows):
  nonlocal atom_count,mass,overlap
  L={(i,j):v for (a,b),v in rows.items() for i in labels[a]for j in labels[b]}
  support=sorted(i for (i,j),v in L.items()if i==j and v>0)
  # signed balance encoded by identical signed coordinates; actual
  # geometric mismatch ratios verified directly on supported pairs
  assert L.get((0,0),0)==L.get((0,1),0)==L.get((1,1),0)
  a=support[0];gauge={i:M[a][i]/C[a][i]for i in support}
  total=F(0)
  for (i,j),v in L.items():
   assert gauge[j]/gauge[i]==M[i][j]/C[i][j]
   N=C[i][j]*v/M[i][j];atomN[i][j]+=N;mass+=N;total+=M[i][j]*N
  assert total==sum(L.values());overlap+=total;atom_count+=1
 for i in range(R):
  atom({(i,i):rem[i]})
  for j in range(i+1,R):
   assert spend[i][j]*spend[j][i]==K[i][j]**2
   atom({(i,i):spend[i][j],(j,j):spend[j][i],(i,j):K[i][j],(j,i):K[i][j]})
 routes=0
 for i in range(m):
  for j in range(m):
   a=0 if i<2 else i-1;b=0 if j<2 else j-1
   N=C[i][j]*K[a][b]/M[i][j]
   assert N==atomN[i][j] and M[i][j]*M[j][i]==C[i][j]**2
   assert N<=k*H*pi[j]
   if M[i][j]>t:assert N==k*H*pi[j]
   S[j]+=k*H*(M[i][j]-t)/delta;routes+=1
 assert S[:2]==[2*H*k]*2
 for j in range(1,m-1):assert S[j+1]==H*k*(2*j+3)+F(j+1,k)
 # exact initial target dual equality with partial spends
 assert overlap==t*mass+sum(pi[i]*delta*S[i]for i in range(m))
 # Actual Hamilton cycle fixed-point invariant boxes, rank recurrence.
 cycle=0
 if R>=3:
  for i in range(R):
   j=(i+1)%R;prev=(i-1)%R;Dj=K[i][i]-sum(spend[i][u]for u in range(R)if u not in (i,j,prev))
   assert Dj-K[prev][i]**2/spend[prev][i]>=spend[i][j]>0;cycle+=1
 lam=1/t;a=F(0)
 for _ in range(R):
  assert 0<=a<F(1,2) and lam-a>0
  a=ep**2*(a+(lam-a)**2/(1-a))
  assert a<F(1,2)
 # full-rank anchors force all original prices
 anchors=0;anchor_routes=0;links=[]
 def anchor(i,j,ni,nj):
  nonlocal mass,overlap,anchors,anchor_routes
  assert ni>=k and nj>=k and pi[i]/ni==pi[j]/nj
  N=[[k*ni*pi[i],k*ni*pi[j]],[k*nj*pi[i],k*nj*pi[j]]]
  assert N[0][1]==N[1][0] and N[0][0]*N[1][1]==N[0][1]**2
  T=sum(map(sum,N));mass+=T;overlap+=T
  units=k*(ni+nj);S[i]+=units;S[j]+=units
  assert T==t*T+delta*units*(pi[i]+pi[j])
  anchors+=1;anchor_routes+=4;links.append((i,j))
 anchor(0,1,k,k);last=0
 for j in range(2,m):
  a=len(pi);pi.append(pi[last]*ep);S.append(F(0));anchor(last,a,10*m*k,k);anchor(a,j,10*m*k,k);last=j
 initial=len(pi);assert anchors==2*m-3
 assert all(s<D/F(10) and s.denominator<=k for s in S)
 fillers=0;filler_routes=0;singleton_rows=0;singleton_large=0;maxdepth=0
 def singleton(i,J):
  nonlocal mass,overlap,singleton_rows,singleton_large
  units=0
  for n,mult in compress(J,k):
   assert n>=1 and mult>=0
   cost=n*min(n,k);T=cost*pi[i]
   assert T==t*T+delta*cost*pi[i]
   units+=mult*cost;mass+=mult*T;overlap+=mult*T
   singleton_rows+=mult;singleton_large+=int(n>=k and mult>0)
  assert units==J;S[i]+=units
 for start in range(initial):
  chain,J=pad_counts(S[start],D,k);cur=start;maxdepth=max(maxdepth,len(chain))
  for r,j,nextS,nfill,x in chain:
   aux=len(pi);pi.append(nfill*k*r*r*pi[cur]);S.append(F(0))
   p=pi[cur];N=[[nfill*k*p,x*p],[x*p,nfill*k*r*r*p]];M2=[[1+delta*r,t],[t,1+delta/r]]
   assert N[0][0]==nfill*k*pi[cur] and N[1][1]==pi[aux]
   assert N[0][1]<=k*nfill*pi[aux] and N[1][0]<=k*pi[cur]
   assert N[0][0]*N[1][1]==N[0][1]**2
   T=sum(map(sum,N));L=sum(M2[i][j]*N[i][j]for i in range(2)for j in range(2))
   assert L==T
   assert L==t*T+delta*((nfill*k+x)*pi[cur]+(1+1/r)*pi[aux])
   S[cur]+=nfill*k+x;S[aux]+=1+1/r;assert S[aux]==nextS
   mass+=T;overlap+=L;fillers+=1;filler_routes+=4;links.append((cur,aux))
   singleton(cur,j);assert S[cur]==D;cur=aux
  singleton(cur,J);assert S[cur]==D
 assert all(s==D for s in S) and all(p>0 for p in pi)
 assert fillers==m-2 and len(pi)==3*m-4 and maxdepth==1
 assert overlap==t*mass+sum(pi)
 # underlying price-propagation graph connected
 seen={0}
 while True:
  nxt=seen|{j for i,j in links if i in seen}|{i for i,j in links if j in seen}
  if nxt==seen:break
  seen=nxt
 assert len(seen)==len(pi)
 return [routes,atom_count,cycle,anchors,anchor_routes,fillers,filler_routes,singleton_rows,singleton_large,len(pi),maxdepth]
total=[0]*11;matched=[0]*11;maxdepth=0
for m in range(3,46):
 z=family(m)
 for i in range(10):total[i]+=z[i]
 if m<=30:
  for i in range(10):matched[i]+=z[i]
 maxdepth=max(maxdepth,z[10])
print('43 one-auxiliary full-unit-cap physical families m=3..45')
print('target routes, baseline atoms, cycle boxes, anchors, anchor routes, filler rows, filler routes, singleton rows, large singleton rows, exact unit caps',total[:10],'max depth',maxdepth)
print('matched m3..30 totals',matched[:10])
print('PASS')
