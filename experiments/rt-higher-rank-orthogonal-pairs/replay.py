"""Exact higher-rank orthogonal signed-pair full unit-cap family."""
from fractions import Fraction as F
from math import gcd,isqrt
from random import Random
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
def family(r,z):
 groups=[2]*r+[1]*z;R=len(groups);m=sum(groups);k=100*m;H=1000*m;D=k*k*H+1;delta=F(1,D);t=1-delta;ep=F(1,10*m)
 label=[];grp=[];pi=[]
 for g,size in enumerate(groups):
  label.append(list(range(len(pi),len(pi)+size)))
  grp.extend([g]*size);pi.extend([ep**(2*g)]*size)
 S=[F(0)]*m
 C=[[1+delta if i==j and groups[grp[i]]==2 else t if i!=j and grp[i]==grp[j] else F(1)for j in range(m)]for i in range(m)]
 M=[[C[i][i]if i==j else t if grp[i]==grp[j] else 1/t if grp[i]<grp[j] else t for j in range(m)]for i in range(m)]
 K=[[H*k*ep**(2*i)if i==j else H*k*ep**(2*max(i,j))/t for j in range(R)]for i in range(R)]
 h=[ep**(-i)for i in range(R)]
 spend=[[F(0)if i==j else K[i][j]*h[j]/h[i]for j in range(R)]for i in range(R)]
 rem=[K[i][i]-sum(spend[i])for i in range(R)];assert all(x>0 for x in rem)
 atom_count=0;atomN=[[F(0)for j in range(m)]for i in range(m)];mass=F(0);overlap=F(0)
 def atom(rows):
  nonlocal atom_count,mass,overlap
  L={(i,j):v for (a,b),v in rows.items()for i in label[a]for j in label[b]}
  support=sorted(i for (i,j),v in L.items()if i==j and v>0)
  assert len(set(grp[i]for i in support))<=2
  # Every signed-pair coordinate is exactly shared within its group;
  # true balance for each orthogonal feature independent.
  for g in range(r):
   a,b=label[g];assert L.get((a,a),0)==L.get((a,b),0)==L.get((b,b),0)
  root=support[0];gauge={i:M[root][i]/C[root][i]for i in support};total=F(0)
  for (i,j),v in L.items():
   assert gauge[j]/gauge[i]==M[i][j]/C[i][j]
   N=C[i][j]*v/M[i][j];atomN[i][j]+=N;mass+=N;total+=M[i][j]*N
  assert total==sum(L.values());overlap+=total;atom_count+=1
 for i in range(R):
  atom({(i,i):rem[i]})
  for j in range(i+1,R):
   assert spend[i][j]*spend[j][i]==K[i][j]**2
   atom({(i,i):spend[i][j],(j,j):spend[j][i],(i,j):K[i][j],(j,i):K[i][j]})
 routes=0;nofloor=0
 for i in range(m):
  for j in range(m):
   L=K[grp[i]][grp[j]];N=C[i][j]*L/M[i][j]
   assert N==atomN[i][j] and M[i][j]*M[j][i]==C[i][j]**2
   assert N<=k*H*pi[j]
   if M[i][j]>t:assert N==k*H*pi[j]
   if i!=j:assert not (M[i][j]>t and M[j][i]>t)
   S[j]+=k*H*(M[i][j]-t)/delta;routes+=1
 for j in range(m):
  gg=grp[j];e=sum(groups[:gg]);assert S[j]==H*k*((2 if groups[gg]==2 else 1)+2*e)+F(e,k)
 assert overlap==t*mass+sum(pi[i]*delta*S[i]for i in range(m))
 # Geometric PSD slack is exactly r disjoint 2x2 rank1 blocks.
 for i in range(m):
  for j in range(m):
   exp=delta if i==j and grp[i]<r else -delta if i!=j and grp[i]==grp[j] and grp[i]<r else 0
   assert C[i][j]-1==exp
 # Exact cycle box and ordinary nonnegative Cholesky invariant.
 cycle=0
 for i in range(R):
  j=(i+1)%R;prev=(i-1)%R;Dj=K[i][i]-sum(spend[i][u]for u in range(R)if u not in (i,j,prev))
  assert Dj-K[prev][i]**2/spend[prev][i]>=spend[i][j]>0;cycle+=1
 lam=1/t;a=F(0)
 for _ in range(R):
  assert 0<=a<F(1,2) and lam-a>0
  a=ep**2*(a+(lam-a)**2/(1-a))
  assert a<F(1,2)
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
 for g in range(r):anchor(*label[g],k,k)
 last=label[0][0]
 for g in range(1,R):
  j=label[g][0];a=len(pi);pi.append(pi[last]*ep);S.append(F(0))
  anchor(last,a,10*m*k,k);anchor(a,j,10*m*k,k);last=j
 initial=len(pi);assert anchors==m+R-2 and initial==m+R-1
 assert all(s<D/F(10) and s.denominator<=k for s in S)
 fillers=0;filler_routes=0;singleton_rows=0;maxdepth=0
 def singleton(i,J):
  nonlocal mass,overlap,singleton_rows
  units=0
  for n,mult in compress(J,k):
   cost=n*min(n,k);T=cost*pi[i]
   assert T==t*T+delta*cost*pi[i]
   units+=mult*cost;mass+=mult*T;overlap+=mult*T;singleton_rows+=mult
  assert units==J;S[i]+=units
 for start in range(initial):
  chain,J=pad_counts(S[start],D,k);cur=start;maxdepth=max(maxdepth,len(chain))
  for rr,j,nextS,nfill,x in chain:
   aux=len(pi);pi.append(nfill*k*rr*rr*pi[cur]);S.append(F(0))
   p=pi[cur];N=[[nfill*k*p,x*p],[x*p,nfill*k*rr*rr*p]];M2=[[1+delta*rr,t],[t,1+delta/rr]]
   assert N[0][0]==nfill*k*pi[cur] and N[1][1]==pi[aux]
   assert N[0][1]<=k*nfill*pi[aux] and N[1][0]<=k*pi[cur]
   assert N[0][0]*N[1][1]==N[0][1]**2
   T=sum(map(sum,N));L=sum(M2[i][j]*N[i][j]for i in range(2)for j in range(2))
   assert L==T==t*T+delta*((nfill*k+x)*pi[cur]+(1+1/rr)*pi[aux])
   S[cur]+=nfill*k+x;S[aux]+=1+1/rr;assert S[aux]==nextS
   mass+=T;overlap+=L;fillers+=1;filler_routes+=4;links.append((cur,aux))
   singleton(cur,j);assert S[cur]==D;cur=aux
  singleton(cur,J);assert S[cur]==D
 assert all(s==D for s in S) and all(p>0 for p in pi)
 assert overlap==t*mass+sum(pi)
 seen={0}
 while True:
  nxt=seen|{j for i,j in links if i in seen}|{i for i,j in links if j in seen}
  if nxt==seen:break
  seen=nxt
 assert len(seen)==len(pi) and maxdepth<=1
 assert fillers==m-2 and len(pi)==2*m+R-3
 return [routes,atom_count,cycle,anchors,anchor_routes,fillers,filler_routes,singleton_rows,len(pi),R*(R-1)//2,R]
total=[0]*11;all_nonzero=0;families=0
for r in range(2,19):
 for z in (0,1,3):
  if r+z<3:continue
  v=family(r,z);families+=1;all_nonzero+=z==0
  for i in range(len(v)):total[i]+=v[i]
print('actual higher-rank full-unit families',families,'all-nonzero',all_nonzero,'rank r up to18')
print('target routes, baseline atoms, cycle boxes, anchors, anchor routes, fillers, filler routes, singleton rows, exact unit caps, exact target contacts, ordinary target ranks',total)
# Asymmetric paired magnitudes P_hQ_h=δ (C diagonal residuals δη and δ/η),
# integer mixed branch ranks where pair q's agree. Calibrated local caps here;
# not additional full-unit construction or all-price assertion.
rng=Random(29018);asym=0;routes=0;caps=0;unequal=0
for it in range(100):
 r=rng.randrange(2,7);z=rng.randrange(0,3);groups=[2]*r+[1]*z;R=r+z;m=2*r+z
 if R<3:continue
 k=rng.randrange(2,6);delta=F(1,100000*m*m*k*k);t=1-delta;ep=F(1,100*k*m)
 n=[];pi=[];eta=[];labels=[];grp=[];rep=[]
 for g,size in enumerate(groups):
  a=rng.randrange(1,3*k+1)
  nn=[a]
  if size==2:nn.append(rng.randrange(k,3*k+1)if a>=k else a)
  rep.append(len(n));labels.append(list(range(len(n),len(n)+size)))
  if size==2 and nn[0]!=nn[1]:unequal+=1
  for nn0 in nn:n.append(nn0);pi.append(nn0*ep**(2*g));eta.append(F(nn0,a));grp.append(g)
 q=[min(x,k)for x in n]
 K=[[n[rep[i]]*q[rep[i]]*pi[rep[i]]if i==j else F(k)*n[rep[min(i,j)]]*pi[rep[max(i,j)]]/t for j in range(R)]for i in range(R)]
 assert 2*k*ep/(t*(1-ep))<1
 C=[[F(1)for j in range(m)]for i in range(m)]
 for g in range(r):
  i,j=labels[g];C[i][i]=1+delta*eta[j];C[j][j]=1+delta/eta[j];C[i][j]=C[j][i]=t
 M=[[C[i][i]if i==j else t if grp[i]==grp[j]else 1/t if grp[i]<grp[j]else t for j in range(m)]for i in range(m)]
 gamma=[F(0)]*m;NN=F(0);LL=F(0)
 for i in range(m):
  for j in range(m):
   L=eta[i]*eta[j]*K[grp[i]][grp[j]];N=C[i][j]*L/M[i][j]
   cost=n[i]*q[i]if i==j else k*n[i]
   assert N<=cost*pi[j]
   if M[i][j]>t:assert N==cost*pi[j]
   assert M[i][j]*M[j][i]==C[i][j]**2
   gamma[j]+=cost*(M[i][j]-t);NN+=N;LL+=L;routes+=1
 assert all(0<x<1 for x in gamma) and LL==t*NN+sum(x*y for x,y in zip(pi,gamma))
 asym+=1;caps+=m
print('asymmetric mixed rank paired geometry calibrated local rows',asym,'unequal paired branches',unequal,'routes',routes,'caps',caps)
print('PASS')
