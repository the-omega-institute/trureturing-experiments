from itertools import combinations,product
from collections import defaultdict
import random
rng=random.Random(9151)
stats=dict(parameter_panels=0,tables=0,jacobi=0,torsion=0,tame=0,census=0)
def teich(p):
 g=next(i for i in range(2,p)if len({pow(i,j,p)for j in range(p-1)})==p-1)
 return next(g+k*p for k in range(p)if pow(g+k*p,p-1,p*p)==1)
def model(p,a,I,psi,P,Q,V,S,H,T):
 N=8;x,y,c,u,v=range(5);Z=dict(zip(I,[5,6]));w=7;m=p**(a-1)
 tab={}
 def setb(i,j,k,z=1):
  if not z:return
  U=tab.setdefault((i,j),[0]*N);U[k]+=z
  U=tab.setdefault((j,i),[0]*N);U[k]-=z
 setb(x,y,c);setb(x,c,u);setb(y,c,v)
 missing=next(j for j in [1,2,3]if j not in I)
 for j,pairs in [(1,[(x,u)]),(2,[(x,v),(y,u)]),(3,[(y,v)])]:
  for b,d in pairs:
   if j in I:setb(b,d,Z[j])
   elif j==psi:setb(b,d,w,H)
 for j in I:
  setb(x,Z[j],w,P.get(j,0));setb(y,Z[j],w,Q.get(j,0))
 setb(c,u,w,P.get(2,0)-Q.get(1,0));setb(c,v,w,P.get(3,0)-Q.get(2,0))
 rel=[[0]*N for _ in range(N)];rel[y][u]=V
 if 1 in I:
  rel[y][Z[1]]=S;rel[c][Z[1]]=V
 rel[y][w]=T;rel[c][w]=S*P.get(1,0)
 rel[u][w]=V*P.get(1,0);rel[v][w]=V*Q.get(1,0)
 # Potential missing [x,u] correction to pc would involve V*H, but V=0 if z1 absent.
 mod=[m]+[p]*(N-1)
 def red(v):
  v=v.copy()
  for i,q in enumerate(mod):
   k,v[i]=divmod(v[i],q)
   for j in range(i+1,N):v[j]+=k*rel[i][j]
  return v
 def zero(v):return not any(red(v))
 def bracket(i,v):
  A=[0]*N
  for j,t in enumerate(v):
   if t:
    for k,s in enumerate(tab.get((i,j),[0]*N)):A[k]+=t*s
  return A
 def e(i):return [int(i==j)for j in range(N)]
 for i,j in product(range(N),repeat=2):
  r=rel[j].copy();r[j]-=mod[j];assert zero(bracket(i,r));stats['torsion']+=1
 for i,j,k in product(range(N),repeat=3):
  A=[0]*N
  for q,r,s in [(i,j,k),(j,k,i),(k,i,j)]:A=[a+b for a,b in zip(A,bracket(q,bracket(r,e(s))))]
  assert zero(A);stats['jacobi']+=1
 r0=teich(p);r=next(r0+k*p*p for k in range(p)if pow(r0+k*p*p,p-1,p**3)==1)
 ch=[0,1,1,1,2]+list(I)+[psi]
 for (i,j),v in tab.items():
  assert zero([t*(r**(ch[i]+ch[j])-r**ch[k])for k,t in enumerate(v)]);stats['tame']+=1
 for i in range(N):
  A=[t*r**ch[k]for k,t in enumerate(rel[i])];A[i]-=mod[i]*r**ch[i];assert zero(A);stats['tame']+=1
 stats['tables']+=1
for p in [7,11,13,17,19]:
 for a in [2,3]:
  totals={}
  for I in combinations([1,2,3],2):
   counts=defaultdict(int);panels=defaultdict(list)
   for psi in sorted(set(I)|{i+1 for i in I}):
    dirs=[]
    if psi in I:dirs.append(('P',psi))
    if psi-1 in I:dirs.append(('Q',psi-1))
    assert len(dirs)in [1,2]
    for vals in ([(1,)] if len(dirs)==1 else [(1,b)for b in range(p)]+[(0,1)]):
     P={};Q={}
     for (sig,j),v in zip(dirs,vals):
      (P if sig=='P'else Q)[j]=v
     for V in (range(p)if I==(1,3)and a>2 else [0]):
      for S in (range(p)if 1 in I else [0]):
       mul=p**3 if 1 in I else p**4
       for H in (range(p)if psi not in I and psi in [1,2,3]else [0]):
        if (V*H*(psi==2 and 2 not in I)+S*Q.get(1,0))%p:continue
        if a==2 and S*P.get(1,0)%p:continue
        counts[psi]+=mul*p # one χ Bockstein choice or fixed non-χ group, p lifts
        panels[psi].append((P,Q,V,S,H));stats['parameter_panels']+=1
   for psi,ps in panels.items():
    for P,Q,V,S,H in rng.sample(ps,min(12,len(ps))):
     model(p,a,I,psi,P,Q,V,S,H,rng.randrange(p)if psi==1 else 0)
   if I==(1,2):
    assert dict(counts)=={1:p**(4 if a==2 else 5),2:2*p**5,3:p**6}
   elif I==(1,3):
    assert dict(counts)=={1:p**(4 if a==2 else 6),2:p**(5 if a==2 else 6),3:p**(5 if a==2 else 6),4:p**(5 if a==2 else 6)}
   else:assert dict(counts)=={2:p**5,3:(p+1)*p**5,4:p**5}
   totals[I]=sum(counts.values());stats['census']+=1
  # Other case γ4 line, terminal rank2: old i1 etc via pair of d6 constituents.
  t1=p**5 if a==2 else p**6;t2=p**6;t3=p**6
  total=sum(totals.values())+t1+t2+t3
  assert total==(2*p**4+9*p**5+4*p**6 if a==2 else 6*p**5+9*p**6)
  stats['census']+=1
print('PASS',stats)
