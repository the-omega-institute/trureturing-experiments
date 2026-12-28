# Independent exact sparse pair-graph fill + balanced-incidence rank audit.
from fractions import Fraction as Q
from itertools import combinations
C=dict(graphs=0,components=0,incidence=0,edges=0,trees=0,PDtrees=0,cyclic=0,leaves=0,cycle_boxes=0,cycle_signs=0)
def rank(a):
 a=[list(map(Q,r))for r in a];i=0
 for j in range(len(a[0])if a else 0):
  k=next((k for k in range(i,len(a))if a[k][j]),None)
  if k is None:continue
  a[i],a[k]=a[k],a[i];v=a[i][j];a[i]=[x/v for x in a[i]]
  for k in range(i+1,len(a)):
   v=a[k][j]
   if v:a[k]=[x-v*y for x,y in zip(a[k],a[i])]
  i+=1
  if i==len(a):break
 return i
def key(i,j):return tuple(sorted((i,j)))
for n in range(1,6):
 allE=list(combinations(range(n),2))
 for mask in range(1<<len(allE)):
  E=[e for i,e in enumerate(allE)if mask>>i&1];adj={i:set()for i in range(n)}
  for a,b in E:adj[a].add(b);adj[b].add(a)
  left=set(range(n));comps=[]
  while left:
   g=[min(left)];left.remove(g[0])
   for i in g:
    for j in adj[i]:
     if j in left:left.remove(j);g.append(j)
   comps.append(g)
  inc=[[int(i==a)-int(i==b)for a,b in E]for i in range(n)]
  assert rank(inc)==n-len(comps);C['incidence']+=1;C['edges']+=len(E)
  for V in comps:
   es=[e for e in E if e[0]in V];s=len(V);C['components']+=1
   w={i:Q(1+(i+mask)%5)for i in V}
   c={(a,b):Q(1+(a+2*b+mask)%7,11)for a,b in es}
   spend=lambda i,j:c[key(i,j)]*w[j]/w[i]
   for slack in [0,1]:
    d={i:sum(spend(i,j)for j in adj[i])+Q(slack if i==V[0]else 0)for i in V}
    if s==1:d[V[0]]=Q(1)
    H=[[d[i]if i==j else c.get(key(i,j),Q(0))for j in V]for i in V]
    K=[[d[i]if i==j else -c.get(key(i,j),Q(0))for j in V]for i in V]
    assert rank(K)==(s if slack or s==1 else s-1)
    if len(es)==s-1:
     C['trees']+=1;assert rank(H)==rank(K)
     if slack or s==1:C['PDtrees']+=1
     chosen=set(es)
    else:
     C['cyclic']+=1;seen={V[0]};queue=[V[0]];chosen=set()
     for i in queue:
      for j in adj[i]:
       if j not in seen:seen.add(j);queue.append(j);chosen.add(key(i,j))
     chosen.add(next(e for e in es if e not in chosen))
    remain=d.copy();T={i:set()for i in V}
    for i,j in es:
     if (i,j)in chosen:T[i].add(j);T[j].add(i)
     else:remain[i]-=spend(i,j);remain[j]-=spend(j,i)
    count=0
    while any(len(x)==1 for x in T.values()):
     i=next(i for i in T if len(T[i])==1);j=next(iter(T[i]))
     assert remain[i]>=spend(i,j)>0
     remain[j]-=c[key(i,j)]**2/remain[i];T[j].remove(i);del T[i];del remain[i];count+=1;C['leaves']+=1
     assert remain[j]>=sum(spend(j,k)for k in T[j])
    if len(es)==s-1:
     assert len(T)==1 and count==s-1
     a=next(iter(T));assert (remain[a]>0)==bool(slack or s==1)
    else:
     assert len(T)>=3 and all(len(x)==2 for x in T.values())
     seq=[next(iter(T))];prev=None
     while True:
      nxt=next(i for i in T[seq[-1]]if i!=prev)
      if nxt==seq[0]:break
      prev=seq[-1];seq.append(nxt)
     assert len(seq)==len(T)
     u={a:spend(a,seq[(i+1)%len(seq)])for i,a in enumerate(seq)}
     A,B,D,E0=Q(1),Q(0),Q(0),Q(1)
     for k in range(1,len(seq)+1):
      a=seq[k%len(seq)];p=seq[k-1];ss=c[key(a,p)]**2
      assert u[a]<=remain[a]-ss/u[p]<=remain[a]
      A,B,D,E0=remain[a]*A-ss*D,remain[a]*B-ss*E0,A,B;C['cycle_boxes']+=1
     for x,sg in [(u[seq[0]],-1),(remain[seq[0]],1)]:
      assert D*x+E0>0 and sg*(D*x*x+(E0-A)*x-B)>=0;C['cycle_signs']+=1
  C['graphs']+=1
print(C)
