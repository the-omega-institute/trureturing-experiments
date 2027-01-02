# Mixed degree 6/7/8 compact and degree 6/7 cusped actual carriers.
# Raw face permutations p map source vertex label to target vertex label.
from itertools import combinations
from collections import defaultdict, Counter
from fractions import Fraction as Q

RAW678 = [
(14,0,7,0,0,1,2,3),(8,0,2,0,0,2,3,1),(3,0,4,0,0,3,2,1),(15,0,12,0,0,2,3,1),
(13,0,1,0,0,1,3,2),(11,0,6,0,0,2,1,3),(0,0,9,0,0,1,2,3),(10,0,5,0,0,1,2,3),
(8,1,2,1,0,1,3,2),(6,2,15,1,0,2,1,3),(12,1,5,1,0,1,3,2),(12,2,5,2,0,3,2,1),
(1,3,3,1,0,3,2,1),(9,2,0,1,0,2,1,3),(14,3,11,3,0,1,2,3),(1,2,9,1,0,3,1,2),
(5,3,15,2,0,1,3,2),(10,3,13,1,0,3,2,1),(6,3,8,3,0,1,2,3),(14,1,10,2,0,2,3,1),
(7,3,2,2,0,3,1,2),(13,3,3,2,0,1,3,2),(6,1,15,3,0,3,2,1),(4,3,2,3,0,1,2,3),
(8,2,7,2,0,1,2,3),(11,1,7,1,0,1,3,2),(0,2,4,2,0,1,2,3),(13,2,14,2,0,3,2,1),
(10,1,4,1,0,1,3,2),(12,3,9,3,0,2,1,3),(11,2,3,3,0,1,3,2),(1,1,0,3,0,3,1,2)]
PORT=[2,6,7,4,11,9,1,3,10,0,8,5]
CHOICE=[0,0,0,0,0,0,1,0,1,0,0,0]
FLIP=[1,1,0,1,1,1,1,1,1,1,1,1]
def pm(f,g,src,dst):
 p=[None]*4;p[f]=g
 for i,j in zip(src,dst):p[i]=j
 assert sorted(p)==list(range(4));return p
def pure_base():
 # core label0; first layer 1..4; four pairs of twin tetra 5..12.
 P=[];trace={};match={};h=[[j for j in range(4) if j!=f] for f in range(4)]
 for f in range(4):P.append((0,f,1+f,3,pm(f,3,h[f],range(3))))
 for k in range(4):P.append((5+2*k,3,6+2*k,3,[0,1,2,3]))
 for x in range(12):
  f,i=divmod(x,3);p=PORT[x];k,j=divmod(p,3)
  a,b=[q for q in range(3) if q!=i];aa,bb=[q for q in range(3) if q!=j]
  if FLIP[x]:aa,bb=bb,aa
  P.append((1+f,i,5+2*k+CHOICE[p],j,pm(i,j,[a,b,3],[aa,bb,3])))
  assert h[f][a]<h[f][b]
  trace[x]=(5+2*k+1-CHOICE[p],j,aa,bb)
  g=h[f][i];match[x]=3*g+h[g].index(f)
 for x,y in match.items():
  assert match[y]==x
  if x<y:
   t,i,a,b=trace[x];u,j,aa,bb=trace[y]
   P.append((t,i,u,j,pm(i,j,[a,b,3],[aa,bb,3])))
 assert len(P)==26
 return P
class DS:
 def __init__(self,n):self.a=list(range(n))
 def f(self,i):
  while self.a[i]!=i:self.a[i]=self.a[self.a[i]];i=self.a[i]
  return i
 def u(self,i,j):
  i,j=self.f(i),self.f(j)
  if i!=j:self.a[j]=i
def sign(p):return (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
def verify(N,P,typ,expectorient):
 # typ(t,i) is I truth; core tets have all False.
 E=list(combinations(range(4),2));ei={e:i for i,e in enumerate(E)}
 F=set(); T=DS(N);V=DS(4*N);G=DS(6*N);O=DS(12*N);adj=defaultdict(list)
 link_cycle_degree=[0]*(12*N)
 for t,f,u,g,p in P:
  assert p[f]==g and (t,f)!=(u,g) and (t,f) not in F and (u,g) not in F
  F.update([(t,f),(u,g)]);T.u(t,u)
  r=-sign(p);adj[t].append((u,r));adj[u].append((t,r))
  for i in range(4):
   if i!=f:assert typ(t,i)==typ(u,p[i]);V.u(4*t+i,4*u+p[i])
  for i,(a,b) in enumerate(E):
   if f in (a,b):continue
   aa,bb=p[a],p[b];j=ei[tuple(sorted((aa,bb)))];G.u(6*t+i,6*u+j)
   for h in (0,1):
    x=12*t+2*i+h;y=12*u+2*j+(h^(aa>bb))
    O.u(x,y);link_cycle_degree[x]+=1;link_cycle_degree[y]+=1
 assert len(F)==4*N and len({T.f(t) for t in range(N)})==1
 assert all(O.f(2*j)!=O.f(2*j+1) for j in range(6*N))
 # each vertex of a truncation-link triangle has two cycle-side incidences;
 # connected components by O therefore have a circular link, allowing loops.
 assert all(d==2 for d in link_cycle_degree)
 o=True;signs={0:1};todo=[0]
 while todo:
  t=todo.pop()
  for u,r in adj[t]:
   if u not in signs:signs[u]=r*signs[t];todo.append(u)
   elif signs[u]!=r*signs[t]:o=False
 assert o==expectorient
 es=defaultdict(list);vs=defaultdict(list);ends=defaultdict(set);colors=defaultdict(set)
 for t in range(N):
  for i in range(4):
   k=V.f(4*t+i);vs[k].append((t,i));colors[k].add(typ(t,i))
  for j,(a,b) in enumerate(E):
   es[G.f(6*t+j)].append((t,j));ends[V.f(4*t+a)].add(O.f(12*t+2*j));ends[V.f(4*t+b)].add(O.f(12*t+2*j+1))
 hist=Counter();roles=Counter()
 assert all(len(c)==1 for c in colors.values())
 for e,occ in es.items():
  t,j=occ[0];a,b=E[j];hi=typ(t,a) or typ(t,b)
  assert not (typ(t,a) and typ(t,b))
  for u,k in occ:
   c,d=E[k];assert (typ(u,c) or typ(u,d))==hi
  hist[len(occ)]+=1;roles[('HI' if hi else 'HH',len(occ))]+=1
  if typ.__name__.startswith('pure') and not hi:
   assert len(occ)==7 and sum(not any(typ(u,i) for i in range(4)) for u,k in occ)==1
 links=sorted(('I' if next(iter(colors[k])) else 'H',len(v),len(ends[k]),Q(len(ends[k]))-Q(len(v),2)) for k,v in vs.items())
 print('PASS topology N',N,'orientable',o,'hist',dict(hist),'roles',dict(roles),'links',links)
 return hist,roles,links
def lift(P):
 R=[]
 for s in (0,1):
  for t,f,u,g,p in P:
   r=s^(sign(p)==1);R.append((2*t+s,f,2*u+r,g,p))
 return R
def pure_type(t,i):return t!=0 and i==3
def pure_lift(t,i):return t//2!=0 and i==3
def compact_type(t,i):return i==0
P=pure_base()
h,r,l=verify(13,P,pure_type,False)
assert h==Counter({6:6,7:6}) and l==[('H',40,18,-2),('I',12,6,0)]
h,r,l=verify(26,lift(P),pure_lift,True)
assert h==Counter({6:12,7:12}) and all(c<=0 for _,_,_,c in l)
assert l==[('H',80,36,-4),('I',24,12,0)]
P=[(t,f,u,g,list(p)) for t,f,u,g,*p in RAW678]
h,r,l=verify(16,P,compact_type,False)
assert h==Counter({6:1,7:6,8:6}) and l==[('H',48,19,-5),('I',16,7,-1)]
h,r,l=verify(32,lift(P),compact_type,True)
assert h==Counter({6:2,7:12,8:12}) and l==[('H',96,38,-10),('I',32,14,-2)]
# Exact analytic constants used in m3 volume margin.
assert Q(50,143)>Q(59,100)**2
assert Q(7,4)**2>3
assert Q(2)*(Q(1,3)+Q(1,81))==Q(56,81)
assert 3*Q(56,81)+Q(5,81)==Q(173,81)
assert Q(2)*Q(8,7)*Q(9,100)==Q(36,175)
assert Q(1,2)*Q(173,162)*Q(36,175)==Q(173,1575)
x=Q(173,1575)-Q(22,7)*(Q(1,1344)+Q(25,768))
assert x==Q(7333,1411200)>Q(1,200)
print('PASS exact compact margin',x)
