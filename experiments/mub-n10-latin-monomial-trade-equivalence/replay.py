from itertools import product,combinations
from functools import lru_cache
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

# exponent tuples in units pi/2: constant, phase exponents.
class Ph:
 def __init__(self,v):self.v=tuple(v)
 def __mul__(self,b):
  if isinstance(b,int):b=one if b==1 else -one
  return Ph(tuple(x+y for x,y in zip(self.v,b.v)))
 __rmul__=__mul__
 def __neg__(self):return Ph((self.v[0]+2,)+self.v[1:])
 def __pow__(self,k):return Ph(tuple(k*x for x in self.v))
def make(p):
 global one,i
 one=Ph((0,)+(0,)*p);i=Ph((1,)+(0,)*p)
 return [Ph((0,)+tuple(int(j==k)for j in range(p)))for k in range(p)]
def D():
 global one,i
 a,b,c=make(3);ba=a**-1;bb=b**-1;bc=c**-1
 # primary Lampio et al p8 D10(3) formula; all entries monomials.
 return [[one]*10,
 [one,-one,-i*a*bb,-i*a,-i*bc,-i,i*bc,i*a,i*a*bb,i],
 [one,-i*b*ba,-one,i*b,i*bc,-i,-i*bc,-i*b,i,i*b*ba],
 [one,-i*ba,i*bb,-one,-i,i,-i,i,-i*bb,i*ba],
 [one,-i*c,i*c,-i,-one,i,i,-i,i*c,-i*c],
 [one,-i,-i,i,i,-one,i,i,-i,-i],
 [one,i*c,-i*c,-i,i,i,-one,-i,-i*c,i*c],
 [one,i*ba,-i*bb,i,-i,i,-i,-one,i*bb,-i*ba],
 [one,i*b*ba,i,-i*b,i*bc,-i,-i*bc,i*b,-one,-i*b*ba],
 [one,i,i*a*bb,i*a,-i*bc,-i,i*bc,-i*a,-i*a*bb,-one]]
def N():
 a,b,c=make(3);ba=a**-1;bb=b**-1
 return [[one]*10,
 [one,one,-one,-one,one,one,-i,-one,-one,i],
 [one,a,c,-i*c,-a,-one,-c,-i*a*b*c,i*a*b*c,i*c],
 [one,-a,-i*c,c,a,-one,-c,i*a*b*c,-i*a*b*c,i*c],
 [one,-i,-i*ba*c,i*ba*c,-one,one,i,b*c,-b*c,-one],
 [one,i*bb,-i*ba*bb*c,i*ba*bb*c,-i*bb,-one,c,-c,i*c,-i*c],
 [one,-i*bb,i*ba*bb*c,-i*ba*bb*c,i*bb,-one,c,i*c,-c,-i*c],
 [one,-one,i*ba*c,-i*ba*c,-i,one,i,-b*c,b*c,-one],
 [one,i,-c,-c,i,-i,-one,c,c,-i],
 [one,-one,i*c,i*c,-one,i,-i,-i*c,-i*c,one]]
def G():
 a,=make(1);ba=a**-1
 A=[one,a,a**2,i*a**3,-i*a**4];B=[one,i*a,-i*a**2,-a**3,i*a**4]
 C=[one,-i*ba**4,-ba**3,i*ba**2,-i*ba];D0=[-one,-i*ba**4,i*ba**3,-ba**2,-ba]
 roll=lambda v,k:v[-k:]+v[:-k] if k else v
 return [roll(A,k)+roll(B,k)for k in range(5)]+[roll(C,k)+roll(D0,k)for k in range(5)]
def run(name,H):
 p=len(H[0][0].v)-1;n=10
 E=[[x.v for x in row]for row in H]
 # Verify literal matrix family Hadamard by grouping each row product by phase powers.
 for u,v in combinations(range(n),2):
  Dct={}
  for c in range(n):
   e=tuple(x-y for x,y in zip(E[u][c],E[v][c]));z=((1,0),(0,1),(-1,0),(0,-1))[e[0]%4]
   a,b=Dct.get(e[1:],(0,0));Dct[e[1:]]=(a+z[0],b+z[1])
  assert all(x==(0,0)for x in Dct.values()),(name,u,v,Dct)
 # column lattice HNF; tuples of basis columns.
 def norm(vs):
  A=Matrix.hstack(*[Matrix(v)for v in vs]);B=hermite_normal_form(A)
  return tuple(tuple(map(int,B[:,j]))for j in range(B.cols))
 start=((0,)*p+(4,),);vertical=(0,)*p+(2,)
 @lru_cache(maxsize=500000)
 def add(HN,v):
  if not any(v[:-1]):return HN if v[-1]%4==0 else None
  K=norm(HN+(v,))
  if norm(K+(vertical,))==K:return None
  return K
 def eq(i,c,j,d):
  v=tuple(E[i][d][k]-E[j][d][k]-E[i][c][k]+E[j][c][k]for k in range(p+1))
  return v[1:]+((2-v[0])%4,)
 def extend(HN,P,i,c):
  for j,d in P.items():
   HN=add(HN,eq(i,c,j,d))
   if HN is None:return None
  return HN
 sols=[];nodes=0
 def dfs(P,D,HN):
  nonlocal nodes
  nodes+=1
  if not D:sols.append((tuple(P[k]for k in range(n)),HN));return
  i=min(D,key=lambda k:len(D[k]))
  for c,K in D[i]:
   d2={}
   for j,V in D.items():
    if j==i:continue
    opts=[]
    for d,_ in V:
     if d==c:continue
     H2=extend(K,P|{i:c},j,d)
     if H2 is not None:opts.append((d,H2))
    if not opts:break
    d2[j]=opts
   else:dfs(P|{i:c},d2,K)
 dfs({}, {i:[(c,start)for c in range(n)]for i in range(n)},start)
 # independent all pair check for each returned transversal constraints.
 for T,HN in sols:
  K=start
  for i,j in combinations(range(n),2):K=add(K,eq(i,T[i],j,T[j]));assert K is not None
  assert K==HN
 print(name,'all compatible transversals',len(sols),'nodes',nodes,flush=True)
 assert len(sols)=={'D':1,'N':0,'G':0}[name] and nodes=={'D':53,'N':47,'G':23}[name]
 if name=='D':assert sols==[(tuple(range(10)),start)]
 # Exact cover with consistent joint parameter lattice.
 masks=[sum(1<<(i*n+c)for i,c in enumerate(T))for T,HN in sols]
 by={i:[k for k,m in enumerate(masks)if m>>i&1]for i in range(n*n)}
 cnode=0
 def cover(left,HN,chosen):
  nonlocal cnode
  cnode+=1
  if not left:return chosen,HN
  i=min((i for i in range(n*n)if left>>i&1),key=lambda i:sum(masks[k]&left==masks[k]for k in by[i]))
  for k in by[i]:
   if masks[k]&left!=masks[k]:continue
   K=HN
   for v in sols[k][1]:
    K=add(K,v)
    if K is None:break
   if K is not None:
    r=cover(left^masks[k],K,chosen+[k])
    if r is not None:return r
  return None
 R=cover((1<<(n*n))-1,start,[])
 print(name,'cover',R is not None,'cover nodes',cnode,flush=True)
 assert R is None and cnode==1
# Independent fixed-parameter direct enumeration in the seven published ACT classes.
def fixed(E):
 n=len(E);out=[]
 def dfs(P,D):
  if not D:out.append(tuple(P[i]for i in range(n)));return
  i=min(D,key=lambda k:len(D[k]))
  for c in D[i]:
   d2={j:[d for d in D[j]if d!=c and (E[i][d]-E[j][d]-E[i][c]+E[j][c])%4==2]for j in D if j!=i}
   if all(d2.values()):dfs(P|{i:c},d2)
 dfs({}, {i:list(range(n))for i in range(n)})
 return out
for name,f,params in [('D',D,[(0,0,1),(0,0,0),(0,1,1)]),('N',N,[(1,0,0),(0,0,0)]),('G',G,[(0,),(2,)])]:
 H=f();run(name,H)
 for x in params:
  E=[[sum(a*b for a,b in zip(v.v,(1,)+x))%4 for v in row]for row in H]
  R=fixed(E);assert len(R)==(1 if name=='D'else 0)
  if name=='D':assert R==[tuple(range(10))]
  print('fixed ACT control',name,x,len(R),flush=True)

# Literal n6 positive control: Paley conference over F5 and its six disjoint trades.
n=6;square={1,4}
E=[[0 if i==j else 1 if i==5 or j==5 or (i-j)%5 in square else 3 for j in range(n)]for i in range(n)]
T=fixed(E)
assert len(T)==6 and len({(i,t[i])for t in T for i in range(n)})==36
L=[[t.index(h)for h in range(n)]for t in T]
F=[[(j+L[a].index(j))%n for a in range(n)]for j in range(n)]
assert all(sorted(row)==list(range(n))for row in F)
assert all(sorted(F[L[a][h]][a]for a in range(n))==list(range(n))for h in range(n))
cnt=0
for a,j,k in product(range(n),repeat=3):
 if j==k:continue
 h=L[a].index(k);hp=L[a].index(j)
 ap=next(t for t in range(n)if L[t][h]==j);app=next(t for t in range(n)if L[t][hp]==k)
 assert (F[j][a]-F[j][ap]-F[k][app]+F[k][a])%n==0
 # Y_a phase taken from the literal Hadamard at row L[a,h], column h.
 assert (E[j][h]-E[k][h]-E[j][hp]+E[k][hp])%4==2
 cnt+=1
assert cnt==180
print('PASS n6 trade partition/frequency/antiphase positive control, 180 pairs',flush=True)
print('PASS all continuous order10 D/N/G trade charts and all seven BH(10,4) ACT representatives excluded',flush=True)
