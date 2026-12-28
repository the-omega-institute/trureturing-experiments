from fractions import Fraction as Q
from itertools import combinations
from random import Random
from collections import Counter

def det(A):
 A=[[Q(x) for x in row] for row in A];n=len(A);out=Q(1)
 for i in range(n):
  r=next((j for j in range(i,n) if A[j][i]),None)
  if r is None:return Q(0)
  if r!=i:A[r],A[i]=A[i],A[r];out=-out
  p=A[i][i];out*=p
  for j in range(i+1,n):
   c=A[j][i]/p
   for k in range(i+1,n):A[j][k]-=c*A[i][k]
   A[j][i]=0
 return out
edges=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
frames=[[0,1,2,3,4,5],[1,2,0,4,5,3],[2,1,0,5,4,3],
 [3,1,5,0,4,2],[4,5,0,1,2,3],[5,4,0,2,1,3]]
opp=[3,4,5,0,1,2]
def gram(x):
 G=[[Q(int(i==j)) for j in range(4)] for i in range(4)]
 for j,(a,b) in enumerate(edges):G[a][b]=G[b][a]=-x[j]
 return G
def delta(x):return -det(gram(x))
def N_data(x,i):
 fr=frames[i];r,a,b,o,c,d=[x[j] for j in fr]
 N=a*b+c*d+r*(a*c+b*d)-(r*r-1)*o
 D1=r*r+a*a+d*d+2*r*a*d-1
 D2=r*r+b*b+c*c+2*r*b*c-1
 dn=[Q(0)]*6
 for j,v in zip(fr,[a*c+b*d-2*r*o,b+r*c,a+r*d,1-r*r,d+r*a,c+r*b]):dn[j]=v
 return N,D1,D2,dn
def grad(x):return [2*N_data(x,opp[i])[0] for i in range(6)]
def curvature_check(x):
 assert delta(x)==0 and all(z>1 for z in x)
 g=grad(x);NN=[N_data(x,i)[0] for i in range(6)]
 for i in range(6):
  n,d1,d2,_=N_data(x,i);assert n*n==d1*d2
 assert sum(n<0 for n in NN)==2
 c=1/(2*NN[0]*NN[opp[0]])
 assert c>0 and all(c*2*NN[i]*NN[opp[i]]==1 for i in range(6))
 HX=[[2*N_data(x,opp[i])[3][j] for j in range(6)] for i in range(6)]
 assert all(HX[i][j]==HX[j][i] for i in range(6) for j in range(6))
 # Hessian of Delta in true-length coordinates, conjugated by reciprocal sinh.
 HH=[[HX[i][j]+(x[i]*g[i]/(x[i]*x[i]-1) if i==j else 0) for j in range(6)] for i in range(6)]
 Db=[[(-N_data(x,i)[3][j]/(NN[i]*NN[i]))+(x[i]/((x[i]*x[i]-1)*NN[i]) if i==j else 0) for j in range(6)] for i in range(6)]
 k=next(i for i in range(6) if g[i]);f=[i for i in range(6) if i!=k]
 basis=[]
 for i in f:
  w=[Q(0)]*6;w[i]=1;w[k]=-g[i]/g[k];basis.append(w)
 def bil(M,a,b):return sum(a[i]*M[i][j]*b[j] for i in range(6) for j in range(6))
 R=[[bil(HH,a,b) for b in basis] for a in basis]
 S=[[bil(Db,a,b) for b in basis] for a in basis]
 assert all(S[i][j]==c*R[i][j] for i in range(5) for j in range(5))
 assert all(det([row[:i] for row in R[:i]])>0 for i in range(1,6))

rng=Random(71286);updates=0;curvature=0
for _ in range(1200):
 x=[Q(rng.randrange(5,50),4) for i in range(6)]
 i=rng.randrange(6);u=Q(rng.randrange(-3,10),11)
 y=x.copy();y[i]+=u
 N=N_data(x,opp[i])[0];r=x[opp[i]]
 assert delta(y)-delta(x)==2*N*u-(r*r-1)*u*u
 updates+=1
for _ in range(1000):
 r,a,b=[Q(rng.randrange(5,30),4) for i in range(3)]
 # Two rational equal-radicand charts.
 for x in ([r,a,b,1+(a+b)**2/(r-1),a,b],
           [r,a,a,1+2*(a*a+b*b+2*r*a*b)/(r*r-1),b,b]):
  curvature_check(x);curvature+=1

# Literal 18-cell min-six face pairing.
ps=[[0,1,2,3,4,5,6,7,8],[1,2,0,4,5,3,7,8,6],[3,4,7,6,2,0,8,5,1],[4,5,6,0,8,7,1,3,2]]
ow=[[-1]*6 for _ in range(18)];deg=[]
for k,(a,b) in enumerate(edges):
 f,g=[i for i in range(4) if i not in (a,b)]
 inv={v:u for u,v in enumerate(ps[g])};unseen=set(range(9))
 while unseen:
  i=min(unseen);C=[]
  while i in unseen:unseen.remove(i);C.append(i);i=inv[ps[f][i]]
  v=len(deg);deg.append(2*len(C))
  for j in C:ow[j][k]=ow[9+ps[f][j]][k]=v
assert deg==[6,6,6,18,18,6,6,6,18,18]
def connected(faces):
 G=[set() for _ in range(18)]
 for f in faces:
  for u,v in enumerate(ps[f]):G[u].add(9+v);G[9+v].add(u)
 seen={0};todo=[0]
 while todo:
  for j in G[todo.pop()]-seen:seen.add(j);todo.append(j)
 return len(seen)==18
assert connected(range(4))
for v in range(4):
 assert connected([f for f in range(4) if f!=v])
 vs=set(ow[t][j] for t in range(18) for j,e in enumerate(edges) if v in e)
 assert len(vs)==5 and 18-27+len(vs)==-4
x=[Q(2),Q(50),Q(2),Q(5),Q(2),Q(2),Q(9,4),Q(7,4),Q(5),Q(2)]
ordinary=[];flat_boundary=[];flat_interior=[];pin=set();free_coeff=[]
for t,c in enumerate(ow):
 z=[x[i] for i in c];d=delta(z)
 if d>0:ordinary.append(t);pin.update(c)
 else:
  act=[i for i in range(6) if N_data(z,i)[0]<0]
  assert len(act)==2 and opp[act[0]]==act[1]
  if d==0:
   flat_boundary.append(t)
   if 5 in c:free_coeff.append(grad(z)[c.index(5)])
  else:flat_interior.append(t)
assert pin==set(range(10))-{5}
assert len(flat_boundary)==6 and all(5 in ow[t] for t in flat_boundary)
assert Counter(free_coeff)=={Q(144):4,Q(-7056):2}
assert 49*144-7056==0
print('carrier classes',len(ordinary),len(flat_boundary),len(flat_interior),'cert',Counter(free_coeff))

# Independent exact Fourier-Motzkin feasibility for strict homogeneous rows.
# Enforce margin >=1 by scaling; inequalities represented coeff dot w <= rhs.
def feasible(rows,n):
 A=[(list(map(Q,row)),Q(-1)) for row in rows]
 for k in range(n):
  pos=[];neg=[];zero=[]
  for a,b in A:
   c=a[-1];z=(a[:-1],b)
   if c>0:pos.append((z,c))
   elif c<0:neg.append((z,c))
   else:zero.append(z)
  A=zero[:]
  for (a,b),p in pos:
   for (c,d),q in neg:
    A.append(([(-q)*v+p*w for v,w in zip(a,c)],(-q)*b+p*d))
  A=list({(tuple(a),b):(a,b) for a,b in A}.values())
  if any(not any(a) and b<0 for a,b in A):return False
 return all(b>=0 for a,b in A)
# Exact certificate search: a basic support has at most n+1 rows.
def solve_columns(cols,n):
 k=len(cols);A=[[Q(cols[i][j]) for i in range(k)]+[Q(0)] for j in range(n)]
 A.append([Q(1)]*k+[Q(1)]);r=0
 for c in range(k):
  i=next((i for i in range(r,len(A)) if A[i][c]),None)
  if i is None:return None
  A[r],A[i]=A[i],A[r];v=A[r][c];A[r]=[z/v for z in A[r]]
  for j in range(len(A)):
   if j==r:continue
   v=A[j][c];A[j]=[u-v*w for u,w in zip(A[j],A[r])]
  r+=1
 if any(not any(a[:-1]) and a[-1] for a in A):return None
 x=[A[i][-1] for i in range(k)]
 return x if all(v>0 for v in x) else None
def certificate(rows,n):
 for k in range(1,min(len(rows),n+1)+1):
  for S in combinations(range(len(rows)),k):
   x=solve_columns([rows[i] for i in S],n)
   if x is not None:
    assert sum(x)==1 and all(sum(x[j]*rows[i][k] for j,i in enumerate(S))==0 for k in range(n))
    return S
 return None
def restricted(U,rows,inc):
 ids=[i for i,I in enumerate(inc) if I&U];us=sorted(U)
 return ids,[[rows[i][j] for j in us] for i in ids]
trials=0;steps=0
for _ in range(350):
 n=rng.randint(1,5);m=rng.randint(1,7);U0=set(range(n))
 inc=[set(j for j in range(n) if rng.randrange(2)) or {rng.randrange(n)} for i in range(m)]
 rows=[[rng.randrange(-3,4) if j in inc[i] else 0 for j in range(n)] for i in range(m)]
 U=U0.copy()
 while U:
  ids,A=restricted(U,rows,inc);C=certificate(A,len(U))
  assert (C is None)==feasible(A,len(U))
  if C is None:break
  U1=U-set().union(*(inc[ids[i]] for i in C));assert len(U1)<len(U)
  U=U1;steps+=1
 exact=set()
 for k in range(1,n+1):
  for S in combinations(range(n),k):
   _,A=restricted(set(S),rows,inc)
   if feasible(A,k):exact.update(S)
 assert U==exact
 trials+=1
print('PASS',updates,'opposite update identities;',curvature,'rational strict curvature panels;',trials,'exact peeling vs exhaustive support panels;',steps,'certificate removals')
