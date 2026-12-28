from fractions import Fraction as F
from random import Random
from itertools import combinations
from math import isqrt
rng=Random(291605)
counts={'global_profiles':0,'row_inequalities':0,'global_inequalities':0,'spectral_root_identities':0,'price_checks':0,'ppt_modifications':0,'graph_sources':0,'graph_rows':0}
# Exact dual and spectral lower controls with heterogeneous ranks and overlapping rows.
for _ in range(600):
 k=rng.randrange(2,6); N=rng.randrange(3,10); R=rng.randrange(3,10)
 rows=[list(range(N))] + [sorted(rng.sample(range(N),rng.randrange(2,N+1))) for a in range(R-1)]
 ns=[[rng.choice(list(range(1,k))+[k*j*j for j in range(1,4)]) for j in row] for row in rows]
 cs=[[n*min(n,k) for n in nr] for nr in ns]
 us=[[isqrt(c) for c in cr]for cr in cs];assert all(u*u==c for ur,cr in zip(us,cs)for u,c in zip(ur,cr))
 S=[sum(cr) for cr in cs];x=[F(rng.randrange(-10,11),rng.randrange(1,5)) for i in range(N)]
 t=F(rng.randrange(1,10),10);gamma=[F(0) for i in range(N)];D=[F(0)for i in range(N)];W=F(0)
 for row,nr,cr,ur,sa in zip(rows,ns,cs,us,S):
  pp=[rng.randrange(1,10) for j in row];P=[F(a,sum(pp))for a in pp];q=[F(c,sa) for c in cr];alpha=F(1,sa)
  B=[[F(rng.randrange(0,8),100)for j in row]for i in row]
  for i in range(len(row)):B[i][i]+=(1-t)/P[i]
  C=[[cr[i] if i==j else nr[i]*k for j in range(len(row))]for i in range(len(row))]
  m=[sum(C[i][j]*B[i][j] for i in range(len(row)))for j in range(len(row))]
  w=sum(ur[j]*x[row[j]] for j in range(len(row)))
  exact=sum((t+sum(q[i]*B[i][j] for i in range(len(row))))*sa*x[row[j]]**2 for j in range(len(row)))
  bound=sum((t*sa+m[j])*x[row[j]]**2 for j in range(len(row)))
  assert w*w<=exact<=bound;counts['row_inequalities']+=1
  for j,src in enumerate(row):gamma[src]+=m[j];D[src]+=sa
  W+=w*w
 assert W<=sum((t*D[j]+gamma[j])*x[j]**2 for j in range(N));counts['global_inequalities']+=1
 # Algebraic spectral root derived from chosen positive x, choose t sufficiently small for nonnegative m.
 x=[F(rng.randrange(1,7),rng.randrange(1,5))for j in range(N)]
 ws=[sum(u*x[j] for u,j in zip(ur,row))for ur,row in zip(us,rows)]
 t0=min(F(1,2),min(F(u)*w/(x[j]*sa) for ur,row,w,sa in zip(us,rows,ws,S)for u,j in zip(ur,row))/2)
 gamma=[F(0)for i in range(N)];trace=reward=F(0);reduced=F(0)
 for row,nr,cr,ur,sa,w in zip(rows,ns,cs,us,S,ws):
  q=[F(c,sa)for c in cr];alpha=F(1,sa)
  h=[F(u)*w/(sa*x[j]) for u,j in zip(ur,row)]
  r=[F(u)*x[j]/w for u,j in zip(ur,row)]
  m=[(h0-t0)*sa for h0 in h];assert all(m0>=0 for m0 in m)
  assert sum(r)==1 and all(qi/hi==ri for qi,hi,ri in zip(q,h,r))
  for j,src in enumerate(row):gamma[src]+=m[j]
  Nmat=[[q[i]*sa*x[row[j]]**2 for j in range(len(row))]for i in range(len(row))]
  Lmat=[[F(ur[i]*ur[j])*x[row[i]]*x[row[j]] for j in range(len(row))]for i in range(len(row))]
  C=[[cr[i] if i==j else nr[i]*k for j in range(len(row))]for i in range(len(row))]
  trace+=sum(map(sum,Nmat));reward+=sum(map(sum,Lmat))
  for i in range(len(row)):
   for j in range(len(row)):
    assert Nmat[i][j]<=C[i][j]*x[row[j]]**2 and Nmat[i][j]*Nmat[j][i]==Lmat[i][j]**2
    counts['price_checks']+=1
  found=False
  for i,j in combinations(range(len(row)),2):
   for a,b in [(i,j),(j,i)]:
    if q[a]<alpha*C[a][b] and h[a]<h[b]:
     lam=(1+min(alpha*C[a][b]/q[a],(h[b]/h[a])**2))/2
     old=Nmat[a][b]+Nmat[b][a];Nmat[a][b]*=lam;Nmat[b][a]/=lam
     gap=old-Nmat[a][b]-Nmat[b][a];assert gap>0
     assert Nmat[a][b]<=C[a][b]*x[row[b]]**2 and Nmat[b][a]<=C[b][a]*x[row[a]]**2
     assert Nmat[a][b]*Nmat[b][a]==Lmat[a][b]**2
     reduced+=gap;counts['ppt_modifications']+=1;found=True;break
   if found:break
 assert reward==t0*trace+sum(g*xj*xj for g,xj in zip(gamma,x));counts['spectral_root_identities']+=1
 assert trace>reduced>=0
 if reduced>0:assert t0*trace/(trace-reduced)>t0
 counts['global_profiles']+=1
# Scalable cyclic 2-regular tripartite connected incidence, exact graph controls.
for L in range(2,101):
 rows=[(i,L+i,2*L+i)for i in range(L)]+[(i,L+(i+1)%L,2*L+(i+1)%L)for i in range(L)]
 assert len(set(rows))==2*L
 deg=[0]*(3*L);adj=[set()for i in range(3*L)]
 for row in rows:
  for i in row:deg[i]+=1;adj[i].update(row)
 assert all(d==2 for d in deg)
 seen={0};stack=[0]
 while stack:
  for j in adj[stack.pop()]-seen:seen.add(j);stack.append(j)
 assert len(seen)==3*L
 counts['graph_sources']+=3*L;counts['graph_rows']+=2*L
# Exact outward interval calculations.
class I:
 def __init__(self,a,b=None):self.a=F(a);self.b=F(a if b is None else b);assert self.a<=self.b
 def __add__(self,o):
  o=o if isinstance(o,I) else I(o);return I(self.a+o.a,self.b+o.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,o):return self+-o
 def __rsub__(self,o):return I(o)+-self
 def __mul__(self,o):
  o=o if isinstance(o,I)else I(o);z=[a*b for a in (self.a,self.b)for b in (o.a,o.b)];return I(min(z),max(z))
 __rmul__=__mul__
 def __truediv__(self,o):
  o=o if isinstance(o,I)else I(o);assert o.a>0;return self*I(1/o.b,1/o.a)
 def __pow__(self,k):
  assert k==2;return self*self
lo=F(95686593881368,10**14);hi=F(95686593881369,10**14)
def ff(t):return F(2)/(23*t)+F(8)/(22*t+1)+F(12)/(24*t-1)-1
assert ff(lo)>0>ff(hi)
t=I(lo,hi);den=[23*t,22*t+1,24*t-1];h=[v/22 for v in den];r=[I(v)/d for v,d in zip([2,8,12],den)]
assert h[1].a>h[0].b and h[0].a>h[2].b
ell=[[t*r[i]*r[j]*h[i]/h[j]for j in range(3)]for i in range(3)];s=F(-3,20000)
A=[[I(0),ell[0][1],ell[0][2]],[ell[0][1]-s,I(0),ell[1][2]],[ell[0][2]+s,ell[1][2]-s,I(0)]]
for i in range(3):A[i][i]=r[i]-sum(A[i])
for i,j,l in [(1,0,26),(2,0,36),(2,1,1600)]:assert (A[i][j]-ell[i][j]).a>F(l,10**6)
D=[A[i][i]-r[i]**2 for i in range(3)];assert all(d.a>F(v,10**6)for d,v in zip(D,[3500,9100,9800]))
def H(i,j):return (A[i][j]+A[j][i])/2-sum(A[k][i]*A[k][j]/r[k]for k in range(3))
assert H(0,0).a>F(3380,10**6) and H(1,1).a>F(8770,10**6)
assert H(0,1).a>F(-1350,10**6) and H(0,1).b<F(1350,10**6)
assert 3380*8770>1350**2
for i,j,d,a,b in [(0,1,5600,31500,33000),(1,2,9400,190400,198300),(2,0,5800,47500,49700)]:
 assert (D[i]*D[j]).a>F(d,10**6)**2
 assert (A[i][j]*A[j][i]).a>F(a,10**6)**2
 assert (r[i]*r[j]).b<F(b,10**6)
 assert d+a>b
lam=F(1001,1000);N01=r[0]*r[1]*h[0]/h[1];N10=r[0]*r[1]*h[1]/h[0]
Delta=(lam-1)*(N10/lam-N01)
assert Delta.a>F(9,10**8)
Z=sum(r[i]/h[i]for i in range(3));pi=[r[i]/(11*h[i])for i in range(3)];S=2*Z+pi[0]+2*pi[2]
assert S.b<3 and lo>F(19,20) and 1<lam<2
assert 2*F(19,20)*F(9,10**8)/3>F(1,20_000_000)
print(counts)
print('exact bracket signs',ff(lo),ff(hi))
print('literal strict floor, Hessian, 6 squared radical, ratio and uniform PPT gap assertions PASS')
