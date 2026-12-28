from fractions import Fraction as F
from random import Random
from itertools import product
from math import prod
X=F(1001,1000);a2=(X-1)/(2*X*X+4);beta=2*X+3/X
assert a2==F(500,3002001) and a2>F(1,10000) and beta<6 and 3/X-2*X>F(1,2)
v=[F(1),-beta,F(1)];h=[F(1),X,X*X];n=[2,1,3];k=2;c=[i*min(i,k) for i in n]
S=[[1+a2*v[i]*v[j] for j in range(3)]for i in range(3)]
t=(1+a2)/(X*X);M=[[h[j]/h[i]*S[i][j] for j in range(3)]for i in range(3)];B=[[M[i][j]-t for j in range(3)]for i in range(3)]
assert S[0][1]==S[1][2]==(1+a2)/X and S[0][2]==1+a2
assert t>F(99,100) and t<1
assert all(B[i][j]>F(1,1000) if i<=j else B[i][j]==0 for i in range(3)for j in range(3))
C=[[c[i] if i==j else n[i]*k for j in range(3)]for i in range(3)]
gamma=[sum(C[i][j]*B[i][j]for i in range(3))for j in range(3)]
assert all(0<g<F(1,20) for g in gamma)
W=[None,6*X*X/(3-2*X*X),F(1)]
W[0]=W[1]*(6*X*X+3)/4
assert X*X<F(3,2) and W[1]>X*X and W[0]>W[1]*X*X>X**4
T=[[W[0],W[1]*X,X*X],[W[1]*X,W[1]/2,X],[X*X,X,F(1)]]
ker=[F(2),-beta,F(3)]
assert all(sum(T[i][j]*ker[j]for j in range(3))==0 for i in range(3))
# Exact rational weighted CP factorization, no square roots.
u=[W[0],(2*W[0]+3*X*X)/beta,X*X];w=[F(0),3/beta,F(1)]
coef=[1/W[0],1-X**4/W[0]]
assert all(x>0 for x in coef) and all(x>=0 for z in [u,w]for x in z)
assert W[0]-X**4>0
assert all(sum(zz[i]*zz[j]*a for zz,a in zip([u,w],coef))==T[i][j]for i in range(3)for j in range(3))
assert all(sum(zz[i]*ker[i]for i in range(3))==0 for zz in [u,w])
L=[[2*n[i]*n[j]*T[i][j]for j in range(3)]for i in range(3)]
N=[[h[i]/h[j]*L[i][j]for j in range(3)]for i in range(3)]
pi=[n[i]*W[i]for i in range(3)]
assert all(N[i][j]<=pi[j]*C[i][j]for i in range(3)for j in range(3))
assert all(N[i][j]==pi[j]*C[i][j] if B[i][j]>0 else N[i][j]<pi[j]*C[i][j] for i in range(3)for j in range(3))
tr=sum(map(sum,N));reward=sum(map(sum,L));budget=sum(pi[j]*gamma[j]for j in range(3))
assert reward==t*tr+budget
for zz,a in zip([u,w],coef):
 z=[n[i]*zz[i]for i in range(3)]
 assert sum(v[i]*z[i]for i in range(3))==0 and all(x>=0 for x in z)
 assert sum(M[i][j]*h[i]/h[j]*z[i]*z[j]for i in range(3)for j in range(3))==sum(z)**2
# All constants of the universal no-single-contact gap, exact.
eps=F(1,10**10)
assert t-eps>F(81,100) and F(9,10)-F(1,1000)>F(7,8)
assert F(1,32)-320000*eps>F(1,40)
assert 120000*eps<F(4,1000)**2
assert 16*F(1,100000)+2*64*320000*eps<F(5,1000)
assert F(1,1000)+F(4,1000)+F(5,1000)<F(1,16)
# Exact nonnegative rational amplitude p,q samples, including zero-support boundaries.
rng=Random(291643);counts={'product_panels':0,'energy_identities':0,'gap_checks':0,'graph_rows':0,'graph_sources':0,'general_contact_identity':0}
min_gap=F(1)
def test(x,y):
 global min_gap
 if not any(x) or not any(y):return
 xp=sum(a*a for a in x);yp=sum(a*a for a in y);z=[a*b for a,b in zip(x,y)]
 p=[a*a/xp for a in x];q=[b*b/yp for b in y]
 fid=sum(z)**2/(xp*yp)
 G=t+sum(B[i][j]*q[i]*p[j]for i in range(3)for j in range(3))-fid
 residual=(a2*sum(v[i]*z[i]for i in range(3))**2+sum(S[i][j]/(h[i]*h[j])*(h[j]*y[i]*x[j]-h[i]*y[j]*x[i])**2 for i in range(3)for j in range(i+1,3)))/(xp*yp)
 assert G==residual>=0
 alpha=[max(q[i]/C[i][j]for i in range(3))for j in range(3)]
 slack=sum(p[j]*B[i][j]*(C[i][j]*alpha[j]-q[i])for i in range(3)for j in range(3))
 d=fid-sum(gamma[j]*p[j]*alpha[j]for j in range(3));gap=t-d
 assert gap==G+slack>eps
 min_gap=min(min_gap,gap);counts['product_panels']+=1;counts['energy_identities']+=1;counts['gap_checks']+=1
# Grid includes all rational amplitude supports, signed magnitudes irrelevant.
grid=[tuple(map(F,z))for z in product(range(4),repeat=3) if any(z)]
for x in grid:
 for y in grid:test(x,y)
for _ in range(10000):
 x=[F(rng.randrange(0,100),rng.randrange(1,50))for i in range(3)]
 y=[F(rng.randrange(0,100),rng.randrange(1,50))for i in range(3)]
 test(x,y)
# Generic exact symmetric gauge contact decomposition controls.
for _ in range(1000):
 d=rng.randrange(2,7);hv=[F(rng.randrange(1,10),rng.randrange(1,10))for i in range(d)]
 vs=[[F(rng.randrange(-3,4),20)for i in range(d)]for j in range(2)]
 S0=[[1+sum(v0[i]*v0[j]for v0 in vs)for j in range(d)]for i in range(d)]
 assert all(s>0 for row in S0 for s in row)
 x=[F(rng.randrange(0,8),5)for i in range(d)];y=[F(rng.randrange(0,8),5)for i in range(d)];z=[a*b for a,b in zip(x,y)]
 qf=sum(S0[i][j]*hv[j]/hv[i]*x[j]**2*y[i]**2 for i in range(d)for j in range(d))-sum(z)**2
 rhs=sum(sum(v0[i]*z[i]for i in range(d))**2 for v0 in vs)+sum(S0[i][j]/(hv[i]*hv[j])*(hv[j]*y[i]*x[j]-hv[i]*y[j]*x[i])**2 for i in range(d)for j in range(i+1,d))
 assert qf==rhs>=0;counts['general_contact_identity']+=1
# Scalable connected tripartite degree-two cap family.
for m in range(2,101):
 rows=[(i,m+i,2*m+i)for i in range(m)]+[(i,m+(i+1)%m,2*m+(i+1)%m)for i in range(m)]
 assert len(set(rows))==2*m
 deg=[0]*(3*m);adj=[set()for i in range(3*m)]
 for row in rows:
  for i in row:deg[i]+=1;adj[i].update(row)
 assert all(d==2 for d in deg)
 seen={0};stack=[0]
 while stack:
  for j in adj[stack.pop()]-seen:seen.add(j);stack.append(j)
 assert len(seen)==3*m
 assert len(rows)*reward==t*len(rows)*tr+sum(pi[i//m]*2*gamma[i//m] for i in range(3*m))
 counts['graph_rows']+=len(rows);counts['graph_sources']+=3*m
print(counts)
print('exact t',t,'caps',gamma)
print('all exact rational panel gaps > 1/10^10; strict bound is universally proved in source.')
