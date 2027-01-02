"""Exact controls for actual (k,3)-UM -> complex orthogonal-design packing.
Arithmetic is SymPy exact integers, rationals and Gaussian rationals; no float decisions.
The Haar and characteristic-class statements are analytic/topological, not sampled claims.
"""
import sympy as S
from itertools import product,combinations
from random import Random
from math import comb
I=S.I
rng=Random(130126)
X=S.Matrix([[0,1],[1,0]]);Y=S.Matrix([[0,-I],[I,0]]);Z=S.diag(1,-1)
zero=lambda a,b:S.zeros(a,b)
def dagger(A):return A.conjugate().T
def sm(mats,n):return sum(mats,S.zeros(n))
def clifford(r):
 b=r.bit_length()-1;G=[]
 def tens(A):return S.kronecker_product(*A) if A else S.ones(1)
 for j in range(b):
  G.append(tens([Z]*j+[X]+[S.eye(2)]*(b-j-1)))
  G.append(tens([Z]*j+[Y]+[S.eye(2)]*(b-j-1)))
 G.append(tens([Z]*b))
 E=[S.eye(r)]+[I*g for g in G]
 # At r=1 only I and iI, giving k=3; at r2/r4 saturates k=r+3.
 for a,b in combinations(E,2):assert dagger(a)*b+dagger(b)*a==zero(r,r)
 return E
def rational_unit(r):
 v=[S.Rational(rng.randrange(-3,4),5)for _ in range(2*r-1)];d=1+sum(t*t for t in v)
 w=[(2-d)/d]+[2*t/d for t in v];assert sum(t*t for t in w)==1
 return S.Matrix([w[2*j]+I*w[2*j+1]for j in range(r)])
counts=dict(groups=0,blocks=0,physical=0,kom=0,mom=0)
def check_design(groups,physical=None,n=None):
 # groups contain actual orthonormal rectangular frame contrasts.
 r=groups[0][0].cols;m=len(groups[0]);p=groups[0][0].rows;s=len(groups);k=s+1;q=m*s
 A=sum(groups,[]);H={};delta=0;ss=0
 assert p==r*m
 for g in groups:
  assert sm([B*dagger(B)for B in g],p)==S.eye(p)
  counts['groups']+=1
  for i,j in product(range(m),repeat=2):assert dagger(g[i])*g[j]==S.eye(r)*int(i==j)
 for si,tj in product(range(q),repeat=2):
  B=dagger(A[si])*A[tj]
  if si//m==tj//m:assert B==S.eye(r)*int(si==tj);continue
  assert B+dagger(B)==S.zeros(r)
  C=S.simplify(-I*B);assert dagger(C)==C;H[si,tj]=C
  delta+=S.trace(C)**2;ss+=S.trace(C*C)
  counts['blocks']+=1
 assert ss==q*(k-2)*r
 assert delta>=0 and delta<=q*r*(r+3-k)
 if physical is not None:
  # physical centered frames indexed by s,b (lower p coordinates),
  # basis contrasts preserve squared trace array of skew overlaps.
  d2=0
  for s0,t0 in product(range(s),repeat=2):
   if s0==t0:continue
   for b,c in product(range(n),repeat=2):
    B=dagger(physical[s0][b])*physical[t0][c]
    assert B+dagger(B)==S.zeros(r)
    d2+=S.simplify(S.trace(-I*B))**2
    counts['physical']+=1
  assert S.simplify(d2-delta)==0
 for _ in range(8):
  xi=rational_unit(r);w=[B*xi for B in A];K=S.zeros(q)
  for i,j in product(range(q),repeat=2):
   g=S.expand((dagger(w[i])*w[j])[0]);assert S.re(g)==int(i==j)
   K[i,j]=S.re(I*g)
   if (i,j) in H:assert S.expand(K[i,j]+(dagger(xi)*H[i,j]*xi)[0])==0
   else:assert K[i,j]==0
   counts['kom']+=1
  assert K.T==-K;f=sum(t*t for t in K);assert f<=q
  if k==r+3:assert f==q and K*K==-S.eye(q)
  # Exact projection-contraction identity in every real orthonormal column.
  W=S.Matrix.hstack(*[S.Matrix([S.re(t)for t in z]+[S.im(t)for t in z])for z in w]);J=S.BlockMatrix([[S.zeros(p),-S.eye(p)],[S.eye(p),S.zeros(p)]]).as_explicit()
  assert W.T*W==S.eye(q) and W.T*J*W==K
  R=J*W-W*K;assert R.T*R==S.eye(q)-K.T*K
 # Exact expectation formula from coordinate fourth moments; test each H.
 for H0 in H.values():
  zsum=0
  for i,j in product(range(r),repeat=2):zsum+=H0[i,i]*H0[j,j]+H0[i,j]*H0[j,i]
  assert zsum==S.trace(H0)**2+S.trace(H0*H0);counts['mom']+=1
 return k,q,delta,S.Rational(ss+delta,r*(r+1))
# Literal binary Clifford frames: anchor V=(I,0), V_{s,+/-}=(I,+/-U_s*)/sqrt2.
# The unique contrast is A_s=(0,U_s*) in the complement.
for r in (1,2,4,8):
 E=clifford(r);g=[[dagger(a)]for a in E]
 physical=[[dagger(a)/S.sqrt(2),-dagger(a)/S.sqrt(2)]for a in E]
 # For literal projections verify binary pair/triple compression with integer
 # numerator projections N=I +/- Γ. The identities are N_s N_t N_s=2 N_s;
 # N_s(N_t N_u+N_u N_t)N_s=4 N_s, since P=N/2.
 G=[S.diag(*([1]*r+[-1]*r))]+[S.BlockMatrix([[S.zeros(r),a],[dagger(a),S.zeros(r)]]).as_explicit()for a in E]
 for A,B in combinations(G,2):assert A*B+B*A==S.zeros(2*r)
 for j,k0 in combinations(range(len(G)),2):
  for a,b in product((-1,1),repeat=2):
   N,M=S.eye(2*r)+a*G[j],S.eye(2*r)+b*G[k0];assert S.simplify(N*M*N-2*N)==S.zeros(2*r)
 for j,k0,l in combinations(range(len(G)),3):
  for a,b,c in product((-1,1),repeat=3):
   N,M,R=[S.eye(2*r)+s*G[idx]for idx,s in zip((j,k0,l),(a,b,c))]
   assert S.simplify(N*(M*R+R*M)*N-4*N)==S.zeros(2*r)
 result=check_design(g,physical,2)
 if r in (2,4):assert result[0]==r+3 and result[2]==0
 if r==1:assert result[2]>0 # nontraceless control
 print('binary actual',r,result)
# Known actual four-outcome (4,3)-UM: Designolle--Farkas Appendix C.
# Use quaternion units iX,-iY,iZ in the paper's representation.
r=2;n=4;m=3;p=6
q0=S.eye(2);q1=I*X;q2=-I*Y;q3=I*Z
H=S.Matrix([[(-1)**((i&j).bit_count())for j in range(n)]for i in range(n)])/2
D=H[:,1:]
E=(q0,q1,q2,q3);F=(q0,q2,q3,q1)
settings=[]
settings.append([S.Matrix.vstack(*[q0*int(a==b)for a in range(n)])for b in range(n)])
for twist in ((q0,)*4,E,F):settings.append([S.Matrix.vstack(*[H[a,b]*twist[a]for a in range(n)])for b in range(n)])
# Every physical pair/triangle identity, all compression anchors.
for s,t in product(range(4),repeat=2):
 if s==t:continue
 for b,c in product(range(n),repeat=2):
  V,W=settings[s][b],settings[t][c];assert S.simplify(dagger(V)*W*dagger(W)*V-q0/4)==S.zeros(r)
for s,t,u in product(range(4),repeat=3):
 if len({s,t,u})<3:continue
 for a,b,c in product(range(n),repeat=3):
  V,W,R=settings[s][a],settings[t][b],settings[u][c];M=dagger(V)*W*dagger(W)*R*dagger(R)*V;assert S.simplify(M+dagger(M)-q0/8)==S.zeros(r)
# Anchor standard outcome0, all gauges are already positive.
V=settings[0][0];physical=[];groups=[]
for frame in settings[1:]:
 assert all(S.simplify(dagger(V)*W-q0/2)==S.zeros(r)for W in frame)
 centers=[(W-V/2)[2:,:]for W in frame];physical.append(centers)
 groups.append([sum((D[b,j]*centers[b]for b in range(n)),S.zeros(p,r))for j in range(m)])
assert check_design(groups,physical,n)==(4,9,0,6)
# Verify integer imbalance bound arithmetic at odd n4 ranks and topology parity.
for r in range(1,33):
 for n in range(2,13):
  p=(n-1)*r
  for k in range(3,2*r+2):
   q=(k-1)*(n-1);d=2*p-q
   pon=2*((r-1)//2);sw=max(2*j for j in range(r)if comb(p,j)%2)
   assert pon<=2*(r-1) and sw<=2*(r-1)
   if q==2*p and r>=3:assert pon>0
   if r%2 and n==4 and 9*(k-2)<=r*(r+3-k):assert k<=(r*(r+3)+18)//(r+9)
print('PASS exact controls:',counts)
