"""Independent exact finite review; no live carrier receipts or native tools."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,random
B=Path(__file__).parent
count=0

def check(v):
 global count
 assert v
 count+=1

def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def sub(a,b):return add(a,neg(b))
def cj(a):return a[0],-a[1]
def prod(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def mm(a,b):return [[sumc(prod(a[i][k],b[k][j]) for k in range(len(a))) for j in range(len(a))] for i in range(len(a))]
def adj(a):return [[cj(a[j][i]) for j in range(len(a))] for i in range(len(a))]
def sumc(it):
 z=(0,0)
 for t in it:z=add(z,t)
 return z
def tr(x,w):return (1 if x>=0 else -1)*(abs(x)//w)
def chord(z):
 x,y=sorted(map(abs,z),reverse=True)
 if 12*y<=5*x:return 2*x+(2*y+4)//5
 if 4*y<=3*x:return (7*x+4*y+3)//4
 return (53*x+46*y+34)//35

# The exact native integer ceilings bound the complete complex modulus.
for x in range(121):
 for y in range(x+1):
  h=chord((x,y));check(h*h>=4*(x*x+y*y))
for w in [8,17,2**28]:
 for x in [-3*w-1,-2*w,-w-1,-w,-w+1,-1,0,1,w-1,w,w+1,2*w,3*w+1]:
  u=x-w*tr(x,w)
  check(abs(u)<w);check(tr(-x,w)==-tr(x,w))
# No grid substitutes for the identities: verify polynomial coefficients by samples
# and use the explicit factorizations in the human proof below.
for x in range(100):
 for y in range(x+1):
  check((10*x+2*y)**2-100*(x*x+y*y)==8*y*(5*x-12*y))
  check((7*x+4*y)**2-64*(x*x+y*y)==(12*y-5*x)*(3*x-4*y))
  check((53*x+46*y)**2-4900*(x*x+y*y)==(4*y-3*x)*(697*x-696*y))

rng=random.Random(245110)
cases=0
for N in range(1,6):
 for L in range(1,5):
  for repeat in range(4):
   q=[[[ (rng.randrange(-41,42),rng.randrange(-41,42)) for t in range(L)] for s in range(L)] for d in range(N)]
   q[0]=[[(0,0) for t in range(L)] for s in range(L)]
   at=lambda d:q[d] if d>=0 else adj(q[-d])
   dim=N*L
   Q=[[at(j//L-i//L)[i%L][j%L] for j in range(dim)] for i in range(dim)]
   S=mm(Q,Q);check(S==adj(S))
   W=17
   R=[[(tr(z[0],W),tr(z[1],W)) for z in row] for row in S]
   U=[[(z[0]-W*r[0],z[1]-W*r[1]) for z,r in zip(row,rr)] for row,rr in zip(S,R)]
   check(R==adj(R));check(U==adj(U))
   for i in range(dim):
    check(U[i][i][1]==0)
    for j in range(dim):check(max(map(abs,U[i][j]))<W)
   direct=[sum(chord(z) for z in row) for row in U]
   reconstructed=[0]*dim
   reconstructedS=[[None]*dim for _ in range(dim)]
   for lag in range(N):
    C=[[sumc(prod(q[k][s][u],at(lag-k)[u][t]) for k in range(N) for u in range(L)) for t in range(L)] for s in range(L)]
    for i in range(N-lag):
     j=i+lag
     for s in range(L):
      for t in range(L):
       check(C[s][t]==S[L*i+s][L*j+t])
       reconstructedS[L*i+s][L*j+t]=C[s][t]
       reconstructedS[L*j+t][L*i+s]=cj(C[s][t])
       a,b=C[s][t]
       u=(a-W*tr(a,W),b-W*tr(b,W));h=chord(u)
       reconstructed[L*i+s]+=h
       if i!=j:reconstructed[L*j+t]+=h
     if j+1<N:
      A=mm(adj(q[i+1]),q[j+1]);Z=mm(q[N-1-i],adj(q[N-1-j]))
      C=[[sub(add(C[s][t],A[s][t]),Z[s][t]) for t in range(L)] for s in range(L)]
   check(reconstructedS==S);check(reconstructed==direct)
   check(mm(R,R)==mm(R,adj(R)))
   # Exact Cauchy/Schur quadratic bound for arbitrary complex test vectors.
   for rep in range(3):
    x=[(rng.randrange(-5,6),rng.randrange(-5,6)) for _ in range(dim)]
    lhs=sumc(prod(cj(x[i]),prod(U[i][j],x[j])) for i in range(dim) for j in range(dim))
    check(lhs[1]==0)
    mass=sum(a*a+b*b for a,b in x)
    check(2*abs(lhs[0])<=max(direct)*mass)
   cases+=1
# Why ordered endpoint products and both endpoints are needed.
B0=[[(0,0),(1,0)],[(0,0),(0,0)]]
check(mm(B0,adj(B0))!=mm(adj(B0),B0))
# Exact integer range arguments, independent of observed carrier coefficients.
N,L,n,W=512,11,5632,2**28
check(99*6*N<2*N*N)
check(n*3*W<2**63)
check(2**28*2**30<2**63)
check(F(99,70)**2-F(2)==F(1,4900))
report={
 'status':'accepted_with_stated_scope','assertions':count,'small_matrix_cases':cases,
 'reviewed_sources':{p:hashlib.sha256((B/p).read_bytes()).hexdigest() for p in ['hypothesis-contract.json','r245-fourth-power.cpp','r245-fourth-check.py']},
 'mathematics':[
 'S=D^2 Q^2 and W=D^2/E imply Q^2=R/E+U/D^2 exactly.',
 'Odd componentwise toward-zero truncation preserves Hermitian symmetry; U has real diagonal.',
 'Each chord2(U_ij)>=2|U_ij|. Hermitian row/column Schur bound gives ||U/D^2||<=max row chord sum/(2D^2).',
 'Hermitian R and row_sum_abs(R^2)<=r^2 imply ||R||<=r, with no PSD assumption on R.',
 'Thus ||Q||^2=||Q^2||<=r/E+alpha. Comparison to uniform alpha is a separate exact assertion in the consumer.',
 'For envelope i=j, all sector orientations occur and only their own row is incremented; for i<j the mirror row is incremented exactly once.'],
 'integer_range':[
 'New residues satisfy |component|<W, hence chord ceiling<3W and each full row<3nW<2^63.',
 'Before remainder multiplication |vr|,|vi|<2^30, giving W*|vr|<2^58; original S intermediates and chord numerators use retained pre-product guard.',
 'The 8n^2 maxr^2<2^61 guard covers complete R^2 row sums and chord numerators.'],
 'limits':[
 'No live norm receipt read; no independent full 5632-dimensional numerical replay.',
 'No Lean compilation or proof acceptance; no continuous CM supplier rederivation.',
 'Binary parsers rely on generated bounded scientific inputs and are not hardened for adversarial INT64_MIN payloads.'],
 'uncompiled_blueprint':[
 'Prove odd_trunc and integer remainder identity, then Matrix.IsHermitian for R,U.',
 'Prove exact complex modulus chord bounds by the three supplied homogeneous squared-gap factorizations.',
 'Prove Hermitian finite-matrix row-norm bound using re-inner quadratic bound and 2ab<=a^2+b^2.',
 'Apply Matrix.l2_opNorm_conjTranspose_mul_self twice, then triangle inequality to Q^2=R/E+U/D^2.']}
(B/'review-residue.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
