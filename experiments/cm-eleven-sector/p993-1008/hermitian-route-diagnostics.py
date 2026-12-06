"""Exact Gaussian-integer checks of the reused quadratic-form route.

These finite identities test sign, conjugation and equality boundaries.
They do not replace the general written proof or any complete numerical replay.
"""
from pathlib import Path
import hashlib,json,random
B=Path(__file__).parent
add=lambda x,y:(x[0]+y[0],x[1]+y[1])
neg=lambda x:(-x[0],-x[1])
conj=lambda x:(x[0],-x[1])
mul=lambda x,y:(x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
sc=lambda a,x:(a*x[0],a*x[1])
n2=lambda x:x[0]**2+x[1]**2
sumc=lambda xs:tuple(map(sum,zip(*xs)))
def mv(a,x):return [sumc([mul(y,z) for y,z in zip(row,x)]) for row in a]
def mm(a,b):return [[sumc([mul(a[i][u],b[u][j]) for u in range(len(a))]) for j in range(len(a))] for i in range(len(a))]
def quad(a,x):return sumc([mul(conj(x[i]),z) for i,z in enumerate(mv(a,x))])
def theorem_form(a,x):return sumc([mul(mul(conj(x[i]),x[j]),a[i][j]) for i in range(len(a)) for j in range(len(a))])
def wrong_form(a,x):return sumc([mul(mul(x[i],conj(x[j])),a[i][j]) for i in range(len(a)) for j in range(len(a))])
def chord(z):
 x,y=sorted(map(abs,z),reverse=True)
 if 12*y<=5*x:v=2*x+(2*y+4)//5
 elif 4*y<=3*x:v=(7*x+4*y+3)//4
 else:v=(53*x+46*y+34)//35
 assert v*v>=4*n2(z)
 return v
rng=random.Random(266);assertions=wrong_orientation_detected=fixtures=0
for n in range(1,5):
 for trial in range(60):
  A=[[(0,0) for j in range(n)] for i in range(n)]
  for i in range(n):
   A[i][i]=(rng.randrange(-5,6),0)
   for j in range(i+1,n):
    A[i][j]=(rng.randrange(-5,6),rng.randrange(-5,6));A[j][i]=conj(A[i][j])
  A2=mm(A,A);P=1+trial%7;D=1+trial%3
  trunc=lambda x:(1 if x>=0 else -1)*(abs(x)//P)
  R=[[tuple(trunc(v) for v in z) for z in row] for row in A2]
  U=[[add(A2[i][j],neg(sc(P,R[i][j]))) for j in range(n)] for i in range(n)]
  R2=mm(R,R)
  b=max(sum(map(chord,row)) for row in R2);h=max(sum(map(chord,row)) for row in U)
  k=0
  while 2*k*k<h or (2*k*k-h)**2<2*b*P*P:k+=1
  d=2*k*k-h
  for t in range(30):
   x=[(rng.randrange(-4,5),rng.randrange(-4,5)) for _ in range(n)]
   nx=sum(map(n2,x));rx=mv(R,x);ax=mv(A,x)
   qr2=quad(R2,x);qu=quad(U,x);qr=quad(R,x)
   assert qr2==(sum(map(n2,rx)),0);assertions+=1
   assert theorem_form(R2,x)==qr2 and theorem_form(U,x)==qu;assertions+=1
   assert 2*qr2[0]<=b*nx;assertions+=1
   assert (2*P)**2*sum(map(n2,rx))<=d*d*nx;assertions+=1
   assert 2*P*qr[0]<=d*nx;assertions+=1
   assert qu[1]==qr[1]==0 and 2*abs(qu[0])<=h*nx;assertions+=1
   assert sum(map(n2,ax))==P*qr[0]+qu[0];assertions+=1
   assert sum(map(n2,ax))<=k*k*nx;assertions+=1
   # Q=A/D: this last integer inequality is exactly ||Qx||<=(k/D)||x||.
   wrong_orientation_detected+=wrong_form(R,x)!=qr
  fixtures+=1
assert wrong_orientation_detected>0
report=dict(status='pass',fixtures=fixtures,exact_assertions=assertions,wrong_unconjugated_substitution_detected=wrong_orientation_detected,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),Lean_verified=False,independent_full_replay=False)
(B/'hermitian-route-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
