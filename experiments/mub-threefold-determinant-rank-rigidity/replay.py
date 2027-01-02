"""Exact controls for general three-fold determinant/line-sum and low odd ranks.
Every coefficient in actual Pauli operator replay is Gaussian integer;
the proof's arbitrary n and rank quantifiers are analytic."""
from itertools import combinations,product
from random import Random
# Gaussian integers represented as (real,imag); Pauli canonical monomial X^x Z^z.
def ga(a,b):return (a[0]+b[0],a[1]+b[1])
def gm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def gs(a,s):return (a[0]*s,a[1]*s)
def gc(a):return (a[0],-a[1])
I={(0,0):(1,0)}
def add(A,B):
 C=A.copy()
 for k,v in B.items():
  C[k]=ga(C.get(k,(0,0)),v)
  if not any(C[k]):del C[k]
 return C
def scale(A,s):return {k:gs(v,s) for k,v in A.items() if any(gs(v,s))}
def mul(A,B):
 C={}
 for (x,z),a in A.items():
  for (y,w),b in B.items():
   k=(x^y,z^w)
   C[k]=ga(C.get(k,(0,0)),gs(gm(a,b),(-1)**((z&y).bit_count())))
 return {k:v for k,v in C.items() if any(v)}
def adj(A):return {(x,z):gs(gc(v),(-1)**((x&z).bit_count())) for (x,z),v in A.items()}
def sm(A):
 C={}
 for a in A:C=add(C,a)
 return C
def char(a,b):return (-1)**((a&b).bit_count())
def clifford(n):
 p=(n-1)//2
 # n=2 separately uses a one-qubit representation here if desired.
 if p==0:p=1
 G=[]
 for j in range(p):
    G.append({(1<<j,(1<<j)-1):(1,0)})
    G.append({(1<<j,(1<<(j+1))-1):(0,1)})
 G.append({(0,(1<<p)-1):(1,0)})
 E=[I]+[{k:gm((0,1),v) for k,v in g.items()} for g in G[:n-1]]
 for a in range(1,n):
   assert adj(E[a])==scale(E[a],-1)
   assert mul(E[a],adj(E[a]))==I
 for a,b in combinations(range(n),2):
   assert add(mul(E[a],adj(E[b])),mul(E[b],adj(E[a])))=={}
 return E,1<<p
panels=lines=0
for n in [4,8,16]:
 E,r=clifford(n)
 # Actual normalized overlaps for standard P, scalar Walsh Q, row-twist
 # Clifford R. Work with raw integer-scale triangle sqrt(n)*Z.
 F=[sm(scale(E[x],char(x,u)) for x in range(n)) for u in range(n)]
 for a in range(n):
  for b in range(n):
   for c in range(n):
    Z=scale(mul(F[b^c],adj(E[a])),char(a,b)*char(a,c))
    assert add(Z,adj(Z))==scale(I,2)
    assert mul(Z,adj(Z))==scale(I,n)
    assert Z.get((0,0),(0,0))==(1,0)
    panels+=1
 # conditional sums in actual matrix rows, and cyclic traces on first index
 for a,b in product(range(n),repeat=2):
    vals=[scale(mul(F[b^c],adj(E[a])),char(a,b)*char(a,c)) for c in range(n)]
    assert sm(vals)==scale(I,n);lines+=1
    vals=[scale(mul(F[c^b],adj(E[a])),char(a,c)*char(a,b)) for c in range(n)]
    assert sm(vals)==scale(I,n);lines+=1
 for b,c in product(range(n),repeat=2):
    zsum=sm(scale(mul(F[b^c],adj(E[a])),char(a,b)*char(a,c)) for a in range(n))
    assert zsum.get((0,0),(0,0))==(n,0);lines+=1
# Determinant exponents: a pair-factorized array has identically zero cube
# difference over Z (hence mod any integer); independent centered arrays obey
# sum of cube differences = n^3 times the unprimed entry.
rng=Random(130126); cubes=averages=0
for n in range(2,9):
 U=[[rng.randrange(-11,12) for _ in range(n)] for _ in range(n)]
 S=[[rng.randrange(-11,12) for _ in range(n)] for _ in range(n)]
 W=[[rng.randrange(-11,12) for _ in range(n)] for _ in range(n)]
 def t(a,b,c):return U[a][b]+S[b][c]-W[a][c]
 vv=[]
 for k in range(3):
    v=[rng.randrange(-4,5) for _ in range(n-1)];v.append(-sum(v));vv.append(v)
 def centered(a,b,c):return vv[0][a]*vv[1][b]*vv[2][c]
 def delta(f,a,b,c,aa,bb,cc):
    return sum((-1)**(i+j+k)*f((a,aa)[i],(b,bb)[j],(c,cc)[k]) for i,j,k in product((0,1),repeat=3))
 # all cubes at each n, no sampled phase values within the chosen control.
 for a,b,c in product(range(n),repeat=3):
    total=0
    for aa,bb,cc in product(range(n),repeat=3):
        assert delta(t,a,b,c,aa,bb,cc)==0
        total+=delta(centered,a,b,c,aa,bb,cc)
        cubes+=1
    assert total==n**3*centered(a,b,c);averages+=1
# n4 modulus6 and parity constraints, exhaustive all relevant integer imbalances.
for r in range(1,14):
 ts=[t for t in range(-r,r+1,2) if (64*t)%6==0]
 assert all(t%3==0 for t in ts)
 if r in (3,5,7):assert ts==[-3,3]
 if r in (2,4):assert ts==[0]
# Every 4-row balanced sign matrix with balanced columns. Check choice
# of partner and exact minority weighted coefficients modulo row balance.
rows=[r for r in product((-1,1),repeat=4) if sum(r)==0]
matrices=same=orth=0
for M in product(rows,repeat=4):
 if any(sum(M[b][c] for b in range(4)) for c in range(4)):continue
 matrices+=1
 for b in range(4):
    options=[bb for bb in range(4) if bb!=b and sum(x*y for x,y in zip(M[b],M[bb]))>=0]
    assert options
    for bb in options:
      w=[x*y for x,y in zip(M[b],M[bb])]
      if sum(w)==4:
        assert w==[1]*4;same+=1
      else:
        assert sum(w)==0
        # w = 2(e_i - e_j) plus/minus the row sign relation, i plus of b', j minus.
        plus=[i for i in range(4) if M[bb][i]==1 and w[i]==1]
        minus=[i for i in range(4) if M[bb][i]==-1 and w[i]==-1]
        assert len(plus)==len(minus)==1
        d=[w[i]-2*(int(i==plus[0])-int(i==minus[0])) for i in range(4)]
        assert tuple(d)==tuple(-x for x in M[bb])
        orth+=1
for r in (3,5,7):
    p=(r-3)//2
    assert r-2*p==3 and p<3
print('actual Clifford triangle panels',panels,'actual conditional sums',lines,
      'integer cube checks',cubes,'centered cube averages',averages,
      'balanced sign matrices',matrices,'same/orthogonal row pairs',same,orth,'PASS')
