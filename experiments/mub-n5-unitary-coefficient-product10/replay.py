from itertools import permutations,product,combinations
from functools import lru_cache
from collections import Counter
F=[(0,)+p for p in permutations(range(1,5))];fi={p:i for i,p in enumerate(F)}
INV=[tuple(p.index(x) for x in range(5)) for p in F]
REL=[[fi[tuple(g[INV[i][x]] for x in range(5))] for g in F] for i in range(24)]
# ring Z[sqrt3,sqrt7,i], bit indices of basis monomials
Z=(0,)*8
@lru_cache(None)
def el(n,idx=0):return tuple(n if i==idx else 0 for i in range(8))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def scale(a,n):return tuple(n*x for x in a)
FAC=[(-1 if i&4 else 1)*(3 if i&1 else 1)*(7 if i&2 else 1) for i in range(8)]
@lru_cache(None)
def mul(a,b):
 out=[0]*8
 for i,x in enumerate(a):
  if x:
   for j,y in enumerate(b):
    if y:out[i^j]+=x*y*FAC[i&j]
 return tuple(out)
def mm(A,B):return tuple(add(mul(A[i*2],B[j]),mul(A[i*2+1],B[2+j])) for i,j in product(range(2),repeat=2))
def msum(A,B):return tuple(add(x,y) for x,y in zip(A,B))
def mscale(A,n):return tuple(scale(x,n) for x in A)
# 2 times basis I,C,iX,iCX
B=[(el(2),Z,Z,el(2)),(add(el(-1),el(1,5)),Z,Z,add(el(-1),el(-1,5))),
   (Z,el(2,4),el(2,4),Z),(Z,add(el(-1,4),el(-1,1)),add(el(-1,4),el(1,1)),Z)]
# Projector numerator (unnormalized) coordinates: d I + x X + y Y + z Z
# all candidate opposite directions explicit, unit after dividing by d
D=[]
D.append((el(1),Z,Z,el(1)));D.append((el(1),Z,Z,el(-1)))
angles=[(el(2),Z),(el(1),el(1,1)),(el(-1),el(1,1)),(el(-2),Z),(el(-1),el(-1,1)),(el(1),el(-1,1))]
for x,y in angles:D.append((el(2),x,y,Z))
for x,y in angles:
 for s in [1,-1]:D.append((el(1,2),x,y,el(s,1)))
assert len(D)==20
opp=[D.index((d,neg(x),neg(y),neg(z))) for d,x,y,z in D]
P=[(add(d,z),add(x,mul(el(-1,4),y)),add(x,mul(el(1,4),y)),add(d,neg(z))) for d,x,y,z in D]
assert all(mm(M,M)==tuple(mul(el(2),mul(d,x)) for x in M) for M,(d,*_) in zip(P,D))
# each coefficient row encodes 2 times actual matrix, exact signs

def coeff(x,y):
 cx=int(x in (2,3));cy=int(y in (2,3))
 if x==0 and y==0:return (1,0,0,0)
 if x==0:return (0,0,-1,0) if cy==0 else (0,0,0,-1)
 if y==0:return (0,0,1,0) if cx==0 else (0,0,0,1)
 dif=cx-cy
 return (1,0,0,0) if dif==0 else ((0,1,0,0) if dif==1 else (-1,-1,0,0))
@lru_cache(None)
def constraints(k,h):
 def pair(a,t):
  if (-2*a-k+2*h[t])%5:return (0,0,0,0)
  return coeff(a,h[t])
 rows=set()
 for a,t in product(range(5),repeat=2):
  if a==t:rows.add(pair(a,t))
  else:
   c=(a+h[a]-h[t])%5;rows.add(tuple(x+y for x,y in zip(pair(a,t),pair(c,a))))
 rows.discard((0,0,0,0));return tuple(sorted(rows))
@lru_cache(None)
def allowed(row):
 M=(Z,)*4
 for n,b in zip(row,B):M=msum(M,mscale(b,n))
 return tuple(sum(1<<j for j,Q in enumerate(P) if mm(mm(V,M),Q)==(Z,)*4) for V in P)
TABLE={}
for k in range(5):
 for h in F:
  masks=[(1<<20)-1]*20
  for row in constraints(k,h):
   A=allowed(row);masks=[x&y for x,y in zip(masks,A)]
  TABLE[k,fi[h]]=masks
# exact rank over rationals
from fractions import Fraction as Fr
def rank(rows):
 A=[[Fr(x) for x in r] for r in rows];r=0
 for j in range(4):
  k=next((k for k in range(r,len(A)) if A[k][j]),None)
  if k is None:continue
  A[r],A[k]=A[k],A[r];p=A[r][j];A[r]=[x/p for x in A[r]]
  for k in range(r+1,len(A)):
   x=A[k][j];A[k]=[v-x*w for v,w in zip(A[k],A[r])]
  r+=1
 return r
stats=Counter()
for k in range(5):
 for h in F:
  R=rank(constraints(k,h));cnt=sum(mask.bit_count() for mask in TABLE[k,fi[h]])
  stats[k,R,cnt]+=1
  # rank3 => rational null line has positive definite determinant, so impossible.
  # rank2 => determinant quadratic nondegenerate, <=2 rank1 lines. We verify exactly2.
  # rank1 => exactly one diagonal unitary up to scalar; solution is orthogonal rotated spinor.
  assert (R==3 and cnt==0) or (R==2 and cnt==2) or (R==1 and cnt==20)
  if R==1:
   assert all(row[2:]==(0,0) and (row[0]==0 or row[1]==0 or row[0]==row[1]) for row in constraints(k,h))
print('pair type exact certificate',stats,'distinct constraint matrices',allowed.cache_info(),flush=True)
assert len(set(D))==20
# Normalized projectors must be distinct (different positive scales allowed).
for j,k in combinations(range(20),2):
    assert any(mul(D[j][0],P[k][x])!=mul(D[k][0],P[j][x]) for x in range(4))
# Every rank1-pair relation uses a diagonal unitary I,C,C², so two such relations
# from opposite spinors cannot have a common target. Thus every physical spinor
# must occur in a rank2 constraint and is in the explicit candidate set.
@lru_cache(None)
def ok(delta,f,d,g,e):
    return bool(TABLE[delta,REL[f][g]][d]>>e&1)
# Common outcome relabel fixing 0 makes one site-0 profile identity.
# Root second profile may equal it. Spinors are opposite directions.
hist=Counter()
for g,d in product(range(24),range(20)):
    root=((0,d),(g,opp[d]))
    # necessary: each other site admits at least one pair of opposite candidate
    # directions, each compatible with BOTH fixed root profiles/spinors
    pat=[]
    for delta in range(1,5):
        dirs={e for f,e in product(range(24),range(20))
              if all(ok(delta,h,b,f,e) for h,b in root)}
        pat.append(any(opp[e] in dirs for e in dirs))
    assert not all(pat)
    hist[tuple(pat)]+=1
assert sum(hist.values())==480
print('PASS all normalized roots',sum(hist.values()),'nonempty-site patterns',dict(hist))
