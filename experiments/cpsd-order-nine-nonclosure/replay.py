from fractions import Fraction as F
from math import gcd
from itertools import product
from collections import defaultdict
import sympy as S
# Data: each unit vector has sparse signed squared rational coordinates.
# For each 2-row weighted pair the two columns are actual radicals
# of the displayed rational squared coordinates. Trace overlaps are rational.
eps=F(1,4)
names=('A','B','C','D1','D2')
counts=defaultdict(int)
def construct(p,q):
 assert 0<p<q and gcd(p,q)==1
 delta=eps*F(p,2*q); alpha=2+delta; d=2*q
 vectors=[]; pairs={}; budgets=[F(0)]*d
 def singleton(col,row,w):
  vectors.append((col,w,{row:(1,F(1))},None));budgets[row]+=w
 def pair(row,x,w,c1,c2):
  W=1+w
  assert 0<x<W
  if w==1: t=F(1,2)
  else:
   assert w==1+eps and x<=1
   t=(w-x)/(W-2*x)
  assert 0<=t<=1
  v={row:(1,x*t),row+1:(1,(W-x)*(1-t))}
  z={row:(-1,x*(1-t)/w),row+1:(1,(W-x)*t/w)}
  assert sum(vv for _,vv in v.values())==1
  assert sum(vv for _,vv in z.values())==1
  for a in [row,row+1]:
   assert v[a][1]+w*z[a][1]==(x if a==row else W-x)
   budgets[a]+=v[a][1]+w*z[a][1]
  assert v[row][1]*v[row+1][1]==w*w*z[row][1]*z[row+1][1]
  assert v[row][0]*v[row+1][0]==-z[row][0]*z[row+1][0]
  pairs[row]=(x,w)
  vectors.extend([(c1,F(1),v,row),(c2,w,z,row)])
 singleton('D2',0,1+eps)
 x=alpha-(1+eps)
 hi=0
 for k in range(1,q+1):
  row=2*(k-1)
  pair(row,x,F(1),'A','B')
  x+=delta
  if k==q:
   assert x==1 and row+1==d-1
   singleton('C',row+1,F(1));break
  assert x==1-eps+eps*F((k*p)%q,q)
  assert 1-eps<=x<1
  high=x+2*delta>1
  if x+2*delta==1:assert k==q-1
  if high:hi+=1
  w=1+eps if high else F(1)
  pair(row+1,x,w,'C','D2' if high else 'D1')
  x+=delta-(eps if high else 0)
 assert budgets==[alpha]*d and hi==p-1
 by={name:[] for name in names}
 for i,(name,w,v,key) in enumerate(vectors):by[name].append(i)
 assert [len(by[n]) for n in names]==[q,q,q,q-p,p]
 # Orthogonality within each color, including union of both D colors.
 for name,ids in list(by.items())+[('D union',by['D1']+by['D2'])]:
  seen=set()
  for i in ids:
   support={r for r,(_,z) in vectors[i][2].items() if z}
   assert not seen&support
   seen|=support
 # All actual squared trace overlaps via literal support, independently of a
 # numerical eigensolver. For same pair use determinant of the two-column Gram.
 def dot2(i,j):
  if i==j:return F(1)
  _,wi,vi,ki=vectors[i];_,wj,vj,kj=vectors[j]
  shared=set(vi)&set(vj)
  if not shared:return F(0)
  if len(shared)==1:
   r=next(iter(shared));return vi[r][1]*vj[r][1]
  assert ki==kj and ki is not None and wi*wj==pairs[ki][1]
  x,w=pairs[ki];return 1-x*(1+w-x)/w
 G=[[F(0)]*6 for _ in range(6)]
 G[0][0]=F(d)
 for i,n in enumerate(names,1):
  G[0][i]=G[i][0]=F(len(by[n]))
  for j,m in enumerate(names,1):
   G[i][j]=sum((dot2(a,b) for a in by[n] for b in by[m]),F(0))
 G=[[x/d for x in row] for row in G]
 # 9 outcomes order A1,A0,B1,B0,C1,C0,D0,D1,D2
 I=[1,0,0,0,0,0];A=[0,1,0,0,0,0];B=[0,0,1,0,0,0];C=[0,0,0,1,0,0]
 D1=[0,0,0,0,1,0];D2=[0,0,0,0,0,1]
 sub=lambda x,y:[a-b for a,b in zip(x,y)]
 rows=[A,sub(I,A),B,sub(I,B),C,sub(I,C),sub(sub(I,D1),D2),D1,D2]
 M=[[sum(F(u)*G[i][j]*F(v) for i,u in enumerate(X) for j,v in enumerate(Y)) for Y in rows] for X in rows]
 assert [M[i][i] for i in range(9)]==[F(1,2)]*7+[F(q-p,2*q),F(p,2*q)]
 assert all(0<=a<=1 for row in M for a in row)
 groups=[[0,1],[2,3],[4,5],[6,7,8]]
 for g,h in product(groups,repeat=2):
  assert sum(M[i][j] for i in g for j in h)==1
  if g==h:assert all(M[i][j]==0 for i,j in product(g,repeat=2) if i!=j)
 # Exact common sum vectors and irrational-limit affine relation.
 for g in groups[1:]:
  c=[F(int(i in g)-int(i in groups[0])) for i in range(9)]
  assert all(sum(c[i]*M[i][j] for i in range(9))==0 for j in range(9))
 c=[1-alpha,-alpha,F(1),F(0),F(1),F(0),F(0),F(1),1+eps]
 assert all(sum(c[i]*M[i][j] for i in range(9))==0 for j in range(9))
 # Lower dimension rank-per-eigenspace obstruction for rational parameter.
 for dim in range(1,2*q):
  possible=[k for k in range(1,dim+1) if (F(p,2*q)*k).denominator==1]
  if p%2:assert not possible
  else:
   assert q%2 and possible in ([],[q])
   if possible:assert F(q,2).denominator==2
 # Literal full radical matrices on small panels: independent check of all 81 entries.
 if q<=7:
  PP={n:S.zeros(d) for n in names}
  for n,w,v,key in vectors:
   mat=S.zeros(d,1)
   for r,(sg,z) in v.items():mat[r]=sg*S.sqrt(S.Rational(z.numerator,z.denominator))
   PP[n]+=mat*mat.T
  PP={n:P.applyfunc(S.simplify) for n,P in PP.items()}
  for n,P in PP.items():assert (P*P-P).applyfunc(S.simplify)==S.zeros(d)
  assert (PP['D1']*PP['D2']).applyfunc(S.simplify)==S.zeros(d)
  U=S.eye(d)
  mats=[PP['A'],U-PP['A'],PP['B'],U-PP['B'],PP['C'],U-PP['C'],U-PP['D1']-PP['D2'],PP['D1'],PP['D2']]
  for P in mats:assert P==P.T and (P*P-P).applyfunc(S.simplify)==S.zeros(d)
  assert (sum((F(v)*P for v,P in zip(c,mats)),S.zeros(d))).applyfunc(S.simplify)==S.zeros(d)
  for i,j in product(range(9),repeat=2):
   a=S.simplify((mats[i]*mats[j]).trace()/d)
   assert a==S.Rational(M[i][j].numerator,M[i][j].denominator)
   counts['full literal radical Gram entries']+=1
  counts['full literal panels']+=1
 counts['rational panels']+=1;counts['weighted pairs']+=len(pairs)
 counts['exact Gram entries']+=81
 return M
for q in range(2,41):
 for p in range(1,q):
  if gcd(p,q)==1:construct(p,q)
# Exact convergents t = sqrt(2)/2. The limit argument is analytic compactness,
# not numerical extrapolation. Every panel is an actual rational Gram.
pp,qq=1,1;p,q=2,3
for k in range(5):
 M=construct(p,q)
 assert 0<p<q and abs(2*p*p-q*q)==1
 print('convergent',p,q,'literal rank',2*q,'diagonals',','.join(str(M[i][i]) for i in range(9)),flush=True)
 pp,p=p,2*p+pp;qq,q=q,2*q+qq
print('PASS',dict(counts))
