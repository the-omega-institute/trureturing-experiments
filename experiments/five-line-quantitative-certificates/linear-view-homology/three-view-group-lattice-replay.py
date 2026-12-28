from itertools import product,combinations,combinations_with_replacement,permutations
from random import Random
from sympy import Matrix
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ
rng=Random(2929)
def span(L):
 S={0}
 for x in L:S|={a^x for a in list(S)}
 return S
def basis(S):
 B=[];T={0}
 for x in sorted(S):
  if x not in T:B.append(x);T|={a^x for a in list(T)}
 return B
def dim(S):return len(S).bit_length()-1
def subs(k):
 S={frozenset([0])}
 for x in range(1,1<<k):S|={frozenset(span(tuple(U)+(x,)))for U in list(S)}
 return sorted(S,key=lambda a:(len(a),sorted(a)))
def rowm(k,subspaces):
 n=1<<k;out=[]
 for U in subspaces:
  B=basis(U)
  cells=[tuple((x&b).bit_count()%2 for b in B)for x in range(n)]
  out.extend([tuple(int(c==a)for c in cells)for a in sorted(set(cells))])
 return out
def snf(A):
 D=smith_normal_form(Matrix(A),domain=ZZ)
 return [abs(int(D[i,i]))for i in range(min(D.shape))if D[i,i]]
def gf2rank(rows):
 piv={}
 for row in rows:
  a=sum(int(v)<<i for i,v in enumerate(row))
  while a:
   j=a.bit_length()-1
   if j in piv:a^=piv[j]
   else:piv[j]=a;break
 return len(piv)
triplePanels=tripleSmith=defectCases=badRunningSaturated=badRunningTorsion=0
for k in range(1,5):
 X=subs(k)
 for U,V,W in combinations_with_replacement(X,3):
  d=dim(U&V&W)
  t=dim(U)+dim(V)+dim(W)-dim(span(U|V|W))-dim(U&V)-dim(U&W)-dim(V&W)+d
  assert t>=0
  r=len(U|V|W);tors=t*(1<<d)
  A=rowm(k,[U,V,W]);assert gf2rank(A)==r-tors,(k,U,V,W,t,d)
  triplePanels+=1;defectCases+=bool(t)
  if k<=3 or rng.randrange(100)==0:
   D=snf(A);assert D==[1]*(r-tors)+[2]*tors,(k,U,V,W,D,r,tors)
   tripleSmith+=1
  running=any((c&span(a|b)) in [c&a,c&b] for a,b,c in permutations([U,V,W]))
  if not running:
   if t==0:badRunningSaturated+=1
   else:badRunningTorsion+=1
  if running:assert t==0
print(dict(triplePanels=triplePanels,tripleSmith=tripleSmith,defectCases=defectCases,badRunningSaturated=badRunningSaturated,badRunningTorsion=badRunningTorsion))
# Finite group triangle Smith vs independent group presentation SNF.
def cyclic(n):return [[(a+b)%n for b in range(n)]for a in range(n)]
def abprod(ns):
 el=list(product(*(range(n)for n in ns)));idx={x:i for i,x in enumerate(el)}
 return [[idx[tuple((a+b)%n for a,b,n in zip(x,y,ns))]for y in el]for x in el]
def dihedral(n):
 el=list(product(range(2),range(n)));idx={x:i for i,x in enumerate(el)}
 return [[idx[(a^c,(b+(-d if a else d))%n)] for c,d in el]for a,b in el]
def permgroup(n,even=False):
 el=list(permutations(range(n)))
 if even:el=[p for p in el if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2==0]
 idx={x:i for i,x in enumerate(el)}
 return [[idx[tuple(a[b[i]]for i in range(n))]for b in el]for a in el]
Gs=[(f'C{n}',cyclic(n))for n in range(1,9)]+[(f'D{2*n}',dihedral(n))for n in range(3,7)]+[('C2xC2',abprod([2,2])),('C2xC4',abprod([2,4])),('C2^3',abprod([2,2,2])),('C3xC3',abprod([3,3])),('S3',permgroup(3)),('A4',permgroup(4,True))]
groupPanels=groupRows=rectangleChecks=0
for name,M in Gs:
 n=len(M); assert M[0]==list(range(n)) and all(r[0]==i for i,r in enumerate(M))
 rows=[[int(x==i)for x in range(n)for y in range(n)]for i in range(n)]+[[int(y==i)for x in range(n)for y in range(n)]for i in range(n)]+[[int(M[x][y]==i)for x in range(n)for y in range(n)]for i in range(n)]
 D=snf(rows)
 if n>1:
  rel=[[int(M[x][y]==z)-int(x==z)-int(y==z)for z in range(1,n)]for x in range(n)for y in range(n)]
  pres=snf(rel);tors=[d for d in pres if d>1];assert len(pres)==n-1
 else:tors=[]
 r=3*n-2;assert D==[1]*(r-len(tors))+tors,(name,D,tors)
 # Direct rectangle effect and anchor completion exact reconstruction.
 for _ in range(20):
  w=[[rng.randrange(-10,11)for y in range(n)]for x in range(n)]
  a=[sum(row)for row in w];b=[sum(w[x][y]for x in range(n))for y in range(n)];c=[sum(w[x][y]for x in range(n)for y in range(n)if M[x][y]==z)for z in range(n)]
  base=[[0]*n for _ in range(n)]
  for x in range(1,n):base[x][0]=a[x]
  for y in range(1,n):base[0][y]=b[y]
  base[0][0]=a[0]+b[0]-sum(a)
  cz=[sum(base[x][y]for x in range(n)for y in range(n)if M[x][y]==z)for z in range(n)]
  for x in range(1,n):
   for y in range(1,n):
    q=w[x][y];cz[M[x][y]]+=q;cz[0]+=q;cz[x]-=q;cz[y]-=q;rectangleChecks+=1
  assert cz==c
 groupPanels+=1;groupRows+=len(rows)
 print(name,'torsion',tors)
print(dict(groupPanels=groupPanels,groupRows=groupRows,rectangleChecks=rectangleChecks))# Additional literal ordered-product views, m >= 3.
arityPanels=arityColumns=arityChecks=0
for name,M in Gs:
 n=len(M)
 for m in [3,4,5]:
  if n**m>1500: continue
  words=list(product(range(n),repeat=m))
  def wordprod(w):
   p=0
   for x in w:p=M[p][x]
   return p
  outcomes=[(*w,wordprod(w)) for w in words]
  rows=[[int(out[i]==x) for out in outcomes] for i in range(m+1) for x in range(n)]
  D=snf(rows)
  if n>1:
   rel=[[int(M[x][y]==z)-int(x==z)-int(y==z)for z in range(1,n)]for x in range(n)for y in range(n)]
   pres=snf(rel);tors=[x for x in pres if x>1]
  else:tors=[]
  rank=(m+1)*n-m
  assert D==[1]*(rank-len(tors))+tors,(name,m,D,tors)
  arityPanels+=1;arityColumns+=len(words)
  for x,y in product(range(n),repeat=2):
   def delta(w):return [int(out==w) for out in words]
   ex=[(x,y)+(0,)*(m-2),(0,)*m,(x,)+(0,)*(m-1),(0,y)+(0,)*(m-2)]
   z=[a+b-c-d for a,b,c,d in zip(*(delta(w) for w in ex))]
   res=[sum(a*b for a,b in zip(row,z)) for row in rows]
   assert res[:m*n]==[0]*(m*n)
   assert res[m*n:]==[int(M[x][y]==i)+int(i==0)-int(x==i)-int(y==i) for i in range(n)]
   arityChecks+=1
print(dict(arityPanels=arityPanels,arityColumns=arityColumns,arityChecks=arityChecks))
