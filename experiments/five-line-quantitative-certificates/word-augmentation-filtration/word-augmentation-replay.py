from itertools import product, combinations, permutations
from random import Random
from math import comb
from sympy import Matrix, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
from sympy.polys.domains import ZZ
rng=Random(20261229)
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
def augment(v):return Matrix([-sum(v),*v])
def convolution(M,a,b):
 n=len(M);out=[0]*n
 for x,y in product(range(n),repeat=2):out[M[x][y]]+=a[x]*b[y]
 return Matrix(out)
def powers(M,k):
 n=len(M)
 if n==1:return [None]+[zeros(0,0)]*k
 basis=[eye(n-1)[:,i]for i in range(n-1)]
 A=[None,eye(n-1)]
 for s in range(2,k+1):
  cols=[convolution(M,augment(A[-1][:,j]),augment(b))[1:,0]for j in range(A[-1].cols)for b in basis]
  H=hermite_normal_form(Matrix.hstack(*cols))
  assert H.shape==(n-1,n-1)
  A.append(H)
 return A
def snf(A):
 D=smith_normal_form(A,domain=ZZ);return sorted(abs(int(D[i,i]))for i in range(min(D.shape))if D[i,i])
def modrank(A,p):
 a=[[int(t)%p for t in row]for row in A.tolist()];r=0
 for j in range(A.cols):
  z=next((i for i in range(r,A.rows)if a[i][j]),None)
  if z is None:continue
  a[r],a[z]=a[z],a[r];k=pow(a[r][j],-1,p);a[r]=[k*t%p for t in a[r]]
  for i in range(r+1,A.rows):
   if a[i][j]:
    k=a[i][j];a[i]=[(x-k*y)%p for x,y in zip(a[i],a[r])]
  r+=1
  if r==A.rows:break
 return r
def subs(k):return list(range(1<<k))
def prodword(M,w,F,order):
 z=0
 for i in order:
  if F>>i&1:z=M[z][w[i]]
 return z
def literal(M,k,menu,orders):
 n=len(M);words=list(product(range(n),repeat=k))
 logs=[[prodword(M,w,F,orders[F])for F in menu]for w in words]
 return Matrix([[int(row[j]==i)for row in logs]for j,F in enumerate(menu)for i in range(n)])
def predicted(M,k,menu,A):
 n=len(M);blocks=[]
 blocks.append(Matrix([int(i==0)for F in menu for i in range(n)]))
 for S in subs(k)[1:]:
  if not any(S&F==S for F in menu):continue
  B=A[S.bit_count()]
  for j in range(B.cols):
   v=augment(B[:,j])
   blocks.append(Matrix([v[i]if S&F==S else 0 for F in menu for i in range(n)]))
 return Matrix.hstack(*blocks)
def obsinc(k,menu,d):
 return Matrix([[int(S&F==S)for S in subs(k)[1:]if S.bit_count()<=d]for F in menu])
def downclosed(menu):
 return all(T in menu for F in menu for T in subs(F.bit_length())if T&F==T)
Gs=[('C1',cyclic(1)),('C2',cyclic(2)),('C3',cyclic(3)),('C4',cyclic(4)),('C5',cyclic(5)),('C2xC2',abprod([2,2])),('S3',permgroup(3)),('D8',dihedral(4)),('A4',permgroup(4,True))]
panels=literalCols=hnfChecks=rankChecks=snfChecks=wordChecks=0
for name,M in Gs:
 n=len(M)
 for k in range(1,5):
  if n**k>130:continue
  A=powers(M,k)
  orders={F:list(range(k)) for F in subs(k)}
  # include downward menus, sparse menus, no-global-order edge cycle.
  menus=[list(range(1<<k)),[F for F in subs(k)if F.bit_count()<=1],[(1<<k)-1]]
  menus += [[F for F in subs(k)if rng.random()<.45]or [0]for _ in range(4)]
  if k>=3:menus.append([0]+[F for F in subs(k)if F.bit_count() in [1,2]])
  for mi,menu in enumerate(menus):
   order=orders.copy()
   if k>=3 and mi==len(menus)-1:
    # Reverse only edge 0,2: coherent local orders, no global order on triangle.
    order[5]=list(reversed(range(k)))
   L=literal(M,k,menu,order);P=predicted(M,k,menu,A)
   HL=hermite_normal_form(L)
   assert HL==hermite_normal_form(P),(name,k,menu)
   hnfChecks+=1;panels+=1;literalCols+=L.cols
   assert HL.cols == 1+(n-1)*sum(bool(F)for F in menu)
   for p in [2,3,5]:
    depths=[modrank(A[s],p) if n>1 else 0 for s in range(1,k+1)]+[0]
    expected=1+sum((depths[d-1]-depths[d])*modrank(obsinc(k,menu,d),p)for d in range(1,k+1))
    assert modrank(HL,p)==expected,(name,k,menu,p,expected)
    rankChecks+=1
   if downclosed(menu):
    D=snf(HL)
    # Compare prime valuations of all nonzero factors against independent direct-sum blocks.
    factors=[1]+[q for F in menu if F for q in snf(A[F.bit_count()])]
    assert len(factors)==len(D)
    for p in [2,3,5,7,11,13]:
     def val(x):
      j=0
      while x%p==0:x//=p;j+=1
      return j
     assert sorted(map(val,D))==sorted(map(val,factors)),(name,k,menu,p)
    snfChecks+=1
   # Exact ordered product expansion for independently sampled anchored contrast component.
   for _ in range(10):
    S=rng.randrange(1<<k);a=[rng.randrange(n)for i in range(k)]
    value=[0]*(len(menu)*n)
    for T in subs(k):
     if T&~S:continue
     w=tuple(a[i]if T>>i&1 else 0 for i in range(k))
     sign=(-1)**(S.bit_count()-T.bit_count())
     for j,F in enumerate(menu):value[j*n+prodword(M,w,F,order[F])]+=sign
    for j,F in enumerate(menu):
     expect=[0]*n
     if S&F==S:
      v=Matrix([1]+[0]*(n-1))
      for i in order[F]:
       if S>>i&1:
        b=[int(x==a[i])-int(x==0)for x in range(n)];v=convolution(M,v,b)
      expect=list(v)
     assert value[j*n:(j+1)*n]==expect
     wordChecks+=1
 print('completed',name,panels,flush=True)
print(dict(panels=panels,literalCols=literalCols,hnfChecks=hnfChecks,rankChecks=rankChecks,snfChecks=snfChecks,wordChecks=wordChecks))
# Cyclic prime exact powers and elementary formula; distinct generator recurrence via cyclic shift matrix.
primePanels=0
for p in [2,3,5,7,11,13,17]:
 M=cyclic(p)
 A=powers(M,18)
 for s in range(1,19):
  a,b=divmod(s-1,p-1)
  expected=[p**a]*(p-1-b)+[p**(a+1)]*b
  assert snf(A[s])==expected,(p,s,snf(A[s]),expected)
  primePanels+=1
print(dict(primePanels=primePanels))
# D8 double-order exact determinant certificate; group labels (a,b) lex.
M=dihedral(4);n=8;words=list(product(range(n),repeat=2))
a=lambda x:x//4;l=lambda x:x%2;h=lambda x:(x%4)//2
for x,y in words:
 xy,yx=M[x][y],M[y][x]
 assert (h(xy)+h(yx)+a(xy)*l(xy)-a(x)*l(x)-a(y)*l(y))%2==0
# T coordinates total, input x/y and product xy nonidentity, and nonrepresentative yx class cells.
cols=[[1]+[int(x==i)for i in range(1,8)]+[int(y==i)for i in range(1,8)]+[int(M[x][y]==i)for i in range(1,8)]+[int(M[y][x]==j)for j in [3,6,7]] for x,y in words]
D=Matrix(cols).T
chosen=[15,1,2,3,33,5,6,7,8,9,10,11,12,13,14,16,20,21,24,32,36,37,40,48,56]
assert D[:,chosen].det()==-8
assert snf(D)==[1]*22+[2,2,2]
print(dict(D8cells=64,D8det=-8,D8Smith=[2,2,2]))
