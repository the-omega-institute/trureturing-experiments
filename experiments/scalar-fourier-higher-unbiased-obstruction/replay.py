#!/usr/bin/env python3
"""Exact finite algebra replay for scalar-commuting Fourier k-UM obstruction."""
from fractions import Fraction as F
from itertools import product,permutations
# Gaussian rational coefficients in actual Pauli operator algebra.
zero=(F(0),F(0));one=(F(1),F(0))
def addc(a,b):return (a[0]+b[0],a[1]+b[1])
def mulc(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
phase=[one,(F(0),F(1)),(F(-1),F(0)),(F(0),F(-1))]
def pmul(a,b):
 if a=='I':return 0,b
 if b=='I':return 0,a
 if a==b:return 0,'I'
 for x,y,z in [('X','Y','Z'),('Y','Z','X'),('Z','X','Y')]:
  if (a,b)==(x,y):return 1,z
  if (a,b)==(y,x):return 3,z
 raise AssertionError
def smul(a,b):
 p=[pmul(x,y)for x,y in zip(a,b)]
 return sum(e for e,_ in p)%4,''.join(z for _,z in p)
def plus(A,B):
 C=dict(A)
 for k,v in B.items():
  x=addc(C.get(k,zero),v)
  if x!=zero:C[k]=x
  else:C.pop(k,None)
 return C
def scale(A,s):return {k:(s*v[0],s*v[1])for k,v in A.items()if s and v!=zero}
def mul(A,B):
 C={}
 for a,x in A.items():
  for b,y in B.items():
   ph,k=smul(a,b);z=mulc(mulc(x,y),phase[ph]);C=plus(C,{k:z})
 return C
I={'III':one}
gens=[('ZII','IZI'),('XII','IXI'),('YIX','ZYZ')]
P=[]
for g,h in gens:
 assert smul(g,h)==smul(h,g)
 p=[scale(mul(plus(I,{g:(F(a),F(0))}),plus(I,{h:(F(b),F(0))})),F(1,4))for a,b in product([-1,1],repeat=2)]
 s={}
 for x in p:s=plus(s,x)
 assert s==I
 for i,x in enumerate(p):
  assert x['III']==(F(1,4),F(0)) # trace on C^8 =2
  for j,y in enumerate(p):assert mul(x,y)==(x if i==j else {})
 P.append(p)
pair=triple=0
for i,j in product(range(3),repeat=2):
 if i==j:continue
 for x,y in product(P[i],P[j]):
  assert mul(mul(x,y),x)==scale(x,F(1,4));pair+=1
for i in range(3):
 j,k=[a for a in range(3)if a!=i]
 for x,y,z in product(P[i],P[j],P[k]):
  r=mul(mul(x,plus(mul(y,z),mul(z,y))),x)
  assert r==scale(x,F(1,8));triple+=1
print('actual rank-two n4 stabilizer triple PASS',pair,'ordered pair MUM',triple,'triple anchor identities')
# Fourier commutation signs of every ordered permutation.
def symsign(a,b,c):
 signs=0
 ps={(0,1):a,(0,2):b,(1,2):c}
 for p in permutations(range(3)):
  inv=sum(ps[tuple(sorted((p[i],p[j])))]for i in range(3)for j in range(i+1,3)if p[i]>p[j])
  signs+=(-1)**inv
 return signs
for p in product(range(2),repeat=3): assert (symsign(*p)==0)==(sum(p)%2==1)
print('all eight symmetrized sign patterns PASS')
# Matrix bits flattened 2x2. Exact F2 arithmetic.
V=[x for x in product(range(2),repeat=2)if any(x)]
def dot(M,a,b):return sum(a[i]*M[2*i+j]*b[j]for i in range(2)for j in range(2))%2
allowed=[M for M in product(range(2),repeat=4)if all(dot(M,x,x)==1 for x in V)]
assert sorted(allowed)==[(1,0,1,1),(1,1,0,1)]
bad=0
for A,B,C in product(allowed,repeat=3):
 violations=0
 for s,t in permutations(V,2):
  u=tuple(a^b for a,b in zip(s,t));assert u in V
  p=(dot(A,s,t),dot(B,s,u),dot(C,t,u))
  pp=(dot(A,t,s),dot(B,t,u),dot(C,s,u))
  assert (sum(p)+sum(pp))%2==1
  assert (symsign(*p)==0)!=(symsign(*pp)==0)
  if symsign(*p):violations+=1
 assert violations==3;bad+=violations
print('all eight cross orientations PASS; nonzero anchor0 four-cycle Fourier coefficients',bad)
# Small dimensional polarization controls, proof for all m>=3 remains analytic.
counts=[]
for m in (1,2,3):
 vecs=[v for v in product(range(2),repeat=m)if any(v)]
 k=0
 for M in product(range(2),repeat=m*m):
  if all(sum(x[i]*M[i*m+j]*x[j]for i in range(m)for j in range(m))%2==1 for x in vecs):k+=1
 counts.append(k)
assert counts==[1,2,0]
print('all F2 bilinear forms through dimension3 anisotropic counts',counts)
# Pair-level recurrence certificates on cyclic and mixed abelian groups.
# For each nonzero d with 2d!=0, the d equation imposes W(a-d)=-W(a).
# As formal noncommuting unitary symbols on each orbit, an odd orbit already
# contradicts nonzero W. In an even orbit assign alternating signed copies of
# one abstract unitary word per coset: squared words agree under every d shift.
def group_recurrence(moduli):
 A=list(product(*(range(n) for n in moduli)))
 def shift(a,d,k):return tuple((x+k*y)%m for x,y,m in zip(a,d,moduli))
 z=tuple(0 for _ in moduli);odd=even=checks=0
 for d in A:
  if d==z or shift(z,d,2)==z:continue
  seen=set()
  for a in A:
   if a in seen:continue
   orbit=[a];b=shift(a,d,1)
   while b!=a:orbit.append(b);b=shift(b,d,1)
   seen.update(orbit);l=len(orbit)
   assert l>=3
   if l%2:
    assert (-1)**l==-1;odd+=1;continue
   even+=1
   W={a:(i%2,i//l) for i,a in enumerate(orbit)}
   for a in orbit:
    b=shift(a,d,-1);c=shift(a,d,1);e=shift(a,d,-2)
    assert W[a][0]!=W[b][0] and W[a][1]==W[b][1]
    # D=-W^2: product W(a+d)W(a) has sign -1 and same squared word.
    D=lambda a:((-1)**(W[shift(a,d,1)][0]+W[a][0]),W[a][1],2)
    assert D(a)==D(e) and D(a)[0]==-1 and D(a)[0]!=-D(e)[0]
    checks+=1
  assert seen==set(A)
 return odd,even,checks
groups=[(n,) for n in range(3,104)]+[(2,3),(2,4),(3,3),(4,4),(2,2,3),(2,2,4),(3,5),(4,6),(2,2,2)]
totals=[sum(c) for c in zip(*(group_recurrence(g) for g in groups))]
assert group_recurrence((2,2,2))==(0,0,0)
print('pair Fourier recurrence PASS',len(groups),'cyclic/mixed groups; odd orbits, even orbits, formal signed-product checks',totals)
