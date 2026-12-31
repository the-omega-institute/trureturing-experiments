from fractions import Fraction as F
from itertools import product
# exact real cubic field, and complex over i sqrt(2)
z=(F(0),)*3;o=(F(1),F(0),F(0));c=(F(0),F(1),F(0))
def a(x,y):return tuple(i+j for i,j in zip(x,y))
def s(x,t):return tuple(i*t for i in x)
def sub(x,y):return a(x,s(y,-1))
def m(x,y):
 q=[F(0)]*5
 for i,j in product(range(3),repeat=2):q[i+j]+=x[i]*y[j]
 for i in (4,3):q[i-2]+=q[i];q[i-3]+=q[i]*F(2,9)
 return tuple(q[:3])
def inv(x):
 mat=[[m(x,tuple(F(k==j) for k in range(3)))[i] for j in range(3)]+[F(i==0)] for i in range(3)]
 for i in range(3):
  j=next(j for j in range(i,3) if mat[j][i]);mat[i],mat[j]=mat[j],mat[i];d=mat[i][i];mat[i]=[v/d for v in mat[i]]
  for j in range(3):
   if j!=i:
    d=mat[j][i];mat[j]=[v-d*w for v,w in zip(mat[j],mat[i])]
 return tuple(row[-1] for row in mat)
def rat(x):return (F(x),F(0),F(0))
ze=(z,z);on=(o,z)
def ca(x,y):return a(x[0],y[0]),a(x[1],y[1])
def cm(x,y):return sub(m(x[0],y[0]),s(m(x[1],y[1]),2)),a(m(x[0],y[1]),m(x[1],y[0]))
def csr(x,t):return s(x[0],t),s(x[1],t)
G=[[on,on,on],[(rat(F(1,3)),z),on,(rat(F(1,3)),rat(F(1,3)))],[(rat(F(1,3)),z),(rat(F(1,3)),rat(F(-1,3))),on]]
I=[[on if i==j else ze for j in range(3)] for i in range(3)]
P=[[[G[j][k] if j==i else ze for k in range(3)] for j in range(3)] for i in range(3)]
def mm(X,Y):
 out=[[ze]*3 for _ in range(3)]
 for i,j,k in product(range(3),repeat=3):out[i][j]=ca(out[i][j],cm(X[i][k],Y[k][j]))
 return out
D=[[ca((a(o,c),z) if i==j else ze,csr(G[i][j],-1)) for j in range(3)] for i in range(3)]
words=[()]+[(i,) for i in range(3)]+[(i,j) for i,j in product(range(3),repeat=2) if i!=j]
M=[I]+P+[mm(P[i],P[j]) for i,j in words[4:]]
cols=[[u for row in mm(X,D) for val in row for u in val] for X in M]
A=list(map(list,zip(*cols)));n=len(words)
def rref(A):
 n=len(A[0]);r=0;piv=[]
 for j in range(n):
  k=next((i for i in range(r,len(A)) if A[i][j]!=z),None)
  if k is None:continue
  A[r],A[k]=A[k],A[r];d=inv(A[r][j]);A[r]=[m(x,d) for x in A[r]]
  for i in range(len(A)):
   if i!=r:
    d=A[i][j]
    if d!=z:A[i]=[sub(x,m(d,y)) for x,y in zip(A[i],A[r])]
  piv.append(j);r+=1
  if r==len(A):break
 return A,piv
A,piv=rref(A)
print('kernel rank',len(piv),'piv',piv)
B=[]
for j in range(n):
 if j in piv:continue
 v=[z]*n;v[j]=o
 for i,k in enumerate(piv):v[k]=s(A[i][j],-1)
 B.append(v)
print('kernel basis',[(words[j],v) for j in range(n) for v in []])
for v in B:print([(w,x) for w,x in zip(words,v) if x!=z])
assert len(piv)==9 and len(B)==1
expect=[(F(0),F(-1),F(1))]+[(F(-1),F(1),F(0))]*3+[o]*6
assert B[0]==expect
# In full normalization, the selected degree-four leading terms of p(S)^2
# include only S^4. After eliminating each final outcome, exactly the three
# absent-setting choices times four signs contribute to P1 Q1 P1 Q1.
from collections import Counter
T=[0,0,1,1,2,2]
def red(w):
 out=[]
 for i in w:
  if out and T[out[-1]]==T[i]:
   if out[-1]!=i:return None
  else:out.append(i)
 return tuple(out)
coef=Counter()
for selected in product(range(3),repeat=3):
 substs=[]
 for i,j in enumerate(selected):
  substs.append([((2*i+j,),1)] if j<2 else [((),1),((2*i,),-1),((2*i+1,),-1)])
 for w in product(range(3),repeat=4):
  for choices in product(*(substs[i] for i in w)):
   ww=red(tuple(i for u,s in choices for i in u))
   if ww is not None:coef[ww]+=__import__('math').prod(s for u,s in choices)
assert coef[(0,2,0,2)]==12
print('PASS: exact rank-nine contact map, sole polynomial kernel, forbidden normalization coefficient 12')
