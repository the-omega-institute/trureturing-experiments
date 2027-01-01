from fractions import Fraction as F
from itertools import combinations,permutations
from math import isqrt
# Exact real radical tower, quotient by each t_k^2-r_k in prior variables.
class K:
 def __init__(self):
  self.rad=[]; self.cache={}
 def c(self,x):return {0:F(x)} if x else {}
 def add(self,a,b):
  r=a.copy()
  for i,v in b.items():
   r[i]=r.get(i,F(0))+v
   if not r[i]: del r[i]
  return r
 def neg(self,a):return {i:-x for i,x in a.items()}
 def sub(self,a,b):return self.add(a,self.neg(b))
 def sc(self,a,x):return {i:v*F(x) for i,v in a.items() if v*x}
 def mon(self,a,b):
  k=(min(a,b),max(a,b))
  if k in self.cache:return self.cache[k]
  common=a&b
  if not common: r={a|b:F(1)}
  else:
   bit=common.bit_length()-1
   r=self.mul(self.mon(a^(1<<bit),b^(1<<bit)),self.rad[bit])
  self.cache[k]=r;return r
 def mul(self,a,b):
  r={}
  for i,x in a.items():
   for j,y in b.items():r=self.add(r,self.sc(self.mon(i,j),x*y))
  return r
 def sum(self,xs):
  r={}
  for x in xs:r=self.add(r,x)
  return r
 def prod(self,xs):
  r=self.c(1)
  for x in xs:r=self.mul(r,x)
  return r
 def rt(self,a):
  i=len(self.rad);self.rad.append(a);return {1<<i:F(1)}
 def ivmul(self,a,b):
  P=[x*y for x in a for y in b];return min(P),max(P)
 def ivsqrt(self,a,N):
  assert a[0]>=0
  lo=isqrt((a[0].numerator*N*N)//a[0].denominator)
  hi=isqrt((a[1].numerator*N*N)//a[1].denominator)+1
  return F(lo,N),F(hi,N)
 def interval(self,a,N):
  roots=[]
  def ev(a):
   l=u=F(0)
   for i,x in a.items():
    v=(x,x)
    for j,p in enumerate(roots):
     if i>>j&1:v=self.ivmul(v,p)
    l+=v[0];u+=v[1]
   return l,u
  for r in self.rad:roots.append(self.ivsqrt(ev(r),N))
  return ev(a)
 def sg(self,a):
  if not a:return 0
  for n in [10**4,10**8,10**16,10**32,10**64]:
   l,u=self.interval(a,n)
   if l>0:return 1
   if u<0:return -1
  raise AssertionError(('unresolved sign',a,l,u))
 def matmul(self,A,B):
  return [[self.sum(self.mul(x,y) for x,y in zip(row,col)) for col in zip(*B)] for row in A]
 def det(self,A):
  n=len(A);r={}
  for p in permutations(range(n)):
   s=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
   r=self.add(r,self.sc(self.prod(A[i][p[i]] for i in range(n)),s))
  return r
 def matcols(self,L):return list(map(list,zip(*L)))

def submat(A,I,J=None):
 if J is None:J=I
 return [[A[i][j] for j in J] for i in I]

def panel(equal):
 K0=K();c=K0.c;mul=K0.mul;add=K0.add;sub=K0.sub;sc=K0.sc;neg=K0.neg
 s3=K0.rt(c(3));m=sc(s3,F(1,2));p=c(F(1,2));one=c(1);zero={}
 if not equal:
  s2=K0.rt(c(2));s6=mul(s2,s3);v=K0.rt(add(c(2),s2))
  w=K0.rt(sub(mul(add(sc(s2,7),sc(s3,6)),add(c(7),sc(s2,5))),mul(K0.sum([c(39),sc(s2,27),sc(s3,22),sc(s6,16)]),v)))
  x=sub(sc(K0.prod([add(c(3),s6),add(one,s2),sub(c(2),v),s2]),F(1,4)),sc(mul(w,s2),F(1,2)))
  q=sc(s2,F(1,2));r=neg(sc(v,F(1,2)))
 else:
  s5=K0.rt(c(5));s15=mul(s3,s5)
  v=K0.rt(K0.sum([c(2),sc(s3,6),sc(s5,-2),sc(s15,-2)]))
  x=sc(mul(sub(mul(add(c(3),s3),sub(c(3),s5)),sc(v,2)),add(c(5),s5)),F(1,40))
  q=p;r=neg(sc(add(s5,one),F(1,4)))
 A=[[one,neg(m),p,p,neg(m),zero],[neg(m),one,neg(m),x,p,q],[p,neg(m),one,neg(m),p,r],[p,x,neg(m),one,neg(m),m],[neg(m),p,p,neg(m),one,neg(p)],[zero,q,r,m,neg(p),one]]
 # Exact kernel via adjugate last column; all principal 3x3 positive, determinant zero.
 J=[1,2,3,5];U=submat(A,J);assert K0.det(U)=={}
 for n in range(1,4):
  for I in combinations(range(4),n):assert K0.sg(K0.det(submat(U,I)))==1
 uk=[sc(K0.det(submat(U,[i for i in range(4) if i!=3],[j for j in range(4) if j!=k])),(-1)**(3+k)) for k in range(4)]
 assert all(K0.sg(z)==1 for z in uk)
 u6=[{} for _ in range(6)]
 for i,a in zip(J,uk):u6[i]=a
 # Source angle pi/6 in base; sin=1/2, sin(pi/3)=sqrt3/2.
 vs=[[zero,zero,p,m,p,zero],[p,zero,zero,p,m,zero],[m,p,zero,zero,p,zero],[p,m,p,zero,zero,zero],[m,zero,zero,zero,one,p],u6]
 # Correction: u5 center5: endpoints 1,6 with increments c=pi/6 and f=pi/3.
 # coefficient at1 sin f=sqrt3/2, center sin(c+f)=1, at6 sin c=1/2.
 B=K0.matcols(vs);W=K0.matmul(A,B)
 assert K0.sg(K0.det(B))!=0
 supports=[{2,3,4},{0,3,4},{0,1,4},{0,1,2},{0,4,5},{1,2,3,5}]
 E={(1,4)}|({(2,4)} if equal else set())
 for i,v in enumerate(vs):
  assert {j for j,z in enumerate(v) if K0.sg(z)>0}==supports[i]
  assert all(K0.sg(W[j][i])>=0 for j in range(6))
  assert all(W[j][i]=={} for j in supports[i])
 for i,j in combinations(range(6),2):
  cross=K0.sum(mul(vs[i][k],W[k][j]) for k in range(6))
  assert K0.sg(cross)==(0 if (i,j) in E else 1),(equal,i,j,cross)
 # Exact physical rescaling to make four-support U a rational generator:
 # D_i=u6_i on its support, 1 elsewhere. Then D^{-1}u6 is indicator support,
 # A_CP=hh^T has rational integral entries, exposure is zero by exact original quadratic.
 h=[int(i in supports[5]) for i in range(6)]
 assert all(u6[i]=={} for i in range(6) if not h[i])
 assert K0.sum(mul(u6[i],W[i][5]) for i in range(6))=={}
 # Forced positive mixed line: for each actual edge (i,j), choose t=sqrt2*v_i[k]/v_j[k]
 # at their common row k=1 physically (0 zero-based). Scale by b=v_i+t*v_j
 # on union. The rational h indicator spans the rational plane intersection,
 # because the physical v_i normalized at its exclusive coordinate has at
 # shared row k exact value 1/(1+sqrt2), irrational. Hence dim2 impossible.
 # Choose t via known exact values at row 1: Q and R have respectively 1/2 and sqrt3/2,
 # T has sqrt3/2; Q/T ratio sqrt3/3, R/T ratio 1.
 k2=next((z for z in [K0.rt(c(2))]),None)
 for i,j in sorted(E):
  t=mul(k2,sc(s3,F(1,3))) if i==1 else k2
  assert mul(t,vs[j][0])==mul(k2,vs[i][0])
  b=[add(vs[i][k],mul(t,vs[j][k])) for k in range(6)]
  assert all(K0.sg(b[k])==(1 if k in supports[i]|supports[j] else 0) for k in range(6))
  assert K0.sum(mul(b[k],v) for k,v in enumerate(K0.matmul(A,[[z] for z in b])[k][0] for k in range(6)))=={}
  # exact h=1 contribution after rescaling; center coefficient product t>0;
  # lambda=1, diagonal residual zero, so full ordinary rational Gram witness h.
  assert K0.sg(t)==1
 print('PASS primary literal Case19', 'equality' if equal else 'strict', 'E',sorted(E),'positive four-support kernel, six-ray determinant,15 cross signs, rational singleton and forced-line controls',flush=True)
if __name__=='__main__':
 panel(False);panel(True)
