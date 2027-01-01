from fractions import Fraction as F
from itertools import permutations, combinations_with_replacement
import sympy as sy
x=sy.symbols('x'); p=sy.Poly(x**5-5*x**3+4*x-1,x)
assert sy.Poly(p,x,modulus=2).is_irreducible
# sign changes in disjoint exact rational intervals; degree=5 proves all roots simple
intervals=[(F(-195408,100000),F(-195407,100000)),(F(-115099,100000),F(-115098,100000)),(F(27583,100000),F(27584,100000)),(F(79073,100000),F(79074,100000)),(F(203849,100000),F(203850,100000))]
def poly(t):return t**5-5*t**3+4*t-1
assert all(poly(a)*poly(b)<0 for a,b in intervals)
# interval arithmetic
class I:
 def __init__(self,a,b=None): self.a=F(a);self.b=F(a if b is None else b)
 def __add__(self,q):
  if not isinstance(q,I):q=I(q)
  return I(self.a+q.a,self.b+q.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,q):return self+-q
 def __mul__(self,q):
  if not isinstance(q,I):q=I(q)
  t=[self.a*q.a,self.a*q.b,self.b*q.a,self.b*q.b];return I(min(t),max(t))
 __rmul__=__mul__
 def __pow__(self,n):
  r=I(1)
  for _ in range(n):r=r*self
  return r
 def __repr__(self):return f'[{float(self.a):.9f},{float(self.b):.9f}]'
roots=[I(a,b) for a,b in intervals[:4]]
rows=[[I(1) for a in roots],roots,[a*a for a in roots],[a**4-4*a*a+I(2) for a in roots]]
target=[I(1),I(F(-51,100)),I(F(146,100)),I(F(34,100))]
def det(M):
 s=I(0)
 for q in permutations(range(4)):
  t=I((-1)**sum(q[i]>q[j] for i in range(4) for j in range(i+1,4)))
  for i in range(4):t=t*M[i][q[i]]
  s=s+t
 return s
D=det(rows);nums=[det([[target[i] if j==k else rows[i][j] for j in range(4)] for i in range(4)]) for k in range(4)]
assert D.b<0 and all(n.b<0 for n in nums) or D.a>0 and all(n.a>0 for n in nums)
print('determinant and Cramer intervals:',D,nums)
# moment m[d] = E[C_d]/2. C5=x+1; C6+C4=x*C5; C10=C5^2-2
E1,E2,E4=F(-51,100),F(146,100),F(34,100)
m={0:F(1),1:E1/2,2:(E2-2)/2,4:E4/2,5:(E1+1)/2,6:(E2+E1-E4)/2,10:(E2+2*E1-1)/2}
assert set(abs(a-b) for a in [0,1,-1,5,-5] for b in [0,1,-1,5,-5])==set(m)
# Directed edge maps source i -> target j, exponent j,i; one key per parallel edge
edges={};tri=[];nxt=4

def edge(i,j,h,label=None):
 assert i!=j
 k=(min(i,j),max(i,j),label);v=h if i<j else -h
 if k in edges:assert edges[k]==v
 else:edges[k]=v
 return (k,i,j,h)

def face(e,f,g):
 # path i->j->k->i
 assert e[2]==f[1] and f[2]==g[1] and g[2]==e[1]
 assert e[3]+f[3]+g[3]==0
 assert len({e[1],f[1],g[1]})==3
 tri.append((e,f,g))

def rev(e):k,i,j,h=e;return k,j,i,-h
l=[edge(0,1,0),edge(1,2,1),edge(2,0,0)]
H={a:edge(0,3,a,a) for a in [0,1,-1,5,-5]}
for a in [1,-1,5,-5]:
 cycle=(l if a>0 else [rev(e) for e in l[::-1]])*abs(a)+[H[0],rev(H[a])]
 L=len(cycle);w=list(range(nxt,nxt+L));c=nxt+L;nxt+=L+1
 assert cycle[-1][2]==cycle[0][1] and sum(e[3] for e in cycle)==0
 acc=0
 for t,e in enumerate(cycle):
  _,i,j,h=e;k=w[t];b=w[(t+1)%L]
  verti=edge(i,k,0);vertj=edge(j,b,0);diag=edge(i,b,h);top=edge(k,b,h)
  spoke=edge(c,k,acc);nextspoke=edge(c,b,acc+h)
  face(e,vertj,rev(diag));face(verti,top,rev(diag));face(spoke,top,rev(nextspoke));acc+=h
 assert acc==0
# build sparse operator blocks with pairs (exponent, coefficient)
def add(A,B,s=1):
 C=A.copy()
 for ij,(h,q) in B.items():
  if ij in C:
   h0,v=C[ij];assert h0==h;v+=s*q
   if v:C[ij]=(h,v)
   else:del C[ij]
  elif q:C[ij]=(h,s*q)
 return C

def times(A,B):
 C={}
 for (i,k),(h,a) in A.items():
  for (l,j),(g,b) in B.items():
   if k==l:C=add(C,{(i,j):(h+g,a*b)})
 return C

def diag(vs):return {(i,i):(0,F(1)) for i in vs}
labels=[diag([i]) for i in range(nxt)];ep={};ei={};ti=[];cert=[]
for k,h in edges.items():
 i,j,_=k
 for sign in [1,-1]:
  Q={(i,i):(0,F(1,5)),(j,j):(0,F(4,5)),(j,i):(h,F(2*sign,5)),(i,j):(-h,F(2*sign,5))}
  R=add(diag([i,j]),Q,-1)
  assert times(Q,Q)==Q and times(R,R)==R and not times(Q,R)
  idx=len(labels);labels.extend([Q,R]);ep[k,sign]=Q;ei[k,sign]=idx
  cert.append({idx:1,idx+1:1,i:-1,j:-1})
 cert.append({ei[k,1]:1,ei[k,-1]:1,i:-F(2,5),j:-F(8,5)})
for T in tri:
 vs=[e[1] for e in T];Q={(i,i):(0,F(1,3)) for i in vs}
 for _,i,j,h in T:Q[j,i]=(h,F(1,3));Q[i,j]=(-h,F(1,3))
 R=add(diag(vs),Q,-1)
 assert times(Q,Q)==Q and times(R,R)==R and not times(Q,R)
 idx=len(labels);labels.extend([Q,R]);ti.append(idx)
 cert.append({idx:1,idx+1:1,**{i:-1 for i in vs}})
 c={idx:1,**{i:-F(1,3) for i in vs}}
 for k,_,_,_ in T:c[ei[k,1]]=-F(5,12);c[ei[k,-1]]=F(5,12)
 cert.append(c)
# parallel relation, signed differences (factor 1/2 cancels)
c={}
for a,sig in [(5,1),(-5,1),(1,-1),(-1,-1),(0,-1)]:
 k=H[a][0];c[ei[k,1]]=sig;c[ei[k,-1]]=-sig
cert.append(c)
# Compute full literal weighted trace Gram, every possible shared ordered physical block
# explicit full matrix computed as sparse upper triangle and exact checks
count=0;nonzero=0;diff=set()
G={}
for ia,ib in combinations_with_replacement(range(len(labels)),2):
 A,B=labels[ia],labels[ib]
 z=F(0)
 for (i,j),(h,a) in A.items():
  if (j,i) in B:
   g,b=B[j,i];d=abs(h+g);diff.add(d);assert d in m
   z+=a*b*m[d]
 assert z>=0
 count+=1;nonzero+=bool(z)
 if z:G[ia,ib]=z
assert diff==set(m)
print('vertices, edges, faces, labels, upper Gram entries, nonzero, moment differences:',nxt,len(edges),len(tri),len(labels),count,nonzero,sorted(diff))
print('moments:',m)

def gram(i,j):return G.get((min(i,j),max(i,j)),F(0))
for c in cert:
 assert sum(a*b*gram(i,j) for i,a in c.items() for j,b in c.items())==0
for i,e in ei.items():assert gram(e,e+1)==0
for e in ti:assert gram(e,e+1)==0
for i in range(nxt):
 assert gram(i,i)==1
 for j in range(i):assert gram(i,j)==0
print('literal Gram zero-norm identities:',len(cert),'zero complementary contacts:',len(ei)+len(ti),'axis orthogonal contacts:',nxt*(nxt-1)//2)
