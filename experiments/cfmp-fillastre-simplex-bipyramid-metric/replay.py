#!/usr/bin/env python3
"""Exact actual d-dimensional face geometry and d=4 cone-angle identities."""
import sympy as S,itertools as I,collections as C
Q=S.Rational
for d in range(3,7):
 # Coordinates (l_0,...,l_{d-1}, z) with sum l=0.
 # Actual Euclidean metric is (d-1)/d * sum l_i^2 + z^2.
 P=Q(2);q=[Q(2*i-d+1,d)for i in range(d)];assert sum(q)==0 and P>max(map(abs,q))
 labels=[(i,s)for i in range(d)for s in [1,-1]]
 # Actual vertex enumeration, using l_last=-sum others.
 N=[]
 for i,s in labels:
  N.append(S.Matrix([[int(i==j)if i<d-1 else -1 for j in range(d-1)]+[s]]))
 H=[P+s*q[i]for i,s in labels]
 VV={}
 for ids in I.combinations(range(2*d),d):
  M=S.Matrix.vstack(*(N[i]for i in ids))
  if M.det()==0:continue
  x=M.inv()*S.Matrix([H[i]for i in ids])
  sl=[H[i]-(N[i]*x)[0]for i in range(2*d)]
  if min(sl)<0:continue
  assert tuple(i for i,v in enumerate(sl)if v==0)==ids
  VV[ids]=S.Matrix([*x[:d-1],-sum(x[:d-1]),x[-1]])
 assert len(VV)==2+d*(d-1)
 def R(z):return d*P-sum(abs(z-x)for x in q)
 def point(z,j=None):
  ls=[P-abs(z-x)for x in q]
  if j is not None:ls[j]-=R(z)
  assert sum(ls)==0
  return tuple(ls+[z])
 expected={point(-P),point(P)}|{point(q[i],j)for i,j in I.product(range(d),repeat=2)if i!=j}
 assert set(tuple(v)for v in VV.values())==expected
 def dot(x,y):return Q(d-1,d)*sum(a*b for a,b in zip(x[:-1],y[:-1]))+x[-1]*y[-1]
 def tri(a,b,c):
  u,v=b-a,c-a
  return S.sqrt(dot(u,u)*dot(v,v)-dot(u,v)**2)/2
 def integrate(lo,hi):
  cuts=[lo]+[x for x in q if lo<x<hi]+[hi]
  return sum((b-a)*(R(a)+R(b))/2 for a,b in zip(cuts,cuts[1:]))
 seen=C.Counter()
 for face in I.combinations(range(2*d),d-2):
  active=[v for v in VV if set(face)<=set(v)]
  if len(active)<3:continue
  # Since simple and d-2 common facets, genuine 2-face.
  base=active.pop();order=[base]
  while active:
   j=next(j for j,v in enumerate(active)if len(set(v)&set(order[-1]))==d-1)
   order.append(active.pop(j))
  assert len(set(order[-1])&set(order[0]))==d-1
  actual=S.simplify(sum(tri(VV[base],VV[order[j]],VV[order[j+1]])for j in range(1,len(order)-1)))
  L=[labels[i]for i in face];multi=C.Counter(i for i,s in L)
  double=[i for i,k in multi.items()if k==2]
  if not double:
   m=d-2;r=sum(1 for i,s in L if s==1)
   lo=max([q[i]for i,s in L if s==1]+[-P])
   hi=min([q[i]for i,s in L if s==-1]+[P])
   assert lo<hi
   coeff=S.sqrt(Q(2*(d-1),d))*S.sqrt(1+Q(d-1,d)*(m+Q((2*r-m)**2,2)))
   expected=coeff*integrate(lo,hi)
   seen['A']+=1
  else:
   assert len(double)==1
   i=double[0];assert all(s*(q[i]-q[j])>0 for j,s in L if j!=i)
   expected=S.sqrt(3)*Q(d-1,2*d)*R(q[i])**2
   seen['B']+=1
  assert S.simplify(actual-expected)==0,(d,face,actual,expected)
 # Count all 2-faces from interval-compatible active sign choices.
 nA=0
 for ids in I.combinations(range(d),d-2):
  # ordered selected indices must be first all + then all -, d-1 choices.
  nA+=d-1
 nB=d*S.binomial(d-1,d-4)if d>=4 else 0
 assert seen['A']==nA and seen['B']==nB
 print("PASS d",d,"actual vertices",len(VV),"all 2-face areas",seen,flush=True)
# d4 exact weight and quadratic formula on q sorted chamber.
P,x,y,z=S.symbols('P x y z',real=True);A,B,Cc=S.symbols('A B C',positive=True)
q=[x,y,z,-x-y-z]
# Exterior angles determined by unit normals' actual Gram: same sign 1/3,
# opposite sign -2/3, doubled same index 0; corresponding slant area factors.
assert (Q(1)-Q(1,3))/2==Q(1,3)
assert (-1-Q(1,3))/2==-Q(2,3)
assert Q(1-1,2)==0
assert S.sqrt(Q(3,2))*S.sqrt(1+Q(3,4)*(2+Q(4,2)))==S.sqrt(6)
assert S.sqrt(Q(3,2))*S.sqrt(1+Q(3,4)*2)==S.sqrt(15)/2
r=[4*P-sum(q[j]-q[i]if j>i else q[i]-q[j]for j in range(4))for i in range(4)]
times=[-P]+q+[P];sizes=[0]+r+[0]
expr=S.expand(sum((A*(S.binomial(k,2)+S.binomial(4-k,2))+B*k*(4-k))*(times[k+1]-times[k])*(sizes[k+1]+sizes[k])/2 for k in range(5))+Cc*sum(t*t for t in r))
a,b,c=S.symbols('a b c',real=True)
new=[-(3*a+2*b+c)/4,(a-2*b-c)/4,(a+2*b-c)/4]
E=S.expand(expr.subs(dict(zip([x,y,z],new)),simultaneous=True))
G=S.hessian(E,[P,a,b,c])/2
assert G==S.Matrix([[24*A+64*Cc,-6*A+6*B-24*Cc,-8*A+8*B-32*Cc,-6*A+6*B-24*Cc],
 [-6*A+6*B-24*Cc,3*A/2-6*B+12*Cc,2*A-5*B+12*Cc,3*A/2-3*B+8*Cc],
 [-8*A+8*B-32*Cc,2*A-5*B+12*Cc,2*A-8*B+16*Cc,2*A-5*B+12*Cc],
 [-6*A+6*B-24*Cc,3*A/2-3*B+8*Cc,2*A-5*B+12*Cc,3*A/2-6*B+12*Cc]])
adj=G.adjugate()
assert S.expand(adj[1,2]+8*(A+2*B)*(3*B-4*Cc)**2)==0
assert S.expand(adj[1,1]-16*(A+2*B)**2*(3*B-4*Cc))==0
assert S.expand(adj[2,2]-8*(3*B-4*Cc)**2*(3*A+3*B+4*Cc))==0
assert S.cancel(adj[1,2]**2/(adj[1,1]*adj[2,2])-(3*B-4*Cc)/(2*(3*A+3*B+4*Cc)))==0
# Angle of independent disjoint sorting swaps, and ordinary octahedron boundary edge.
assert S.factor(adj[1,3])==0
f=S.Matrix([4,-3,-2,-1]);g=S.Matrix([4,-1,-2,-3])
assert S.factor((f.T*adj*g)[0])==0
# Strict analytic inequality bounds used with alpha>pi/3, beta in (pi/2,pi).
assert Q(12,5)**2<6 and Q(17,10)**2<3 and 15<16
assert Q(12,5)/3+3*Q(17,10)/4>2 and 15>3
# Check ideal endpoint of each ordered d4 support sector.
assert S.expand(E.subs({a:0,b:2*P,c:0}))==0
print("PASS d4 Lorentz matrix, exact triple-angle cos² and strict >pi/3, independent/boundary right angles")
