import sympy as s
from fractions import Fraction as Q
from itertools import product
q=s.symbols('q',real=True)
G=s.Matrix([[1,-1,-1,-1],[-1,1,-1,-1],[-1,-1,1,-q],[-1,-1,-q,1]])
N=G.inv()
def eq(a,b): assert s.simplify(a-b)==0,(a,b)
eq(G.det(),-8*(1+q))
eq(N[0,0],(1+q)/8);eq(N[0,1],-(3-q)/8)
eq(N[2,2],1/(2*(1+q)))
eq(-N[0,1]/N[0,0],(3-q)/(1+q))
eq((3-q)/(1+q)-1,2*(1-q)/(1+q))
# combinatorial fixed-sum extreme patterns are feasible for both regimes
edges=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
for n in range(201):
 S=Q(n,100) # normalize by pi
 a=[0]*6;a[0]=min(1,S);a[-1]=max(0,S-1)
 assert sum(a)==S and all(sum(v for e,v in zip(edges,a) if i in e)<=1 for i in range(4))
# exact signed-area and threshold parameter algebra, all rational carrier N,E
Ncases=0;Dcases=0
for Np in range(3,101):
 P=Np-1
 for E in range(2,Np):
  A=E-2;d=Np-E
  assert P-A>=2 and d+1<=P
  assert 0<Q(2*E-3,2*P)<1
  for k in range(1,20):
   w=Q(k,40);z=1-w
   assert 0<w<Q(1,2) and 0<z<1 and d+z<=P
   assert 1-Q(d+z,P)==Q(A+w,P)
   if A>=1:
    assert Q(2,A+w)+Q(1,P-A-w)<Q(8,3)
   else:
    assert Q(w,3*P)<Q(1,12) and Q(1,18*P*P)<1
   Dcases+=1
  Ncases+=1
# Check signed normalized area lower-envelope Jensen and strict-region combinatorics
cnt=0
for k in range(1,6):
 for row in product([Q(0),Q(1,4),Q(1,2),Q(3,4),Q(1)],repeat=k):
  lhs=sum(max(0,2*a-1) for a in row);rhs=max(0,2*sum(row)-k)
  assert lhs>=rhs
  cnt+=1
print('PASS exact single-edge angle Gram/cofactors, 201 angle masks,',Ncases,'carrier counts,',Dcases,'derivative controls,',cnt,'signed area envelopes')
