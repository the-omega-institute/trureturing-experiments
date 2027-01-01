import sympy as s
from itertools import combinations
I=range(4);E=list(combinations(I,2))
def comp(i,j): return tuple(k for k in I if k not in (i,j))
def gram(c): return s.Matrix(4,4,lambda i,j:1 if i==j else -c[comp(i,j)])
def eq(a,b): assert s.simplify(a-b)==0,(a,b)
# exact cap/regularized constants from matrices, not copied k_i/C values
for k in (1,2):
 S=set(range(k)); H=set(I)-S
 if k==1:
  ca={e:s.Rational(1,2) if set(e)&S else 1 for e in E}
  si={e:s.sqrt(3)/2 if set(e)&S else 0 for e in E}
 else:
  ca={e:0 if set(e)<=S else 1 if set(e)<=H else s.sqrt(2)/2 for e in E}
  si={e:1 if set(e)<=S else 0 if set(e)<=H else s.sqrt(2)/2 for e in E}
 G=gram(ca); C=G.adjugate()
 T=0
 for i in S:
  ki=2*s.prod(si[e] for e in E if i in e)
  vals=[]
  for j in H:
   f=ki*(-C[j,j])/C[i,j]**2
   ti=s.simplify(1/f);vals.append(ti)
   # exp(2 Lred)=4Cij²/(|Cjj| ki), so exponent of 4b−1−log(t_i) equals 4
   exp2red=4*C[i,j]**2/((-C[j,j])*ki)
   eq(exp2red/ti,4)
  assert all(x==vals[0] for x in vals)
  T+=vals[0]
 eq(T,s.sqrt(3) if k==1 else 2)
 for i,j in E:
  if {i,j}<=H:
   eq(C[i,j]**2,C[i,i]*C[j,j])
   coeff=s.sqrt(-G.det())/s.sqrt(C[i,i]*C[j,j])
   assert coeff>0
   eq(coeff,2*s.sqrt(3)/3 if k==1 else 1)
# exact minimum-cover private-edge witness, and nonempty cases
from collections import Counter
cnt=Counter();covers=0;private=0
for mask in range(1,64):
 H=[e for n,e in enumerate(E) if mask>>n&1]
 cv=[S for n in range(1,5) for S in combinations(I,n) if all(set(S)&set(e) for e in H)]
 k=len(cv[0]);cnt[k]+=1
 for S in cv:
  if len(S)!=k: break
  covers+=1
  for i in S:
   assert any(i in e and not set(e)<=set(S) for e in H)
   private+=1
assert cnt=={1:22,2:40,3:1}
# literal Jacobi minor identity in six independent offdiagonal cos variables
xs=s.symbols('x0:6')
G=gram(dict(zip(E,xs))); C=G.adjugate(); d=G.det()
for i,j in E:
 eq(C[i,j]**2-C[i,i]*C[j,j],-d*(1-xs[E.index((i,j))]**2))
print('PASS exact cap and coefficient, HH derivatives, 6 generic Jacobi identities,',covers,'minimum covers,',private,'private-edge obligations')
