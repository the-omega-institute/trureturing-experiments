#!/usr/bin/env python3
"""Exact finite checks for the all-V circuit characterization, no float.
Analytical proof handles every ray array; replay exhibits strict support witnesses,
balanced/unbalanced actual flips and a degenerate nonempty bad circuit."""
import sympy as S,itertools as I
Q=S.Rational
def vectors(rows):return [S.Matrix(v)for v in rows]
def detcols(W):return S.Matrix.hstack(*W).det()
def inside(V,C,x):
 # Caratheodory in R^3: for a rank-3 cone of 4 rays, test its 3-subsets;
 # for a 2-ray diagonal, solve the rank-2 linear equation exactly.
 if len(C)==2:
  M=S.Matrix.hstack(*(V[i]for i in C));assert M.rank()==2
  if M.row_join(x).rank()!=2:return False
  sol=M.gauss_jordan_solve(x)[0]
  return min(sol)>=0
 return any(min(S.Matrix.hstack(*(V[i]for i in T)).inv()*x)>=0 for T in I.combinations(C,3))
def circuits(V):
 out=[]
 for C in I.combinations(range(len(V)),4):
  W=S.Matrix.hstack(*(V[i]for i in C))
  rel=[(-1)**i*W[:,[j for j in range(4)if j!=i]].det()for i in range(4)]
  if 0 in rel or len([x for x in rel if x>0])!=2:continue
  assert W*S.Matrix(rel)==S.zeros(3,1)
  extra=[j for j in range(len(V))if j not in C and inside(V,C,V[j])]
  balance=S.expand(sum((a*V[i].norm()for a,i in zip(rel,C)),S.Integer(0)))
  # Exact equality in the algebraic number field.
  zero=S.simplify(balance)==0
  out.append((C,tuple(rel),tuple(extra),zero))
 return out
def positive_span(V,c):
 assert all(x>0 for x in c)
 assert S.Matrix.hstack(*V)*S.Matrix(c)==S.zeros(3,1) and S.Matrix.hstack(*V).rank()==3
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det3(a,b,c):
 return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
# Finite positive-part norm strict support witness; find three independent
# integer vectors in the open separator cone for every outsider.
def support(V,C):
 out=[i for i in range(len(V))if i not in C]
 assert all(not inside(V,C,V[i])for i in out)
 vv=[tuple(map(int,v))for v in V];U=[]
 for i in out:
  chosen=[]
  for m in [1,2,4,8,16,32,64]:
   for u in I.product(range(-m,m+1),repeat=3):
    if not all(dot(u,vv[j])<0 for j in C)or dot(u,vv[i])<=0:continue
    if not chosen:chosen.append(u)
    elif len(chosen)==1:
     if any(chosen[0][a]*u[b]!=chosen[0][b]*u[a]for a,b in I.combinations(range(3),2)):chosen.append(u)
    elif det3(chosen[0],chosen[1],u)!=0:
     chosen.append(u);break
   if len(chosen)==3:break
  assert len(chosen)==3
  U.extend(chosen)
 features=[[max(0,dot(u,v))for u in U]for v in vv]
 squares=[sum(t*t for t in a)for a in features]
 for i in C:assert squares[i]==0
 for i in out:
  assert squares[i]>0
  num=[sum(t*u[j]for t,u in zip(features[i],U))for j in range(3)]
  assert dot(num,vv[i])==squares[i]
  for j in C:assert dot(num,vv[j])<0
  for j in out:
   if i==j:continue
   v=dot(num,vv[j]);assert v<=0 or v*v<squares[i]*squares[j]
 print("PASS strict support",C,"outsiders",len(out),"feature count",len(U),flush=True)
 return len(out)
# Balanced square pyramid and unbalanced asymmetric pyramid.
P1=vectors([(1,0,1),(0,1,1),(-1,0,1),(0,-1,1),(0,0,-1)])
P2=vectors([(1,0,2),(0,1,1),(-1,0,1),(0,-1,1),(0,0,-1)])
P3=vectors([(1,0,2),(0,1,1),(-1,0,1),(0,-1,1),(0,0,1),(0,0,-1)])
P4=vectors([(1,0,2),(0,1,1),(-1,0,1),(0,-1,1),(1,1,10),(1,2,-9)])
positive_span(P1,[1,1,1,1,4]);positive_span(P2,[1,1,1,1,5]);positive_span(P3,[1,1,1,1,1,6])
positive_span(P4,[Q(24,25),Q(24,25),Q(103,50),Q(153,50),Q(1,10),1])
assert circuits(P1)==[((0,1,2,3),(2,-2,2,-2),(),True)]
assert circuits(P2)==[((0,1,2,3),(2,-3,2,-3),(),False)]
assert circuits(P3)==[((0,1,2,3),(2,-3,2,-3),(4,),False)]
assert all(detcols([P4[i]for i in c])!=0 for c in I.combinations(range(6),3))
rr=circuits(P4)
assert len(rr)==4 and len([r for r in rr if not r[2]])==3 and all(not r[3]for r in rr)
count=support(P1,(0,1,2,3))+support(P2,(0,1,2,3))
for c,_,extra,_ in rr:
 if not extra:count+=support(P4,c)
count+=support(P4,(0,2))+support(P4,(1,3))
assert count==16
# Actual area quadratic matrices of both simple refinements of two empty
# circuits (same fixed outside facet). The difference is exactly the original
# flip coefficient times squared circuit equation, not an abstract witness.
def area_matrix(V,H):
 n=len(V);h=S.symbols('h:'+str(n));vv={}
 for ids in I.combinations(range(n),3):
  M=S.Matrix.vstack(*(V[i].T for i in ids))
  if not M.det():continue
  p=M.inv()*S.Matrix([H[i]for i in ids])
  if all(V[i].dot(p)<=H[i]for i in range(n)):
   assert tuple(i for i in range(n)if V[i].dot(p)==H[i])==ids
   vv[ids]=M.inv()*S.Matrix([h[i]for i in ids])
 A=S.zeros(n)
 for i in range(n):
  seq=[c for c in vv if i in c];assert len(seq)>=3
  order=[seq.pop()]
  while seq:
   k=next(k for k,c in enumerate(seq)if len(set(c)&set(order[-1]))==2)
   order.append(seq.pop(k))
  cr=sum((vv[p].cross(vv[q])for p,q in zip(order,order[1:]+order[:1])),S.zeros(3,1))
  ar=cr.dot(V[i])/(2*V[i].norm());sg=S.sign(ar.subs(dict(zip(h,H))));assert sg in [-1,1]
  A+=sg*S.hessian(ar,h)/2
 return A.applyfunc(S.simplify),set(vv)
for V,balanced in [(P1,True),(P2,False)]:
 A,U=area_matrix(V,[-Q(1,100),0,0,0,2])
 B,W=area_matrix(V,[Q(1,100),0,0,0,2]);assert U!=W
 D=B-A
 if balanced:assert D==S.zeros(5)
 else:
  c=S.Matrix([2,-3,2,-3,0]);expected=(S.sqrt(5)-2*S.sqrt(2))/36
  assert (D-expected*c*c.T).applyfunc(S.simplify)==S.zeros(5)
# P3 blocks its only otherwise nonbalanced full-rank (2,2) circuit.
# Explicit actual cap supports show both horizontal faces and all side facets.
_,U=area_matrix(P3,[0,0,0,0,-1,3]);assert len(U)==8
print("PASS circuits, degenerate obstruction, true balanced/unbalanced area jumps, exact support witnesses",count)
