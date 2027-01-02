#!/usr/bin/env python3
"""Exact replay of real width-three rank-one rational descent with arbitrary traces."""
import sympy as S
from itertools import product,combinations
Q=S.Rational; rt=S.sqrt
def sm(M): return M.applyfunc(S.simplify)
def outer(v):return sm(v*v.T)
def tr(A,B):return S.simplify(S.trace(A*B))
def gramcheck(A,B):
 n=len(A); assert len(B)==n
 for i in range(n):
    assert A[i].rank()==1 or A[i]==S.zeros(3)
    assert all(t.is_Rational for t in B[i])
    assert B[i]==B[i].T
    # exact PSD test in our two alternate constructions (block positive outer products)
 for i,j in product(range(n),repeat=2):
    a=tr(A[i],A[j]); b=tr(B[i],B[j])
    assert a.is_Rational and a==b
 return n*n
def core():
 E=[S.eye(3)[:,i] for i in range(3)]
 V=[E[0],E[1],(E[0]+E[1])/rt(2),(E[0]-E[1])/rt(2)]
 P=[outer(v) for v in V]; w=S.Matrix([1,1,rt(rt(7)-2)])
 X=outer(w); Y=S.diag(1,1,0)*X*S.diag(1,1,0)
 assert S.trace(X)==rt(7) and tr(X,X)==7 and tr(Y,Y)==4
 A=P+[X,2*X] # duplicate line ratio rational, both traces irrational
 B=[S.diag(p[:2,:2],S.zeros(3)) for p in P]
 Z=S.diag(Y[:2,:2],1,1,1)
 B +=[Z,2*Z]
 assert S.Matrix.hstack(*V,w).rank()==3
 # Gram of normalized common lines spans Sym2.
 assert S.Matrix.hstack(*(p[:2,:2].reshape(4,1) for p in P)).rank()==3
 # Actual vector Gram lives in Q(sqrt2,sqrt7), exceptional trace can change sign.
 C=sm(S.Matrix.hstack(*V,w).T*S.Matrix.hstack(*V,w))
 assert C.rank()==3 and all(S.simplify(c*c).is_Rational for c in C)
 cnt=0
 for x,y in product([1,-1],repeat=2):
    D=sm(C.subs({rt(2):x*rt(2),rt(7):y*rt(7)},simultaneous=True))
    assert D.rank()==3 and D[4,4]==y*rt(7)
    assert D[:4,:4].rank()==2
    det=S.simplify(D.extract([0,1,4],[0,1,4]).det())
    assert det.is_positive if y==1 else det.is_negative
    cnt+=1
 for p in B:
    assert p.is_positive_semidefinite
 a=gramcheck(A,B)
 print('different trace squareclasses:',len(A),'labels;',a,'literal Gram checks; width5;',cnt,'embeddings PASS')
 return a

def scaled():
 E=[S.eye(3)[:,i] for i in range(3)]
 P=[outer(v) for v in E+[ (E[0]+E[1])/rt(2), (E[0]-E[1])/rt(2)]]
 A=[rt(2)*p for p in P]+[3*rt(2)*P[0]]
 B=[S.diag(p,p) for p in P]+[3*S.diag(P[0],P[0])]
 assert all(not S.trace(x).is_Rational for x in A)
 for p in B:assert p.is_positive_semidefinite
 a=gramcheck(A,B);print('same nonsquare trace class:',len(A),'labels;',a,'Gram checks; width6 PASS')
 return a
def signs():
 cnt=0
 for n in range(4,11):
    full=(1<<n)-1
    canonical=lambda v:min(v,v^full)
    singletons={canonical(1<<i) for i in range(n)}
    assert len(singletons)==n
    for a,b in combinations(sorted(singletons),2):
       assert canonical(a^b) not in singletons|{0};cnt+=1
 print(cnt,'exact singleton-quotient closure controls PASS')
 return cnt
if __name__=='__main__':
 print('TOTAL',core()+scaled(),'literal Gram comparisons;',signs(),'sign controls')
