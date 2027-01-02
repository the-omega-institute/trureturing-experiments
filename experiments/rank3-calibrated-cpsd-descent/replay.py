#!/usr/bin/env python3
"""Exact replay of calibrated three-axis rational CPSD descent (SymPy exact)."""
import sympy as S
from itertools import combinations
Q=S.Rational; I=S.I
def skew_generators(m):
    J=S.Matrix([[0,-1],[1,0]]); X=S.Matrix([[0,1],[1,0]])
    Z=S.diag(1,-1); U=S.eye(2); k=S.kronecker_product
    if m==4:
        return [k(J,U),k(Z,J),k(X,J)]
    return [k(J,U,U),k(Z,J,U),k(Z,Z,J),k(X,U,J)]

def mat(m, coeff):
    return coeff[0]*S.eye(m)+sum((a*B for a,B in zip(coeff[1:],skew_generators(m))),S.zeros(m))

def qform(z): return S.simplify(z*S.conjugate(z))
def block(M): return S.BlockMatrix(M).as_explicit()
def original(d,c,z):
    a,b,e=[c[i]*z[i] for i in range(3)]
    return S.Matrix([[d[0],a,S.conjugate(e)],[S.conjugate(a),d[1],b],[e,S.conjugate(b),d[2]]])
def lifted(d,c,H):
    U=S.eye(H[0].rows); a,b,e=[c[i]*H[i] for i in range(3)]
    return block([[d[0]*U,a,e.T],[a.T,d[1]*U,b],[e,b.T,d[2]*U]])
def psd_original(M):
    for k in (1,2,3):
        for ids in combinations(range(3),k):
            assert S.simplify(M.extract(ids,ids).det()).is_nonnegative is True
def psd_rational(M):
    # Exact LDL pivot test; a zero diagonal requires its entire residual row zero.
    assert M==M.T
    M=S.Matrix(M); n=M.rows
    for i in range(n):
        p=M[i,i]; assert p>=0
        if p==0:
            assert all(M[j,i]==0 for j in range(i+1,n))
        else:
            v=M[i+1:,i]
            M[i+1:,i+1:]=M[i+1:,i+1:]-v*v.T/p
def traceprod(A,B): return sum(A[i,j]*B[j,i] for i in range(A.rows) for j in range(A.cols))
def ordinary_gram(d,c,dd,cc,z):
    return sum(a*b for a,b in zip(d,dd))+2*sum(a*b*qform(t) for a,b,t in zip(c,cc,z))
def forests():
    # Includes zero axis and rank-deficient weighted 2x2 panels.
    return [((1,0,0),(0,0,0)),((0,1,0),(0,0,0)),((0,0,1),(0,0,0)),
            ((3,3,0),(1,0,0)),((0,3,3),(0,1,0)),((3,0,3),(0,0,1))]
def run(name,z,H,panels,loop_a=None):
    m=H[0].rows; U=S.eye(m); gs=skew_generators(m)
    for j,A in enumerate(gs):
        assert A.T==-A and A*A==-U
        for B in gs[:j]: assert A*B+B*A==S.zeros(m)
    for t,A in zip(z,H):
        assert A.T*A==qform(t)*U and A*A.T==qform(t)*U
        assert all(x.is_Rational for x in A)
    if loop_a is not None:
        K=H[0]*H[1]*H[2]
        assert K+K.T==2*loop_a*U
        assert K.T*K==S.prod(qform(t) for t in z)*U
    panels=forests()+panels
    # Forest defaults need large diagonal if q_e>9.
    panels=[(tuple(Q(x) for x in d),tuple(Q(x) for x in c)) for d,c in panels]
    As=[]; Bs=[]
    for d,c in panels:
        A=original(d,c,z); psd_original(A); B=lifted(d,c,H); psd_rational(B)
        As.append(A); Bs.append(B)
    for i,(d,c) in enumerate(panels):
        for j,(dd,cc) in enumerate(panels[:i+1]):
            g=ordinary_gram(d,c,dd,cc,z)
            assert S.simplify(traceprod(As[i],As[j])-g)==0
            assert traceprod(Bs[i],Bs[j])==m*g
            # literal rational lift: m=4 one B/2, m=8 two B/4.
            R=Bs[i]/(2 if m==4 else 4); T=Bs[j]/(2 if m==4 else 4)
            assert traceprod(R,T)*(1 if m==4 else 2)==g
    print(name, "panels",len(panels),"Gram",len(panels)*(len(panels)+1)//2,
          "rational width",3*m*(1 if m==4 else 2),"PASS")
    return len(panels),len(panels)*(len(panels)+1)//2

def main():
    rt=S.sqrt
    configs=[]
    z=(rt(2),1,1); H=[mat(4,[Q(7,5),Q(1,5),0,0]),S.eye(4),S.eye(4)]
    panels=[((1,1,1),(Q(1,2),Q(3,4),Q(3,4))),
            ((2,1,0),(1,0,0)),((1,1,1),(0,Q(1,2),Q(1,2))),
            ((4,4,4),(-1,1,1))]
    configs.append(('real odd squareclass',z,H,panels,None))
    z=(rt(2),rt(6),rt(3)); A=mat(4,[1,1,0,0]); B=mat(4,[2,1,1,0])
    H=[A,B,(A*B).inv()*6]
    panels=[((1,2,3),(1,1,1)),((1,2,0),(1,0,0)),
            ((0,2,3),(0,1,0)),((1,0,3),(0,0,1)),((4,4,4),(-1,1,1))]
    configs.append(('real balanced, including rank-one',z,H,panels,6))
    z=(1,1,1+I*rt(7)); U=S.eye(8); K=mat(8,[1,2,1,1,1]); H=[U,U,K]
    panels=[((1,2,15),(1,1,1)),((1,1,0),(1,0,0)),
            ((0,1,1),(0,1,0)),((1,0,8),(0,0,1)),((5,5,5),(1,1,-1))]
    configs.append(('complex rational loop, seven needs four squares',z,H,panels,1))
    z=(1,1,rt(2)+I); H=[S.eye(4),S.eye(4),mat(4,[Q(7,5),1,Q(1,5),0])]
    panels=[((2,3,3),(1,1,1)),((1,1,0),(1,0,0)),
            ((1,0,3),(0,0,1)),((3,3,3),(-1,1,1))]
    configs.append(('complex irrational real-loop',z,H,panels,None))
    total=[0,0]
    for cfg in configs:
        a,b=run(*cfg);total[0]+=a;total[1]+=b
    print("TOTAL",total[0],"actual PSD panels",total[1],"literal original/lift Gram pairs")
if __name__=='__main__':main()
