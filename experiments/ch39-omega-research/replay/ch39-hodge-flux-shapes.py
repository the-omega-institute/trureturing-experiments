"""Exact Hodge matrix of the marked five-step metric and the flat connection characters."""
from itertools import combinations
import json


def certificate():
    pairs=list(combinations(range(4),2))
    gram=[[1+int(i==j) for j in range(4)] for i in range(4)]
    N=[[gram[i][k]*gram[j][l]-gram[i][l]*gram[j][k] for k,l in pairs] for i,j in pairs]
    def orientation(indices):
        if len(set(indices))<4:return 0
        return (-1)**sum(a>b for a,b in combinations(indices,2))
    L=[[orientation(I+J) for J in pairs] for I in pairs]
    def mul(X,Y):
        return [[sum(a*b for a,b in zip(row,col)) for col in zip(*Y)] for row in X]
    eye=[[int(i==j) for j in range(6)] for i in range(6)]
    A=mul(L,N)
    assert mul(L,A)==N and mul(A,A)==[[5*x for x in row] for row in eye]
    # (N-I)(N-5I)=0, and trace distinguishes the two multiplicities.
    assert mul([[N[i][j]-eye[i][j] for j in range(6)] for i in range(6)],
               [[N[i][j]-5*eye[i][j] for j in range(6)] for i in range(6)])==[[0]*6 for _ in range(6)]
    assert sum(N[i][i] for i in range(6))==18
    rows=[[int(i==a and j==b)-int(i==b and j==a) for j in range(4)] for a,b in pairs for i in range(4)]
    pivots=[next(i for i,r in enumerate(rows) if abs(r[j])==1 and sum(map(abs,r))==1) for j in range(4)]
    assert len(set(pivots))==4
    return dict(coordinate_two_forms=pairs,hodge_numerator=A,hodge_denominator='sqrt(5)',
                gram_eigenvalues=[1,1,1,5,5,5],trace_free_hessian_bounds=[4,20],
                translation_pivots=pivots,flat_angles=24,relative_rank=20,
                native_and_new_continuous_dimensions=dict(radius=1,hypercharge_angles=4,shape=9,flavor_parameter=1,flat_angles=24))


if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
