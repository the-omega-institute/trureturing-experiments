"""Rank of the centered Hodge shape equations on rational invariant flux frames."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json

HERE=Path(__file__).resolve().parent


def certificate():
    rank=run_path(str(HERE/'ch39-permutation-hodge-coupling.py'))['rank']
    A=run_path(str(HERE/'ch39-hodge-flux-shapes.py'))['certificate']()['hodge_numerator']
    columns=[]
    chosen=[]
    for j in range(6):
        unit=[int(i==j) for i in range(6)]
        candidate=columns+[unit,[row[j] for row in A]]
        if rank(candidate)==len(columns)+2:
            columns=candidate
            chosen.append(j)
    assert len(columns)==6
    pairs=list(combinations(range(4),2))
    inv=[[Fraction(int(i==j)+1) for j in range(4)] for i in range(4)]
    def multiply(X,Y):
        return [[sum(a*b for a,b in zip(row,col)) for col in zip(*Y)] for row in X]
    def dstar_without_invertible_factor(H,w):
        # For trace-free tangent H, remove the invertible left Hodge factor.
        # H acts here on primal vectors, and the induced action on covectors is transposed.
        form=[[Fraction(0) for _ in range(4)] for _ in range(4)]
        for k,(i,j) in enumerate(pairs):
            form[i][j]=w[k];form[j][i]=-w[k]
        left=multiply(list(zip(*H)),form);right=multiply(form,H)
        return [left[i][j]+right[i][j] for i,j in pairs]
    tangent=[]
    for i in range(4):
        for j in range(i,4):
            Z=[[Fraction(0) for _ in range(4)] for _ in range(4)]
            Z[i][j]=Z[j][i]=1
            H=multiply(inv,Z)
            tr=sum(H[a][a] for a in range(4))
            for a in range(4):H[a][a]-=tr/4
            tangent.append(H)
    ranks=[]
    for k in (1,2,3):
        rk=rank([sum((dstar_without_invertible_factor(H,w) for w in columns[:2*k]),[]) for H in tangent])
        assert rk==9-(3-k)**2
        ranks.append(rk)
    return dict(independent_K_generators_zero_based=chosen,example_integral_columns=columns,
                rational_flux_dimensions=[2,4,6],visible_shape_ranks=ranks,
                invisible_shape_dimensions=[9-r for r in ranks],minimum_for_positive_shape_hessian=6)

if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
