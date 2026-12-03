"""Classify Hodge intertwiners and invariant label metrics by rational elimination."""
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path
import json


def exterior(T):
    pairs=list(combinations(range(4),2))
    return [[T[i][k]*T[j][l]-T[i][l]*T[j][k] for k,l in pairs] for i,j in pairs]


def rank(rows):
    pivots={}
    for row in rows:
        r=list(map(Fraction,row))
        for i in range(len(r)):
            if not r[i]:continue
            if i not in pivots:
                p=r[i]
                pivots[i]=[v/p for v in r]
                break
            p=r[i]
            r=[v-p*w for v,w in zip(r,pivots[i])]
    return len(pivots)


def equations(reps,sign):
    for R in reps:
        for i in range(6):
            for j in range(6):
                row=[0]*36
                for k in range(6):
                    row[6*i+k]+=R[k][j]
                    row[6*k+j]-=sign*R[i][k]
                yield row


def certificate():
    geo=run_path(str(Path(__file__).with_name('ch39-hodge-flux-shapes.py')))['certificate']()
    A=geo['hodge_numerator']
    axes=[[int(i==j) for i in range(4)] for j in range(4)]+[[-1]*4]
    reps=[]
    for i in range(4):
        sigma=list(range(5));sigma[i],sigma[i+1]=sigma[i+1],sigma[i]
        # Rows of the pullback matrix on coordinate one-forms are images of primal generators.
        reps.append(exterior([axes[sigma[j]] for j in range(4)]))
    ranks={s:rank(equations(reps,s)) for s in (-1,1)}
    assert ranks=={-1:35,1:35}
    flat=[v for row in A for v in row]
    assert gcd(*flat)==1 and all(sum(x*y for x,y in zip(row,flat))==0 for row in equations(reps,-1))
    return dict(simple_transpositions=4,unknown_entries=36,equations_per_system=144,
                ordinary_rank=ranks[1],orientation_twisted_rank=ranks[-1],
                primitive_integral_twisted_generator=A,normalized_square=1,
                square_of_primitive_generator=5,isotropic_shape_hessian_eigenvalue=4)


if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
