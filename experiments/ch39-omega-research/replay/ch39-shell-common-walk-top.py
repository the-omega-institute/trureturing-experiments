"""Exact common probabilities of history-dependent events on the unweighted shell."""
from itertools import permutations
from math import ceil, floor, gcd, prod
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
parent = run_path(str(HERE / "ch39-terminal-shell-top.py"))


def multiply(matrix, v):
    return tuple(sum(a*b for a,b in zip(row,v,strict=True)) for row in matrix)


def determinant(matrix):
    total=0
    for p in permutations(range(len(matrix))):
        inversions=sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        total+=(-1)**inversions*prod(matrix[i][j] for i,j in enumerate(p))
    return total


def certificate():
    coords,edges,_=parent["shell"]["build"]()
    neighbors=[[j for j in range(len(coords)) if (i,j) in edges] for i in range(len(coords))]
    degrees=list(map(len,neighbors))
    classes=sorted(set(degrees))
    matrix=[]
    for d in classes:
        profiles={tuple(sum(degrees[j]==b for j in neighbors[i]) for b in classes)
                  for i in range(len(coords)) if degrees[i]==d}
        assert len(profiles)==1
        matrix.append(profiles.pop())
    det=determinant(matrix)
    assert det==2*3*5
    half=tuple(x//2 for x in classes)
    assert all(2*y==x for x,y in zip(classes,half))
    assert gcd(*half)==1
    cycles={}
    for prime in (2,3,5):
        v=tuple(x%prime for x in half)
        seen={}
        while v not in seen:
            assert any(v)
            seen[v]=len(seen)
            v=tuple(x%prime for x in multiply(matrix,v))
        cycles[prime]=dict(preperiod=seen[v],period=len(seen)-seen[v],repeated_vector=v)
    # Arbitrary path events can use distinct successful path counts at distinct
    # starts. Find the first common depth at which all stations can round into J.
    approx={}
    for label,band in parent["bands"].items():
        counts=(1,)*len(classes)
        first_by_class={}
        for depth in range(32):
            successes={}
            for d,n in zip(classes,counts):
                lo=ceil(band[0]*n)
                hi=floor(band[1]*n)
                if lo<=hi:
                    first_by_class.setdefault(d,depth)
                    successes[d]=dict(paths=n,accept=lo)
            if len(successes)==len(classes):
                approx[label]=dict(first_all_sites_depth=depth,first_by_degree=first_by_class,
                                   witnesses_by_degree=successes)
                break
            counts=multiply(matrix,counts)
        assert label in approx
    replicas={}
    for label,band in parent["bands"].items():
        for r in range(64):
            n=2**r
            low,high=ceil(band[0]*n),floor(band[1]*n)
            if low<=high:
                replicas[label]=dict(first_equal_depth_independent_replicas=r,
                                     denominator=n,smallest_numerator=low,largest_numerator=high)
                break
        assert label in replicas
    return dict(ordinal=2852211511,degree_class_sizes={d:degrees.count(d) for d in classes},
                quotient=matrix,determinant=det,half_first_counts=half,nonzero_modular_cycles=cycles,
                common_probabilities_at_every_positive_depth=["0","1/2","1"],
                common_depth_for_separate_band_approximations=approx,replica_threshold=replicas)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
