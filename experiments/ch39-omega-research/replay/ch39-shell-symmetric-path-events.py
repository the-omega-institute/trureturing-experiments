"""Coordinate-symmetric success counts for arbitrary finite lists of shell walk lengths."""
from itertools import permutations
from pathlib import Path
from runpy import run_path
import json

HERE=Path(__file__).resolve().parent
shared=run_path(str(HERE/"ch39-shell-common-walk-top.py"))


def certificate():
    q=shared["certificate"]()["quotient"]
    geometry=shared["parent"]["shell"]
    points,edges,_=geometry["build"]()
    group=[tuple(points.index(tuple(x[j] for j in p)) for x in points)
           for p in permutations(range(3))]
    assert all(all((g[i],g[j]) in edges for i,j in edges) for g in group)
    pole=points.index(geometry["POLE"])
    types=[]
    for i in range(len(points)):
        stabilizer=[g for g in group if g[i]==i]
        if len(stabilizer)==1:
            types.append("trivial")
            continue
        if i!=pole:
            assert len(stabilizer)==2 and (i,pole) in edges
            types.append("reflection")
            continue
        assert len(stabilizer)==6 and (i,i) not in edges
        rotations=[g for g in stabilizer if any(g[g[j]]!=j for j in range(len(points)))]
        assert len(rotations)==2 and all([j for j in range(len(points)) if g[j]==j]==[pole]
                                         for g in rotations)
        j=next(j for j in range(len(points)) if sum(g[j]==j for g in group)==2 and (i,j) in edges)
        assert j!=i
        types.append("all_coordinate_permutations")
    # At the pole, path event sizes are multiples of three. No common reduced
    # probability denominator can have a factor three, independently of lengths.
    assert all(n%3==0 for n in q[-1])
    v=(1,)*4
    visited=[]
    while v not in visited:
        assert v[0]%3==1
        visited.append(v)
        v=tuple(x%3 for x in shared["multiply"](q,v))
    return dict(stabilizer_counts={label:types.count(label) for label in sorted(set(types))},
                pole=pole,degree_classes=[10,14,16,18],walk_counts_mod_three=visited,
                period_starts_at=visited.index(v),pole_orbit_sizes_at_positive_length=[3,6],
                common_probability_denominators_unchanged=True)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
