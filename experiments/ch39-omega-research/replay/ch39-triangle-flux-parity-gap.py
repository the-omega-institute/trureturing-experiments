"""Exact exterior-square lattice metric, shortest fluxes, and their residue classes."""
from itertools import combinations,product
import json


def certify():
    pairs=list(combinations(range(4),2))
    gram=[[int(i==j)+1 for j in range(4)] for i in range(4)]
    exterior=[[gram[i][k]*gram[j][l]-gram[i][l]*gram[j][k] for k,l in pairs]
              for i,j in pairs]
    def norm(f):
        return sum(f[i]*sum(x*y for x,y in zip(row,f)) for i,row in enumerate(exterior))
    units=[tuple(int(i==j) for i in range(4)) for j in range(4)]+[(0,)*4]
    expected=set()
    classes=[]
    for i,j,k in combinations(range(5),3):
        a,b=([x-y for x,y in zip(units[v],units[i])] for v in (j,k))
        F=tuple(a[x]*b[y]-a[y]*b[x] for x,y in pairs)
        expected.update((F,tuple(-v for v in F)))
        classes.append(tuple(v%2 for v in F))
    # The inverse Gram of the primal five-step metric is I+J >= I.
    # Its exterior square has eigenvalues 1 and 5, so norm <=3 implies
    # coordinate squared norm <=3 and each integer coordinate lies in {-1,0,1}.
    found={f for f in product((-1,0,1),repeat=6) if 0<norm(f)<=3}
    if found!=expected or any(norm(f)!=3 for f in found) or len(set(classes))!=10:
        raise ValueError('short flux classification')
    # A nonoptimal competitor in a fixed parity class differs by twice a
    # lattice vector. Its squared norm is congruent to 3 modulo four.
    # The example and its S5 orbit test whether the first gap is attained.
    first=min(n for f in product(range(-2,3),repeat=6)
              if tuple(i%2 for i in f)==classes[0] and (n:=norm(f))>3)
    if first%4!=3:
        raise ArithmeticError('parity congruence')
    # Search the entire norm ball up to this value using exterior >= identity.
    from math import isqrt
    b=isqrt(first)
    values=set()
    for f in product(range(-b,b+1),repeat=6):
        if sum(i*i for i in f)>first or tuple(i%2 for i in f)!=classes[0]:
            continue
        n=norm(f)
        if 3<n<=first:
            values.add(n)
    other=min(values)
    return dict(shortest_squared_norm=3,oriented_shortest_fluxes=len(found),
                distinct_triangle_residue_classes=len(set(classes)),minimum_per_class=2,
                next_squared_norm_same_class=other,quartic_gap_per_unit=other**2-9,
                free_integer_ground_signs=2**len(classes))


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
