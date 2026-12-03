"""Construct a saturated integer basis for the translation-invariant flat holonomy angles."""
from itertools import combinations
import json


def certify():
    triples=list(combinations(range(5),3))
    coords=[tuple(int(i==j) for i in range(4)) for j in range(4)]+[(0,)*4]
    rows=[]
    for i,j,k in triples:
        a,b=[[x-y for x,y in zip(coords[v],coords[i])] for v in (j,k)]
        rows.extend([[a[u]*b[v]-b[u]*a[v] for v in range(4)] for u in range(4)])
    pivots=[]
    signs=[]
    for j in range(4):
        pivot=next(i for i,r in enumerate(rows) if all(r[k]==0 for k in range(4) if k!=j)
                   and abs(r[j])==1 and 4 in triples[i//4])
        pivots.append(pivot)
        signs.append(rows[pivot][j])
    basis=[]
    for i,r in enumerate(rows):
        if i in pivots:
            continue
        character=[0]*40
        character[i]=1
        for j,z in enumerate(r):
            character[pivots[j]]-=z*signs[j]
        if any(sum(character[h]*rows[h][j] for h in range(40)) for j in range(4)):
            raise ArithmeticError('base point translation changes relative character')
        basis.append(character)
    if len(basis)!=36:
        raise ArithmeticError('relative torus dimension')
    return dict(connection_holonomies=40,faithful_common_translations=4,
                independent_relative_characters=len(basis),pivot_rows_zero_based=pivots,
                largest_number_of_elementary_loops=max(sum(abs(z) for z in r) for r in basis),
                finite_translation_kernel_order=1)

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
