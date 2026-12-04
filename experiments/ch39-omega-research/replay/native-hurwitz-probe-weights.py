from fractions import Fraction as F
from itertools import combinations, product

def dot(a, b):
    return sum(x*y for x, y in zip(a, b))

def k(a, b):
    return F(dot(a,b)**2, dot(a,a)*dot(b,b))

axes = [tuple(int(i==j) for j in range(4)) for i in range(4)]
rays = axes + [(1,)+s for s in product((-1,1),repeat=3)]
groups = [list(combinations(axes,2)), [((1,1,0,0),(1,-1,0,0))], [], []]
for i in range(4):
    for j,k0 in combinations([t for t in range(4) if t!=i],2):
        for sign in (-1,1):
            u = [0]*4
            v = [0]*4
            u[i]=v[i]=5
            u[j],v[j]=3,-3
            u[k0],v[k0]=4*sign,-4*sign
            groups[2].append((u,v))
for a,b in product((-1,1),repeat=2):
    groups[3].append(((1,a,1,b),(1,a,-1,-b)))
rows = []
means = [F(0)]*12
for group,mass in zip(groups,[F(1,3)]+[F(2,9)]*3):
    for u,v in group:
        assert dot(u,v)==0
        row = [(k(s,u)-k(s,v))**2 for s in rays]
        assert sum(row)==2
        rows.append(row)
        for i,value in enumerate(row):
            means[i] += mass*value/len(group)
assert means==[F(1,6)]*12 and len(rows)==35
rank=0
for col in range(12):
    pivot=next((j for j in range(rank,len(rows)) if rows[j][col]),None)
    if pivot is None:
        continue
    rows[rank],rows[pivot]=rows[pivot],rows[rank]
    for j in range(rank+1,len(rows)):
        f=rows[j][col]/rows[rank][col]
        rows[j]=[x-f*y for x,y in zip(rows[j],rows[rank])]
    rank+=1
assert rank==12
print("35 rational orthogonal pairs, 12 independent columns, every weighted column mean = 1/6")
