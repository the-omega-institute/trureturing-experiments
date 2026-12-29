from itertools import product
from sympy import Matrix
from math import gcd
from functools import reduce
cases=0
for capacities in [(),(1,),(2,2),(1,3,2),(3,3),(2,1,2,2),(4,2,1)]:
    slots=[(i,a) for i,q in enumerate(capacities) for a in range(1,q)]
    d=len(slots)
    def encode(c):
        return tuple(c[1] if c is not None and c[0]==i else 0
                     for i in range(len(capacities)))
    for r,L in product(range(d+1),range(2,6)):
        cells=[]; g=[]
        def add(a,b,c,h):
            cells.append((a,b)+encode(c));g.append(h)
        for j,k,s in product(range(r+1),range(L),(0,1)):
            c=(slots[j] if j<r else None) if s else (slots[j-1] if j and k==0 else None)
            add(('u',j,k),('v',j,(k+1-s)%L),c,(1 if s else -1)*L**j)
        # Connect the cycles via bridges; create spare labels on pendant edges.
        for j in range(r):
            add(('u',j,0),('v',j+1,0),None,0)
        for k,c in enumerate(slots[r:]):
            add(('u',0,0),('leaf',k),c,0)
        assert len(set(cells))==len(cells)
        rows=[(t,a) for t in range(2+len(capacities)) for a in sorted({p[t] for p in cells})]
        A=Matrix([[int(p[t]==a) for p in cells] for t,a in rows])
        B=Matrix([[int(p[t]==a) for p in cells] for t,a in rows if t<2])
        assert A.rank()-B.rank()==r and len(A.nullspace())==1
        assert A*Matrix(g)==Matrix.zeros(A.rows,1) and reduce(gcd,g)==1
        assert sum(max(x,0) for x in g)==L*sum(L**j for j in range(r+1))
        # All bridge rows positive in both witness tables; every category effective.
        x=Matrix([max(z,0)+int(z==0) for z in g])
        y=Matrix([max(-z,0)+int(z==0) for z in g])
        assert A*x==A*y and all(v>0 for v in A*x + A*y)
        cases+=1
print(f'connected exact rank, primitive kernel, degree, full effective alphabets: {cases} cases')
