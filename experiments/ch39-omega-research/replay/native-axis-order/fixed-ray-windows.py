"""Exact fixed-ray incidence spectrum of the six-prime mixed gates (SymPy 1.14)."""
from itertools import combinations, product
import sympy as sp

signs = list(product((1,-1),repeat=3))
events = list(product(range(2),range(3),signs))
w,x,y,z = coords = sp.symbols("w x y z")
norm = sum(a*a for a in coords)
rotation = sp.Matrix([
    [w*w+x*x-y*y-z*z, 2*(x*y-w*z), 2*(x*z+w*y)],
    [2*(x*y+w*z), w*w-x*x+y*y-z*z, 2*(y*z-w*x)],
    [2*(x*z-w*y), 2*(y*z+w*x), w*w-x*x-y*y+z*z],
])

def transpose(matrix):
    return tuple(zip(*matrix))

def frame(event):
    side,axis,corner = event
    matrix = tuple(tuple(corner[j] if i==axis else 0 for j in range(3)) for i in range(3))
    return transpose(matrix) if side else matrix

def rotate_left(matrix, generator):
    a,b,c = matrix
    if generator==0:
        return a,tuple(-k for k in c),b
    return tuple(-k for k in b),a,c

def image(matrix, generator):
    if generator<2:
        return rotate_left(matrix,generator)
    if generator<4:
        return transpose(rotate_left(transpose(matrix),generator-2))
    return transpose(matrix)

def distinct(triple):
    for a,b in combinations(triple,2):
        side,i,s = events[a]
        other,j,t = events[b]
        if side==other and (i==j or s==t or s==tuple(-k for k in t)):
            return False
    return True

def representatives():
    index = {frame(event):i for i,event in enumerate(events)}
    permutations = [[index[image(frame(event),g)] for event in events] for g in range(5)]
    remaining = {triple for triple in combinations(range(48),3) if distinct(triple)}
    assert len(remaining)==7296
    reps = []
    while remaining:
        first = min(remaining)
        seen, stack = {first}, [first]
        while stack:
            triple = stack.pop()
            for perm in permutations:
                target = tuple(sorted(perm[i] for i in triple))
                if target not in seen:
                    stack.append(target)
                    seen.add(target)
        assert seen<=remaining
        remaining-=seen
        reps.append(first)
    assert len(reps)==11
    return reps

def real_points(equations, variables):
    if not variables:
        return [{}] if all(f==0 for f in equations) else []
    basis = sp.groebner(equations,*variables,order="lex")
    if basis[-1]==1:
        return []
    assert basis.is_zero_dimensional
    variable = variables[-1]
    polynomial = sp.Poly(basis[-1],variable,domain=sp.QQ)
    roots = polynomial.ground_roots()
    # Checking the quotient by all rational linear factors rules out additional real fibres.
    remainder = polynomial
    for root,multiplicity in roots.items():
        remainder = remainder.exquo(sp.Poly(variable-root,variable,domain=sp.QQ)**multiplicity)
    assert remainder.count_roots(-sp.oo,sp.oo)==0
    points = []
    for root in roots:
        reduced = [f.subs(variable,root) for f in basis]
        points.extend({**pt,variable:root} for pt in real_points(reduced,variables[:-1]))
    return points

forms = []
for side,axis,corner in events:
    mat = rotation.T if side else rotation
    forms.append(sp.expand(sum(mat[axis,j]*corner[j] for j in range(3))-norm))

def count_hits(values):
    return sum(1 for form in forms if form.subs(values)==0)

if __name__=="__main__":
    count = 0
    for triple in representatives():
        for chart in range(4):
            assignment = {coords[j]:0 for j in range(chart)}|{coords[chart]:1}
            equations = [forms[i].subs(assignment) for i in triple]
            for point in real_points(equations,coords[chart+1:]):
                values = assignment|point
                assert all(forms[i].subs(values)==0 for i in triple)
                entries = rotation.subs(values) / norm.subs(values)
                assert all(entry in (-1,0,1) for entry in entries)
                assert count_hits(values)==24
                count += 1
    examples = [(0,1,1,3),(1,2,3,5),(0,1,2,5),(0,1,1,1),(0,0,1,2),(0,0,0,1)]
    spectrum = [count_hits(dict(zip(coords,example))) for example in examples]
    assert spectrum==[0,1,2,6,8,24]
    print("7296 triples, 11 symmetry classes, 4 charts, real solutions with multiplicities of occurrence",count)
    print("six attained incidence counts",spectrum)
