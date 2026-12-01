"""Half-period variation of det(m I + L_q) on the nineteen-site clock torus."""
from itertools import combinations, product
from flint import acb, acb_mat, arb, ctx
from itertools import permutations
from math import gcd

R=867
pole=(17,17,17)
outer=sorted(set(permutations((1,5,29))))
inner=sorted(set(permutations((13,13,23))))
sites=outer+inner+sorted(x for x in product(range(30),repeat=3)
                         if sum(a*a for a in x)==R and x not in outer+inner)
P=sites.index(pole)
N=len(sites)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))
def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
def d(i,j):
    return 2*(R-dot(sites[i],sites[j]))
spokes={(1,5,29),(5,29,1),(29,1,5)}
def softened(i,j):
    return i==P and sites[j] in spokes or j==P and sites[i] in spokes
def norm(z):
    a,b=z;g=gcd(a,b)
    return (a//g,b//g)
def link(i,j):
    a,b=sites[i],sites[j]
    z=norm((R*(R+dot(pole,a)+dot(a,b)+dot(b,pole)),-det(pole,a,b)))
    return tuple(-k for k in z) if d(i,j)==200 else z


ctx.prec = 224
order = 7
roots = [acb(0, 2 * arb.pi() * j / order).exp() for j in range(order)]
points = list(product(range(order), repeat=2))
frequencies = list(product(range(-3, 4), repeat=2))
edges = [(i,j,d(i,j),link(i,j)) for i,j in combinations(range(N),2) if d(i,j) <= 804]
assert N == 19 and len(edges) == 135
assert {(i,j) for i,j,D,_ in edges if D in (724,804)} == {
    (i,j) for i in range(6) for j in range(6,9) if d(i,j) in (724,804)}
assert sum(softened(i,j) for i,j,_,_ in edges)==3

def unsoftened_coefficients(charge):
    # Characteristic polynomial of -L is det(m I + L).
    fixed = acb_mat(N,N)
    clocked = []
    for i,j,D,(a,b) in edges:
        z = acb(a, b * arb(R).sqrt())
        gain = (z / abs(z)) ** charge
        fixed[i,i] -= 1
        fixed[j,j] -= 1
        if D in (724,804):
            clocked.append((i,j,D,gain))
        else:
            fixed[i,j], fixed[j,i] = gain, gain.conjugate()
    values = []
    for s,t in points:
        matrix = acb_mat(fixed)
        for i,j,D,gain in clocked:
            z = gain * roots[s if D==724 else t]
            matrix[i,j], matrix[j,i] = z, z.conjugate()
        poly = matrix.charpoly().coeffs()
        assert len(poly)==20 and all(z.imag.contains(0) for z in poly)
        values.append([z.real for z in poly])
    return { (a,b): [sum(roots[(-a*s-b*t) % order] * row[k] for (s,t),row
                         in zip(points,values,strict=True)) / order**2 for k in range(N+1)]
            for a,b in frequencies }
