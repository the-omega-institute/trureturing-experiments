"""以凸包内球面 Voronoi 公共边长度除以站距，检验几何电导双窗。"""
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_mat

directory = Path(__file__).parent


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def cross(x,y):
    a,b,c = x
    d,e,f = y
    return b*f-c*e,c*d-a*f,a*e-b*d


def difference(x,y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def primitive(v):
    divisor = gcd(*v)
    return tuple(a//divisor for a in v)


def angle(a,b):
    return (dot(a,b)/(arb(dot(a,a))*dot(b,b)).sqrt()).acos()


def hull_planes(sites):
    planes = set()
    for a,b in combinations(sites,2):
        normal = cross(a,b)
        signs = [dot(normal,c) for c in sites]
        if min(signs)>=0:
            planes.add(primitive(normal))
        elif max(signs)<=0:
            planes.add(primitive(tuple(-v for v in normal)))
    return planes


def conductances(n,sites):
    planes = hull_planes(sites)
    for (i,a),(j,b) in combinations(enumerate(sites),2):
        normal = difference(a,b)
        if 289*dot(normal,normal)>804*n*n:
            continue
        walls = [*planes,*[difference(a,c) for c in sites if c not in (a,b)]]
        ends = set()
        for wall in walls:
            ray = cross(wall,normal)
            if not any(ray):
                continue
            if min(ray)<0:
                ray = tuple(-v for v in ray)
            if min(ray)>=0 and all(dot(ray,h)>=0 for h in walls):
                ends.add(primitive(ray))
        if len(ends)>=2:
            assert len(ends)==2
            yield i,j,angle(*ends)/angle(a,b)


def low_angle(n,geo,model,u,eps,coefs):
    sites = geo["points"](n)
    N = len(sites)
    R,_ = geo["angle_ratio"](n,sites)
    pf,h,v,required = coefs
    scale = 2**20
    low = fmpz_mat(N,N)
    degree = [arb(0) for _ in sites]
    squares = [arb(0) for _ in sites]
    edges = 0
    for i,j,c in conductances(n,sites):
        k = int((scale*c).floor().unique_fmpz())
        assert k>0 and k<=scale*c<k+1
        low[i,i] += k
        low[j,j] += k
        low[i,j] -= k
        low[j,i] -= k
        for index in (i,j):
            degree[index] += c
            squares[index] += c**2
        edges += 1
    eigen = []
    for z,count in low.charpoly().complex_roots():
        if z!=0:
            assert z.imag.contains(0) and z.real>0
            eigen.extend([z.real/scale]*count)
    eigen.sort()
    assert len(eigen)==N-1
    # Every rounding error is bounded by the same multiple of the
    # complete graph Laplacian. On the constant complement it is N/scale.
    upper = [x+arb(N)/scale for x in eigen]
    fermion = [3*eigen[0]/N,*eigen[:N-4]]
    higgs = [eigen[0]/N,*eigen[:N-2]]
    row_moments = sorted((d*d+s).upper() for d,s in zip(degree,squares,strict=True))
    mean = sum(row_moments[3:])/(N-3)
    sheet = model["sheet"]

    def finite(mass,vector):
        return sheet(mass,R,vector)-sheet(mass,eps*R,vector)

    positive = pf*sum(sheet(x*x/u,R,False) for x in fermion)
    positive += h*sum(model["scalar"](x*x/u,R) for x in higgs)
    vector = v*sum(finite(u*x,True) for x in upper)
    even = pf*(N-3)*finite(u*mean,False)
    bound = positive-vector-even
    assert bound<arb("1.274")<required
    return edges,bound


def verify():
    ctx.prec = 256
    geo = run_path(str(directory/"ch39-enlarged-shell-angular-window.py"))
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    model = chiral["model"]
    uniform = run_path(str(directory/"ch39-integer-shell-uniform-scale.py"))
    coefs = uniform["coefficients"](model)
    u = chiral["arc"]["first_arc"]()
    eps = (model["mz"]/arb("1e13"))**2
    R0 = (chiral["geo"]["theta"](804)/chiral["geo"]["theta"](12))**2
    assert 1357/(12*R0.sqrt())>arb("13.24918")
    for m in (3,5,7,9,11,13,19,23,41):
        edges,bound = low_angle(m,geo,model,u,eps,coefs)
        print("奇参数、正电导数、联合投影上界",m,edges,bound.str(12))


if __name__=="__main__":
    verify()
