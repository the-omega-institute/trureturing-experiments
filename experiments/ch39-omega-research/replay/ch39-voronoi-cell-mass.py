"""以凸包内球面 Voronoi 胞面积作站点测度，检验全部完整整数壳。"""
from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz, fmpz_mat

directory = Path(__file__).parent
voronoi = run_path(str(directory/"ch39-voronoi-shell-threshold.py"))
dot,cross = voronoi["dot"],voronoi["cross"]
primitive,angle = voronoi["primitive"],voronoi["angle"]


def hull(sites):
    ordered = sorted(sites,key=lambda a:(Fraction(a[0],sum(a)),Fraction(a[1],sum(a))))

    def chain(points):
        vertices = []
        for point in points:
            while len(vertices)>=2 and dot(cross(vertices[-2],vertices[-1]),point)<=0:
                vertices.pop()
            vertices.append(point)
        return vertices

    return chain(ordered)[:-1]+chain(reversed(ordered))[:-1]


def clip(vertices,normal):
    values = [dot(normal,p) for p in vertices]
    if min(values)>=0:
        return vertices
    clipped = []
    for j,point in enumerate(vertices):
        a,b = values[j-1],values[j]
        if a*b<0:
            other = vertices[j-1]
            clipped.append(primitive(tuple(abs(a)*u+abs(b)*v for u,v in zip(point,other,strict=True))))
        if b>=0:
            clipped.append(point)
    return clipped


def triangle(o,x,y):
    det = abs(dot(o,cross(x,y)))
    if det==0:
        return arb(0)
    a,b,c = [arb(dot(z,z)).sqrt() for z in (o,x,y)]
    return 2*(det/(a*b*c+dot(o,x)*c+dot(o,y)*b+dot(x,y)*a)).atan()


def shares_and_degrees(m,sites):
    boundary = hull(sites)
    total = sum(triangle((1,1,1),x,boundary[i-1]) for i,x in enumerate(boundary))
    orbit = {}
    for center in sites:
        if center!=tuple(sorted(center)):
            continue
        vertices = boundary
        walls = {}
        for other in sorted(sites,key=lambda x:-dot(center,x)):
            if other==center:
                continue
            normal = primitive(voronoi["difference"](center,other))
            walls[normal] = other
            vertices = clip(vertices,normal)
        area = sum(triangle(center,x,vertices[i-1]) for i,x in enumerate(vertices))
        degree = arb(0)
        for i,x in enumerate(vertices):
            y = vertices[i-1]
            normal = primitive(cross(y,x))
            neighbor = walls.get(normal) or walls.get(tuple(-v for v in normal))
            if neighbor is None:
                continue
            delta = voronoi["difference"](center,neighbor)
            if 289*dot(delta,delta)<=804*m*m:
                degree += angle(x,y)/angle(center,neighbor)
        assert area>0 and degree>0
        orbit[center] = area/total,degree
    rows = [orbit[tuple(sorted(point))] for point in sites]
    assert sum(s for s,_ in rows).contains(1)
    return rows


def small_spectra(m,sites,rows,R,model,u,eps,coefficients):
    pf,h,v,required = coefficients
    N = len(sites)
    mass = [N*s for s,_ in rows]
    J = [[arb(0) for _ in sites] for _ in sites]
    for i,j,c in voronoi["conductances"](m,sites):
        J[i][i] += c/mass[i]
        J[j][j] += c/mass[j]
        J[i][j] = J[j][i] = -c/(mass[i]*mass[j]).sqrt()
    assert all((row[i]*mass[i]).overlaps(rows[i][1]) for i,row in enumerate(J))
    scale = 2**30
    integer = fmpz_mat(N,N)
    for i in range(N):
        for j in range(i+1):
            value = J[i][j]*scale
            # The integer is only a proposal. Arb certifies the entrywise error.
            candidate = round(float(value))
            assert abs(value-candidate)<1
            integer[i,j] = integer[j,i] = candidate
    eigen = []
    for z,count in integer.charpoly().complex_roots():
        assert z.imag.contains(0)
        eigen.extend([z.real/scale]*count)
    eigen.sort()
    error = arb(N)/scale
    assert len(eigen)==N and abs(eigen[0])<error and eigen[1]>error
    lower = [x-error for x in eigen[1:]]
    upper = [x+error for x in eigen[1:]]
    shares = sorted(s.lower() for s,_ in rows)
    fermion = [sum(shares[:3])*lower[0],*lower[:N-4]]
    scalar = [shares[0]*lower[0],*lower[:N-2]]
    sheet = model["sheet"]
    positive = pf*sum(sheet(x*x/u,R,False) for x in fermion)
    positive += h*sum(model["scalar"](x*x/u,R) for x in scalar)

    def finite(square,vector):
        return sheet(square,R,vector)-sheet(square,eps*R,vector)

    vector = v*sum(finite(u*x,True) for x in upper)
    moments = sorted(sum(x*x for x in row).upper() for row in J)
    even = pf*(N-3)*finite(u*sum(moments[3:])/(N-3),False)
    score = positive-vector-even
    assert score<arb("1.2990")<required
    return score


def verify():
    ctx.prec = 320
    uniform = run_path(str(directory/"ch39-integer-shell-uniform-scale.py"))
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    geometry = run_path(str(directory/"ch39-enlarged-shell-angular-window.py"))
    local = run_path(str(directory/"ch39-nineteen-lattice-shells.py"))["odd_local_factor"]
    model = chiral["model"]
    coefficients = uniform["coefficients"](model)
    pf,h,_,required = coefficients
    w = pf+h
    u = chiral["arc"]["first_arc"]()
    eps = (model["mz"]/arb("1e13"))**2
    R0 = (chiral["geo"]["theta"](804)/chiral["geo"]["theta"](12))**2

    theta = (1-arb(804)/1734).acos()
    assert (1-theta**2/48)/24>arb(1)/25
    assert (1-theta**2/24)*arb("2.1")>2
    base = arb(420)
    assert (base.sqrt()-1)**2/4>R0
    xstar = arb("4.2")*arb.pi()*(arb(".4")*R0).sqrt()*base/(base-1)
    decay = arb("2.11")/(150+xstar)
    assert 2*w/base<decay
    tail = w*(10*base**2).log()-pf*arb(3).log()-decay*(base-1)
    assert tail<arb("1.459")<required
    print("至少420站时的联合投影上界",tail.str(12))

    low,finite = [],[]
    for m in range(3,420,2):
        N = prod(local(int(p),int(j)) for p,j in fmpz(m).factor())
        assert N>=m
        if N>=420:
            continue
        sites = geometry["points"](m)
        assert len(sites)==N
        R,data = geometry["angle_ratio"](m,sites)
        rows = shares_and_degrees(m,sites)
        if m==17:
            assert data==(12,804,135) and R.overlaps(R0)
        if m!=17 and R<R0:
            score = small_spectra(m,sites,rows,R,model,u,eps,coefficients)
            low.append((score.upper(),m))
        else:
            assert m==17 or R>R0
            shares = sorted(s.lower() for s,_ in rows)
            average = sum(d/s for s,d in rows)/(N*(N-1))
            bound = -pf*sum(shares[:3]).log()-h*shares[0].log()
            bound -= arb("2.11")*(N-1)/(150+average*(R0/R).sqrt())
            assert bound<arb("1.21702")<required
            finite.append((bound.upper(),m))
    assert len(finite)==164 and len(low)==9
    assert max(finite)[1]==39 and max(low)[1]==11
    print("有限高角比壳的个数、最大投影上界及奇参数",len(finite),max(finite))
    print("低角比壳的个数、最大投影上界及奇参数",len(low),max(low))


if __name__=="__main__":
    verify()
