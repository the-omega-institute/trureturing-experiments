"""十二长边的三步确定性输运和短边时变支撑的精确分类。"""
from itertools import combinations,product
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb,arb,ctx,fmpz_mat

directory = Path(__file__).parent


def minors_two(a,b):
    return [a[i]*b[j]-a[j]*b[i] for i,j in combinations(range(4),2)]


def minors_three(a,b,c):
    return [a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])
            +a[k]*(b[i]*c[j]-b[j]*c[i]) for i,j,k in combinations(range(4),3)]


def classify(long,local,routes):
    C = ((1,-1,0,0,-1,1,0,0,0,0,0,0),(0,0,1,-1,0,0,-1,1,0,0,0,0),
         (-1,1,1,-1,0,0,0,0,-1,1,0,0),(-1,1,1,-1,0,0,0,0,0,0,-1,1))
    M = fmpz_mat([list(row) for row in C])
    incidence = fmpz_mat(12,9)
    for row,(i,j,_,_) in enumerate(long):
        incidence[row,i] = 1
        incidence[row,j] = -1
    assert incidence.rank()==8 and (M*incidence).is_zero()
    assert any(abs(fmpz_mat([[row[j] for j in js] for row in C]).det())==1
               for js in combinations(range(12),4))
    y = tuple(sum(v for v,(_,_,d,_) in zip(row,long,strict=True) if d==804) for row in C)
    assert gcd(*y)==1
    orders = {1:set(),2:set()}
    count = 0
    for picked in product(*routes):
        path_matrix = fmpz_mat(12,len(local))
        for row,path in enumerate(picked):
            for u,v in zip(path,path[1:]):
                e = tuple(sorted((u,v)))
                path_matrix[row,local.index(e)] += 1 if u<v else -1
        cols = (M*path_matrix).transpose().tolist()
        vectors = {tuple(map(int,col)) for col in cols if any(col)}
        for a in vectors:
            orders[1].add(gcd(*minors_two(a,y))//gcd(*a))
        for a,b in combinations(vectors,2):
            den = gcd(*minors_two(a,b))
            if den>0:
                orders[2].add(gcd(*minors_three(a,b,y))//den)
        count += 1
    assert count==64 and orders=={1:{1},2:{1,2,3}}
    print("全部三步路由数、一条和两条时变边的非零秩交阶",count,orders)


def verify():
    ctx.prec = 256
    geo = run_path(str(directory/"ch39-arc-relative-determinant.py"))
    voronoi = run_path(str(directory/"ch39-voronoi-shell-threshold.py"))
    sites = geo["sites"]
    pole = sites.index((17,17,17))
    native = {(i,j):(d,z) for i,j,d,z in geo["edges"]}
    local = [(i,j) for i,j,_ in voronoi["conductances"](17,sites)]
    graph = [dict() for _ in sites]
    for i,j in local:
        z = native[i,j][1]
        graph[i][j] = z
        graph[j][i] = z.conjugate()
    long = [(i,j,d,z) for i,j,d,z in geo["edges"] if d in (724,804)]
    routes = [[(i,k,l,j) for k in graph[i] for l in graph[k] if j in graph[l]]
              for i,j,_,_ in long]
    classify(long,local,routes)

    def transport(path):
        value = acb(1)
        for a,b in zip(path,path[1:]):
            value *= graph[a][b]
        return value

    by_outer = {}
    for (i,j,d,z),paths in zip(long,routes,strict=True):
        selected = [p for p in paths if (pole in p)==(d==804)]
        assert len(selected)==1
        by_outer.setdefault(i,{})[d] = (selected[0],z)
    corrections = {}
    for row in by_outer.values():
        pa,za = row[724]
        pb,zb = row[804]
        assert pa[:2]==pb[:2] and pb[2]==pole
        k,l = pa[1:3]
        assert native[tuple(sorted((k,l)))][0]==72
        multiplier = (transport(pb)/zb)/(transport(pa)/za)
        e = tuple(sorted((k,l)))
        value = multiplier if k<l else multiplier.conjugate()
        if e in corrections:
            assert corrections[e].overlaps(value)
        else:
            corrections[e] = value
    assert len(corrections)==3
    for (k,l),value in corrections.items():
        assert arb(".0632297")<abs(value.arg())<arb(".0632300")
        graph[k][l] *= value
        graph[l][k] = graph[k][l].conjugate()

    for n in (1,19,35,11430,11431,11432,964890,27804036):
        z = geo["phases"](acb.zeta_zero(n).imag)
        ratio = z[804]/z[724]
        assert all(abs(ratio**k-1)>arb(".01") for k in (1,2,3))
        for row in by_outer.values():
            path,bare = row[724]
            outer = z[724]*bare/transport(path)
            for d,(path,bare) in row.items():
                produced = outer*transport(path)*(ratio if d==804 else 1)
                for q in (1,2,3,4,6,-4):
                    assert (produced**q).overlaps((bare*z[d])**q)
    print("三条静态几何修正边、三条时变辐边、八个零点和六种带号荷",len(corrections),3)


if __name__=="__main__":
    verify()
