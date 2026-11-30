"""由原壳 Berry 取向选择三柄，并检查对称平方及无碰撞构造的整数类。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz_mat

ROOT = Path(__file__).resolve().parent


def verify():
    geo = run_path(str(ROOT/"ch39-arc-relative-determinant.py"))
    genus = run_path(str(ROOT/"ch39-cyclic-index-three-minimum-genus.py"))
    sites, radius = geo["sites"], geo["R"]
    pole = sites.index((17,17,17))
    outer = {sites.index(x) for x in geo["outer"]}
    rotate = [sites.index((y,z,x)) for x,y,z in sites]
    reflect = [sites.index((x,z,y)) for x,y,z in sites]
    edges = {(i,j):(d,u) for i,j,d,u in geo["edges"]}

    def edge(a,b):
        key = tuple(sorted((a,b)))
        d,u = edges[key]
        return d, u if a<b else u.conjugate()

    def clock_triangle(x,d):
        dest, = [j if i==x else i for (i,j),(length,_) in edges.items()
                 if x in (i,j) and length==d]
        assert x<dest and dest not in outer
        return (pole,x,dest,pole)

    def holonomy(path,phases):
        value = acb(1)
        for a,b in zip(path,path[1:]):
            d,u = edge(a,b)
            phase = phases.get(d,acb(1))
            value *= u*(phase if a<b else phase.conjugate())
        return value

    loops = {(x,d):clock_triangle(x,d) for x in outer for d in (724,804)}
    selected = set()
    for x in outer:
        for d in (724,804):
            path = loops[x,d]
            _,_,j,_ = path
            assert [edge(a,b)[0] for a,b in zip(path,path[1:])] == [544,d,68]
            p,u,v = sites[pole],sites[x],sites[j]
            t = radius+geo["dot"](p,u)+geo["dot"](u,v)+geo["dot"](v,p)
            det = geo["det"](p,u,v)
            assert t == (2800 if d==724 else 2760)
            assert abs(det) == (4760 if d==724 else 4080)
            ratio = Fraction(-det,17*t)
            if d==724:
                assert abs(ratio)==Fraction(1,10)
                if ratio>0:
                    selected.add(x)
            else:
                assert abs(ratio)==Fraction(2,23)
            actual = holonomy(path,{})
            assert (actual.imag/actual.real).contains(arb(ratio.numerator)/ratio.denominator/arb(3).sqrt())
            assert tuple(rotate[y] for y in path)==loops[rotate[x],d]
            assert holonomy(loops[reflect[x],d],{}).overlaps(actual.conjugate())
    assert selected=={0,3,4} and {rotate[x] for x in selected}==selected
    assert {reflect[x] for x in selected}==outer-selected
    for x in outer:
        sign = 1 if x in selected else -1
        for d,b in ((724,acb(10*arb(3).sqrt(),sign)/arb(301).sqrt()),
                    (804,acb(23*arb(3).sqrt(),-2*sign)/arb(1591).sqrt())):
            assert holonomy(loops[x,d],{}).overlaps(b)
    print("Berry 正支与镜像支",sorted(selected),sorted(outer-selected))

    for n in (35,38,48067,48068):
        z = acb.zeta_zero(n)
        assert z.real == arb(1)/2
        phases = geo["phases"](z.imag)
        values = {x:holonomy(loops[x,724],phases) for x in outer}
        mean = sum(values.values())/len(values)
        assert abs(mean)>arb("0.998")
        for x,w in values.items():
            ratio = w/mean
            sign = 1 if x in selected else -1
            assert ratio.overlaps(acb(1,sign/(10*arb(3).sqrt())))
            assert sign*ratio.imag>arb("0.0577")
        print("实际正零点与正号三站",n,sorted(x for x,w in values.items() if (w/mean).imag>0))

    positions,perm,chi,_ = genus["regular_orbits"](geo)
    dim = len(positions)

    def vector(path):
        assert path[0]==path[-1]
        result = fmpz_mat(dim,1)
        for a,b in zip(path,path[1:]):
            assert tuple(sorted((a,b))) in edges
            if pole not in (a,b):
                result[positions[tuple(sorted((a,b)))],0] += 1 if a<b else -1
        return result

    def surface(pairs,expected,adjacent):
        cycle = fmpz_mat(dim,dim)
        for qloop,ploop in pairs:
            q,p = vector(qloop),vector(ploop)
            assert (chi*q).entries()==[0,1] and (chi*p).entries()==[1,0]
            cycle += q*p.transpose()-p*q.transpose()
        assert perm*cycle*perm.transpose()==cycle
        assert -(chi*cycle*chi.transpose())[0,1]==expected and cycle.rank()==2*len(pairs)
        for x in selected:
            qe = tuple(sorted(loops[x,804][1:3]))
            pe = tuple(sorted(loops[x,724][1:3]))
            assert cycle[positions[qe],positions[pe]]==adjacent
        return cycle

    same_site = [(loops[x,804],loops[x,724]) for x in sorted(selected)]
    surface(same_site,3,1)
    surface([(loops[x,804],loops[x,724]) for x in sorted(outer)],6,1)
    assert [i for i,v in enumerate(rotate) if i==v] == [pole]
    assert not any({rotate[i],rotate[j]}=={i,j} for i,j in edges)

    # 另一组环代表不同的雅可比二维类，逐柄要求两个粒子的闭路顶点不交。
    disjoint = []
    for x in sorted(selected):
        qloop = loops[x,804]
        a,b = loops[rotate[rotate[x]],724][1:3]
        options = []
        for y in range(len(sites)):
            if y in qloop or y in (a,b):
                continue
            ay,by = tuple(sorted((a,y))),tuple(sorted((b,y)))
            if ay in edges and by in edges and all(edges[e][0] not in (724,804) for e in (ay,by)):
                options.append((edges[by][0],y))
        best = min(d for d,y in options)
        y, = [y for d,y in options if d==best]
        ploop = (a,b,y,a)
        assert not set(ploop)&set(qloop)
        assert [edge(u,v)[0] for u,v in zip(ploop,ploop[1:])] == [724,52,504]
        assert a!=pole and b!=pole and rotate[a]!=pole
        assert edge(a,b)[0]==724 and edge(b,rotate[a])[0]==244
        disjoint.append((qloop,ploop))
    assert {tuple(tuple(rotate[v] for v in loop) for loop in pair) for pair in disjoint}==set(disjoint)
    assert ((14,0,8,14),(4,6,13,4)) in disjoint
    surface(disjoint,3,0)
    print("同站三柄、有向六站、无碰撞三柄的指标",3,6,3)
    print("无碰撞手柄顶点与自由旋转底环面",disjoint,"亏格",1+len(disjoint))


if __name__=="__main__":
    with ctx.workprec(192):
        verify()
