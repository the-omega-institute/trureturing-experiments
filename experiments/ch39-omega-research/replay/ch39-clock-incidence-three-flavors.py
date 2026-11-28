"""仅用原带钟边与中性站原方程构造十九站手征核，验算谱隙与味简并。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

base = run_path(str(Path(__file__).with_name("ch39-shell-three-incidence-modes.py")))
shell, geo = base["shell"], base["geo"]
clock_edges = {(i,j):d for (i,j),d in shell["edges"].items() if d in (724,804)}
outer = sorted({i for i,j in clock_edges})
inner = sorted({j for i,j in clock_edges})
quiet = sorted(set(range(19))-set(outer+inner))


def structure():
    assert outer == list(range(6)) and inner==[6,7,8] and len(quiet)==10
    for i in outer:
        assert sorted(d for (a,j),d in clock_edges.items() if a==i)==[724,804]
    # T^†T 在三个定向内圈点对上有相同的两条通道，静态相位均为 (16−√−3)/√259。
    for j,k in ((6,7),(7,8),(8,6)):
        powers = []
        for i in outer:
            if (i,j) in clock_edges and (i,k) in clock_edges:
                a,b,counts = shell["walk_product"]([j,i,k])
                assert (a,b)==(16,-1)
                powers.append((counts[724],counts[804]))
        assert sorted(powers)==[(-1,1),(1,-1)]
    assert all(geo["V"][i]>959990 for i in quiet)


def adjoint(m):
    return m.conjugate().transpose()


def identity(n):
    return acb_mat([[int(i==j) for j in range(n)] for i in range(n)])


def orbit_fraction(projector):
    edges = list(clock_edges)
    rot = base["rotation"]()
    transform = acb_mat(12,12)
    handed = acb_mat(12,12)
    for k,(i,j) in enumerate(edges):
        transform[edges.index((rot[i],rot[j])),k]=1
        x,y,z = geo["sites"][i]
        handed[k,k]=int((x-y)*(y-z)*(z-x)>0)
    omega = acb(-arb(1)/2,arb(3).sqrt()/2)
    fractions = []
    for unit in (acb(1),omega,omega.conjugate()):
        sector = (identity(12)+unit*transform+unit**2*(transform*transform))/3
        rank = (sector*projector).trace()
        assert rank.contains(1) and rank.rad()<arb("1e-38")
        fraction = (sector*projector*handed).trace()
        assert fraction.imag.contains(0) and 0<fraction.real<1
        fractions.append(fraction.real)
    return fractions


def verify():
    ctx.prec=256
    structure()
    raw = {(i,j):z for i,j,d,z in geo["edges"]}
    gap = 3-(5+64/arb(259).sqrt()).sqrt()
    assert gap>arb(".0038")
    print("九站钟边磁拉普拉斯的全相位锐谱隙",gap.str(15))
    for n in (11366,11431,2346312,2346314):
        clocks = geo["phases"](acb.zeta_zero(n).imag)
        full = geo["matrix"](0,clocks)
        D = acb_mat(22,19)
        for row,((i,j),d) in enumerate(clock_edges.items()):
            D[row,i]=-1
            D[row,j]=raw[i,j]*clocks[d]
        for i,p in enumerate(quiet,12):
            for j in range(19):
                D[i,j]=full[p,j]
        core = acb_mat([[D[i,j] for j in range(9)] for i in range(12)])
        H = adjoint(core)*core
        relative = (clocks[724]*clocks[804].conjugate()).real
        cosines = [16/arb(259).sqrt(), -arb(13)/(2*arb(259).sqrt()), -arb(19)/(2*arb(259).sqrt())]
        roots = [2]*3
        for v in cosines:
            delta = (5+4*v*relative).sqrt()
            roots.extend((3-delta,3+delta))
        # 比较完整九次特征多项式，在十个整数参数处独立计算。
        for t in range(10):
            det = (t*identity(9)-H).det()
            expected = arb(1)
            for value in roots:
                expected *= t-value
            assert (det-acb(expected)).contains(0)
        projector = identity(12)-core*(adjoint(core)*core).inv()*adjoint(core)
        assert (projector.trace()-3).contains(0)
        for d in (724,804):
            mask = acb_mat([[int(i==j and length==d) for j in range(12)]
                            for i,length in enumerate(clock_edges.values())])
            diff = 2*projector*mask*projector-projector
            assert all(z.contains(0) and z.rad()<arb("1e-38") for z in diff)
        fractions = sorted(orbit_fraction(projector),key=lambda v:float(v.mid()))
        high,low=fractions[-1],fractions[0]
        ceiling=(high/low).max((1-low)/(1-high))
        print("高度、轮换不变非负对角质量的锐倍率",n,ceiling.str(13))
        # 完成的十九站左零模嵌入前十二个输出，检查它在全部站方程都为零。
        lifted = acb_mat([[projector[i,j] if i<12 and j<12 else 0 for j in range(22)]
                         for i in range(22)])
        assert all(z.contains(0) and z.rad()<arb("1e-38") for z in adjoint(D)*lifted)
        print("实际高度、核心最小本征值",n,min(roots).str(13))


if __name__=="__main__":
    verify()
