"""十九站几何电导舍去两种零点钟与恢复单条长边后的首个谱矩。"""
from collections import Counter, deque
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

directory = Path(__file__).parent


def distances(graph,start):
    distance,ways = {start:0},{start:1}
    queue = deque([start])
    while queue:
        i = queue.popleft()
        for j in graph[i]:
            if j not in distance:
                distance[j] = distance[i]+1
                ways[j] = 0
                queue.append(j)
            if distance[j]==distance[i]+1:
                ways[j] += ways[i]
    return distance,ways


def verify():
    ctx.prec = 256
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    area = run_path(str(directory/"ch39-voronoi-cell-mass.py"))
    geo = chiral["geo"]
    sites = geo["sites"]
    pole = chiral["soft"]["pole"]
    N = len(sites)
    rows = area["shares_and_degrees"](17,sites)
    mass = [N*x for x,_ in rows]
    native = {(i,j):(d,z) for i,j,d,z in geo["edges"]}
    edges = list(area["voronoi"]["conductances"](17,sites))
    counts = Counter(native[i,j][0] for i,j,_ in edges)
    assert counts=={12:3,32:3,52:6,56:6,68:3,72:3,136:6,152:6,216:6}
    assert sum(counts.values())==42

    def matrix(q):
        M = acb_mat(N,N)
        for i,j,w in edges:
            d,berry = native[i,j]
            assert d not in (724,804)
            phase = 1 if pole in (i,j) else berry**q
            M[i,i] += w/mass[i]
            M[j,j] += w/mass[j]
            M[i,j] = -phase*w/(mass[i]*mass[j]).sqrt()
            M[j,i] = M[i,j].conjugate()
        return M

    boundary = chiral["boundary_sites"]()
    eigen = [x.real for x in matrix(0).eig(multiple=True)]
    levels = {0:[x for x in eigen if x>0]}
    assert len(levels[0])==N-1
    for q in chiral["model"]["charges"]:
        levels[q] = chiral["high_squares"](matrix(q),boundary)
    higgs = chiral["high_squares"](matrix(3),[pole])
    inv,mu,common = chiral["arc"]["readout"](levels,geo["theta"](804)/geo["theta"](12),
        chiral["arc"]["first_arc"](),fermion_weight=2,higgs_levels=higgs,min_mu="1e9")
    assert arb(".10025904849")<1/inv<arb(".10025904850")
    assert arb("3.64209723e10")<mu<arb("3.64209725e10") and common>42
    print("纯几何图在全部高度的交汇所需强耦合、交点 GeV", (1/inv).str(14),mu.str(14))

    base = matrix(1)
    keep = [i for i in range(N) if i not in boundary]
    graph = [[] for _ in sites]
    for i,j,_ in edges:
        graph[i].append(j)
        graph[j].append(i)

    def second(i,j,berry,phase):
        M = base+acb_mat(N,N)
        M[i,i] += 1/mass[i]
        M[j,j] += 1/mass[j]
        M[i,j] -= berry*phase/(mass[i]*mass[j]).sqrt()
        M[j,i] = M[i,j].conjugate()
        square = M*M
        moment = sum(abs(square[a,b])**2 for a in keep for b in keep)
        return moment

    heights = [acb.zeta_zero(n).imag for n in (11430,11431,11432)]
    clocks = [geo["phases"](height) for height in heights]
    assert all(set(clock)=={724,804} for clock in clocks)
    for d in (724,804):
        candidates = [(i,j,z) for (i,j),(length,z) in native.items() if length==d]
        assert len(candidates)==6
        for i,j,z in candidates:
            distance,ways = distances(graph,i)
            assert distance[j]==3 and ways[j]==(2 if d==724 else 1)
            plus = second(i,j,z,acb(1))
            minus = second(i,j,z,acb(-1))
            mean = (plus+minus)/2
            cosine = (plus-minus)/2
            sine = second(i,j,z,acb(0,1))-mean
            if d==724:
                assert arb("1.01830")<cosine<arb("1.01832")
                assert arb(".02277")<abs(sine)<arb(".02279")
            else:
                assert arb(".13276")<cosine<arb(".13278")
                assert arb(".01217")<abs(sine)<arb(".01218")
        i,j,z = candidates[0]
        values = [second(i,j,z,clock[d]) for clock in clocks]
        if d==724:
            assert (i,j)==(0,7) and values[0]>values[1]>values[2]
            assert min(abs(values[a]-values[b]) for a,b in ((0,1),(1,2)))>arb(".1713")
        else:
            assert (i,j)==(0,8) and values[0]<values[1]<values[2]
            assert min(abs(values[a]-values[b]) for a,b in ((0,1),(1,2)))>arb(".0290")
        print("重接平方弦长、站对与连续三枚零点的二阶谱矩",d,(i,j),
              [x.str(14) for x in values])


if __name__=="__main__":
    verify()
