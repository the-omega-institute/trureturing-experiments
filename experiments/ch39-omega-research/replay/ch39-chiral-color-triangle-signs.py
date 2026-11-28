"""在原壳全部三角形上比较全格最优手征制备与 46:3 制备的色 Wilson 实迹。"""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

graph = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))["graph"]


def traces(z):
    def character(row):
        return sum((z**abs(k)).real for k in row)/3
    light = character((-1,-1,2))
    old = (46*character((-2,-2,4))+3*character((-9,4,5)))/49
    fraction = arb(4)/1023
    # 只用单个归一实迹在 [-1,1] 中，以及已证的最优高型总概率上界。
    return (1-fraction)*light + fraction*arb(0,1), old


def signs(z):
    new,old = traces(z)
    def sign(x):
        return 1 if x>0 else (-1 if x<0 else 0)
    return sign(new),sign(old)


def verify():
    ctx.prec = 256
    geo = graph["geo"]
    edges = {(i,j):(d,u) for i,j,d,u in geo["edges"]}
    triangles = []
    fixed = Counter()
    conditional = Counter()
    dominant = ((0,0,0),(-3,-1,4),(-1,0,1),(-1,-1,2))
    error = arb(2)*165/786419
    for i,j,k in combinations(range(19),3):
        pairs = ((i,j),(j,k),(i,k))
        if any(p not in edges for p in pairs):
            continue
        lengths, units = zip(*(edges[p] for p in pairs),strict=True)
        winding = tuple((lengths[0]==d)+(lengths[1]==d)-(lengths[2]==d) for d in (724,804))
        z = units[0]*units[1]*units[2].conjugate()
        triangles.append((z,winding))
        if winding == (0,0):
            fixed[signs(z)] += 1
            light = [sum((z**abs(k)).real for k in r)/3 for r in dominant]
            assert all(abs(x)>error for x in light)
            assert all(abs(x)>arb(".32") for x in light)
            conditional[tuple(1 if x>0 else -1 for x in light)] += 1
    assert len(triangles) == 529 and fixed == {(-1,1):70,(1,1):363}
    assert conditional == {(1,-1,-1,-1):70,(1,1,1,1):363}
    print("联合最优制备在四组实际高度的零绕数面符号", sorted(conditional.items()))
    print("原壳三角总数、两钟净绕数为零时 (新,旧) 的符号计数",len(triangles),sorted(fixed.items()))
    reference = {1:(82,9),14:(118,0),2346292:(73,57)}
    for n,(negative,positive) in reference.items():
        phases = geo["phases"](acb.zeta_zero(n).imag)
        results = Counter(signs(z*phases[724]**a*phases[804]**b) for z,(a,b) in triangles)
        assert all(0 not in pair for pair in results)
        assert (results[-1,1],results[1,-1]) == (negative,positive)
        print("实际零点与 (新,旧) 符号计数",n,sorted(results.items()))
    full = sorted(set(graph["boundary_sites"]()) | {graph["soft"]["pole"]})
    for i,j,k in combinations(full,3):
        z = edges[i,j][1]*edges[j,k][1]*edges[i,k][1].conjugate()
        new,old = traces(z)
        assert arb("-.337") < new < arb("-.328") and old > arb(".9105")
        print("满度三角、新实迹包含范围、旧实迹", (i,j,k),new.lower().str(8),new.upper().str(8),old.str(8))


if __name__ == "__main__":
    verify()
