"""用 27 的两个通带和 16 的缺带，在全部十九点完整整壳中恢复壳及三条弦。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

lattice = run_path(str(Path(__file__).with_name("ch39-nineteen-lattice-shells.py")))
bands = run_path(str(Path(__file__).with_name("ch39-smoothed-prime-unification.py")))


def inside(omega, order, atom):
    gap = abs(order*omega-arb(atom).log())-arb(1)/32
    assert not gap.contains(0)
    return gap < 0


def candidates():
    ctx.prec = 192
    rows = []
    for radius_squared in (867,1083):
        sites = list(lattice["shell"](radius_squared))
        chords = {sum((a-b)**2 for a,b in zip(x,y)) for x,y in combinations(sites,2)} | {0}
        angles = {d:(1-arb(d)/(2*radius_squared)).acos() for d in chords}
        for d0,d1,d2 in combinations(sorted(chords),3):
            first, second = angles[d1]-angles[d0], angles[d2]-angles[d0]
            flags = (inside(first,8,27), inside(second,7,27), not inside(second,6,16))
            rows.append(((radius_squared,d0,d1,d2),flags))
    return rows


def verify():
    rows = candidates()
    good = [v for v,f in rows if all(f)]
    assert len(rows)==7771 and good==[(867,244,724,804)]
    two = [v for v,f in rows if all(f[:2])]
    assert two==[(867,244,724,804),(1083,224,776,864)]
    for j in range(3):
        retained = [v for v,f in rows if all(f[k] for k in range(3) if k!=j)]
        assert len(retained) > 1
        print("略去第",j+1,"项时的候选数",len(retained))
    margin = []
    for R,x,a,b in two:
        w = (1-arb(b)/(2*R)).acos()-(1-arb(x)/(2*R)).acos()
        assert list(bands["prime_band"](6*w)) == ([17] if R==867 else [16,17])
        margin.append(abs(6*w-arb(16).log())-arb(1)/32)
    assert margin[0]>0>margin[1]
    print("第六带 16 到通带边界的有符号距离", *(x.str(12) for x in margin))


if __name__ == "__main__":
    verify()
