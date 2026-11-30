"""比较可变共同半宽和只使用正检出的频带时，十九点整壳及三弦选择的唯一性。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

old = run_path(str(Path(__file__).with_name("ch39-prime-support-selects-shell.py")))


def verify():
    ctx.prec = 192
    original, rival = (867,244,724,804), (1083,224,776,864)
    intervals, tenth, dictionary = {}, [], {}
    for R in (867,1083):
        points = old["lattice"]["shell"](R)
        distances = sorted({0} | {sum((a-b)**2 for a,b in zip(p,q)) for p,q in combinations(points,2)})
        angles = {d:(1-arb(d)/(2*R)).acos() for d in distances}
        if R == 867:
            # 同一轴上的两个备选钟频相差超过两倍半宽，对任意正谐波阶亦然。
            assert all(angles[hi]-angles[lo] > arb(1)/16 for lo,hi in ((292,632),(824,1568)))
        for d,a,b in combinations(distances,3):
            x,y = angles[a]-angles[d], angles[b]-angles[d]
            key = (R,d,a,b)
            lower = abs(8*x-arb(27).log()).max(abs(7*y-arb(27).log()))
            upper = abs(6*y-arb(16).log())
            intervals[key] = lower,upper
            if old["inside"](x,10,61) and old["inside"](y,7,27):
                tenth.append(key)
            if key in (original,rival):
                dictionary[key] = [[set(old["bands"]["prime_band"](k*w)) for k in range(1,10)] for w in (x,y)]
    assert tenth == [original]
    assert all(a <= b for axis,other in zip(dictionary[original],dictionary[rival]) for a,b in zip(axis,other))
    a,b = intervals[original]
    c,d = intervals[rival]
    assert a < c < d < arb(1)/32 < b
    for key,(lo,hi) in intervals.items():
        if key not in (original,rival):
            assert hi < lo or hi < a or lo > b
    print("带宽使原壳唯一的两段 (a,c]、(d,b]，端点 a,c,d,b", *(z.str(12) for z in (a,c,d,b)))
    print("两项正检出第一次可达：第十带 61 与另一轴第七带 27",tenth)


if __name__ == "__main__":
    verify()
