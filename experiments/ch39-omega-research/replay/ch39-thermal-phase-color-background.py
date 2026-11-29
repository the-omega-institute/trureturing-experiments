"""两个原生钟各取至多八阶谐波，使有限 Gibbs 混合在全相位支配色谱需求。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, arb

cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))


def rational_centers(depth):
    # 半角开方从 cos(pi/2)=0 生成 2^(depth+1) 次单位根。
    cosine = arb(0)
    for _ in range(1,depth):
        cosine = ((1+cosine)/2).sqrt()
    root = acb(cosine,(1-cosine**2).sqrt())
    table = []
    scale = 2**32
    for i in range(2**depth):
        u = root**(2*i+1)
        a,b = [int(((x*scale).mid()+arb(1)/2).floor().unique_fmpz()) for x in (u.real,u.imag)]
        assert abs(acb(a,b)/scale-u) < arb(2)**-31
        table.append((Fraction(a,scale),Fraction(b,scale)))
    return table


def rational_weight(clocks, centers, depth):
    scale = Fraction(7*2**depth,22)
    energy = sum(((x-a)**2+(y-b)**2)**8 for (x,y),(a,b) in zip(clocks,centers,strict=True))
    return 1/(1+energy*scale**16)**200


def verify():
    reference, leaves, depth = cover["certified_cells"]()
    profiles, routing = cover["group_backgrounds"](reference, leaves, depth)
    # Gibbs 微态取原二分胞。每个微态输出所属覆盖块预先冻结的谱。
    counts = [0]*len(profiles)
    depths = set()
    for d,i,j,_,_ in leaves:
        depths.add(d)
        while (d,i,j) not in routing:
            assert d > 0
            d,i,j = d-1,i//2,j//2
        counts[routing[d,i,j]] += 1
    assert sum(counts)==len(leaves)==101602 and min(counts)>0
    assert min(depths)>=8
    dilation = arb(53)/50
    assert arb(8).sqrt()*dilation < 3
    eps = arb(1)/10**8
    ticks = cover["P"]
    for profile in profiles:
        upper = int(profile.sum())*cover["bin_width"] + cover["heavy_budget"]
        assert arb(upper)/ticks**2 < 1-eps

    # E = 各坐标 |e^(ip)-e^(ic)|^16 / h^16 之和，h = pi/n。
    # 本胞内 E <= 2，离开扩张胞的单坐标弦长用 sin(x) >= x-x^3/6 包围。
    lower = min((dilation-dilation**3*(arb.pi()/2**d)**2/24)**16 for d in depths)
    beta = 60
    bad_mass = len(leaves)*(-beta*(lower-2)).exp()
    assert lower > arb("2.53") and bad_mass < eps
    print("微态数与实际背景数",len(leaves),len(profiles))
    print("离开扩张胞的能量下界、逆温60时这些状态的总概率上界",
          lower.str(13),bad_mass.str(13))
    # 第二种选择只用有理系数。界内的角比、弦距与中心舍入统一向外包围。
    assert arb(3141)/1000 < arb.pi() < arb(22)/7
    good, bad = [], []
    for d in sorted(depths):
        table = rational_centers(d)
        assert 0 < rational_weight(((1,0),(0,1)),(table[0],table[-1]),d) < 1
        scale = arb(7*2**d)/22
        error = scale * arb(2)**-31
        good.append(2*(1+error)**16)
        ratio = (arb(3141)/1000)*7/22
        bad.append((ratio*(dilation-dilation**3*(arb(22)/(7*2**d))**2/24)-error)**16)
    rational_bad_mass = len(leaves)*((1+max(good))/(1+min(bad)))**200
    assert rational_bad_mass < eps
    print("二百次倒数幂选择中，离开扩张胞的状态总概率上界",rational_bad_mass.str(13))


if __name__ == "__main__":
    verify()
