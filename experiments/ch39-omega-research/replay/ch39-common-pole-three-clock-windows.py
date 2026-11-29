"""同一被动耦合进入三个频窗的锐范数和通道增益的必要差异。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    directory = Path(__file__).parent
    shell = run_path(str(directory/"ch39-three-spoke-visible-spectrum.py"))
    wave = run_path(str(directory/"ch39-kirchhoff-circle-spectrum.py"))
    state,count = wave["circle_spectrum"]()
    pi,eps = arb.pi(),arb(".005")
    cube = acb(0,2*pi/3).exp()
    mass = run_path(str(directory/"ch39-finite-pole-clock-scattering.py"))["mass_bound"](shell)
    sites = shell["sites"]
    rotate = [sites.index((y,z,x)) for x,y,z in sites]
    inner = (6,rotate[6],rotate[rotate[6]])

    def angles(h):
        short,raw = state(h)
        common = [a for a,_ in raw[:4]]
        result = []
        for k in range(3):
            # 此处 M 为从内站到外站的压缩块，短去程矩阵元取共轭。
            norm = sum(abs(sum(short[i,j].conjugate()*cube**(-k*l)
                               for l,j in enumerate(inner)))**2 for i in range(6))
            sigma = (norm/54).sqrt()
            row = list(common)
            for sign in (-1,1):
                theta = (sign*sigma).acos()
                row.extend([pi*(h+arb(".5"))-theta,pi*(h+arb(".5"))+theta])
            result.append(row)
        return result

    def modulo(a):
        k = (a/(2*pi)).floor().unique_fmpz()
        assert k is not None
        return a-2*pi*k

    def gain2(t,phase):
        return 2*(t-mass)*(phase/2).tan()

    heights = [acb.zeta_zero(n).imag for n in (11430,11431,11432)]
    bands = []
    gains = {}
    for h,sector in zip(heights,(0,2,1),strict=True):
        left,right = h-eps,h+eps
        assert count(h,eps) == 0
        before,after = angles(left),angles(right)
        intervals = []
        for lowrow,hirow in zip(before,after,strict=True):
            for a,b in zip(lowrow,hirow,strict=True):
                a,b = modulo(a),modulo(b)
                assert 0 < a < b
                if a > pi:
                    continue
                assert a < pi
                high = None if b > pi else gain2(right,b)
                intervals.append((gain2(left,a),high))
        bands.append(intervals)
        phi = min((modulo(a) for a in before[sector]),key=float)
        g = gain2(left,phi)
        assert any(g.overlaps(l) for l,u in intervals)
        assert all(l.lower() > g.upper() or l.overlaps(g) for l,u in intervals)
        gains[sector] = g
        rotate_back = acb(1,-g/(2*(left-mass)))/acb(1,g/(2*(left-mass)))
        assert (rotate_back*acb(0,phi).exp()).overlaps(acb(1))
    norm = max(v.sqrt() for v in gains.values())
    assert arb("91.18210002") < norm < arb("91.18210004")
    ratios = []
    for triple in product(*bands):
        finite = [b for _,b in triple if b is not None]
        assert finite
        highstart = max(x.lower() for x,_ in triple).union(max(x.upper() for x,_ in triple))
        lowend = min(x.lower() for x in finite).union(min(x.upper() for x in finite))
        ratios.append(highstart/lowend)
    spread = min(x.lower() for x in ratios).union(min(x.upper() for x in ratios))
    bound = spread*(1-mass/(heights[0]-eps))
    assert arb("1.28953842") < spread < arb("1.28953844") and bound > arb("1.27041960")
    print("三个循环特征空间内的耦合范数", [gains[k].sqrt().str(14) for k in range(3)])
    print("三频窗所需平方增益跨度、非负有限谱下的条件数下界",spread.str(14),bound.str(14))

    # 冻结三项校准后逐分支查过零。窗口端点避开频率根。
    def floor_count(t):
        total = 0
        for k,row in enumerate(angles(t)):
            loss = 2*(gains[k]/(2*(t-mass))).atan()
            for angle,m in zip(row,(3,3,1,1,1,1,1,1),strict=True):
                turns = ((angle-loss)/(2*pi)).floor().unique_fmpz()
                assert turns is not None
                total += m*int(turns)
        return total

    for n,expected in [(11428,0),(11429,0),(11433,1),(11434,0),(964890,0),(27804036,0)]:
        h = acb.zeta_zero(n).imag
        number = floor_count(h+eps)-floor_count(h-eps)
        assert number == expected
        print("冻结后检验",n,"窗内模数",number)


if __name__ == "__main__":
    verify()
