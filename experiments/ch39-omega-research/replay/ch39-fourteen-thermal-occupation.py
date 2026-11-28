"""以实际壳谱验证任意非负热迹混合对前十四枚零点的占据上界。"""
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def verify_squared_hinges(knots):
    """依次平移整系数二次式，核验整条实轴上的非负性。"""
    curvature = half_slope = value = 0
    for left, right in pairwise(sorted(knots)):
        curvature += knots[left]
        width = right-left
        end = value + 2*half_slope*width + curvature*width**2
        assert value >= 0 and end >= 0
        if curvature > 0 and -curvature*width < half_slope < 0:
            assert curvature*value >= half_slope**2
        value = end
        half_slope += curvature*width
    assert half_slope >= 0 and curvature+knots[max(knots)] > 0


def verify():
    ctx.prec = 192
    heights = [zero.imag for zero in acb.zeta_zeros(1,36)]
    soft = shell["soft"]
    pole = soft["pole"]
    spokes = [v if u==pole else u for u,v,_,_ in shell["geo"]["edges"] if pole in (u,v)]
    assert len(spokes) == len(set(spokes)) == 18
    assert set(soft["star"]["orbit"]) <= set(spokes) and len(soft["star"]["orbit"]) == 3
    assert heights[0] > 14 and soft["point"]["study"]["offset"] > 0
    deficit_bound = arb(23)/(25*2**20)
    assert 6*deficit_bound < arb("1e-5") and 1-deficit_bound > arb(1)/2
    assert (-arb("1e-4")).exp() > arb(4)/5 and 1+18*(-arb(5)).exp() < arb(5)/4

    scale = 10**12
    for charge in (1,-4,2,-3,6):
        knots = Counter()
        ground = []
        for j,height in enumerate(heights,1):
            eigenvalues = shell["laplacian"](charge,height).eig(multiple=True)
            assert len(eigenvalues)==19 and all(z.imag.contains(0) and z.real>0 for z in eigenvalues)
            levels = [z.real for z in eigenvalues]
            if charge==2:
                lowest = min(levels,key=lambda x:x.mid())
                assert all(lowest < x for x in levels if x is not lowest)
                ground.append(lowest)
            for level in levels:
                if j<=14:
                    knots[int((scale*level.lower().fmpq()).floor())] -= 11
                else:
                    knots[int((scale*level.upper().fmpq()).ceil())] += 10
        assert sum(knots.values()) == 19*(22*10-14*11)
        verify_squared_hinges(knots)
        print("荷与已核验谱结点数",charge,len(knots))
        if charge==2:
            assert all(ground[13] < x for x in ground[:13])
            assert all(ground[13] < x for x in ground[14:35])
            assert ground[35] < ground[13]
            print("第十四枚、第15至35枚中最小值、第三十六枚的基态能量",
                  ground[13].str(13),min(ground[14:35],key=lambda x:x.mid()).str(13),
                  ground[35].str(13))


if __name__ == "__main__":
    verify()
