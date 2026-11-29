"""两个基本三角 Wilson 项组成的局域精度与有限微态混合。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb

two = run_path(str(Path(__file__).with_name("ch39-two-loop-color-selection.py")))
thermal = two["thermal"]


def verify():
    two["verify"]()
    reference, leaves, depth = thermal["cover"]["certified_cells"]()
    profiles, routing = thermal["cover"]["group_backgrounds"](reference,leaves,depth)
    eps = arb(1)/10**8
    for profile in profiles:
        mass = int(profile.sum())*thermal["cover"]["bin_width"]+thermal["cover"]["heavy_budget"]
        assert arb(mass)/thermal["cover"]["P"]**2 < 1-eps
    splits = 16
    states = len(leaves)*splits**2
    guard = 1 + (arb(53)/50-1)*splits
    good, bad = [], []
    for d in sorted({d for d,*_ in leaves}):
        fine_depth = d+4
        centers = thermal["rational_centers"](fine_depth)
        assert len(centers) == 2**d*splits
        width = arb(22)/(7*len(centers))
        error = (arb(2)**-21+arb(2)**-31)/width
        good.append(2*(1+error)**2)
        ratio = (arb(3141)/1000)*7/22
        bad.append((ratio*(guard-guard**3*width**2/24)-error)**2)
        # 在四个实际壳站的两条基本三角上，|z-v|² 只含单次绕行与常数。
        x,y = Fraction(3,5),Fraction(4,5)
        a,b = centers[0]
        assert (x-a)**2+(y-b)**2 == 1+a*a+b*b-2*(x*a+y*b)
    assert states==26010112 and len(profiles)==227 and routing
    gibbs = states*(-24*(min(bad)-max(good))).exp()
    gaussian = states*((1+max(good))/(1+min(bad)))**96
    assert gibbs < arb("4.77e-12") < eps
    assert gaussian < arb("8.79e-13") < eps
    print("基本三角作用的微态数、好态能量上界、错态能量下界",
          states,max(good).str(12),min(bad).str(12))
    print("逆温 24 与 96 个复高斯自由度各自的错态概率上界",
          gibbs.str(12),gaussian.str(12))


if __name__=="__main__":
    verify()
