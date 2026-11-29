"""在 11431 的既有三线校准上，将四次响应的有限动量壳放回 GeV 标尺。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb


shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def verify():
    stiffness, scale, radius = shell["verify"]()
    height = acb.zeta_zero(11431).imag
    boundary = shell["boundary_sites"]()
    maps = {}
    masses = {}
    interior = [j for j in range(19) if j not in boundary]
    for q in (1,4,-2):
        lap = shell["laplacian"](q,height)
        roots = shell["high_squares"](lap,boundary)
        factor = 1/stiffness if q == 1 else stiffness
        maps[q] = acb_mat([[lap[j,k] for k in range(19)] for j in interior])*factor.sqrt()*scale/radius
        masses[q] = (max(roots)*factor).sqrt()*scale/radius
    for q in (4,-2):
        # 行空间为 (十九个左场，十六个右伴侣)，列空间为 (十九个右场，十六个左伴侣)。
        bare = acb_mat(35,35)
        for j in range(16):
            for k in range(19):
                bare[k,19+j] = maps[1][j,k].conjugate()
                bare[19+j,k] = maps[q][j,k]
        normalized = bare/arb("8.19e15")
        margin = acb_mat(35,35)
        for j in range(35):
            margin[j,j] = 1
        margin -= normalized*normalized.conjugate().transpose()
        # 逐一验证顺序主子式严格为正，覆盖完整的三十五个质量方向，包括简并零模。
        for size in range(1,36):
            leading = acb_mat([[margin[j,k] for k in range(size)] for j in range(size)])
            assert leading.det().real > 0
    maximum = max(masses.values())
    assert maximum < arb("8.19e15")
    assert arb("1e13") < arb("2.5e16") and 3*maximum < arb("2.5e16") and arb("5e16") < arb("1e17")
    c1, c2 = arb(1053)/5000, arb(40704)/83521
    lower = 6*arb("33.0441")**4/19*(c1+c2)/2-9*(arb(".8659")**4+arb(".01410")**4)
    w = arb(".63811")**2/2
    z = w+3*arb(".467453")**2/10
    portals = 72+6*w**2+3*z**2
    remaining = (lower-portals/4)*arb(2).log()/(8*arb.pi()**2)
    assert remaining > arb("1153.25")
    print("最重夸克裸质量 GeV", maximum.str(12), "十八重双重态和净弱矢量后的壳响应下端", remaining.lower().str(10))


if __name__ == "__main__":
    verify()
