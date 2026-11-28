"""从两高度原站点关联计算三模激发、相对钟弦长律及各向同性质量的障碍。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

phase = run_path(str(Path(__file__).with_name("ch39-clock-kernel-geometric-phase.py")))
identity, adjoint = phase["identity"], phase["adjoint"]
geo, zero = phase["pole"]["geo"], phase["pole"]["zero"]


def inputs():
    omega = acb(-1, arb(3).sqrt())/2
    source = acb_mat(9, 3)
    rotation = phase["core"]["base"]["rotation"]()
    for k in range(3):
        site = 6
        for j in range(3):
            source[site,k] = omega**(-k*j)/arb(3).sqrt()
            site = rotation[site]
    return source


def verify():
    ctx.prec = 256
    source = inputs()
    data = list(phase["character_data"]())
    static = (phase["incidence_at"](1)-phase["incidence_at"](-1))/2
    assert zero(adjoint(source)*source-identity(3))
    overlaps = []
    for k, (basis, v, _, c) in enumerate(data):
        column = acb_mat([[source[i,k]] for i in range(9)])
        bright = adjoint(basis)*static*column
        assert zero(adjoint(bright)*bright-identity(1))
        assert zero(adjoint(v)*bright)
        overlaps.append(abs(c))
    upper = max((1+ri)/(1-rj) for i,ri in enumerate(overlaps)
                for j,rj in enumerate(overlaps) if i != j)
    assert upper < 274
    # 两种部门已有参考窗，逐项使用最小重质量与最大轻质量。
    windows = run_path(str(Path(__file__).with_name("ch39-three-arm-scale-free.py")))["WINDOWS"]
    needed = [arb(lo[2])/arb(hi[0])/upper for lo,hi in windows]
    assert needed[0] > 490 and needed[1] > arb("3.4")
    print("各向同性站源的质量倍率统一上界", upper.str(14))
    print("正源协方差所需的最小条件数下界", [x.str(12) for x in needed])

    pairs = [(acb(1), acb(1)), (acb(1), acb(-1)), (acb(0,1), acb(-4,3)/5)]
    for a,b in ((2346312,2346313), (2346313,2346314), (2346312,2346338)):
        clocks = [geo["phases"](acb.zeta_zero(n).imag) for n in (a,b)]
        pairs.append(tuple(t[724]*t[804].conjugate() for t in clocks))
    for index,(old,new) in enumerate(pairs):
        p = phase["edge_kernel"](new)
        transport = p*phase["incidence_at"](old)*source
        assert zero(transport - (old-new)*p*static*source)
        gram = adjoint(transport)*transport
        expected = acb_mat(3,3)
        for k,(_, _, _, c) in enumerate(data):
            ratio = (1-abs(c)**2)/(2*(1+(c*new).real))
            expected[k,k] = abs(old-new)**2*ratio
        assert zero(gram-expected)
        if index:
            values = [gram[k,k].real for k in range(3)]
            assert min(values)>0
            print("相位对、三个平方奇异值",index,[x.str(10) for x in values])
            if index==1:
                assert max(values)/min(values)>arb("273.7")


if __name__ == "__main__":
    verify()
