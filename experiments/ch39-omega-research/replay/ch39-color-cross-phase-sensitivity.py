"""以共同九站 Schur 补直接控制整个平滑跨壳响应的相位灵敏度。"""
from pathlib import Path
from runpy import run_path

from flint import arb

cover = run_path(str(Path(__file__).with_name("ch39-full-phase-color-cover.py")))


def verify():
    cover["certify_reductions"]()
    minimum = arb(1)/16
    speed = arb(8).sqrt()
    high_error = arb(24)/160000
    relative_unit = arb("4.44212")/arb("4.44204")-1
    remainder = high_error*(2+speed/(4*minimum))
    lipschitz = 9*(2*remainder+relative_unit*speed/(4*minimum))
    uniform = 18*((1+high_error).log()+(1+relative_unit).log())
    assert lipschitz < arb(".038") and uniform < arb(".00303")
    print("减法跨壳响应的全动量相位斜率、任意两相位的振幅差上界",
          lipschitz.str(12), uniform.str(12))

    for depth, bound in ((35, "6.26e-10"), (75, "5.70e-22")):
        # 归一化后的四路频率及计算表误差均至多 2^(-depth)。
        radius = arb.pi()/2*(arb("1.5")*arb.pi()+4)*arb(2)**-depth/arb(".059")
        # 深度22的抽样证书较小标定误差仅用于解码；Bernstein 只涉及频率误差。
        samples = 2**(148+2*(depth-22))
        failure = arb("5.48e-35")
        # 两端全部 160 个参考/目标层再容许各自对数舍入 2^(-depth-9)。
        error = lipschitz*radius + uniform*failure + 80*arb(2)**(-depth-9)
        assert 1872*arb(2)**(-depth-9) < arb(".015")
        assert error < arb(bound)
        print("二分深度、四路各自的样本数、单传感壳的完整响应误差",
              depth, samples, error.str(12))


if __name__ == "__main__":
    verify()
