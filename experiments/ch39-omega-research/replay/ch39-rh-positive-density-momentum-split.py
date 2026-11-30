"""在两钟相位各自变化的邻域，认证原希格斯与重叠费米子的不同最低动量。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


cross = run_path(str(Path(__file__).with_name("ch39-overlap-10995-intermediate-momentum.py")))


def verify():
    ctx.prec = 192
    center = arb(1072217)/100
    radius = arb(1)/10**6
    higgs, peak, scalar_gap, *_ = cross["source"]["ground"]["evaluate"](center)
    assert higgs == cross["left"]
    # 真标量跃迁峰至多移动 8r；返回的 gap 是协变拉普拉斯的隙，归一化大一倍。
    assert peak-8*radius > 4 and scalar_gap-32*radius > arb(".0042")
    fermion = cross["middle"]
    high, other = cross["scan"](center, arb(0), {fermion}, arb(".1459"))
    # 所有纤维的 Wilson 谱在中心离零 > .009，证书由 scan 逐个验算。
    kernel_move = 16*radius
    assert arb(".009")-kernel_move > arb(".008")
    sign_move = kernel_move/arb(".008")
    assert other-high-2*sign_move > arb(".0034")
    # 两个中心作同时相位反号后等谱。仅须一只钟两中心相距超过 2r。
    phase = center*cross["higgs"]["regge"]["native"]["a"]
    assert abs(phase.sin()) > radius
    density = 2*(radius/arb.pi())**2
    assert density > arb("2.0264e-13")
    print("模13最低动量代表", higgs, fermion)
    print("邻域内拉普拉斯隙、费米奇异值间隔、两盒密度分别大于",
          (scalar_gap-32*radius).lower().str(11), (other-high-2*sign_move).lower().str(11),
          density.lower().str(12))


if __name__ == "__main__":
    verify()
