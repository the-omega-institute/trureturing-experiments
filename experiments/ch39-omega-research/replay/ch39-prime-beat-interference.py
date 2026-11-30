"""用 27 与 41 的三个相干强度判定全窗交点，并逐对检验丢失一个强度时的反例。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

decade = run_path(str(Path(__file__).with_name("ch39-charged-unification-decade.py")))
charged = decade["charged"]


def check_reflection(model):
    sites = model["sites"]
    permutation = [sites.index((y,x,z)) for x,y,z in sites]
    edges = {(i,j):d for i,j,d,_ in model["edges"]}
    pole = (17,17,17)
    clocks = 0
    for (i,j),d in edges.items():
        a,b = permutation[i],permutation[j]
        assert edges[min(a,b),max(a,b)] == d
        assert sum(sites[i]) == sum(sites[a])
        assert model["dot"](pole,sites[i]) == model["dot"](pole,sites[a])
        assert model["dot"](sites[i],sites[j]) == model["dot"](sites[a],sites[b])
        assert model["det"](pole,sites[i],sites[j]) == -model["det"](pole,sites[a],sites[b])
        if d in (724,804):
            assert i < 6 <= j < 9 and a < 6 <= b < 9
            clocks += 1
    assert clocks == 12 and len(edges) == 135


def verify():
    model, _, _ = decade["equal"]["shell"]()
    check_reflection(model)
    reference = charged["spectra"](model,35)
    phases = model["phases"](acb.zeta_zero(36).imag)
    a,b = phases[724],phases[804]
    z,w = a**8*b.conjugate()**7, a**9*b.conjugate()**8
    assert (z.imag*w.imag) > arb(".3")
    cases = (
        ("第36枚实际目标", z, w),
        ("反射27", z.conjugate(), w),
        ("反射41", z, w.conjugate()),
        ("以41为轴反射27", w**2*z.conjugate(), w),
        ("以27为轴反射41", z, z**2*w.conjugate()),
    )
    for index,(label,x,y) in enumerate(cases):
        # 字符行列式为 −1。实轴反射保留相应参考强度，以另一信号为轴的反射保留交叉强度。
        target = {724:x**8*y.conjugate()**7, 804:x**9*y.conjugate()**8}
        spectra = charged["phase_spectra"](model,target)
        tables = [r+12*t for r,t in zip(reference,spectra,strict=True)]
        known = None
        if index == 0:
            known = decade["branches"]["root_box"](tables,"-.4309725","28.6365238",117)
            assert arb("-.45") < known[0] < arb("-.40")
            assert arb("1e15") < 1000*known[1].exp() < arb("1e16")
        _, inside = decade["classify"](tables,known)
        assert bool(inside) == (index == 0)
        print(label,"整个高能矩形的根数",int(bool(inside)),flush=True)
    print("交换前两坐标保持所有弧及十二条钟弧的外向内方向，三项强度的各两项均有反例。")


if __name__ == "__main__":
    verify()
