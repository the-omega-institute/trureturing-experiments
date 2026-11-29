"""全连续零点带上，三色固定轻核与同一点全色群单态的相对位置。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

local = run_path(str(Path(__file__).with_name("ch39-unmarked-site-chord-response.py")))


def verify():
    ctx.prec = 128
    left,right = [acb.zeta_zero(n).imag for n in (2346312,2346344)]
    leaves = 0

    def certify(index, panels):
        nonlocal leaves
        h = left+(right-left)*(2*index+1)/(2*panels)
        h += arb(0,((right-left)/(2*panels)).upper())
        try:
            a,b = [local["light_basis"](h,q)[1] for q in (-9,4)]
            squared = [abs(sum(a[i,k].conjugate()*b[i,k] for i in range(19)))**2
                       for k in range(3)]
            bounded = all(v < arb(".996") for v in squared)
        except (ValueError,ZeroDivisionError):
            bounded = False
        if bounded:
            leaves += 1
            return
        assert panels < 2**19, (index,panels)
        certify(2*index,2*panels)
        certify(2*index+1,2*panels)

    def certify_frame(index, panels):
        center = left+(right-left)*(2*index+1)/(2*panels)
        radius = ((right-left)/(2*panels)).upper()
        margin = arb(".01")+arb("6.5")*radius
        frames = [local["light_basis"](center,q)[1] for q in (-9,4,5)]
        for k in range(3):
            columns = acb_mat([[frame[i,k] for frame in frames] for i in range(19)])
            gram = columns.conjugate().transpose()*columns
            for j in range(3):
                gram[j,j] -= margin**2
            if any(not (acb_mat([[gram[i,j] for j in range(size)]
                                 for i in range(size)]).det().real > 0) for size in (1,2,3)):
                assert panels < 2**17
                return certify_frame(2*index,2*panels)+certify_frame(2*index+1,2*panels)
        return 1

    assert arb(3).sqrt()*arb("11.2")/3 < arb("6.5")
    for index in range(1024):
        certify(index,1024)
    direct_sum_panels = sum(certify_frame(i,1024) for i in range(1024))
    print("合并三个轻核的直接和在",direct_sum_panels,"个连续小区间上最小奇异值均大于 0.01")
    print("连续高度子区间",leaves,"任意三色轻态的裸全局色单态投影概率小于 0.998。")


if __name__ == "__main__":
    verify()
