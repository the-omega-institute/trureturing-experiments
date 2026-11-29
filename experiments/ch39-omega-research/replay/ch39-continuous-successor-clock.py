"""全部实际零点上，连续相位读出预报下一枚三辐边钟的最小最大角误差。"""
from flint import acb, arb, ctx


def verify():
    ctx.prec = 80
    pi = arb.pi()
    step = arb("6.8")
    cutoff = arb(5000)
    count = int(cutoff.zeta_nzeros().unique_fmpz())
    # 把跨过低段右端点的最后一个间距也包括在内。
    heights = [z.imag for z in acb.zeta_zeros(1, count+1)]
    assert heights[-2] < cutoff < heights[-1]
    gaps = [b-a for a, b in zip(heights, heights[1:])]
    assert all(0 < g < step for g in gaps[1:])
    assert arb("6.88731449") < gaps[0] < arb("6.88731450")
    # HSW 式 (5.6) 的中心化计数误差，小于 3.525。
    small_error = arb("2.5167") + 1 + 1/(50*arb(1).exp())
    assert small_error < arb("3.525")
    assert step*(cutoff/(2*pi)).log()/(2*pi) > 2*small_error
    # 百万高度以上采用 HSW 表一所引 Trudgian 的 N(T) 界。
    x = arb(10**6).log()
    log_two = arb(2).log()
    error = arb(".112") * (x + log_two) + arb(".278")*(x + log_two).log() + arb("3.385")
    margin = step*(x-(2*pi).log())/(2*pi) - 2*error
    derivative = step/(2*pi) - 2*(arb(".112") + arb(".278")/(x + log_two))
    assert margin > 1 and derivative > 0
    omega = (1-arb(804)/1734).acos() - (1-arb(724)/1734).acos()
    angle = omega*gaps[0]/2
    assert 0 < 2*angle < pi
    assert arb(".19173114") < angle < arb(".19173116")
    assert arb("10.98538") < 180*angle/pi < arb("10.98540")
    print("低段起点数、首间距、其余低段间距上界", count, gaps[0].str(15),
          max(v.upper() for v in gaps[1:]).str(12))
    print("高段起点的计数余量、关于对数高度的全段导数下界",
          margin.str(12), derivative.str(12))
    print("连续预报最小最大角误差（弧度、度）", angle.str(15), (180*angle/pi).str(15))


if __name__ == "__main__":
    verify()
