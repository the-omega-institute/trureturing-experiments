"""有质量五链物质的规范极化在不同体积与边界下的解析条带误差。"""

from flint import arb, ctx


def verify():
    ctx.prec = 192
    half_width = arb(1)/4096
    mass_floor = arb(".00000252017")
    denominator = mass_floor-8*(half_width.cosh()-1)-2*((4*half_width).cosh()-1)
    assert denominator > arb(".0000013")
    # 对实外部波矢，分子中两个共轭因子各自按解析延拓估计。
    c1, c5 = half_width.cosh(),(4*half_width).cosh()
    analytic_bound = 2*((2*c1+4*c5)/denominator
                        +2*(2*c1+2*c5)**2/denominator**2)
    length = 2**19
    # j=1,...,4 时，D(2+D) >= 32 / N²。
    tail = 1/((length*half_width).exp()-1)
    four_dimensional = sum(arb(c)*(2*tail)**j for j,c in enumerate((1,4,6,4,1)) if j)
    error = 323132*analytic_bound*four_dimensional*length**2/32
    assert error < arb("1e-23")
    coefficient = 1/(24*arb.pi()**2*arb(5).sqrt())
    print("解析条带上的分母下界、每个边界的归一格和误差上界、红外对数系数",
          denominator.str(13),error.str(13),coefficient.str(14))


if __name__ == "__main__":
    verify()
