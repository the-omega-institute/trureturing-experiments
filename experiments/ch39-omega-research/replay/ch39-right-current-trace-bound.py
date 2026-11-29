"""任意秩右手带电顶角的一圈下降预算及四倍尺度时的弱双重态数下界。"""
from flint import acb, arb, ctx


def verify():
    ctx.prec = 192
    scale = arb(4)
    rho = scale**2
    max_difference = (1-1/rho)*(-rho.log()/(rho-1)).exp()
    prefactor = arb(134)/(222*arb.pi())
    quadratic = prefactor*scale.log()
    linear = prefactor*3*arb.pi()/16*max_difference
    print("平方强度、迹范数的系数",quadratic.str(16),linear.str(16))
    min_gap, ct_gap = arb(".09698"), arb("3.65993")
    for refs in (1,2):
        b = refs*linear
        singular = 2*min_gap/(b+(b*b+4*quadratic*min_gap).sqrt())
        copies = ct_gap/(quadratic+b)
        assert singular>(arb(".46014") if refs==1 else arb(".35716"))
        floor = 10 if refs==1 else 8
        assert floor<copies<floor+1
        print("单或双侧、秩一所需奇异值、粲顶所需双重态数比值",refs,singular.str(15),copies.str(14))

    # 直接复算两个不同质量的指定谱对。
    x,y = arb(".9947154782829826"), arb(".5")
    zl,zh = arb(".25"),arb(4)
    def kernel(u,analytic):
        a = (1-u)*x*x+u*y*y
        w = u*(1-u)
        return x*y*((1+w*zl/a).log(analytic=analytic)/zl-(1+w*zh/a).log(analytic=analytic)/zh)
    moment = acb.integral(kernel,0,1,abs_tol=arb("1e-26"),rel_tol=arb("1e-26"))
    assert moment.imag.contains(0) and 0<moment.real<arb.pi()/16*max_difference
    gap = prefactor*3*arb(".2")*moment.real
    assert arb(".005472")<gap<arb(".005479")
    print("顶底指定异谱对 ±0.1 右手流的三线差",gap.str(15))


if __name__=="__main__":
    verify()
