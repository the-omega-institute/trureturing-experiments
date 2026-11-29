"""从同一对弧法向钟计算五步方环作用与希格斯动能的共同质量误差。"""

from flint import acb, arb, ctx


def verify():
    ctx.prec = 256
    cosine2 = arb(8741547)/12563572
    angle = [(1-arb(d)/1734).acos()-(1-arb(244)/1734).acos() for d in (724,804)]
    lows, highs, costs = {}, {}, []
    for index in range(35,59):
        height = acb.zeta_zero(index).imag
        a,b = [(height*delta).sin()**2 for delta in angle]
        e = a*b*(1-cosine2)
        action = 8*e*(1+2*(a+b)-4*e)
        derivative = 8*(1+2*(a+b)-8*e)
        assert action > 0 and derivative > 0
        lower = 4*e/(a+b+((a-b)*(a-b)+4*a*b*cosine2).sqrt())
        trial = 4*(1-(1-min(a,b)*(1-cosine2)).sqrt())+4*e
        assert 0 < lower < trial and trial.is_finite()
        costs.append(action)
        lows[index], highs[index] = lower, trial
    assert all(arb("0.0000016293") < act < arb("6.26927") for act in costs)
    assert all(x > arb("0.000026948") for x in lows.values())
    assert lows[57] > arb("0.27836713") and highs[43] < arb("0.000061310")
    assert (lows[57]-highs[43])/2 > arb("0.13915290")
    print("第57枚希格斯带底下界", lows[57].str(14), "第43枚试探上界", highs[43].str(14))
    print("任何共同质量反项的最坏误差大于 0.13915290 个跃迁平方质量单位")


if __name__ == "__main__":
    verify()
