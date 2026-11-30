"""检验凝聚基态配对动量的全盒平均界和各边长的解析常数。"""
from flint import arb, ctx


def shape_derivative(overlap):
    p = (1+overlap)/2
    return 3*(30*p-20*arb(3).sqrt()*(1-p))


def discrete_bound(n):
    step = arb.pi()/n
    largest = (n-1)//3
    return arb(1)/2-(largest*step).sin()*step.sin()


def verify():
    ctx.prec = 128
    for n in (2, 3, 5, 6, 13):
        lower = discrete_bound(n)
        assert shape_derivative(lower) > 0
        print("每边格数、第一链平均实部下界与形状导数下界", n,
              lower.str(14), shape_derivative(lower).str(14))
    general = arb(1)/2-arb(3).sqrt()/2*(arb.pi()/7).sin()
    threshold = 7-4*arb(3).sqrt()
    assert general > threshold and shape_derivative(general) > 0
    assert discrete_bound(13) > arb(".30304") and shape_derivative(discrete_bound(13)) > arb("22.42238")
    print("适用于每边至少七格的统一下界、负载驻点的实部",general.str(14),threshold.str(14))


if __name__ == "__main__":
    verify()
