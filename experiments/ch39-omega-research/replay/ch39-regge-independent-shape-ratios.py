"""以两对等铰链阶数四球的精确行列式求任意共同正壳谱的锐权比界。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

root = Path(__file__).resolve().parent
large = run_path(str(root/"ch39-native-regge-scaling-shell-force.py"))
small = large["previous"]


def verify():
    ctx.prec = 256
    p28, r28, w28 = large["geometry"]()
    p24, r24 = small["p"], small["r"]
    w24 = p24*r24.derivative()-p24.derivative()*r24
    numerator, denominator = w24*p28*r28, w28*p24*r24
    change = numerator.derivative()*denominator-numerator*denominator.derivative()
    coeffs = change.coeffs()
    assert all(v>0 for v in coeffs[:42]) and all(v<0 for v in coeffs[42:])
    assert len(coeffs)>42 and all(c>0 for c in denominator.coeffs())
    assert numerator[0]<0 and numerator.degree()==denominator.degree()
    assert 6*numerator.leading_coefficient()==7*denominator.leading_coefficient()
    evaluate = small["evaluate"]
    def ratio(x):
        a = (evaluate(p24-r24,x)/evaluate(r24,x)).log1p()
        b = (evaluate(p28-r28,x)/evaluate(r28,x)).log1p()
        return a/b
    def derivative_ratio(x):
        return evaluate(numerator,x)/evaluate(denominator,x)
    lo,hi = arb(0),arb(2)
    assert derivative_ratio(lo)<ratio(lo) and derivative_ratio(hi)>ratio(hi)
    for _ in range(96):
        mid = (lo+hi)/2
        value = derivative_ratio(mid)-ratio(mid)
        assert not value.contains(0)
        if value>0:
            hi=mid
        else:
            lo=mid
    critical = lo.union(hi)
    minimum, maximum = ratio(arb(0)), ratio(critical)
    assert arb(".9437085504628")<minimum<arb(".9437085504629")<arb(7)/6
    assert arb("1.3817722565781")<maximum<arb("1.3817722565782")
    assert arb("1.00387262638")<critical<arb("1.00387262639")
    source = small["sibling"]
    native_min = min((v.lower()/(1+source["beta"]*(v.lower()+10))).lower()
                     for v in source["gauge"]["xs"])
    assert native_min>arb("1.60")>critical and arb(9000)>native_min
    at_native_bound = ratio(arb("1.60"))
    assert at_native_bound<arb("1.37")
    print("导数商转向多项式次数、正负系数个数",change.degree(),42,len(coeffs)-42)
    print("锐下界、唯一极大位置、锐上界",minimum.str(19),critical.str(19),maximum.str(19))
    print("第 35 枚参考塔 s≥1 时的额外上界",at_native_bound.str(18))


if __name__ == "__main__":
    verify()
