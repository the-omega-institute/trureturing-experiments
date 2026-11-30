"""将最低414个正零点四舍五入到八分之一，验证最短弧六次滤波的整壳分类。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

here = Path(__file__).resolve().parent
sixth = run_path(str(here/"ch39-sixth-shortest-arc-readout.py"))


def small_frequencies(terms):
    steps = 4096
    angle = arb(1)/steps
    # 在每格中点直接计算差值和一阶导数，再用二阶导数的全局界包围整格。
    radius = angle/2
    second = sum(w.abs_upper()*t**2 for t,w in terms)
    assert second < arb("2.0e7")
    worst = arb(0)
    for i in range(2460):
        center = (i+arb(1)/2)*angle
        zero = arb(0)
        first = arb(0)
        for t,w in terms:
            sn,cs = (center*t).sin_cos()
            zero += w*cs
            first -= w*t*sn
        bound = abs(zero)+radius*abs(first)+radius**2*second/2
        assert bound < arb(".66")
        worst = max(worst,bound.upper())
    assert 12*(arb(1)/20).asin() < arb(2460)/steps
    print("全部小角候选中有限和由于舍入发生的最大变化上界",worst.str(12))


def verify():
    ctx.prec = 144
    data = (here/"ch39-prime-two-zero-heights.u96be").read_bytes()
    ordinates = [arb(int.from_bytes(data[i:i+12],"big"))/2**80+arb(0,arb(1)/2**81)
                 for i in range(0,414*12,12)]
    rounded = []
    for t in ordinates:
        n = (8*t+arb(1)/2).floor().unique_fmpz()
        assert n is not None and 0 < n < 8192
        rounded.append(arb(n)/8)
    terms = [(t,2*(t/384).sinc()**12) for t in rounded]
    terms.extend((t,-2*(t/384).sinc()**12) for t in ordinates)
    small_frequencies(terms)
    error = sixth["tail"](700,arb("4.1"))
    assert error+arb(".66") < 1
    # 阈值以上的十一组来自全壳证书，用整数平方弦长的获胜值逐一验证。
    cases = ((3,12),(5,8),(7,32),(9,8),(11,8),(13,12),(15,8),(17,12),(19,32),(23,32),(41,72))
    for u,d in cases:
        f = 12*((arb(d)/(3*u*u)).sqrt()/2).asin()
        response = sixth["window"]["nonprime"](f)-sixth["sum_zeros"](f,rounded)
        if u==17:
            assert 1<response<2
            print("八分之一高度的十九点壳读数",response.str(15))
        else:
            assert response < 1 or response > 2
    print("每个高度至多十三位整数，正高度数",len(rounded))


if __name__=="__main__":
    verify()
