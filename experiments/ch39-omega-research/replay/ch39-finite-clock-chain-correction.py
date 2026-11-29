"""首只原钟在有限周期链上的传播读数是否补足第39枚的体积力矩。"""

from pathlib import Path
from runpy import run_path

from flint import arb

local = run_path(str(Path(__file__).with_name("ch39-native-loop-axis-torque.py")))


def top_half_trace(angle, length):
    step = 2*arb.pi()/length
    return max((angle-step*j).cos() for j in range(length))


def verify():
    a, b, p, product, linear, _ = local["torque"](39)
    alpha, beta = a.acos(), b.acos()
    fifth_angle_bound = 2*abs(p).asin()
    assert beta < arb.pi()/13 and fifth_angle_bound < arb.pi()/13
    assert arb.pi()/13 < alpha < arb.pi()/12
    assert arb.pi()/14 < beta < 3*arb.pi()/14
    coefficient = 36*(3*local["axis"]**2+2*local["axis"]-1)
    for length in range(1, 15):
        top = top_half_trace(alpha, length)
        shift = 2*(top-a)
        assert linear+4*shift+coefficient*product < 32
        added_slope = 8*product*local["axis"]*shift
        if length <= 12:
            assert shift.contains(0)
        elif length == 13:
            assert arb(".00012058174") < added_slope < arb(".00012058176")
            print("第十三点格的传播增益与附加每胞斜率", shift.str(14), added_slope.str(14))
    cosine_phase = [(2*arb.pi()*j/14).cos() for j in range(14)]
    sine_phase = [(2*arb.pi()*j/14).sin() for j in range(14)]
    best = top_half_trace(alpha, 14)+b
    candidates = []
    for j in range(14):
        for k in range(14):
            sa, sb = sine_phase[j], sine_phase[k]
            squared = (1-a*a)*sa**2 + (1-b*b)*sb**2 + 2*p*local["axis"]*sa*sb
            upper = a*cosine_phase[j]+b*cosine_phase[k]+squared.nonnegative_part().sqrt()
            if k == 0 and j in (1, 13):
                # 第一轴本征态精确达到，数值包围只作交叉核对。
                assert (upper-best).contains(0)
            else:
                candidates.append(upper)
    gap = best-max(candidates)
    assert gap > arb(".00772470")
    assert fifth_angle_bound < arb.pi()/14
    print("第十四点格原角处两条正向钟边的次优动量差",gap.str(14))
    gain = 2*(top_half_trace(beta, 14)-b)
    assert gain > arb(".00178730")
    print("第十四点格在平行轴上还可从第二只钟取得的增益", gain.str(14))

    axis = local["axis"]
    q = p*axis
    first_gain = 2*(top_half_trace(alpha, 14)-a)
    radial = 2*a+2*b-3+first_gain
    extra = (2*radial+gain)*gain
    coefficient = linear+4*first_gain-72*product+36*(p*p+2*q*p+3*q*q)
    necessary = coefficient+extra/(p-q)**2
    difference = (p-q)**2*(32-necessary)
    assert arb("-.001724841047") < difference < arb("-.001724841045")
    assert arb("52.6690619085") < necessary < arb("52.6690619086")
    print("十四点平行减原角的每胞作用、与平行轴打平的刚度",
          difference.str(15), necessary.str(15))



if __name__ == "__main__":
    verify()
