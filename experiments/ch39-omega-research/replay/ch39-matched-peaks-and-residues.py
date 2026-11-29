"""实际五窗中全部峰位与外端口留数相同的两种正内谱，检验低频电磁极化。"""
from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    root = Path(__file__).resolve().parent
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    branches = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    inputs = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    y = list(map(arb,inputs["CENTERS"][:6]))
    gain = 27830/(y[2]**2-y[1]**2)
    spring,mass = 2612342-gain*y[1]**2,arb(".02143")
    amps = [gain*v*v for v in y]
    poles = [h*h for h in (1,10,30,50,70,90,110,140,170,210,250,300)]
    signed = [Fraction(1,prod(x-v for v in poles if x!=v)) for x in poles]
    norm = sum(map(abs,signed))
    weights = [abs(v)/norm for v in signed]
    weight = [arb(v.numerator)/v.denominator for v in weights]
    assert all(sum(w*x**k for w,x in zip(signed,poles,strict=True))==0 for k in range(11))

    def tagged_root(number,flavor,label):
        t0 = acb.zeta_zero(number).imag
        lo,hi = t0-arb(".005"),t0+arb(".005")
        def residual(t):
            c,s,ls = branches(modes,t)
            react = spring/t-mass*t+amps[flavor]*t*sum(w/(t*t-x) for w,x in zip(weight,poles,strict=True))
            return react-(ls[label]-c)/s
        assert residual(lo)>0>residual(hi)
        for _ in range(90):
            mid = (lo+hi)/2
            value = residual(mid)
            if value>0:
                lo=mid
            else:
                assert value<0
                hi=mid
        return lo.union(hi)

    tags = ((11429,2,0),(11430,1,4),(11431,1,5),(11432,2,6),(11433,2,1))
    locations = [tagged_root(*tag) for tag in tags]
    coordinates = [v*v for v in locations]
    def numerator(x):
        return prod((1-x/z)**2 for z in coordinates)
    perturb = [w*(1 if v>0 else -1)*numerator(x) for w,v,x in zip(weight,signed,poles,strict=True)]
    choices = [[w+sign*dw for w,dw in zip(weight,perturb,strict=True)] for sign in (-1,1)]
    for row in choices:
        assert all(v>0 for v in row) and sum(row).contains(1)
    for z in coordinates:
        assert all(sum(dw/(z-x)**order for dw,x in zip(perturb,poles,strict=True)).contains(0)
                   for order in (1,2))

    def response(row,squared):
        return sum(w*squared/(squared+x) for w,x in zip(row,poles,strict=True))
    difference = response(choices[0],arb(9))-response(choices[1],arb(9))
    assert arb(".58")<difference<arb(".59")
    print("五个峰位",*(v.str(16) for v in locations))
    print("虚频 3 的两响应、差",*(response(row,arb(9)).str(16) for row in choices),difference.str(16))

    # 在一个先前未用的真实零点中心取无量纲实频传递 zR(z)。
    test = acb.zeta_zero(11434).imag**2
    norm_ball = arb(norm.numerator)/norm.denominator
    next_difference = abs(2*test*numerator(test)/(norm_ball*prod(test-x for x in poles)))
    assert arb("2.43648e-80")<next_difference<arb("2.43650e-80")
    print("第 11434 枚纵坐标处的无量纲实频读数差",next_difference.str(15))

    # 在误差以 b(s) 的绝对值度量时，整条相容直线的最优单次读数共用一个虚频。
    def log_derivative(v):
        return 1+2*sum(v/(v+z) for z in coordinates)-sum(v/(v+x) for x in poles)
    low,high = arb(0),arb(10)
    assert log_derivative(low)>0>log_derivative(high)
    for _ in range(90):
        middle = (low+high)/2
        value = log_derivative(middle)
        if value>0:
            low = middle
        else:
            assert value<0
            high = middle
    best = low.union(high)
    split = 2*best*numerator(-best)/(norm_ball*prod(best+x for x in poles))
    assert split>difference
    print("最大分离虚频、读数差、相对下一实频读数的倍率",best.sqrt().str(16),split.str(16),
          (split/next_difference).str(16))

    charges = [arb(16)/9]*3+[arb(4)/9]*3
    def electromagnetic(q):
        integral = arb(0)
        # w=u(1-u) 在 [0,1/2] 单调，另一半由对称性计入。
        panels = 512
        for k in range(panels):
            left,right = arb(k)/(2*panels),arb(k+1)/(2*panels)
            w = (left*(1-left)).union(right*(1-right))
            sq = q*q*w
            s = sq.nonnegative_part().sqrt()
            background = spring+mass*sq+s*(arb.pi()*s).tanh()
            # 差的闭式避免把两个几乎相等的高频响应分别向外舍入。
            delta = 2*sq*numerator(-sq)/(norm_ball*prod(sq+x for x in poles))
            low = response(choices[1],sq)
            value = sum(c*(1+a*delta/(background+a*low)).log()
                        for c,a in zip(charges,amps,strict=True))
            integral += w*value/panels
        return 27*integral/(2*arb.pi())
    value = electromagnetic(arb(6))-electromagnetic(arb(".1"))
    value += arb(0,arb("1e-10"))
    print("两尺度电磁逆耦合变化的分离",value.lower().str(13),value.upper().str(13))
    assert arb(".00769")<value<arb(".00776")


if __name__=="__main__":
    verify()
