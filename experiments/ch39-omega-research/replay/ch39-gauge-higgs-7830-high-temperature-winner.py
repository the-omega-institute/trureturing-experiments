"""十三格上首7830个原高度及平滑高度在全部 T≥60 的规范加希格斯自由能赢家。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

root = Path(__file__).resolve().parent
cold = run_path(str(root/"ch39-gauge-higgs-zero-temperature-7830.py"))
walk = run_path(str(root/"ch39-joint-torque-return-resolvent.py"))


def radial_cost():
    temp = arb(60)
    z = arb.pi().sqrt()/(4*temp.sqrt())
    assert 10*z<1
    spectrum = walk["adjacency_spectrum"]()
    third_moment = sum(m*z*x/(1-z*x)**2 for x,m in spectrum)/13**4
    # 两步均为反向回退；四步的270个闭走中190个循环约化为空。
    fourth = sum(m*x**4 for x,m in spectrum)/13**4
    assert (fourth-270).contains(0) and 270-8*10==190
    word_count = third_moment-20*z*z-760*z**4
    perturbation = temp*arb(6)/5*arb(".000031")**2*word_count
    # 两个独立钟对的交叉项因第一、三方向对换严格为零。
    trig = [(2*arb.pi()*j/13).sin_cos() for j in range(13)]
    moment = arb(0)
    for k in product(range(13),repeat=4):
        a,b,c,d = [trig[j] for j in k]
        eig = 2*(a[1]+b[1]+c[1]+d[1]+trig[(-sum(k))%13][1])
        derivative = -2*(a[0]-c[0])
        second = -2*(a[1]+c[1])
        den = 1-z*eig
        ratio = z*derivative/den
        moment += -z*second/den-ratio*ratio
    winding = temp*2*(arb.pi()/13)**2*moment/(13**4)
    total = (winding.sqrt()+perturbation.sqrt())**2
    assert total<arb("6.15e-10"),(winding,perturbation,total)
    print("T≥60 扭曲、近中心平方速度与标量配分总代价上界",
          *(x.upper().str(14) for x in (winding,perturbation,total)))
    return total


def rank(heights,candidate,small,expense):
    shape = cold["SHAPE"]
    a,b = [cold["native"]["shell"][i] for i in ("a","b")]
    assert len(heights)==7830
    gauge = []
    for t in heights:
        x,y = (a*t).sin()**2,(b*t).sin()**2
        gauge.append(8*shape*x*y*(1+2*(x+y)-4*shape*x*y))
    order = sorted(range(7830),key=lambda j:float(gauge[j].mid()))
    first,second = order[:2]
    assert (first+1,second+1)==(candidate,527)
    assert all(gauge[second]<gauge[j] for j in order[2:])
    gap = gauge[second]-gauge[first]
    assert gap>expense
    t = heights[first]
    cos_small = ((a,b)[small]*t).cos()
    assert cos_small<0 and (-cos_small).acos()<arb(".000031")
    print("首名、规范次名及其两项规范作用、间隔、联合全窗余量",
          candidate,527,*(x.str(15) for x in (gauge[first],gauge[second],gap,gap-expense)))


def verify():
    ctx.prec = 192
    expense = radial_cost()
    source = cold["native"]["prior"]
    rank(source["certified_heights"](8000),5260,1,expense)
    control = run_path(str(root/"ch39-smooth-midpoints-global-shell.py"))
    ctx.prec = 192
    midpoints = [control["first_midpoint"]()]+[control["control"]["smooth"](n) for n in range(2,7831)]
    rank(midpoints,3824,0,expense)


if __name__=="__main__":
    verify()
