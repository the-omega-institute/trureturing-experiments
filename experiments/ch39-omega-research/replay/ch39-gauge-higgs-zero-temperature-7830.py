"""在首7830枚真实背景及原固定壳轴上求13⁴盒完整希格斯加规范作用的前两名。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
native = run_path(str(ROOT/"ch39-two-zero-gauge-higgs-free-energy-order.py"))["native"]
spectrum = run_path(str(ROOT/"ch39-thirteen-regge-ground-clock-control.py"))
SHAPE = arb(3822025)/12563572


def gauge_and_cap(t, trig):
    a, b = [native["shell"][key] for key in ("a", "b")]
    sa, ca = (a*t).sin_cos()
    sb, cb = (b*t).sin_cos()
    x, y = sa**2, sb**2
    c5 = 1-2*SHAPE*x*y
    gauge = 8*SHAPE*x*y*(1+2*(x+y)-4*SHAPE*x*y)
    def cap(c, s):
        return max((c*v+s*u).upper() for u,v in trig)
    maximum = 2*cap(ca,abs(sa))+2*cap(cb,abs(sb))+cap(c5,(1-c5**2).nonnegative_part().sqrt())
    lower = (gauge+1-max(arb(0),maximum.upper()-4)**2).lower()
    return gauge, lower


def compare(heights, contenders, modes, kinetic_floors, gap_range, third_floor):
    assert len(heights) == 7830
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(7)]
    scores = [gauge_and_cap(t,trig) for t in heights]
    ranking = []
    for n, mode, threshold in zip(contenders,modes,kinetic_floors):
        t = heights[n-1]
        gauge = scores[n-1][0]
        k, top, kinetic_gap, _, _, _ = spectrum["evaluate"](t)
        assert k == mode
        scalar = 1-(top-4)**2
        ranking.append(gauge+scalar)
        assert kinetic_gap > arb(threshold)
        print(n, "最低动量代表、T、拉普拉斯间隙下界",k,top.str(19),kinetic_gap.str(15))
        print("每胞规范项、希格斯项、总作用",gauge.str(19),scalar.str(19),ranking[-1].str(19))
    gap = ranking[1]-ranking[0]
    assert arb(gap_range[0]) < gap < arb(gap_range[1])
    floor = min(score for n, (_,score) in enumerate(scores,1) if n not in contenders)
    assert floor > arb(third_floor) > ranking[1]
    print("前两名每胞间隔与其余7828个背景的每胞作用下界",gap.str(20),floor.str(18))


def verify():
    ctx.prec = 192
    actual = native["prior"]["certified_heights"](8000)
    compare(actual, (6342,2320), ((2,0,11,0),(3,0,10,0)), (".45262",".43328"),
            (".00028948267204417046",".00028948267204417047"), ".00048240497210489")
    control = run_path(str(ROOT/"ch39-smooth-midpoints-global-shell.py"))
    ctx.prec = 192
    smooth = [control["first_midpoint"]()]+[control["control"]["smooth"](i) for i in range(2,7831)]
    assert all(a<b for a,b in zip(smooth,smooth[1:])) and smooth[-1] < 8000 < control["control"]["smooth"](7831)
    print("平滑对照第一上升支中点", smooth[0].str(15))
    compare(smooth, (1870,424), ((0,1,0,12),(4,0,9,0)), (".44422",".44707"),
            (".00020700545115515867",".00020700545115515868"), ".00047953062767793")


if __name__ == "__main__":
    verify()
