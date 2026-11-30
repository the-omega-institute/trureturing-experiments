"""第39枚、十三格盒全夹角域的标量谱隙和三项联合极小作用导数。"""
from pathlib import Path
from runpy import run_path

from flint import arb

ground = run_path(str(Path(__file__).with_name("ch39-higgs-first-ground-wave.py")))
words = ground["words"]


def verify():
    A,B = (w[3] for w in words[:2])
    a,b = A.acos(), B.acos()
    x,y = 1-A*A,1-B*B
    h = x*y
    delta = 2*arb.pi()/13
    s0 = 1-arb(8741547)/12563572
    w_max = (1-2*h).acos()
    assert 0 < w_max < b < delta/2 < a < arb.pi()/12
    # 第二、四方向任何错配及第五方向任何错配的损失都超过均匀模的损失。
    loss_u = (delta-a).cos()-A
    loss_v = B-(delta-b).cos()
    loss_w = w_max.cos()-(delta-w_max).cos()
    assert loss_v > 2*loss_u and loss_w > 2*loss_u
    assert 4*delta.sin()*a.sin() > 2*loss_u
    # 若第二、四、五方向皆为零，只需验证一维 U/U† 对的格点排序。
    scores = [max((delta*j+a).cos(),(delta*j-a).cos()) for j in range(7)]
    assert scores[1] > scores[0] and all(value < scores[0] for value in scores[2:])
    gap = 4*loss_u
    assert arb(".01191386") < gap < arb(".01191387")

    def slopes(s, moving=True):
        q = 1-2*h*s
        T = 2*((delta-a).cos() if moving else A)+2*B+q
        scalar = 4*h*(T-4)
        gauge = 8*h*(1+2*(x+y)-8*h*s)
        return T, scalar, gauge

    domain = arb(0).union(arb(1))
    t,scalar,gauge = slopes(domain)
    assert t-4 > arb(".8877") and scalar > arb(".01077") and gauge > arb(".02904")
    assert slopes(domain,False)[1] > arb(".01069")
    t0,sh,sw = slopes(s0)
    assert abs(t0-ground["certify"](13,(1,0,-1,0))[0]) < arb("1e-40")
    assert arb(".01082244744") < sh < arb(".01082244746")
    assert arb(".02945550526") < sw < arb(".02945550528")
    assert arb(".04027795270") < sh+sw < arb(".04027795273")
    theta_factor = 2*(s0*(1-s0)).sqrt()
    print("十三格全角域精确拉普拉斯间隙",gap.str(16))
    print("原角的标量、十方环、单位刚度联合导数", *(v.str(15) for v in (sh,sw,sh+sw)))
    print("原锐角的合力矩",(-theta_factor*(sh+sw)).str(15))
    print("全域两项导数下界",scalar.lower().str(14),gauge.lower().str(14))


if __name__ == "__main__":
    verify()
