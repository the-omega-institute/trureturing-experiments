"""冻结六味结点负载相对于公共质量弹簧背景的欧氏 Wilson 相位响应。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb


def identity(n):
    return acb_mat([[int(i==j) for j in range(n)] for i in range(n)])


def verify():
    root = Path(__file__).resolve().parent
    geo = run_path(str(root/"ch39-arc-relative-determinant.py"))
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    y = list(map(arb,physical["CENTERS"][:6]))
    gain_sq = arb(27830)/(y[2]**2-y[1]**2)
    spring = arb(2612342)-gain_sq*y[1]**2
    mass = arb(".02143")
    length = 2*arb.pi()+geo["theta"](244)-geo["theta"](804)
    peak = 16/(arb(2).exp()*length**2*spring**2)
    prefactor = 96*gain_sq*sum(x*x for x in y)/(spring*(1-peak)**3)
    cap = prefactor*peak**2
    integrated = prefactor*16/spring**4 * 6/(2*length)**4
    assert peak < arb("9.383e-15") and cap < arb("9.006e-29")
    assert integrated < arb("1.153e-28")
    print("全频六味二阶响应与对数频率积分的绝对上界",cap.str(14),integrated.str(14))

    s = arb(".5")
    prop = acb_mat(36,36)
    embed = acb_mat(36,9)
    forward = [acb_mat(3,6) for _ in range(3)]
    backward = [acb_mat(6,3) for _ in range(3)]
    denom = 2/((1+(-2*arb.pi()*s).exp())*arb(18).sqrt())
    for i in range(6):
        for j in range(3):
            d = sum((x-y)**2 for x,y in zip(geo["sites"][i],geo["sites"][6+j],strict=True))
            ell = geo["theta"](d)
            berry = geo["unit"](i,6+j)
            short = (-s*ell).exp()*berry
            long = -(-s*(2*arb.pi()-ell)).exp()*berry.conjugate()
            e = 3*i+j
            prop[18+e,e],prop[e,18+e] = short,long
            embed[e,i],embed[18+e,6+j] = 1/arb(3).sqrt(),1/arb(6).sqrt()
            charge = int((i,j)==(0,0))
            for k in range(3):
                forward[k][j,i] = -denom*short*acb(0,charge)**k
                backward[k][i,j] = -denom*long*acb(0,-charge)**k

    i36 = identity(36)
    nodal = embed.transpose()*(i36-prop)*(i36+prop).inv()*embed
    product0 = forward[0]*backward[0]
    first = forward[1]*backward[0] + forward[0]*backward[1]
    second = forward[2]*backward[0]+2*forward[1]*backward[1]+forward[0]*backward[2]
    base = spring/s+mass*s
    curvatures = []
    for load in (base,base+gain_sq*y[2]**2*s/(s*s+1)):
        a = load+(arb.pi()*s).tanh()
        reduced = a**2*identity(3)-product0
        assert (nodal+load*identity(9)).det().overlaps(a**3*reduced.det())
        inv = reduced.inv()
        derivative = inv*second+(inv*first)**2
        curvatures.append(-sum(derivative[i,i] for i in range(3)).real)
    top_shift = curvatures[1]-curvatures[0]
    assert arb("-1.850e-32") < top_shift < arb("-1.849e-32")
    print("s=1/2 顶味、外站0至内站6相位的曲率差",top_shift.str(14))


if __name__ == "__main__":
    verify()
