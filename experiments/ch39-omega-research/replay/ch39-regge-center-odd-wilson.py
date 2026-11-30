"""五链 Wilson 环的中心不可辨识性、奇周期最短绕圈和实际零点铰链读数。"""
from pathlib import Path
from runpy import run_path
from flint import acb, acb_mat, arb, ctx

here = Path(__file__).resolve().parent
hinge = run_path(str(here/"ch39-regge-prime-clock-smooth-midpoints.py"))
shell = hinge["native"]


def chebyshev(x,n):
    a,b = arb(1),x
    for _ in range(1,n):
        a,b = b,2*x*b-a
    return b


def verify():
    ctx.prec = 192
    a,b = shell["a"],shell["b"]
    s0 = 1-arb(8741547)/12563572
    t = acb.zeta_zero(11366).imag
    alpha, beta = a*t, b*t
    x = alpha.cos()
    X = acb_mat([[0,1],[1,0]])
    Y = acb_mat([[0,-1j],[1j,0]])
    unit = acb_mat([[1,0],[0,1]])
    adj = lambda v:v.transpose().conjugate()
    def half(v):
        val = v.trace()/2
        assert val.imag.contains(0)
        return val.real

    def values(angle, other):
        u = angle.cos()*unit+acb(0,angle.sin())*X
        v = other.cos()*unit+acb(0,other.sin())*((1-s0).sqrt()*X+s0.sqrt()*Y)
        k = u*v*adj(u)*adj(v)
        return (half(k), half(u*k*adj(u)*adj(k)), half(u**13),
                half(u**12*v*u*adj(v)))

    first = values(alpha,beta)
    paired = values(alpha+arb.pi(),beta)
    assert all(abs(first[i]-paired[i])<arb("1e-42") for i in (0,1))
    assert all(abs(first[i]+paired[i])<arb("1e-42") for i in (2,3))
    E = (1-first[0])/2
    absolute = (1-(E+(1-first[1])/(8*E))).sqrt()
    assert abs(absolute-abs(x))<arb("1e-42")
    assert abs(first[2]-chebyshev(absolute,13))<arb("1e-42") and first[2]>arb(".8054")
    assert hinge["load_slope"](x)>arb(".0167") and hinge["load_slope"](-x)<arb("-13.93")
    # 通用的 N+2 极端情况，两项各由有限 Chebyshev 公式核验。
    root = 3*arb.pi()/26
    example = values(root,beta)
    assert abs(example[2]) < arb("1e-45") and abs(example[3])>arb(".01")
    print("11366 两个局部环、十三步与十五步回路", *(v.str(13) for v in first))
    print("原铰链导数与中心翻转值",hinge["load_slope"](x).str(14),hinge["load_slope"](-x).str(14))
    print("十三步盲点的十五步半迹",example[3].str(12))
    t2 = acb.zeta_zero(42344).imag
    def dist(v):
        return abs(v-(v+arb(1)/2).floor())
    d1 = dist((t2-t)*a/(2*arb.pi())-arb(1)/2)
    d2 = dist((t2-t)*b/(2*arb.pi()))
    second = values(t2*a,t2*b)
    assert d1<arb(".00235") and d2<arb(".00051")
    assert hinge["load_slope"]((t2*a).cos()) < -12
    print("42344 距翻转原双钟的周数、铰链导数",d1.str(12),d2.str(12),
          hinge["load_slope"]((t2*a).cos()).str(14))
    print("两枚实际高度的局部环差",*(abs(first[i]-second[i]).str(10) for i in (0,1)))


if __name__ == "__main__":
    verify()
