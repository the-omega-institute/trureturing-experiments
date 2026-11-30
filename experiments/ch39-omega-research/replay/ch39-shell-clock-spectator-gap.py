"""第 35 个实际零点的平坦外尔伴线扭角及全部格动量奇异值。"""
from itertools import product

from flint import acb, arb, ctx

def verify():
    ctx.prec = 160
    height = acb.zeta_zero(35).imag
    theta = lambda q: (1-arb(q)/1734).acos()
    phase = height*(theta(724)-theta(244))
    step = 2*arb.pi()/13
    sincos = [[(step*j+offset).sin_cos() for j in range(13)] for offset in (arb(0), phase, -phase)]
    lowest, wilson = arb(2), arb(10)
    for k in product(range(13), repeat=4):
        pairs = [sincos[1][k[0]], *(sincos[0][i] for i in k[1:]), sincos[2][-sum(k) % 13]]
        s = [v for v,_ in pairs]
        total = sum(s)
        kinetic = sum(t*t for t in s)-total*total/5
        assert kinetic > 0
        b = arb(61)/40-sum(c for _,c in pairs)
        energy = (b*b+kinetic).sqrt()
        sigma = (2+2*b/energy).sqrt()
        lowest = lowest.min(sigma)
        wilson = wilson.min(energy)
    print("扣除平坦相位规约前的壳角", phase.str(15))
    print("伴线全格 Wilson 隙与重叠最低奇异值", wilson.str(15), lowest.str(15))
    assert arb(".07702048") < lowest < arb(".07702050")
    assert arb(".09737132") < wilson < arb(".09737134")


if __name__ == "__main__":
    verify()
