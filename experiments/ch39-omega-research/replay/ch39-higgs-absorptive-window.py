"""实际零点标定后，夸克塔二粒子割与三处欧氏读数的下界。"""
from flint import arb, ctx


def verify():
    ctx.prec = 160
    p0 = arb("5e16")
    mass = arb("8.19e15")
    coupling = arb("33.0441")
    phase_space = (1-4*(mass/p0)**2)**(arb(3)/2)
    strength = 6*coupling**2*phase_space/(16*arb.pi())
    assert strength > arb("109.92")
    # r[(r+1)^−1−2(r+2)^−1+(r+3)^−1] 在 [1,4] 的积分。
    moment = -(arb(5)/2).log()+4*arb(2).log()-3*(arb(7)/4).log()
    assert strength*moment/arb.pi() > arb("6.208")
    print("两部门夸克塔的一圈吸收部除以 s 在整个类时窗大于 109.92。")
    print("同一谱窗对三点欧氏二差除以 p0² 的贡献大于 6.208。")


if __name__ == "__main__":
    verify()
