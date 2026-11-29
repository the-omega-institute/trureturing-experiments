"""有磁真空中的复合态三步跃迁与三个字符低带的有理余量。"""
from fractions import Fraction as Q


def verify():
    # 以电能系数为单位，磁项的总范数和物质跃迁的上限独立。
    magnetic = Q(1,1000)
    tau = Q(1,10**6)
    gap = Q(4,3)
    bare = 1/gap
    dressed = 1/(gap-2*magnetic)
    # 真空选相后的向量差至多 sqrt(2) W/(gap-W)。
    assert 2*gap**2 < Q(9,4)*(gap-magnetic)**2
    change = 27*(dressed**2-bare**2+3*magnetic/gap*bare**2)
    assert change < Q(2,25)
    third = Q(27,8)
    expanded = 54*dressed**3*139**2*tau/(1-139*dressed*tau)
    outside = Q(64**2,10)*tau**2
    assert 18*(third+change) < 63
    assert expanded < Q(443,1000)
    assert expanded+outside+Q(57,20)*(1+54*dressed**2*tau**2) < third-change
    assert 54*dressed*tau + 54*139*dressed**2*tau**2 < Q(1,1000)
    print("总磁项范数 ≤ J_E/1000，0 < τ ≤ J_E/10⁶ 时，三字符低带与第四能级的距离大于 5.7 τ³/J_E²。")


if __name__ == "__main__":
    verify()
