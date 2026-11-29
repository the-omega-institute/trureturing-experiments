"""四背景差中，重标量正门户惯性数的必要下界。"""
from fractions import Fraction as Q

import sympy as sp
from flint import arb, ctx


def verify():
    # 用含奇异、不定门户的矩阵检验线性化、符号约定和行列式次数。
    A = sp.Matrix([[0,3,0],[3,0,2],[0,2,0]])
    L = sp.Matrix([[2,0],[0,1],[0,0]])
    S = sp.diag(1,-1)
    K = L*S*L.T
    T = (-A).row_join(L).col_join((-S*L.T).row_join(sp.zeros(2)))
    metric = sp.diag(1,1,1,-1,1)
    assert metric*T == T.T*metric
    lam = sp.symbols("lambda")
    pencil = lam**2*sp.eye(3)+lam*A+K
    assert sp.expand(pencil.det()-lam*T.charpoly(lam).as_expr()) == 0

    ratio = Q("8.19e15")/Q("5e16")
    limit = Q(1,32)
    retention = (1-15*ratio**2-15*ratio**4-ratio**6)/(1+ratio**2)**6
    retention += 1-(1-limit)**-3
    heavy = 24*retention*Q("33.0441")**6/19**2
    light = 36*(Q(".8659")**6+Q(".01410")**6)
    w = Q(".63811")**2/2
    z = w+3*Q(".467453")**2/10
    budget = heavy-light-6*w**3-3*z**3
    assert 2*Q("33.0441")**6/19**2 > 70
    def tail(y):
        return 1/(2*(y-limit))+limit/(4*(y-limit)**2)
    weight = (tail(1)-tail(4))/Q(3,8)
    threshold = budget/weight
    assert 32671725 < threshold < 32671726
    ctx.prec = 160
    remaining = budget-90*weight
    lower = arb(remaining.numerator)/remaining.denominator * 3/(64*arb.pi()**2*arb("5e16")**2)
    assert lower > arb("6.587e-29")
    assert 2*Q("33.0441")**6/19**2 > 70*6**6
    assert 16*arb.pi() < 51
    contact = 51**3/(1-Q(51,1152))**3
    assert contact < 151952
    unitary_remainder = budget-contact
    converted = arb(unitary_remainder.numerator)/unitary_remainder.denominator
    assert converted*3/(64*arb.pi()**2*arb("5e16")**2) > arb("6.558e-29")
    print("树级标量接触偏波预算下，任意场数的一圈窗读数均小于 −6.558e-29 GeV^-2。")
    print("单位正门户上界下，抵消负的四背景窗读数至少需要 32671726 个正门户方向。")
    print("不超过九十个正方向时，负读数绝对值除以步长立方大于 6.587e-29 GeV^-2。")


if __name__ == "__main__":
    verify()
