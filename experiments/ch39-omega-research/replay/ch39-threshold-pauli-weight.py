"""有荷 Dirac 对在给定有限阶形状因子下的阈值谱权锐界。"""
from math import comb

from flint import fmpq, fmpq_mat, fmpq_poly


def moment(k):
    # 在 tau=1..2 上积分 sqrt(tau-1)*tau^k。
    return sum(fmpq(2*comb(k, j), 2*j+3) for j in range(k+1))


def gram_entry(i, j, degree):
    # 系数向量先排 F1，再排 F2，每部分按 tau 的幂次递增。
    u, m = divmod(i, degree+1)
    v, n = divmod(j, degree+1)
    k = m+n
    if u != v:
        return 3*moment(k+1)
    if u == 0:
        return 2*moment(k+1)+moment(k)
    return 2*moment(k+1)+moment(k+2)


def minimum(degree):
    size = 2*(degree+1)
    gram = fmpq_mat([[gram_entry(i, j, degree) for j in range(size)] for i in range(size)])
    target = fmpq_mat([[int(i == 0)] for i in range(size)])
    inverse_column = gram.solve(target)
    lower = 1/inverse_column[0, 0]
    extremizer = inverse_column*lower
    assert extremizer[0, 0] == 1
    assert (extremizer.transpose()*gram*extremizer)[0, 0] == lower > 0
    return lower


def verify():
    exact = (fmpq(14, 85), fmpq(194, 102767), fmpq(5224, 138893427))
    tau = fmpq_poly([0, 1])
    for d, target in enumerate(exact):
        value = minimum(d)
        assert value == target
        f1 = (1-tau)**d
        f2 = -f1
        assert f1(0) == 1 and not f1+f2
        assert f1+tau*f2 == (1-tau)**(d+1)
        print("形状因子次数、区间谱权精确下界", d, value)


if __name__ == "__main__":
    verify()
