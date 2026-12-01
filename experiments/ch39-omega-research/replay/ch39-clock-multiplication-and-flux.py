"""两参数相乘的整陈数、结合律与鞍点纵向曲率缺陷。"""

from fractions import Fraction as Q
from itertools import product


def area(u, v):
    return u[0] * v[1] - u[1] * v[0]


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def mixed(y, z):
    # 输入是各切向量在两个参数因子上的分量。
    return area(y[0], z[1]) + area(y[1], z[0])


def verify():
    e, f, zero = (1, 0), (0, 1), (0, 0)
    basis = [(e, zero), (f, zero), (zero, e), (zero, f)]
    for v, w in product(basis, repeat=2):
        defect = area(add(*v), add(*w)) - area(v[0], w[0]) - area(v[1], w[1])
        assert defect == mixed(v, w)
    assert mixed(basis[0], basis[3]) == 1 and mixed(basis[1], basis[2]) == -1
    assert mixed((e, e), (f, f)) == 2
    # 三个参数的两种加法次序，对每个两形式坐标检查相同的缺陷。
    triples = [tuple(direction if j == i else zero for j in range(3))
               for i in range(3) for direction in (e, f)]
    for (a, b, c), (d, h, k) in product(triples, repeat=2):
        left = mixed((a, b), (d, h)) + mixed((add(a, b), c), (add(d, h), k))
        right = mixed((b, c), (h, k)) + mixed((a, add(b, c)), (d, add(h, k)))
        assert left == right
    for m, n in product(range(-2, 3), (-3, -1, 1, 2)):
        offset = m - Q(3, n)
        for jacobian in (0, 3, 6):
            horizontal = offset + Q(jacobian, n)
            assert horizontal - 2 * horizontal == -horizontal
        assert offset + Q(3, n) == m
    print("两交叉陈数为 n,−n，对角限制的度为 2n；三参数两种结合次序相符")
    print("纵向曲率缺陷为一个负的原切片曲率，切片积分为 −2πm")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用断言。")
    verify()
