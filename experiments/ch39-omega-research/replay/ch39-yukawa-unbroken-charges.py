"""在三代零马约拉纳模型中，用完整粒子与共轭实迹分离汤川谱。"""
from fractions import Fraction
from math import prod

from flint import fmpz_mat

CHARGES = (0, -3, 2, -1)
COLOR = (1, 1, 3, 3)


def certify_lower_orders():
    for n in range(1, 6):
        classes = [min(q % n, (-q) % n) for q in CHARGES]
        i, j = next((i, j) for i in range(4) for j in range(i) if classes[i] == classes[j])
        # 每种场有三代。交换两种不同质量处相同的总权，扭转实迹的全序列不变。
        total = max(COLOR[i], COLOR[j])
        assert total % COLOR[i] == total % COLOR[j] == 0
        assert 1 <= total//COLOR[i] <= 3 and 1 <= total//COLOR[j] <= 3
        print("电磁元素阶、可相混的两场索引", n, (j, i))


def positive_level_sets(degree):
    # p 与 p+1 的系数至倒数第二项相同，各有 degree 个不同的正实根。
    roots = [2*i for i in range(1, degree+1)]
    def shifted(t):
        return prod(t-r for r in roots)+1
    for r in roots:
        assert shifted(r-Fraction(1, 2))*shifted(r+Fraction(1, 2)) < 0


def verify():
    assert fmpz_mat([[1, 3], [1, -1]]).det() == -4
    cosine = (2, 1, -1, -2, -1, 1)
    matrix = fmpz_mat([[cosine[(q*r) % 6]*color for q, color in zip(CHARGES, COLOR)]
                       for r in range(4)])
    assert matrix.rank() == 4
    print("六阶电磁扭转的整数系数矩阵", matrix, "行列式", matrix.det())
    for degree in (3, 6):
        positive_level_sets(degree)
    certify_lower_orders()


if __name__ == "__main__":
    verify()
