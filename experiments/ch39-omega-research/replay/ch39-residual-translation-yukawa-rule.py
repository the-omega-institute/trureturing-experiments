"""十三格的剩余平移字符对两个既定最低动量间的汤川矩阵元施加精确选择规则。"""
from itertools import product
from math import gcd


N = 13


def character(momentum, shift):
    return sum(x*y for x, y in zip(momentum, shift)) % N


def free_singlet_zero(momentum):
    # 五相位的正弦全部相等，当且仅当它们在奇数格上全部相同。
    phases = (*momentum, -sum(momentum) % N)
    if len(set(phases)) != 1:
        return False
    assert gcd(5, N) == 1 and phases[0] == 0
    # k=0 处 Wilson 标量为 -139/40，重叠算子为零。
    return True


def verify():
    assert [k for k in product(range(N), repeat=4) if free_singlet_zero(k)] == [(0,0,0,0)]
    cases = [
        ("第十枚实际零点", (3,-4,-4,4), (4,5,-4,-5), (0,0,1,1), 4),
        ("两钟相位开盒", (3,3,-3,-3), (3,4,-3,-3), (1,-1,0,0), 12),
    ]
    for label, scalar, fermion, shift, expected in cases:
        assert character(scalar, shift) == 0
        residue = character(fermion, shift)
        assert residue == expected and gcd(residue, N) == 1
        assert {(residue*j) % N for j in range(N)} == set(range(N))
        assert all(any((f-k*h) % N for f, h in zip(fermion, scalar)) for k in range(N))
        print(label, "平移、希格斯字符指数、两支费米最低动量的字符指数",
              shift, 0, residue, -residue % N)


if __name__ == "__main__":
    verify()
