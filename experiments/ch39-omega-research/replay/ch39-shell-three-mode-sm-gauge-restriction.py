"""核验十五个标准模型左手权、三重覆盖的指标和规范参数的二次型。"""

from itertools import combinations, product


def add(left, right):
    return tuple(x + y for x, y in zip(left, right))


def negate(vector):
    return tuple(-x for x in vector)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def verify():
    rank = 5
    basis = [tuple(int(i == j) for j in range(rank)) for i in range(rank)]
    color, weak = basis[:3], basis[3:]
    representations = {
        "Q": [add(a, b) for a, b in product(color, weak)],
        "L": [negate(b) for b in weak],
        "u^c": [add(a, b) for a, b in combinations(color, 2)],
        "d^c": [negate(a) for a in color],
        "e^c": [add(*weak)],
    }
    expected = {"Q": (1, 6), "L": (-3, 2), "u^c": (-4, 3),
                "d^c": (2, 3), "e^c": (6, 1)}
    charges = (-2, -2, -2, 3, 3)
    for name, weights in representations.items():
        hypercharge, dimension = expected[name]
        assert len(weights) == dimension
        assert all(dot(weight, charges) == hypercharge for weight in weights)
        print(name, "整数超荷、复秩、物理正负核", hypercharge, dimension, (3 * dimension, 0))

    weights = [weight for group in representations.values() for weight in group]
    columns = list(zip(*weights))
    total = tuple(map(sum, columns))
    gram = [[dot(a, b) for b in columns] for a in columns]
    assert len(weights) == 15 and total == (3,) * rank
    assert gram == [[4 * (i == j) + 1 for j in range(rank)] for i in range(rank)]

    # 色线参数取 (h, -h, 0)，两条弱线参数取零。椭圆乘以整数的次数为其平方。
    slope = (1, -1, 0, 0, 0)
    varying = [dot(weight, slope) for weight in weights]
    indices = [3 * (1 + n) ** 2 for n in varying]
    assert sum(varying) == 0 and dot(varying, varying) == 8
    assert sum(indices) == 45 + 8 * 3
    print("总权系数", total, "Gram 矩阵为 4I+11ᵀ")
    print("取 (h,−h,0,0,0) 的总净指数", sum(indices))


if __name__ == "__main__":
    verify()
