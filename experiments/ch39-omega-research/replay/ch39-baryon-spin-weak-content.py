"""由三色费米反对称性核对最低三轨道的自旋、弱同位旋与中心荷。"""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product


def weights(dimension):
    # 用二倍磁量子数，保留整数运算。
    return range(1-dimension, dimension, 2)


def verify():
    components = list(product(weights(2),weights(2)))
    symmetric_cube = Counter((sum(v[0] for v in triple),sum(v[1] for v in triple))
                             for triple in combinations_with_replacement(components,3))
    expected = Counter(product(weights(4),weights(4)))+Counter(components)
    assert symmetric_cube == expected
    assert sum(symmetric_cube.values()) == 20
    assert 3*sum(symmetric_cube.values()) == 60
    assert all(w % 2 == 1 for _,w in symmetric_cube)
    hypercharge = 3*Fraction(1,6)
    assert hypercharge == Fraction(1,2)
    assert {Fraction(w,2)+hypercharge for w in weights(4)} == {-1,0,1,2}
    # 增加一个弱二重态后，用零权重数减去二倍权重 2 的数目求弱单态重数。
    for spin,weak in ((4,4),(2,2)):
        tensored = Counter(a+b for a,b in product(weights(weak),weights(2)))
        assert tensored[0]-tensored[2] == int(spin == 2)
    assert hypercharge + Fraction(-1,2) == 0
    print("每个轨道含 (4,4) 与 (2,2)，三个字符共 60 个低能态。")
    print("三份夸克二重态的弱中心为负，增加一个反超荷二重态后仅 (2,2) 支含弱单态。")


if __name__ == "__main__":
    verify()
