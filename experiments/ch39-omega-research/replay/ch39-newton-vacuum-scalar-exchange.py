"""以原壳的区间本征值核验共同牛顿、真空谱下的带电和中性标量配对。"""
from itertools import product
from pathlib import Path
from runpy import run_path

source = run_path(str(Path(__file__).with_name("ch39-monotone-color-matter.py")))


def verify():
    data = source["endpoints"]()
    counts = [len(reference) for reference, _ in data]
    assert counts == [43]*4 + [37]*8
    points = []
    for grid, (reference, target) in enumerate(data):
        assert len(reference) == len(target)
        for sign, row in ((1, reference), (-1, target)):
            points.extend((value, grid, sign) for value in row)
    points.sort(key=lambda item: item[0].mid())
    assert points[0][0] > 0
    assert all(left[0] < right[0] for left, right in zip(points, points[1:]))

    # 一个坐标就是一个经区间分离的逆平方质量。网格差按参考减目标取向。
    changes = [[sign if owner == grid else 0 for _, owner, sign in points]
               for grid in range(len(data))]
    charged = [max(-v for v in column) for column in zip(*changes)]
    neutral = [max(column) for column in zip(*changes)]
    assert sum(charged) == sum(neutral) == 468
    for row in changes:
        s = [c + v for c, v in zip(charged, row)]
        l = [n - v for n, v in zip(neutral, row)]
        assert min(s) >= 0 and min(l) >= 0
        assert sum(s) == sum(l) == 468
        assert all(a+b == 1 for a, b in zip(s, l))
    for small, large in product(changes[:4], changes[4:]):
        delta = [a-b for a, b in zip(small, large)]
        assert delta.count(1) == delta.count(-1) == 80
    print("互异实谱位置、全部配对数", len(points), 4*8)
    print("各端带电与中性标量权下界及达到式", sum(charged), sum(neutral))
    print("只匹配一对时，每类每端恰需", 80)


if __name__ == "__main__":
    verify()
