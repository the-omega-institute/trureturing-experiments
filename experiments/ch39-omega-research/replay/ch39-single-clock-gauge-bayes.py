"""从既有闭盒复算规范根覆盖和单谐波的 Haar 纤维上界。"""

import ast
from fractions import Fraction
from math import gcd
from pathlib import Path


N = 256
SMALL_COEFFICIENT = 5


def certified_boxes():
    source = Path(__file__).with_name("ch39-joint-gauge-chiral-index-area.py")
    module = ast.parse(source.read_text(encoding="utf-8"), filename=str(source))
    # 只读取既有盒地址，避免加载矩阵和球算术代码。
    boxes, = (
        ast.literal_eval(node.value)
        for node in module.body
        if isinstance(node, ast.Assign)
        and any(isinstance(target, ast.Name) and target.id == "BOXES"
                for target in node.targets)
    )
    return boxes


def covered_cells(boxes):
    cells = set()
    for width, origins in boxes.items():
        for x, y in origins:
            for a, b in ((x, y), (-x - width, -y - width)):
                cells.update(
                    (i % N, j % N)
                    for i in range(a, a + width)
                    for j in range(b, b + width)
                )
    return cells


def closed_axis_statistics(cells):
    columns = [set() for _ in range(N)]
    rows = [set() for _ in range(N)]
    for i, j in cells:
        columns[i].add(j)
        rows[j].add(i)
    projections = tuple(sum(bool(section) for section in sections) for sections in (columns, rows))
    # 固定坐标落在格线上时，左右邻格都属于闭截面。
    maxima = tuple(
        max(len(sections[i - 1] | sections[i]) for i in range(N))
        for sections in (columns, rows)
    )
    runs = (
        sum((i, (j - 1) % N) not in cells for i, j in cells),
        sum(((i - 1) % N, j) not in cells for i, j in cells),
    )
    return projections, maxima, runs


def fiber_maximum(cells, p, q):
    """两个系数均非零时，闭格并集在此字符上的最大条件 Haar 质量。"""
    a, b = abs(p), abs(q)
    numerators = [0] * N
    for i, j in cells:
        start = p * i + q * j + min(0, p) + min(0, q)
        for k in range(1, a + b):
            # 单格卷积密度只有整数折点，环面上按模 N 累加。
            numerators[(start + k) % N] += min(k, a, b, a + b - k)
    return Fraction(max(numerators), N * a * b)


def main():
    boxes = certified_boxes()
    box_counts = {width: len(origins) for width, origins in boxes.items()}
    assert box_counts == {8: 8, 4: 80, 2: 2}
    cells = covered_cells(boxes)
    assert len(cells) == 3600
    assert {((-i - 1) % N, (-j - 1) % N) for i, j in cells} == cells
    area = Fraction(len(cells), N**2)
    projections, axes, runs = closed_axis_statistics(cells)
    assert projections == axes == (96, 96)
    assert runs == (216, 200)

    limit = SMALL_COEFFICIENT
    small = {
        (p, q): fiber_maximum(cells, p, q)
        for p in range(1, limit + 1)
        for q in range(-limit, limit + 1)
        if q != 0 and gcd(p, q) == 1
    }
    small_max = max(small.values())
    large_bound = area + Fraction(max(runs), N * (limit + 1))
    assert len(small) == 38
    assert small[1, 1] == Fraction(5, 32)
    assert small[1, -1] == small_max == Fraction(7, 32)
    assert large_bound == Fraction(801, 4096) < small_max

    print("母盒（宽度、数量）", sorted(box_counts.items()))
    print("闭格并集、归一面积", len(cells), str(area))
    print("两轴投影格数、闭轴截面最大格数", projections, axes)
    print("竖截面、横截面的圆周连续段数之和", runs)
    print("小系数互素字符数、最大值", len(small), str(small_max))
    print("字符 (1,1)、(1,-1) 的精确覆盖上界", str(small[1, 1]), str(small[1, -1]))
    print("最大绝对系数至少为 6 的上界", str(large_bound))
    print("全部字符的纤维上界", str(Fraction(max(projections), N)))
    print("两系数均非零的纤维上界", str(max(small_max, large_bound)))


if __name__ == "__main__":
    main()
