"""认证有限精度的多项式平台拟合至少需要多少次。"""
from pathlib import Path
from runpy import run_path

from flint import arb


# 从升序完整左谱区间中选择的下标。零下标留给需要分辨的零动量。
NODES = {
    12: (1, 3, 6, 10, 14, 19, 23, 27, 33, 40, 48, 55, 59),
    20: (1, 2, 3, 5, 7, 10, 13, 15, 18, 20, 23, 26, 29, 33, 36, 40, 45, 49, 54, 57, 59),
    28: (1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 15, 17, 19, 21, 23, 25, 27, 29, 32, 35, 37, 39, 43, 47, 50, 53, 56, 58, 59),
}


def positive_weight_bound(intervals):
    total = arb(0)
    for i in range(0, len(intervals), 2):
        endpoints = []
        for x in intervals[i]:
            weight = arb(1)
            for j, (lo, hi) in enumerate(intervals):
                if i == j:
                    continue
                node = hi if j < i else lo
                # x0 >= 0. For a node left of x this fraction increases with
                # the node. For a node right of x it decreases with the node.
                weight *= node / abs(node - x)
            endpoints.append(weight.upper())
        total += endpoints[0].max(endpoints[1])
    return total.upper()


def verify():
    base = run_path(str(Path(__file__).with_name("ch39-smooth-left-response-ordered-fibers.py")))
    bounds = base["verify"]()
    for degree, nodes in NODES.items():
        assert len(nodes) == degree + 1 and tuple(sorted(set(nodes))) == nodes
        selected = [bounds[i] for i in nodes]
        assert 0 < bounds[0][1] < selected[0][0]
        assert all(left[1] < right[0] for left, right in zip(selected, selected[1:]))
        u = positive_weight_bound(selected)
        eps = arb(".89199") / (2*u)
        eps_floor = arb(".89199") / (u+1)
        cap = {12:"4.99", 20:"42.20", 28:"802.8"}[degree]
        assert u < arb(cap)
        if degree == 28:
            assert eps > arb(".0005555") and eps_floor > arb(".001109")
        print(degree, "正号拉格朗日权和上界及两种误差下界",
              u.str(12), eps.lower().str(12), eps_floor.lower().str(12))


if __name__ == "__main__":
    verify()
