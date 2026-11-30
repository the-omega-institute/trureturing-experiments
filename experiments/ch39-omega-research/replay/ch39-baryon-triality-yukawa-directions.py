"""实一次交点上保持重子三重性的重标量汤川直接插入与最小迹积分。"""
from fractions import Fraction as F
from itertools import combinations_with_replacement

# 颜色的 3 与 −3 区分基本及其共轭；第三列为 t=−6Y。
fields = {"Q": (3, 2, -1), "U": (-3, 1, 4), "D": (-3, 1, -2),
          "L": (1, 2, 3), "E": (1, 1, -6)}


def triality(t):
    return (t**3-t)//6 % 3


def color_singlet(colors):
    colored = sorted(c for c in colors if abs(c) == 3)
    return colored in ([], [-3, 3], [-3]*3, [3]*3)


def pairs():
    for s, (color, weak, t) in fields.items():
        for direction in (-1, 1):
            for f, g in combinations_with_replacement(fields, 2):
                cf, wf, tf = fields[f]
                cg, wg, tg = fields[g]
                doublets = (weak, wf, wg).count(2)
                if direction*t+tf+tg or doublets not in (0, 2):
                    continue
                if color_singlet([direction*color, cf, cg]):
                    charge = (direction*triality(t)+triality(tf)+triality(tg)) % 3
                    yield s, direction, f, g, charge


def gauge_row(f, g):
    def leg(name):
        c, w, t = fields[name]
        return (F(t*t, 60), F(1, 4) if w == 2 else 0, F(1, 6) if abs(c) == 3 else 0)
    return tuple(a+b for a, b in zip(leg(f), leg(g)))


def verify():
    up = gauge_row("Q", "U")
    assert [6*v for v in up] == [F(17, 10), F(3, 2), 2]
    assert [6*v for v in gauge_row("Q", "D")] == [F(1, 2), F(3, 2), 2]
    assert [2*v for v in gauge_row("L", "E")] == [F(3, 2), F(1, 2), 0]
    vertices = list(pairs())
    allowed = [row[:4] for row in vertices if row[-1] == 0]
    assert len(vertices) == 10 and len(allowed) == 7
    tight = set()
    for s, direction, f, g in allowed:
        hyper, weak, color = gauge_row(f, g)
        x, z = weak-hyper, weak-color
        dual = 5*x-2*z
        assert dual <= 1
        if dual == 1:
            tight.add((s, direction, f, g))
        assert x <= 0 or z <= 0 or z >= x
        print(s if direction == 1 else s+"*", f, g, str(x), str(z), dual)
    assert tight == {("D", 1, "Q", "L"), ("L", 1, "Q", "D")}
    for r1 in (F("1.36"), F("1.95")):
        for r3 in (F(".10"), F(".90")):
            x, y = r1+2*r3, 4*(r1-r3)
            assert min(x, y) > 0
            assert (x/3+y/6, x/3-y/12) == (r1, r3)
            assert x+y == 5*r1-2*r3 and x+y >= 5
    print("直接插入达到双差抵消的最少顶角种类", 2)
    print("归一迹积分的锐预算是 5 r1 − 2 r3，在开区间上的值大于 5。")


if __name__ == "__main__":
    verify()
