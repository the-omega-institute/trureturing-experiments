"""核验原弧几何的三次迹作用及四枚正零点的有向极小余弦。"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb

local = run_path(str(Path(__file__).with_name("ch39-native-loop-axis-torque.py")))


def verify():
    ratio = Fraction(8741547, 12563572)
    assert Fraction(1, 3) < ratio < 1
    axis = (arb(ratio.numerator)/ratio.denominator).sqrt()
    assert (local["axis"] - axis).contains(0)
    for number, sign in ((87, 1), (160, 1), (169, -1), (170, -1)):
        _, _, p, _, _, _ = local["torque"](number)
        assert sign*p > 0
        print(number, "两钟正弦积", p.str(13), "三次作用的唯一极小余弦", (sign*axis).str(13))


if __name__ == "__main__":
    verify()
