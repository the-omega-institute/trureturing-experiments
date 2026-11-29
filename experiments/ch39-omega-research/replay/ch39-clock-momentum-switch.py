"""固定十六点格的两个相位窗：动量换支与解析取向力矩的密度障碍。"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb

local = run_path(str(Path(__file__).with_name("ch39-native-loop-axis-torque.py")))


def verify():
    c = local["axis"]
    pi = arb.pi()
    step = pi/8
    small = 5*pi/64
    large = 17*pi/128
    # 两个窗口的第一钟都优先取绝对动量 step，双动窗内的第二钟亦如此。
    assert step/2 < small < large < 3*step/2
    assert c*small.tan() > (step/2).tan()
    assert 2*(large.sin()**2*(1-c*c).sqrt()).asin() < step/2
    assert 4*large.cos()-3-2*large.sin()**4 > arb(1)/64
    # 任一动量为 pi 时，该钟的负半迹与另一钟至多一的实部之和太小。
    assert 1-large.cos() < 2*large.cos()
    # 在第一窗直接取第二钟零动量，其正反两边连同第五边同时取等。
    width_single = Fraction(7,128)*Fraction(1,16)
    width_both = Fraction(7,128)**2
    assert min(width_single,width_both) == Fraction(49,16384)
    print("双动窗中，第二只钟在第一轴本征线上的增益至少",
          (large.cos()*step.sin()*(c*small.tan()-(step/2).tan())).str(14))
    print("解析修正失配的零点下相对密度",width_both)


if __name__ == "__main__":
    verify()
