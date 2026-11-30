"""用有限正截止与正动量识别八个零点间的标量交换，并给出一次带误差的绝对计数。"""
from pathlib import Path
from runpy import run_path

from flint import arb

source = run_path(str(Path(__file__).with_name("ch39-gravity-across-zero-heights.py")))


def verify():
    positions = source["verify"]()
    count = len(positions)
    y_sum = sum(1/x for x in positions)
    exponent = 0
    while 2**exponent <= 8*y_sum:
        exponent += 1
    u = arb(2)**(-exponent)
    loss = 2*u*y_sum
    assert loss < arb(1)/4
    print("绝对真空读数的截止 2 的负幂、归一化读数亏额上界", exponent, loss.str(13))
    n = count+1
    last_probe = arb(n)/2**39
    bound = (1-last_probe*positions[-1]/4)**(-n*n)-1
    assert 0 < bound and bound < 1
    print("牛顿截止数、真空截止数、含公共减法点的正动量数", 2*count+1, 1, n)
    print("色核行列式全部高次项相对首项的绝对和上界", bound.str(13))


if __name__ == "__main__":
    verify()
