"""正归一化极点展开中，静态矩阵与一个正欧氏动量的联合检验。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, fmpq, fmpq_poly

matrix_bounds = run_path(str(Path(__file__).with_name("ch39-shell-covariance-matrix-bounds.py")))
prior = matrix_bounds["prior"]


def verify():
    h = fmpq_poly([0, 1])
    t = fmpq(4)
    w1, w2 = fmpq(1, 3), fmpq(2, 3)
    assert w1+w2 == 1 and 2*w1+w2/2 == 1
    denominator = (2*t+h)*(t+2*h)
    mixed_numerator = 2*w1*(t+2*h)+w2*(2*t+h)
    assert denominator-(t+h)*mixed_numerator == t*h
    # 两极点模型的分数缺口为 th / [(2t+h)(t+2h)]。
    assert 27*t*h-2*denominator == 4*(h-1)*(16-h)
    lowest, highest = arb(1000), arb(0)
    for scale, grids in zip((37257, 78597), prior["options"]):
        for grid, zero in product(grids, range(35, 44)):
            values = prior["model"]["density_spectrum"](arb(0), scale, zero, grid)
            # 条件高斯积分给 A ≼ P⁻¹ ≼ A+λD，且 ||D|| < 1/4。
            lowest = min(lowest, values[0].lower())
            highest = max(highest, (values[8]+arb(".01")/4).upper())
    assert 1 < lowest and highest < 16
    print("108个模型、全耦合窗的九个完整静态平方质量外包", lowest, highest)
    print("平方欧氏动量4处，两极点构造相对单极点的响应差严格大于", fmpq(2, 27))


if __name__ == "__main__":
    verify()
