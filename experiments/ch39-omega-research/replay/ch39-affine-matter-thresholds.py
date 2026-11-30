"""三对实际网格以低动量矩约束随机仿射阈值机制。"""
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

readout = run_path(str(Path(__file__).with_name("ch39-threshold-width-momenta.py")))


def verify():
    data = readout["source"]["endpoints"]()
    rows = []
    for i, j in ((0, 4), (0, 11), (3, 7)):
        positive = data[i][0]+data[j][1]
        negative = data[i][1]+data[j][0]
        rows.append([sum(x**k for x in positive) - sum(x**k for x in negative)
                     for k in range(1, 4)])
    matrix = arb_mat(rows)
    determinant = matrix.det()
    assert determinant > arb("4.412e-21")
    inverse = matrix.inv()
    row_bounds = [sum(abs(v) for v in row) for row in inverse.tolist()]
    reciprocal = [1/readout["coefficient"](k) for k in (1, 2, 3)]
    # 第三个响应的线性列给出 3wE[AB²]，第 k 个响应的第 k 列给出 wE[A^k]-1。
    defect = (row_bounds[2]*reciprocal[2] + 2*row_bounds[1]*reciprocal[1]
              + row_bounds[0]*(reciprocal[0]+reciprocal[2]/3))
    assert defect < arb("4.072e14")
    print("三对原网格的前三矩行列式、随机仿射机制的误差放大系数上界",
          determinant.str(13), defect.str(12))


if __name__ == "__main__":
    verify()
