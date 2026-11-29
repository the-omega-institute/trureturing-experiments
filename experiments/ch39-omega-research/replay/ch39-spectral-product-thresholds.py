"""由九个低层的谱比直接规定 Dirac 平方逆质量，检验尖阈值格与平滑残差。"""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

ROOT = Path(__file__).resolve().parent
common = run_path(str(ROOT / "ch39-common-grid-thresholds.py"))
six = common["six"]
DIRAC, SCALAR = common["count"]["DIRAC"], common["count"]["SCALAR"]
REFERENCE = common["REFERENCE"]
LARGE_NEAR = (78597, ())
SOURCE = 35
ANCHOR = arb(1)/100  # 所有新增块在第 35 枚正零点共用 s=M²/m²=1/100。
LAWS = {
    "L,D,E": ((3, 1, 1), (2, 1, 2), (4, -1, 2)),
    "Q,L": ((0, 1, 4), (3, 1, 4)),
}


def check_lattice():
    # 九列满秩后，每个层 j 都有 sum_b e_bj (15 d_b) = 15 d_S。
    # 若全部指数的公分母为 k，则色分量迫使 10 | 5k。
    assert all(row[2] % 10 == 0 for row in DIRAC) and SCALAR[2] == 5
    for law in LAWS.values():
        assert all(sum(Fraction(num, den)*DIRAC[r][i] for r, num, den in law) == SCALAR[i]
                   for i in range(3))

    feasible = []
    for u, v in combinations(range(5), 2):
        a, b = DIRAC[u], DIRAC[v]
        for i, j in combinations(range(3), 2):
            det = a[i]*b[j]-a[j]*b[i]
            if det:
                A = Fraction(SCALAR[i]*b[j]-SCALAR[j]*b[i], det)
                B = Fraction(a[i]*SCALAR[j]-a[j]*SCALAR[i], det)
                if all(A*z+B*w == t for z, w, t in zip(a, b, SCALAR)):
                    feasible.append((u, v, A, B))
                break
        else:
            raise AssertionError("存在未检查的秩一表示对")
    assert feasible == [(0, 3, Fraction(1, 4), Fraction(1, 4))]


def matrix_norm(matrix):
    return max(sum(abs(matrix[i, j]).upper() for j in range(matrix.ncols()))
               for i in range(matrix.nrows()))


def rank_certificate(log_ratios):
    # 九行是第 36 至 44 枚正零点；两张全近网格分别在自身第 35 枚归一。
    matrix = arb_mat([[a-b for a, b in zip(log_ratios[LARGE_NEAR, h], log_ratios[REFERENCE, h])]
                      for h in range(36, 45)])
    midpoint = arb_mat(9, 9, [v.mid() for v in matrix.entries()])
    inverse = midpoint.inv()
    identity = arb_mat([[int(i == j) for j in range(9)] for i in range(9)])
    error = matrix_norm(identity-inverse*matrix)
    assert error < arb("1.52e-31")
    condition = matrix_norm(matrix)*matrix_norm(inverse)/(1-error)
    assert condition < arb("3.52e11")
    determinant = matrix.det()
    assert -arb("1.403e-66") < determinant < -arb("1.402e-66")
    print("两张全近网格九列行列式、预条件误差、无穷范数条件数上界",
          determinant.str(14), error.str(9), condition.str(9))


def exposures(hlog, law, anchor_exposure):
    result = arb_mat(3, 4)
    ratios = []
    for representation, num, den in law:
        ratio = (hlog*num/den).exp()
        ratios.append(ratio)
        s = ANCHOR*ratio
        assert six["lo"] < s < six["H"]
        change = six["phi"](s)-anchor_exposure
        for i, strength in enumerate(DIRAC[representation]):
            for n in range(4):
                result[i, n] += strength*change[n, 0]/15
    return result, ratios


def verify():
    check_lattice()
    grids = six["grids"](37257, (632, 804)) + six["grids"](78597, (632, 724, 804))
    levels, log_ratios = {}, {}
    for g in grids:
        for h in range(35, 45):
            values = six["spectrum"](g[0], h, g[1])
            assert all(a < b for a, b in zip(values[:9], values[1:10]))
            levels[g, h] = common["mass_data"](values)
            base = levels[g, SOURCE][0]
            log_ratios[g, h] = [(v/w).log() for v, w in zip(values[:9], base[:9])]
    rank_certificate(log_ratios)
    weights = common["scalar_divided_power_weights"]()
    anchor_exposure = six["phi"](ANCHOR)
    target, prediction, ratios = {}, {}, []
    for g in grids:
        ground = levels[g, SOURCE]
        calibration = common["COMMON_MEAN"]/(ground[1]/9).exp()
        for h in range(36, 45):
            target[g, h] = common["drift"](ground, levels[g, h], calibration, weights)
            for name, law in LAWS.items():
                predicted, mass_ratios = exposures(sum(log_ratios[g, h]), law, anchor_exposure)
                prediction[name, g, h] = predicted
                ratios.extend(mass_ratios)
                for i in range(3):
                    assert (predicted[i, 0]-SCALAR[i]*target[g, h][0, 0]/15).contains(0)
    print("十二网格第36–44枚，两律 s/a 的全范围", min(v.lower() for v in ratios).str(15),
          max(v.upper() for v in ratios).str(15))

    # 原三个减法读数由归一化差商恢复；先比较同高度的两张网格，再形成残差。
    for name in LAWS:
        smallest = [arb.pos_inf() for _ in range(3)]
        example = []
        for g in grids:
            if g == REFERENCE:
                continue
            for h in range(36, 45):
                d = target[g, h] - target[REFERENCE, h]
                pred = prediction[name, g, h] - prediction[name, REFERENCE, h]
                for j in range(1, 4):
                    residual = arb(0)
                    factor = arb(1)
                    for n in range(1, j+1):
                        factor *= six["x"][j]-six["x"][n-1]
                        # 取弱规范支；精确配平对应下式为零。
                        residual += (pred[1, n]-SCALAR[1]*d[n, 0]/15)*six["scale"][n-1]*factor
                    smallest[j-1] = min(smallest[j-1], abs(residual).lower())
                    if g == LARGE_NEAR and h == 36:
                        example.append(residual)
        assert all(v > 0 for v in smallest)
        print(name, "相对参考网格99个情形弱支三个原减法残差的最小绝对值",
              *(v.str(11) for v in smallest))
        print(name, "大壳全近第36枚弱支的带号残差", *(v.str(11) for v in example))


if __name__ == "__main__":
    verify()
