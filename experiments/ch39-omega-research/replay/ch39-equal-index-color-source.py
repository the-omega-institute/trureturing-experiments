"""用基本五维的相同生成元平方迹构造跨五场的有限 Cartan 源。"""
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mat

shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))
Y6 = (-2, -2, -2, 3, 3)
CHARGES = (1, -4, 2, -3, 6)
COLORED = (True, True, True, False, False)
TARGET = (fmpq(-1, 2), fmpq(1, 3), fmpq(-1, 3), fmpq(1, 2), fmpq(2))
COLOR4 = ((4, -3, -1), (4, 0, -4), (4, 0, -4))
COLOR5 = ((5, -4, -1), (3, -3, 0))


def norm(profile):
    return sum(k*k for k in profile)


def integer_profiles():
    # 单个有理无迹色生成元若有范数 30，则 x²+xy+y²=15。
    # 模 5 的惰性迫使非零有理范数的 5 进赋值为偶数。
    assert [(x, y) for x, y in product(range(5), repeat=2)
            if (x*x+x*y+y*y) % 5 == 0] == [(0, 0)]
    assert norm(Y6) == 30
    for bound in (3, 4):
        norms = {x*x+y*y+(x+y)**2
                 for x, y in product(range(-bound, bound+1), repeat=2)
                 if abs(x+y) <= bound}
        if bound == 3:
            assert max(norms) == 18
        else:
            assert max(norms) == 32 and not any(60-n in norms for n in norms)
    for profiles in (COLOR4, COLOR5):
        assert all(sum(row) == 0 for row in profiles)
        assert sum(norm(row) for row in profiles) == 30*len(profiles)


def finite_source():
    # 探针的七个输入来自同一条钟计数为零的闭路，无须连续求导。
    real, imag = shell["path_phase"]((14, 0, 7, 5, 14))
    norm2 = real**2+3*imag**2
    assert isqrt(norm2)**2 == norm2
    cosine = fmpq(real, isqrt(norm2))
    assert cosine == fmpq(299, 301)
    values = [fmpq(1), cosine]
    for _ in range(2, 82):
        values.append(2*cosine*values[-1]-values[-2])

    def quadratic_weights(bound):
        assert len(set(values[:bound+1])) == bound+1
        matrix = fmpq_mat([[values[k*j] for j in range(bound+1)] for k in range(bound+1)])
        return matrix.solve(fmpq_mat([[k*k] for k in range(bound+1)])).entries()

    weights = quadratic_weights(6)
    assert sum(weights) == 0
    for profiles in (COLOR4, COLOR5):
        for q, colored, target in zip(CHARGES, COLORED, TARGET):
            readout = fmpq(0)
            for j, weight in enumerate(weights):
                color = fmpq(1)
                if colored:
                    color = sum(values[abs(k)*j] for row in profiles for k in row)/(3*len(profiles))
                readout += weight*(values[abs(q)*j]-color)/18
            assert readout == target
        adjoints = [[0, 0]+[a-b for i, a in enumerate(row) for k, b in enumerate(row) if i != k]
                    for row in profiles]
        def neutral_octet(coefficients):
            total = fmpq(0)
            for j, w in enumerate(coefficients):
                color = sum(values[abs(k)*j] for row in adjoints for k in row)/(8*len(adjoints))
                total += w*(1-color)/18
            return total
        error = neutral_octet(weights)+fmpq(5, 4)
        bound = max(abs(k) for row in adjoints for k in row)
        assert neutral_octet(quadratic_weights(bound)) == -fmpq(5, 4)
        if profiles == COLOR4:
            assert fmpq(368538, 10**12) < error < fmpq(368540, 10**12)
        else:
            assert fmpq(206883, 10**11) < error < fmpq(206886, 10**11)
        print("中性色八重态的七节点偏差及恢复精确二次矩的频率上界", float(error), bound)
    print("五场共同源", list(TARGET))
    print("最小色生成元最大绝对整数频率及其最少等权谱型份数", 4, 3)
    print("若要求恰两份等权色谱型，最小最大频率", 5)


if __name__ == "__main__":
    integer_profiles()
    finite_source()
