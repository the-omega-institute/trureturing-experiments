"""静态边上的有理两站密度矩阵能否在一步精确产生五场方向。"""
from math import lcm, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx, fmpq, fmpq_mat, fmpz

source = run_path(str(Path(__file__).with_name("ch39-native-winding-preparation.py")))
shell = run_path(str(Path(__file__).with_name("ch39-shell-shortest-flux.py")))


def primitive_pairs():
    result = set()
    for (i, j), chord in shell["edges"].items():
        if chord in (724, 804):
            continue
        a, b = shell["numerator"](i, j)
        if b == 0:
            assert a == 1
        else:
            result.add((a, abs(b)))
    return sorted(result)


def powers(a, b, maximum=12):
    norm = a*a+3*b*b
    root = prod(int(p)**(int(e)//2) for p, e in fmpz(norm).factor())
    radicand = norm//root**2
    real, imag = 1, 0
    values = {}
    for j in range(1, maximum+1):
        real, imag = a*real-3*b*imag, b*real+a*imag
        if j % 2:
            values[j] = (radicand, fmpq(real, norm**(j//2)*root*radicand))
        else:
            values[j] = (1, fmpq(real, norm**(j//2)))
    return values


def double_winding(pairs, winding):
    basis = ((354, 5), (719, 34), (2109, 106), (2181, 52), (2235, 76))
    values = {pair: powers(*pair, maximum=12*winding) for pair in pairs}
    def column(pair):
        v = values[pair]
        result = []
        for q in source["CHARGES"]:
            assert v[2*winding*q][0] == v[winding*q][0] == 1
            result.append((v[2*winding*q][1]-v[winding*q][1])/36)
        return result

    matrix = fmpq_mat([column(pair) for pair in basis]).transpose()
    target = fmpq_mat([[fmpq(a, b)] for a, b in source["DIRECTION"]])
    weights = matrix.solve(target)
    signs = fmpq_mat([[1 if w > 0 else -1] for w in weights.entries()])
    assert all(w != 0 for w in weights.entries())
    total = sum(abs(w) for w in weights.entries())
    dual = matrix.transpose().solve(signs)
    assert (target.transpose()*dual)[0, 0] == total
    for pair in pairs:
        score = abs(sum(x*y for x, y in zip(column(pair), dual.entries())))
        if pair in basis:
            assert score == 1
        else:
            assert score < 1
    probability = [abs(w)/total for w in weights.entries()]
    count = lcm(*(int(v.denominator) for v in probability))
    assert sum(v*count for v in probability) == count
    amplitude = 1/total
    print("第一、第二绕数及精确最优倍率的十进制近似", winding, 2*winding, float(amplitude))
    print("所列五类制备概率的最小共同分母", count)
    print("概率分母的十进制位数", len(str(count)))
    return amplitude, count


def cancel_clocks(indices, frequencies, minimum_weight):
    columns = []
    for n in indices:
        phases = shell["geo"]["phases"](acb.zeta_zero(n).imag)
        column = [arb(1)]
        for chord in (724, 804):
            for j in frequencies:
                z = phases[chord]**j
                column.extend((z.real, z.imag))
        columns.append(column)
    assert len(columns) == 1+4*len(frequencies)
    target = arb_mat([[1]]+[[0]]*(len(columns)-1))
    weights = arb_mat(columns).transpose().solve(target)
    assert all(w > arb(minimum_weight) for w in weights.entries())
    print("消去钟项的实际正零点数", len(columns))


def verify():
    ctx.prec = 256
    indices = (2, 3, 4, 5, 6, 7, 8, 10, 11, 13, 14, 15, 17, 18, 19, 20, 21, 22,
               23, 24, 25, 26, 27, 28, 29, 31, 33, 34, 37, 38, 42, 44, 45, 46, 47,
               55, 56, 57, 59, 61, 62, 63, 66, 67, 74)
    frequencies = sorted({q*k for q in source["CHARGES"] for k in range(1, 5)})
    cancel_clocks(indices, frequencies, ".0000139")
    pairs = primitive_pairs()
    amplitude, count = double_winding(pairs, 2)
    assert len(str(count)) == 241
    assert fmpq(15331214252, 10**21) < amplitude < fmpq(15331214253, 10**21)
    quotient_indices = (1, 2, 3, 4, 6, 7, 8, 10, 11, 12, 13, 16, 21, 22, 24, 25,
                        28, 29, 32, 33, 34, 38, 39, 45, 48, 51, 53, 59, 60)
    cancel_clocks(quotient_indices, (6, 12, 18, 24, 36, 48, 72), ".00205")
    quotient_amplitude, quotient_count = double_winding(pairs, 6)
    assert fmpq(159347725, 10**14) < quotient_amplitude < fmpq(159347727, 10**14)
    assert len(str(quotient_count)) == 771 and quotient_count > count
    # Z6 中心经三种因子各自的试探荷投影。只保留 U(1) 时六个剩余类只有一个合法。
    signed_charges = (1, -4, 2, -3, 6)
    weak = (1, 0, 0, 1, 0)
    triality = (1, -1, -1, 0, 0)
    assert all((q+3*s+2*t) % 6 == 0 for q, s, t in zip(signed_charges, weak, triality))
    assert [k for k in range(6) if all(k*q % 6 == 0 for q in signed_charges)] == [0]
    columns = [powers(a, b, maximum=18) for a, b in pairs]
    assert len(columns) == 19
    classes = sorted(set(c[1][0] for c in columns))
    assert len(classes) == 18 and 1 not in classes
    # 提取读数必须为有理数的两个奇荷分量。按不同平方自由根分别取系数。
    for m, n in ((1, 2), (1, 3), (2, 3)):
        rows = []
        for q in (1, 3):
            for key in classes:
                row = []
                for v in columns:
                    d1, c1 = v[m*q]
                    d2, c2 = v[n*q]
                    row.append((c2 if d2 == key else 0)-(c1 if d1 == key else 0))
                rows.append(row)
        assert fmpq_mat(rows).rank() == len(columns)
    for q in (2, 4, 6):
        assert all(v[q][0] == v[2*q][0] == 1 for v in columns)
    print("非平凡实静态相位类、不同平方自由根与奇荷无理分量的有理秩",
          len(columns), len(classes), len(columns))


if __name__ == "__main__":
    verify()
