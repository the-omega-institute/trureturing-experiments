"""四个实际高度对三类任意非负质量谱的共同取向分离证书。"""

from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

fixed = run_path(str(Path(__file__).with_name("ch39-integer-axis-field-content.py")))
numbers = (87, 160, 169, 170)


def cleared_columns(data, family):
    pairs = [entry[0][family][:2] for entry in data]
    dets = [d for d, _ in pairs]
    assert all(all(value > 0 for value in d.coeffs()) for d in dets)
    return [s * prod(dets[:j] + dets[j+1:]) for j, (_, s) in enumerate(pairs)]


def verify():
    fixed["source"]["ctx"].prec = 1792
    data = [fixed["responses"](number) for number in numbers]
    for number in numbers:
        a, b, _, product, _, _ = fixed["local"]["torque"](number)
        assert 2*a + 2*b - 3 - 2*product > arb(1)/64

    families = [cleared_columns(data, i) for i in range(3)]
    bosons = families[0]
    degree = bosons[0].degree()
    leading = [[p[k] for p in bosons] for k in (degree, degree-1, degree-2)]
    system = arb_mat(leading + [[0, 0, 1, 0]])
    weights = list(system.solve(arb_mat([[0], [0], [0], [-1]])))

    for i, columns in enumerate(families):
        polynomial = sum(w*p for w, p in zip(weights, columns))
        # 两个十九站核的最高三行由闭走迹恒等式精确消去。
        top = max(p.degree() for p in columns)
        last = top - 3 if i < 2 else top
        assert all(polynomial[k].contains(0) for k in range(last+1, top+1))
        assert all(polynomial[k] < 0 for k in range(last+1))
        print("种类", i, "严格负的各次系数", last+1, "精确消去高阶项", top-last)

    required = sum(w*entry[1] for w, entry in zip(weights, data))
    lower = required/sum(abs(w) for w in weights)
    assert arb(".00028602482153075") < lower < arb(".00028602482153077")
    assert data[0][1] > lower
    print("四高度的分离向量", [w.str(13) for w in weights])
    print("所需加权斜率及最坏残差下界", required.str(15), lower.str(15))

    # 从这四枚中删去任一枚，用三个正实权精确满足余下三个方程。
    for omitted, number in enumerate(numbers):
        keep = [j for j in range(len(numbers)) if j != omitted]
        atoms = ((0, 10 if number == 160 else 1), (1, 1000), (0, 10000))
        matrix = []
        for j in keep:
            row = []
            for family, mass_squared in atoms:
                d, s = data[j][0][family][:2]
                row.append(s(mass_squared)/d(mass_squared))
            matrix.append(row)
        positive_weights = arb_mat(matrix).solve(arb_mat([[data[j][1]] for j in keep]))
        assert all(w > 0 for w in positive_weights)
        print("删去", number, "三个严格正的实权", [w.str(10) for w in positive_weights])


if __name__ == "__main__":
    verify()
