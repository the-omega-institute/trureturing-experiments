"""三类原壳场允许全部重新分配时，九个实际高度的共同取向条件。"""

from math import comb, prod
from pathlib import Path
from runpy import run_path

from flint import arb

root = Path(__file__).resolve().parent
fixed = run_path(str(root / "ch39-integer-axis-field-content.py"))
numbers = (39, 87, 88, 151, 152, 160, 161, 169, 170)
coefficients = (".84509401152", "1", "-1", ".42287126897", "-1",
                "-.19024504734", ".14109191466", "-1", ".66776120690")


def positive_to_cutoff(poly, degree, cutoff):
    # 将单项式转换为 [0,cutoff] 的 degree 次 Bernstein 系数。
    scaled = [poly[i]*cutoff**i/comb(degree, i) for i in range(degree+1)]
    for j in range(degree+1):
        assert sum(comb(j, i)*scaled[i] for i in range(j+1)) > 0


def verify():
    fixed["source"]["ctx"].prec = 1792
    weights = list(map(arb, coefficients))
    data = [fixed["responses"](n) for n in numbers]
    epsilon = arb("3e-16")
    for family in range(3):
        columns = [row[0][family] for row in data]
        dets = [column[0] for column in columns]
        denominator = prod(dets)
        numerator = sum(w*column[1]*prod(dets[:i]+dets[i+1:])
                        for i, (w, column) in enumerate(zip(weights, columns)))
        degree = denominator.degree()
        positive_to_cutoff(-numerator, degree, 1000)
        fixed["positive_on_halfline"](epsilon*denominator-numerator, degree)
    required = sum(w*row[1] for w, row in zip(weights, data))
    budget = required/epsilon
    residual = (required-10**12*epsilon)/sum(abs(w) for w in weights)
    assert required > arb(".01551430") and budget > 51714000000000
    assert residual > arb(".00242765")
    print("所需加权斜率、总权数下限与万亿份的最坏残差下界",
          required.str(13), budget.lower().str(13), residual.lower().str(13))


if __name__ == "__main__":
    verify()
