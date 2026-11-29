"""以覆盖全部正质量的对偶不等式和有理质量的见证，夹住带符号行列式权重。"""

from math import comb
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

root = Path(__file__).resolve().parent
local = run_path(str(root / "ch39-native-loop-axis-torque.py"))
source = run_path(str(root / "ch39-native-determinant-axis-response.py"))


def positive_on_halfline(poly, degree):
    # x=z/(1-z)，乘 (1-z)^degree 后的 Bernstein 系数。
    coefficients = [poly[i]/comb(degree, i) for i in range(degree+1)]
    stack = [(coefficients, 0)]
    while stack:
        row, level = stack.pop()
        if all(value > 0 for value in row):
            continue
        assert level < 45
        left, right = [row[0]], [row[-1]]
        while len(row) > 1:
            row = [(a+b)/2 for a, b in zip(row, row[1:])]
            left.append(row[0])
            right.append(row[-1])
        stack.extend([(left, level+1), (right[::-1], level+1)])


def budget(denominator, numerators, target, masses, signs, curvature=False):
    points = list(map(arb, masses))
    matrix = arb_mat([[num(x)/denominator(x) for x in points] for num in numerators])
    dual = matrix.transpose().solve(arb_mat([[s] for s in signs])) * (1-arb("1e-9"))
    if curvature:
        assert dual[1, 0] > 0
    combination = sum(y*num for y, num in zip(dual.entries(), numerators))
    for sign in (-1, 1):
        positive_on_halfline(denominator + sign*combination, denominator.degree())
    lower = sum(y*t for y, t in zip(dual.entries(), target))
    rhs = arb_mat([[t] for t in target])
    if curvature:
        rhs[1, 0] += arb("1e-9")
    weights = matrix.solve(rhs).entries()
    assert all(sign*w > 0 for sign, w in zip(signs, weights))
    upper = sum(abs(w) for w in weights)
    print("全质量下界、有理质量见证权重和", lower.lower().str(15), upper.upper().str(15))
    print("见证的带符号权重", *(w.str(13) for w in weights))
    return lower, upper


def verify():
    source["ctx"].prec = 1792
    numbers = (39, 87, 88)
    polys = [source["polynomials"](n) for n in numbers]
    torques = [local["torque"](n) for n in numbers]
    d, first, second = polys[0]
    _, _, _, p, linear, required = torques[0]
    c = local["axis"]
    compensation = 2*p*(linear-72*p*(1-c*c)) + 288*p*p*c*c
    lower, upper = budget(d*d, [first*d, second*d-first*first], [required, compensation],
                          ["0", ".85359035"], [-1, 1], curvature=True)
    assert arb("1452.3075") < lower and upper < arb("1452.3077")

    dets = [row[0] for row in polys]
    common = dets[0]*dets[1]*dets[2]
    numerators = [row[1]*dets[(i+1)%3]*dets[(i+2)%3] for i, row in enumerate(polys)]
    lower, upper = budget(common, numerators, [row[-1] for row in torques],
                          ["0", ".28963830", "2.19381747"], [-1, 1, -1])
    assert arb("59687.9087") < lower and upper < arb("59687.9090")


if __name__ == "__main__":
    verify()
