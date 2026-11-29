"""三种原壳场在三个实际高度同时取得原角严格局部极小的最少整数份数。"""

from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, arb_poly

root = Path(__file__).resolve().parent
inc = run_path(str(root / "ch39-clock-dirac-axis-separation.py"))
local, source = inc["local"], inc["source"]
positive_on_halfline = run_path(str(root / "ch39-signed-shell-axis-budget.py"))["positive_on_halfline"]
counts = (285, 751, 168)
centers = (".000013452897672", ".425068532652666", "7.979839257932111")
radius = "1e-9"


def responses(number):
    a, b, p, product, linear, required = params = local["torque"](number)
    c = local["axis"]
    missing_curvature = 2*product*(linear - 72*product*(1-c*c)) + 288*product*product*c*c
    rows = []
    for site_potential, sign in ((True, 1), (False, -1)):
        d, first, second = source["polynomials"](number, site_potential=site_potential)
        rows.append((d, sign*first, sign*(second*d-first*first)))
    d, first = inc["reduced_response"](params)
    cosines = [arb(k)/(2*arb(259).sqrt()) for k in (32, -13, -19)]
    z = a*b + p*c
    factors = [arb_poly([4-4*v*z, 1]) for v in cosines]
    second = 32*product * sum(
        (v*factors[(i+1)%3]*factors[(i+2)%3])**2 for i, v in enumerate(cosines)
    )
    rows.append((d, first, second))
    return rows, required, missing_curvature


def totals(data, masses):
    rows, required, cost = data
    slope, curvature, derivatives = -required, -cost, []
    for w, (d, s, k), x in zip(counts, rows, masses):
        den = d(x)
        slope += w*s(x)/den
        curvature += w*k(x)/(den*den)
        derivatives.append(w*(s.derivative()(x)*den - s(x)*d.derivative()(x))/(den*den))
    return slope, curvature, derivatives


def norm(matrix):
    return max(sum(abs(x).upper() for x in row).upper() for row in matrix.tolist())


def verify():
    source["ctx"].prec = 1792
    data = [responses(n) for n in (39, 87, 88)]
    dual = [arb(x)*arb(".99995") for x in ("-2283.606016", "16308.205723", "7573.667734")]
    for family in range(3):
        entries = [row[0][family] for row in data]
        dets = [entry[0] for entry in entries]
        common = dets[0]*dets[1]*dets[2]
        numerator = sum(dual[i]*entry[1]*dets[(i+1)%3]*dets[(i+2)%3]
                        for i, entry in enumerate(entries))
        positive_on_halfline(common-numerator, common.degree())
    lower = sum(y*row[1] for y, row in zip(dual, data))
    assert lower > arb("1203.20")

    point = list(map(arb, centers))
    r = arb(radius)
    box = [x+arb(0, r) for x in point]
    central = [totals(row, point) for row in data]
    bounded = [totals(row, box) for row in data]
    value = arb_mat([[row[0]] for row in central])
    inverse = arb_mat([row[2] for row in central]).inv().mid()
    jacobian = arb_mat([row[2] for row in bounded])
    eye = arb_mat([[int(i == j) for j in range(3)] for i in range(3)])
    q = norm(eye-inverse*jacobian)
    correction = norm(inverse*value)
    assert abs(inverse.det()) > 0 and q < arb(".1") and correction + q*r < r
    assert all(row[1] > 0 for row in bounded)
    print("实权总数下界与达到的整数总数", lower.lower().str(13), sum(counts))
    print("三个高度的严格正总曲率", *(row[1].lower().str(11) for row in bounded))


if __name__ == "__main__":
    verify()
