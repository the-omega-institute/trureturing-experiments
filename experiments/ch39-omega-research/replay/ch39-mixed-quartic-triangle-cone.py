"""十一处实际输入上，混合齐次四次势强端五荷三角正锥的最小最大误差。"""
from argparse import ArgumentParser
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

triangles = run_path(str(Path(__file__).with_name("ch39-quartic-strong-triangle-curvature.py")))
ward = triangles["ward"]
support = (0, 3)  # q=1,2；其余三列的对偶约束有严格余量。


def triangle_rows():
    loops = triangles["triangles"]()
    table = {h: triangles["coefficients"](acb.zeta_zero(h).imag, loops) for h in ward["heights"]}
    base = table[36]
    assert [x > 0 for x in base] == [False, True, True, True, False] and all(not x.contains(0) for x in base)
    assert all(x > 0 for x in table[5457])
    print("第36枚五荷三角行", [x.str(12) for x in base])
    return {h: [v/abs(ref) for v, ref in zip(row, base)] for h, row in table.items()}


def verify_optimum(rows, anchored):
    heights = (5457, 6447) if anchored else (3539, 5457, 6447)
    signs = (1, -1) if anchored else (1, 1, -1)
    constraints = [rows[h] for h in heights]
    rhs_signs = list(signs)
    if anchored:
        constraints.append(rows[36])
        rhs_signs.append(0)
    active = arb_mat([[row[j] for j in support] + [s] for row, s in zip(constraints, rhs_signs)])
    primal = active.solve(arb_mat([[1], [1], [1]])).entries()
    weights, eps = primal[:2], primal[2]
    assert min(primal) > 0
    for h, row in rows.items():
        if h not in heights and (h != 36 or not anchored):
            assert abs(1-sum(w*row[j] for j, w in zip(support, weights))) < eps
    dual = active.transpose().solve(arb_mat([[0], [0], [1]])).entries()
    assert all(y*s > 0 for y, s in zip(dual, signs))
    # 精确系统给出活跃列等号与 ||y||₁=1（参考等式的乘子不计入范数）。
    reduced = [sum(y*row[j] for y, row in zip(dual, constraints)) for j in (1, 2, 4)]
    assert all(z < 0 for z in reduced)
    label = "第36枚归一" if anchored else "一个自由共同总量"
    print(label, "最优误差", eps.str(13, more=True), "非零系数",
          [v.str(9, more=True) for v in weights])
    print("对偶乘子", [v.str(8, more=True) for v in dual],
          "其余三列对偶余量", [v.str(8, more=True) for v in reduced])
    return eps


def direct_rates():
    # 重用固定九次源的原八行构造，在三处留出点取其响应。
    origin = ward["returns"]
    source, poly, nonic = (origin[key] for key in ("source", "poly", "nonic"))
    model, system, rhs = nonic["fit_system"]()
    held = origin["centers"]
    matched = source["pair"]["matched_rows"](tuple(held), refine=True, radius_text="1e-12")
    rates = {}
    for h, (w, parts) in zip(held, matched):
        ctx.prec = 768
        force, _ = source["ball"]["radial_force_and_slope"](parts)
        moment = source["inverse_moment"](model, h, -4, 6)
        gram = poly["gram_matrix"](model, h, moment, nonic["nodes"])
        row = arb_mat([[v] for v in poly["responses"](gram, nonic["coefficients"])])
        functional = system.transpose().solve(row)
        rates[h] = 25*(functional.transpose()*rhs)[0, 0]/((1+5*w)**16*force**2)
        assert rates[h] > 0
        print(h, "原九次源平方速度比", rates[h].str(14, more=True), flush=True)
    return rates


def verify(refine):
    baseline = ward["returns"]["expected_ratios"]
    geometry = triangle_rows()
    inputs = {h: arb(pair[1], arb(".000001"))**2 for h, pair in baseline.items()}
    if refine:
        actual = direct_rates()
        assert all(inputs[h].contains(rate) for h, rate in actual.items())
        inputs = actual
    rows = {h: [inputs.get(h, arb(1))*v for v in row] for h, row in geometry.items()}
    fixed, free = (verify_optimum(rows, anchored) for anchored in (True, False))
    assert arb(".048446") < fixed < arb(".048458")
    assert arb(".048375") < free < arb(".048387")
    if refine:
        assert arb(".04845152") < fixed < arb(".04845159")
        assert arb(".04838059") < free < arb(".04838066")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--refine-rates", action="store_true", help="从原交点重算三处九次源速度")
    verify(parser.parse_args().refine_rates)
