"""一个参考真空高度容许六点相消，任意两个不同的实际高度已足以检出。"""

import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx


def verify(root):
    def load(topic):
        return run_path(str(root / f"ch39-{topic}.py"))

    shell = load("three-ray-chiral-boundary")
    action = load("mincut-global-winding")
    stationary = load("height-independent-flavor-vacuum")
    covering = load("reference-flavor-global-winding")
    flavor = load("chiral-neutral-flavor-phase")
    angles = load("mincut-reference-ckm-action")
    ctx.prec = 256
    x = arb("-.01046")
    y = x - angles["reference_angles"](flavor)[0]
    triangles = action["terms"](shell)
    heights = [z.imag for z in acb.zeta_zeros(1, 6)]
    assert len(heights) == 6 and heights[0] > 14
    assert shell["soft"]["point"]["study"]["offset"] > 0
    deficit = arb(0).union(arb(23)/25*arb(2)**-20/14**2)
    frequency = shell["geo"]["b"] - shell["geo"]["a"]
    orders = range(1, 106)
    bare = {q: action["coeff"](triangles, q, arb(0)) for q in orders}
    variable = {q: action["coeff"](triangles, q, deficit) for q in orders}
    readings = {q: [bare[q][2].real/12*(q*frequency*h).cos() for h in heights]
                for q in orders}

    data = json.loads((root/"ch39-twelve-face-six-zero-prefix.json").read_text())
    witness = data["single_height"]
    weights = {int(q): arb(v)/10**9 for q, v in witness["fixed"].items()}
    unknown = witness["unknown"]
    assert set(weights).isdisjoint(unknown) and set(weights).union(unknown) <= set(orders)
    columns = {q: [1, *action["derivatives"]([(q, variable[q])], x, y)[:2], *readings[q]]
               for q in [*weights, *unknown]}
    matrix = arb_mat([columns[q] for q in unknown]).transpose()
    assert not matrix.det().contains(0)
    rhs = [int(k == 0)-sum(w*columns[q][k] for q, w in weights.items()) for k in range(9)]
    weights.update(zip(unknown, matrix.solve(arb_mat([[v] for v in rhs])).entries(), strict=True))
    assert min(weights.values()) > arb(".00004")
    covering["conjugation_symmetry"](root)
    modes = [(q, [w*c for c in variable[q]]) for q, w in weights.items()]
    drift = covering["global_cover"](action, triangles, weights, modes, x, y)
    assert drift < 0
    print("单高度解覆盖全部亏额，最小支撑权、选向差", min(weights.values()).str(12), drift.str(12))

    # 同一组权在两个不同亏额上驻定。两个偏导对亏额都是仿射式，故其常数项和一次项均为零。
    gradient = {q: stationary["gradient_columns"](action, triangles, q, x, y) for q in orders}
    # 势在目标盒内强凸。让权在中间亏额驻定，端点梯度正比于亏额差的一半。
    soft_slope = [sum(w*gradient[q][k] for q, w in weights.items()) for k in (2, 3)]
    slope_squared = sum(v**2 for v in soft_slope)
    box = arb(".00002")
    _, _, xx, xy, yy = action["derivatives"](modes, x + arb(0, box), y + arb(0, box))
    curvature = 1000
    assert xx > curvature and (xx-curvature)*(yy-curvature) > xy**2
    upper = slope_squared/(8*curvature)
    assert upper < arb(".178")
    # 单位方向 Hessian 范数上界适用于全部允许权及整张环面。
    faces = sum(len(triangles[i, j])*(i*i+j*j) for i, j in ((1,0),(0,1),(1,-1)))
    smoothness = 105**2 * faces
    assert faces == 108

    floors = {(1, 4, 6): ".0001683", (2, 4, 6): ".0022049", (3, 4, 6): ".0065862",
              (4, 5, 6): ".0086231", (1, 2, 3, 4, 5, 6): ".01194"}
    for cert in data["separators"]:
        norm = sum(map(abs, cert["readout"]))
        margins = []
        for q in orders:
            score = sum(m*f for m, f in zip(cert["readout"], readings[q], strict=True))
            score += sum(m*g for m, g in zip(cert["stationary"], gradient[q], strict=True))
            trial = action["energy"](q, variable[q], x, y)
            for i, j, c in cert["comparisons"]:
                assert c >= 0
                other = action["energy"](q, variable[q], arb(i)/10**8, arb(j)/10**8)
                score += c*(trial-other)
            margins.append(score/norm)
        indices = tuple(cert["indices"])
        assert min(margins) > arb(floors[indices])
        print("双高度参考真空", indices, "检出下界", min(margins).str(10))
        if len(indices) == 6:
            # 将两个等式乘子的贡献改写为两端点实际梯度的贡献。
            bare_dual = [arb(c)/norm for c in cert["stationary"][:2]]
            soft_dual = [arb(c)/norm for c in cert["stationary"][2:]]
            gradient_scale = 2*sum((s+deficit*b)**2 for s,b in
                                   zip(soft_dual, bare_dual, strict=True)).sqrt()
            compare_mass = sum(arb(c)/norm for _, _, c in cert["comparisons"])
            lower = arb(".000003")
            allowance = gradient_scale*(2*smoothness*lower).sqrt() + compare_mass*lower*deficit**2
            assert min(margins) > allowance
            first_deficit = arb(23)/25*arb(2)**-20/(heights[0]**2+shell["soft"]["point"]["study"]["offset"])
            assert upper*first_deficit**2 < arb("2.60e-18")
            print("两高度失配除以亏额差平方的下界与构造上界",lower.str(8),upper.str(12))
            print("一组权在全部实际高度上的能隙上界", (upper*first_deficit**2).str(12))



if __name__ == "__main__":
    verify(Path(__file__).resolve().parent)
