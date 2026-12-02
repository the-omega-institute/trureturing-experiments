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


if __name__ == "__main__":
    verify(Path(__file__).resolve().parent)
