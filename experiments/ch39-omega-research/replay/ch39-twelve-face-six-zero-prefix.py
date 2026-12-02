"""前五枚实际正零点的十二面因子可同时消失，第六枚给出统一分离证书。"""

import json
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, arb_mat, ctx


def certify(root):
    def load(topic):
        return run_path(str(root / f"ch39-{topic}.py"))

    shell = load("three-ray-chiral-boundary")
    action = load("mincut-global-winding")
    fixed = load("height-independent-flavor-vacuum")
    global_model = load("reference-flavor-global-winding")
    angles = load("mincut-reference-ckm-action")
    flavor = load("chiral-neutral-flavor-phase")
    ctx.prec = 256

    x = arb("-.01046")
    y = x - angles["reference_angles"](flavor)[0]
    triangles = action["terms"](shell)
    orders = range(1, 107)
    coeff = {q: action["coeff"](triangles, q, arb(0)) for q in orders}
    grad = {q: fixed["gradient_columns"](action, triangles, q, x, y) for q in orders}
    zeros = acb.zeta_zeros(1, 6)
    assert len(zeros) == 6 and all(z.real == arb(1)/2 for z in zeros)
    heights = [z.imag for z in zeros]
    assert heights[0] > 14 and all(a < b for a, b in zip(heights, heights[1:]))
    frequency = shell["geo"]["b"] - shell["geo"]["a"]
    readings = {q: [coeff[q][2].real * (q*frequency*h).cos()/12 for h in heights]
                for q in orders}

    certificates = json.loads(Path(__file__).with_suffix(".json").read_text())
    scale = 10**9
    global_model["conjugation_symmetry"](root)
    cap = arb(23)/25 * arb(2)**-20 / 14**2
    assert shell["soft"]["point"]["study"]["offset"] > 0
    delta = arb(0).union(cap)

    feasible = []
    extended = certificates["cutoff_106"]
    for witness in [*certificates["witnesses"], extended]:
        indices = witness["indices"]
        weights = {int(q): arb(p)/scale for q, p in witness["fixed"].items()}
        unknown = witness["unknown"]
        assert set(weights).isdisjoint(unknown) and set(weights).union(unknown) <= set(orders)
        columns = {q: [arb(1), *grad[q], *(readings[q][i-1] for i in indices)]
                   for q in orders}
        matrix = arb_mat([columns[q] for q in unknown]).transpose()
        assert not matrix.det().contains(0)
        rhs = [arb(int(k == 0)) - sum(w*columns[q][k] for q, w in weights.items())
               for k in range(5 + len(indices))]
        solution = matrix.solve(arb_mat([[r] for r in rhs])).entries()
        weights.update(zip(unknown, solution, strict=True))
        assert min(weights.values()) > 0
        modes = [(q, [w*c for c in action["coeff"](triangles, q, delta)])
                 for q, w in weights.items()]
        drift = global_model["global_cover"](action, triangles, weights, modes, x, y)
        assert drift < 0
        if witness is extended:
            assert arb(".00864") < weights[106] < arb(".008707")
            print("六枚全消见证的第 106 圈权重", weights[106].str(16))
        else:
            assert 106 not in weights
            feasible.append(set(indices))
        print("相消编号", indices, "最小支撑权", min(weights.values()).str(12))
        if indices == [1, 2, 3, 4, 5]:
            sixth = sum(w*readings[q][5] for q, w in weights.items())
            print("首五枚相消见证的第六枚因子", sixth.str(18))

    def score_columns(cert, readout, norm):
        margins = []
        for q in orders:
            terms = sum(c*r for c, r in zip(readout, readings[q], strict=True))
            terms += sum(c*r for c, r in zip(cert["stationary"], grad[q], strict=True))
            reference = action["energy"](q, coeff[q], x, y)
            for i, j, c in cert["comparisons"]:
                assert c >= 0
                competitor = action["energy"](q, coeff[q], arb(i)/10**8, arb(j)/10**8)
                terms += c * (reference - competitor)
            margins.append(terms/norm)
        return margins

    separated = []
    floors = {(1, 4, 6): ".0001683", (2, 4, 6): ".0022049", (3, 4, 6): ".0065862",
              (4, 5, 6): ".0086231", (1, 2, 3, 4, 5, 6): ".01194"}
    conditional = certificates["conditional"]
    for cert in [*certificates["separators"], conditional]:
        indices = tuple(cert["indices"])
        readout = cert["readout"]
        norm = sum(map(abs, readout))
        assert norm > 0 and len(readout) == 6
        assert all(not c or i in indices for i, c in enumerate(readout, 1))
        margins = score_columns(cert, readout, norm)
        bound = min(margins[:105])
        if cert is conditional:
            assert readout[-1] < 0
            ceiling = -bound*norm/abs(readout[-1])
            assert ceiling < arb("-.0348267")
            print("首五枚相消时第六枚的上界", ceiling.str(16))
        else:
            assert bound > arb(floors[indices])
            if len(indices) == 6:
                assert margins[105] < 0
                necessary = bound/(bound-margins[105])
                print("六枚全消所需第 106 圈权重的下界", necessary.str(16))
                assert necessary > 0
            separated.append(set(indices))
            print("检出名单", indices, "最大绝对读数下界", bound.str(16))

    # 目标为第 106 圈权重。消零和驻点的乘子项加权为零，比较项非正。
    floor = certificates["weight_floor"]
    score = score_columns(floor, floor["readout"], 10**10)
    score[105] += 1
    assert min(score) > arb(".0086448")
    print("第 106 圈权重的直接下界", min(score).str(16))

    detected = 0
    for size in range(7):
        for subset in combinations(range(1, 7), size):
            nodes = set(subset)
            can_cancel = any(nodes <= witness for witness in feasible)
            must_detect = any(cert <= nodes for cert in separated)
            assert can_cancel != must_detect
            assert must_detect == ({4, 6} <= nodes and len(nodes) >= 3)
            detected += must_detect
    assert detected == 15


if __name__ == "__main__":
    certify(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
