"""平滑计数中点与实际正零点在同一 105 圈真空约束下的十二面读数。"""

import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx


def smooth_height(n):
    # 选取高度 10 以上的递增支。渐近式用于初值，端点异号用于认证。
    def discrepancy(t):
        theta = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
        return theta - (arb(n)-arb(3)/2)*arb.pi()

    def slope(t):
        return (acb(arb(1)/4, t/2).digamma().real - arb.pi().log())/2

    assert slope(arb(10)) > 0
    y = arb(n)-arb(11)/8
    t = 2*arb.pi()*y/(y/arb(1).exp()).lambertw()
    for _ in range(7):
        t = (t-discrepancy(t)/slope(t)).mid()
    radius = arb("1e-40")
    box = t + arb(0, radius)
    assert box > 10 and discrepancy(t-radius) < 0 < discrepancy(t+radius) and slope(box) > 0
    return box


def verify(root):
    def load(topic):
        return run_path(str(root/f"ch39-{topic}.py"))

    shell = load("three-ray-chiral-boundary")
    action = load("mincut-global-winding")
    stationary = load("height-independent-flavor-vacuum")
    cover = load("reference-flavor-global-winding")
    flavor = load("chiral-neutral-flavor-phase")
    angles = load("mincut-reference-ckm-action")
    ctx.prec = 256
    actual = [z.imag for z in acb.zeta_zeros(1, 6)]
    smooth = [smooth_height(i) for i in range(1, 7)]
    assert actual[0] > 14 and shell["soft"]["point"]["study"]["offset"] > 0
    x = arb("-.01046")
    y = x - angles["reference_angles"](flavor)[0]
    tri = action["terms"](shell)
    freq = shell["geo"]["b"] - shell["geo"]["a"]
    deficit = arb(0).union(arb(23)/25*arb(2)**-20/14**2)
    cover["conjugation_symmetry"](root)
    witness_list = json.loads((root/"ch39-twelve-face-smooth-height-witnesses.json").read_text())
    assert {tuple(w["smooth_indices"]) for w in witness_list} == {(4,), (6,), (1,2,3,4,5,6)}
    for witness in witness_list:
        indices = witness["smooth_indices"]
        heights = [s if i in indices else h for i,(s,h) in enumerate(zip(smooth,actual,strict=True),1)]
        weights = {int(q): arb(v)/10**9 for q,v in witness["fixed"].items()}
        unknown = witness["unknown"]
        assert set(weights).isdisjoint(unknown) and set(weights).union(unknown) <= set(range(1,106))
        columns, coefficients = {}, {}
        for q in [*weights, *unknown]:
            coefficients[q] = action["coeff"](tri, q, arb(0))[2].real/12
            grad = stationary["gradient_columns"](action, tri, q, x, y)
            columns[q] = [1, *grad, *(coefficients[q]*(q*freq*h).cos() for h in heights)]
        matrix = arb_mat([columns[q] for q in unknown]).transpose()
        assert not matrix.det().contains(0)
        rhs = [int(k==0)-sum(w*columns[q][k] for q,w in weights.items()) for k in range(11)]
        weights.update(zip(unknown,matrix.solve(arb_mat([[v] for v in rhs])).entries(),strict=True))
        assert min(weights.values()) > 0
        modes = [(q,[w*c for c in action["coeff"](tri,q,deficit)]) for q,w in weights.items()]
        assert cover["global_cover"](action,tri,weights,modes,x,y) < 0
        actual_readout = [sum(w*coefficients[q]*(q*freq*h).cos() for q,w in weights.items()) for h in actual]
        assert max(map(abs,actual_readout)) > arb(".01194")
        print("替换编号",indices,"恢复实际高度后的六项读数",[v.str(12) for v in actual_readout])


if __name__ == "__main__":
    verify(Path(__file__).resolve().parent)
