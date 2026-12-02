"""首五枚实际读数为零时，沿第六枚通向平滑中点的短弧定位最早相消位置。"""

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
    cover = load("reference-flavor-global-winding")
    flavor = load("chiral-neutral-flavor-phase")
    angles = load("mincut-reference-ckm-action")
    smooth_height = load("twelve-face-smooth-height-control")["smooth_height"]
    ctx.prec = 256
    x = arb("-.01046")
    y = x - angles["reference_angles"](flavor)[0]
    tri = action["terms"](shell)
    h = [z.imag for z in acb.zeta_zeros(1,6)]
    smooth = smooth_height(6)
    freq = shell["geo"]["b"] - shell["geo"]["a"]
    start = freq*h[5]
    displacement = freq*(smooth-h[5])
    assert h[0] > 14 and shell["soft"]["point"]["study"]["offset"] > 0
    orders = range(1,106)
    coeff = {q: action["coeff"](tri,q,arb(0)) for q in orders}
    grad = {q: stationary["gradient_columns"](action,tri,q,x,y) for q in orders}
    factors = {q: c[2].real/12 for q,c in coeff.items()}
    first = {q: [factors[q]*(q*freq*t).cos() for t in h[:5]] for q in orders}
    data = json.loads((root/"ch39-sixth-zero-smoothing-arc.json").read_text())
    scale = 10**10

    # 一行给出 -F_6(t) 的下界，只需在整段上选取至少一行各列为正。
    def correction_rows(certificates):
        constants = []
        for cert in certificates:
            row = []
            for q in orders:
                s = sum(m*v for m,v in zip(cert["grad"],grad[q],strict=True))
                s += sum(m*v for m,v in zip(cert["first_five"],first[q],strict=True))
                ref = action["energy"](q,coeff[q],x,y)
                for i,j,m in cert["comparisons"]:
                    assert m >= 0
                    rival = action["energy"](q,coeff[q],arb(i)/10**8,arb(j)/10**8)
                    s += m*(ref-rival)
                row.append(s/scale)
            constants.append(row)
        return constants

    def cover_parameter(left, right, constants, columns, minimum):
        cells = [(left,right)]
        accepted = 0
        while cells:
            left,right = cells.pop()
            phase = start+left.union(right)*displacement
            values = columns(phase)
            if any(all(v+f > minimum for v,f in zip(row,values,strict=True)) for row in constants):
                accepted += 1
                continue
            assert right-left > arb("1e-9"), (left,right)
            middle = (left+right)/2
            cells.extend(((left,middle),(middle,right)))
        return accepted

    split = arb(82)/100
    accepted = cover_parameter(arb(0), split, correction_rows(data["separators"]),
        lambda phase: [-factors[q]*(q*phase).cos() for q in orders], arb(0))
    slope_cells = cover_parameter(split, arb(1), correction_rows(data["slope_separators"]),
        lambda phase: [-q*displacement*factors[q]*(q*phase).sin() for q in orders], arb(".04"))
    print("全部合格权的弧导数严格大于 0.04，覆盖子区间", slope_cells)

    hit = arb(83)/100
    witness = data["witness"]
    weights = {int(q): arb(v)/10**9 for q,v in witness["fixed"].items()}
    unknown = witness["unknown"]
    assert set(weights).isdisjoint(unknown) and set(weights).union(unknown) <= set(orders)
    columns = {q: [1,*grad[q],*first[q],factors[q]*(q*(start+hit*displacement)).cos()]
               for q in [*weights,*unknown]}
    matrix = arb_mat([columns[q] for q in unknown]).transpose()
    assert not matrix.det().contains(0)
    rhs = [int(k==0)-sum(w*columns[q][k] for q,w in weights.items()) for k in range(11)]
    weights.update(zip(unknown,matrix.solve(arb_mat([[v] for v in rhs])).entries(),strict=True))
    assert min(weights.values()) > 0
    delta = arb(0).union(arb(23)/25*arb(2)**-20/14**2)
    cover["conjugation_symmetry"](root)
    modes = [(q,[w*z for z in action["coeff"](tri,q,delta)]) for q,w in weights.items()]
    assert cover["global_cover"](action,tri,weights,modes,x,y) < 0
    limits = [abs(displacement)*t for t in (arb(82)/100,hit)]
    assert arb(".01504") < limits[0] < limits[1] < arb(".01523")
    print("排除整段的子区间数",accepted,"第六钟差角位移的两端",[a.str(16) for a in limits])


if __name__ == "__main__":
    verify(Path(__file__).resolve().parent)
