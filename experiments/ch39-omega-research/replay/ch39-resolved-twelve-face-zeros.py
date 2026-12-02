"""前六枚零点的十二面平均全部归零时，各面轨道还须留下多少读数。"""

from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx


def verify(root):
    def load(topic):
        return run_path(str(root / f"ch39-{topic}.py"))

    geometry = load("mincut-real-triangle-tomography")
    action = load("mincut-global-winding")
    fixed = load("height-independent-flavor-vacuum")
    covering = load("reference-flavor-global-winding")
    shell = load("three-ray-chiral-boundary")
    angles = load("mincut-reference-ckm-action")
    flavor = load("chiral-neutral-flavor-phase")
    ctx.prec = 256
    x = arb("-.01046")
    y = x - angles["reference_angles"](flavor)[0]
    tri = action["terms"](shell)
    counts = Counter(label for frequency, label in geometry["enumerate_faces"]().values()
                     if frequency == (1, -1))
    labels = [(-26877,-115), (-26877,115), (13872,-23), (13872,23)]
    assert counts == Counter({label: 3 for label in labels})
    assert all(soft == 0 for _, soft in tri[1, -1])
    zeros = acb.zeta_zeros(1,6)
    assert len(zeros) == 6 and all(z.real == arb(1)/2 for z in zeros)
    heights = [z.imag for z in zeros]
    assert heights[0] > 14 and all(a < b for a,b in zip(heights,heights[1:]))
    assert shell["soft"]["point"]["study"]["offset"] > 0
    deficit = arb(0).union(arb(23)/25*arb(2)**-20/14**2)
    orders = range(1,112)
    readings = []
    imaginary = []
    for height in heights:
        clocks = shell["geo"]["phases"](height)
        units = [geometry["unit"](label)*clocks[724]/clocks[804] for label in labels]
        powers = {q: [u**q for u in units] for q in orders}
        readings.append({q: [z.real for z in vs] for q,vs in powers.items()})
        imaginary.append({q: [z.imag for z in vs] for q,vs in powers.items()})
    gradients = {q: fixed["gradient_columns"](action,tri,q,x,y) for q in orders}
    means = {q: [sum(table[q])/4 for table in readings] for q in orders}
    coeffs = {q: action["coeff"](tri,q,arb(0)) for q in orders}
    difference = shell["geo"]["a"] - shell["geo"]["b"]
    for q in orders:
        for h,mean in zip(heights,means[q],strict=True):
            assert (mean-coeffs[q][2].real/12*(q*difference*h).cos()).contains(0)

    data = json.loads(Path(__file__).with_suffix(".json").read_text())
    scale = 10**10
    covering["conjugation_symmetry"](root)
    attainable = set()
    scale_bounds = []
    for witness in [*data["witnesses"], *data["extensions"], data["oriented_witness"]]:
        cutoff = witness.get("cutoff", 106)
        targets = witness["targets"] if "targets" in witness else [witness["n"]]
        members = witness.get("members", [0,1,2])
        w = {int(q): arb(v)/scale for q,v in witness["fixed"].items()}
        unknown = witness["unknown"]
        assert set(w).isdisjoint(unknown) and set(w).union(unknown) <= set(range(1,cutoff+1))
        columns = {q: [1, *gradients[q], *means[q],
                       *(readings[n-1][q][i] for n in targets for i in members)]
                   for q in [*w,*unknown]}
        if cutoff == 111:
            columns = {q: [1, *gradients[q], *(v for table in [*readings,*imaginary] for v in table[q])]
                       for q in [*w,*unknown]}
        matrix = arb_mat([columns[q] for q in unknown]).transpose()
        assert not matrix.det().contains(0)
        rhs = [int(k == 0)-sum(mass*columns[q][k] for q,mass in w.items())
               for k in range(matrix.nrows())]
        w.update(zip(unknown,matrix.solve(arb_mat([[v] for v in rhs])).entries(),strict=True))
        assert min(w.values()) > 0
        modes = [(q,[mass*c for c in action["coeff"](tri,q,deficit)]) for q,mass in w.items()]
        assert covering["global_cover"](action,tri,w,modes,x,y) < 0
        # 第四个面读数由均值为零与其余三项为零直接确定。
        silent = tuple(range(4)) if len(members)==3 else tuple(members)
        if cutoff > 106:
            assert cutoff in w
            assert targets == ([4] if cutoff == 107 else list(range(1,7)))
            assert silent == tuple(range(4))
            if cutoff == 109:
                odd = max(abs(sum(mass*table[q][j] for q,mass in w.items()))
                          for table in imaginary for j in range(4))
                print("109 圈逐面实部相消见证的最大虚部", odd.str(14))
                assert odd < arb(".180654")
            print("扩展截止、同时静默的编号、支撑、最高阶权重", cutoff,targets,len(w),w[cutoff].str(12))
            continue
        n, = targets
        attainable.add((n,silent))
        amplitudes = [sum(mass*readings[3][q][j] for q,mass in w.items()) for j in range(4)]
        scale_bounds.append((sum(v*v for v in amplitudes)/4).sqrt())
        print("可同时静默的编号与面标签", n, silent, "支撑", len(w))

    floors = {(0,3): ".03311", (1,2): ".03474", (1,3): ".01201", (0,1,2,3): ".03590"}
    detected = set()
    for cert in data["separators"]:
        members = tuple(cert["members"])
        readout = cert["readout"]
        norm = sum(map(abs,readout))
        assert norm > 0 and all(not m or j in members for j,m in enumerate(readout))
        margins = []
        for q in orders:
            score = sum(c*v for c,v in zip(readout,readings[3][q],strict=True))
            score += sum(c*v for c,v in zip(cert["equal"],[*gradients[q],*means[q]],strict=True))
            target = action["energy"](q,coeffs[q],x,y)
            for i,j,m in cert["comparisons"]:
                assert m >= 0
                rival = action["energy"](q,coeffs[q],arb(i)/10**8,arb(j)/10**8)
                score += m*(target-rival)
            margins.append(score/norm)
        margin = min(margins[:106])
        assert margin > arb(floors[members])
        detected.add(members)
        average = arb(sum(readout))/4
        length = sum((v-average)**2 for v in readout).sqrt()/norm
        rms = margin/(2*length)
        if members == (0,1,2,3):
            assert rms > arb(".03465")
        print("第四枚的必检面标签", members, "最大绝对值下界",margin.str(12),"面均方根下界",rms.str(12))

    assert all((n,tuple(range(4))) in attainable for n in (1,2,3,5,6))
    for size in range(5):
        for subset in combinations(range(4),size):
            quiet = any(set(subset) <= set(labels) for n,labels in attainable if n==4)
            loud = any(set(labels) <= set(subset) for labels in detected)
            assert quiet != loud
    # 到 108 圈为止，对任意共同真空逐圈分离 24 项读数，无须先令均值为零。
    def exclusion(cert, tables, cutoff):
        norm = sum(map(abs,cert["readout"]))
        assert norm > 0
        margins = []
        for q in range(1,cutoff+1):
            rows = [value for table in tables for value in table[q]]
            score = sum(c*v for c,v in zip(cert["readout"],rows,strict=True))
            score += sum(c*v for c,v in zip(cert["gradient"],gradients[q],strict=True))
            target = action["energy"](q,coeffs[q],x,y)
            for i,j,m in cert["comparisons"]:
                assert m >= 0
                score += m*(target-action["energy"](q,coeffs[q],arb(i)/10**8,arb(j)/10**8))
            margins.append(score/norm)
        return min(margins)

    real_bound = exclusion(data["all_lower"], readings, 108)
    assert real_bound > arb(".000779")
    print("108 圈的 24 项实读数统一下界",real_bound.str(12))
    complex_bound = exclusion(data["oriented_lower"], [*readings,*imaginary], 110)
    assert complex_bound > arb(".000034")
    print("110 圈的 48 项实、虚分量统一下界",complex_bound.str(12))
    print("已构造的第四枚均方根上界",min(scale_bounds).str(12))


if __name__ == "__main__":
    verify(Path(__file__).resolve().parent)
