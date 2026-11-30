"""原十九站的四个符号角、无标记三步 Wilson 和与高能根数的半周期见证。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb

square = run_path(str(Path(__file__).with_name("ch39-actual-clock-square-roots.py")))
lifts = run_path(str(Path(__file__).with_name("ch39-even-charge-lifts.py")))
keys = square["keys"]
signs = tuple(product((1,-1), repeat=2))


def corner(model, reference, sign, triangle_center, eigen_center):
    phases = dict(zip(keys, map(acb, sign)))
    edges = {(i,j):(d,g) for i,j,d,g in model["edges"]}
    triangles = [v for v in combinations(range(19),3) if all(e in edges for e in combinations(v,2))]
    trace = sum(lifts["triangle"](edges,phases,v) for v in triangles)
    assert abs(trace-arb(triangle_center)) < arb(".000001")
    arc = square["charged"]["arc"]
    for q, tip in zip((1,-3),eigen_center):
        lowest = arc["light_levels"](model,phases,charge=q,scan=(0,16))[0]
        assert abs(lowest-arb(tip)) < arb(".000001")
    radius = arb(".008")
    tables = square["tables_for"](model,reference,phases,radius)
    excluded, contained = square["decade"]["classify"](tables,None)
    assert excluded > 0 and contained == 0
    print(sign, "荷一三角和", trace.str(12), "两奇荷最低平方频率", *eigen_center,
          "双角半宽", radius.str(3), "全窗根数", contained, flush=True)


def half_turn_witness(model, reference):
    # 另一背景（不翻号）已由两角各减 .015 的旧证书排除。此处认证同时翻号后的根。
    actual = model["phases"](acb.zeta_zero(10594).imag)
    offset = arb("-.015")
    baseline = square["angles_at"](actual,offset,offset)
    target = square["charged"]["phase_spectra"](model,{k:-z for k,z in baseline.items()})
    tables = [a+12*b for a,b in zip(reference,target)]
    roots = []
    def certify(tables,w,ell):
        box = square["decade"]["branches"]["root_box"](
            tables, w.mid().str(18,radius=False), ell.mid().str(18,radius=False),117)
        assert box[0].contains(w) and box[1].contains(ell)
        roots.append(box)
        return box
    _, covered = square["decade"]["classify"](tables,None,certify_small=certify)
    assert covered > 0 and len(roots)==1
    w,ell = roots[0]
    energy = 1000*ell.exp()
    assert arb("-.442") < w < arb("-.4418") and arb("3.088e15") < energy < arb("3.090e15")
    print("两角同时翻号的一根见证",w.str(9),energy.str(9),flush=True)


def verify():
    model, reference = square["geometry"](acb.zeta_zero(35).imag)
    triangle_centers = ("352.437332","292.556672","292.597464","232.876489")
    eigen_centers = (("1.003324","1.031264"),("2.174417","2.063425"),
                     ("2.216833","2.199449"),("1.422441","1.204045"))
    for sign,triangle_center,eigen_center in zip(signs,triangle_centers,eigen_centers,strict=True):
        corner(model,reference,sign,triangle_center,eigen_center)
    half_turn_witness(model,reference)


if __name__ == "__main__":
    verify()
