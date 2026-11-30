"""逐荷十三塔的参考选择稳定性与规范根分类对照。"""
import os
from pathlib import Path
from runpy import run_path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
square = run_path(str(ROOT / "ch39-actual-clock-square-roots.py"))
decade = square["decade"]
charged, equal = square["charged"], square["equal"]
tower = run_path(str(ROOT / "ch39-all-phase-light-tower-floor.py"))

# 38: 已认证半宽 0.0003。57、68、71: 已认证 Schur 谱隙 > 10^-4，
# 利用 30r 的原角扰动界。五等分格 (1,1): 已认证半宽 10^-6。
INDEX_THREE = ((38, ".0003"), (57, ".000003"), (68, ".000003"),
               (71, ".000003"), ("fifth", ".000001"))
# 两个来自原相邻零点证书，另外两个来自原独立角盒研究。
CONTROL = (
    (48067, ("-.43753266019", "28.7084682767"), ("-.448027523743", "28.8470587723")),
    (48068, ("-.44305296390", "28.7682758889"), None),
    (10593, None, ("-.406902035845", "28.3636057258")),
    (10594, ("-.4434405338", "28.772807513"), None),
)


def phases_at(model, label):
    if label == "fifth":
        return {k: acb(0, 2*arb.pi()/5).exp() for k in square["keys"]}
    z = acb.zeta_zero(label)
    assert z.real == arb(1)/2
    return model["phases"](z.imag)


def combine(reference, target):
    tables = [r+12*t for r,t in zip(reference,target)]
    assert len(tables) == 5 and all(len(row) == 117 for row in tables)
    return tables


def verify_index_three_boxes(model):
    bands = tower["rank_bounds"](model)
    # 一份参考塔独立遍历全相位环面。逐秩放宽仍涵盖其实际相关谱。
    any_reference = [[a.union(b).log()/2-arb(32).log() for a,b in bands[q]]
                     for q in charged["charges"]]
    degrees = [0]*19
    for i,j,d,_ in model["edges"]:
        if d in square["keys"]:
            degrees[i] += 1
            degrees[j] += 1
    for label, text in INDEX_THREE:
        radius = arb(text)
        center = phases_at(model,label)
        target = [[v.log()/2-arb(32).log()
                   for v in square["squared_levels"](model,center,radius,degrees,q)]
                  for q in charged["charges"]]
        # 原区间 Newton 分类把整个 w,L 闭窗一次排除。
        diagonal = decade["classify"](combine(target,target),None)
        arbitrary = decade["classify"](combine(any_reference,target),None)
        assert diagonal == arbitrary == (1,0)
        assert all(outer.contains(inner) for outer_row,inner_row in zip(any_reference,target)
                   for outer,inner in zip(outer_row,inner_row))
        print("I=3", label, "radius", text, "self/any reference", diagonal, arbitrary,
              flush=True)


def classify(tables, seed):
    if seed is None:
        excluded, contained = decade["classify"](tables,None)
        assert excluded > 0 and contained == 0
        return "no root", excluded, contained
    # 原收缩认证证明较宽盒内恰有一个根，随后逐盒分类证明全窗没有别的根。
    w, length = map(arb,seed)
    box = (w+arb(0,arb("2e-6")), length+arb(0,arb("1e-4")))
    assert arb("-.45") < box[0] < arb("-.40")
    assert arb("1e15") < 1000*box[1].exp() < arb("1e16")
    root = decade["branches"]["root_box"](tables,*seed,117,refine=True)
    assert all(wide.contains(narrow) for wide,narrow in zip(box,root))
    excluded, contained = decade["classify"](tables,box)
    assert contained > 0
    return ("unique root", root[0].str(15), root[1].str(15),
            (1000*root[1].exp()).str(15), excluded, contained)


def verify_controls(model):
    reference = charged["phase_spectra"](model,phases_at(model,35),radius_text="1e-12")
    # 原净零证书中 (0,0,8) 的闭盒及同时反号，
    # 对应 [0,pi/16]^2 及 [-pi/16,0]^2。
    for label, original_seed, self_seed in CONTROL:
        phases = phases_at(model,label)
        angles = [phases[k].arg() for k in square["keys"]]
        assert (all(0 < a < arb.pi()/16 for a in angles)
                or all(-arb.pi()/16 < a < 0 for a in angles))
        target = charged["phase_spectra"](model,phases,radius_text="1e-12")
        original = classify(combine(reference,target),original_seed)
        diagonal = classify(combine(target,target),self_seed)
        print("I=0",label,"original",original,"self",diagonal,flush=True)


def verify():
    model,_,_ = equal["shell"]()
    ctx.prec = 160
    verify_index_three_boxes(model)
    verify_controls(model)


if __name__ == "__main__":
    verify()
